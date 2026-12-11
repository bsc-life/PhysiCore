#include <iostream>
#include <memory>
#include <numbers>
#include <span>
#include <tuple>
#include <utility>

#include <biofvm/agent.h>
#include <biofvm/microenvironment_builder.h>
#include <common/generic_agent_container.h>
#include <physicell/environment_builder.h>
#include <physicell/mechanical_agent.h>

#include "common/base_agent_data.h"
#include "common/mesh.h"

using namespace physicore;

namespace {
struct physicore_agent_data
{
	// Combined agents have no data beyond the subsystem storages.
	void add() {}
	void remove_at(index_t /*position*/) {}
};

class physicore_agent : public reactions_diffusion::biofvm::agent, public mechanics::physicell::mechanical_agent
{
public:
	using DataType = physicore_agent_data;
	using InterfaceType = physicore_agent;

	physicore_agent(
		index_t index,
		std::tuple<std::unique_ptr<base_agent_data>, std::unique_ptr<reactions_diffusion::biofvm::agent_data>,
				   std::unique_ptr<mechanics::physicell::mechanical_agent_data>, std::unique_ptr<physicore_agent_data>>&
			data)
		: base_agent_interface(index),
		  reactions_diffusion::biofvm::agent(index, *std::get<1>(data)),
		  mechanics::physicell::mechanical_agent(index, *std::get<2>(data))
	{}

	std::span<real_t> position() override { return reactions_diffusion::biofvm::agent::position(); }
};
} // namespace

int main(int argc, char** argv)
{
	(void)argv;
	(void)argc;

	using core_agent_container =
		physicore::generic_agent_and_data_container<base_agent, reactions_diffusion::biofvm::agent,
													mechanics::physicell::mechanical_agent, physicore_agent>;

	constexpr real_t timestep = 0.1;
	constexpr index_t steps = 10;
	const cartesian_mesh mesh(3, { 0, 0, 0 }, { 1000, 1000, 1000 }, { 20, 20, 20 });

	reactions_diffusion::biofvm::microenvironment_builder diffusion_builder;
	diffusion_builder.resize(mesh.dims, mesh.bounding_box_mins, mesh.bounding_box_maxs, mesh.voxel_shape);
	diffusion_builder.set_name("physicore");
	diffusion_builder.set_time_units("s");
	diffusion_builder.set_space_units("micron");
	diffusion_builder.set_time_step(timestep);
	diffusion_builder.set_simulation_time(steps * timestep);
	diffusion_builder.add_density("oxygen", "dimensionless", 10.0, 0.0, 1.0);
	const std::shared_ptr<reactions_diffusion::biofvm::microenvironment> micro_env = diffusion_builder.build();

	mechanics::physicell::environment_builder mechanics_builder;
	mechanics_builder.resize(mesh.dims, mesh.bounding_box_mins, mesh.bounding_box_maxs, mesh.voxel_shape);
	mechanics_builder.set_time_step(timestep);
	mechanics_builder.set_simulation_time(steps * timestep);
	mechanics_builder.add_substrate("oxygen");
	mechanics::physicell::mechanical_parameters cell_type;
	cell_type.name = "example";
	cell_type.radius = 30.0;
	cell_type.cell_BM_repulsion_strength = 100.0;
	cell_type.relative_maximum_adhesion_distance = 1.25;
	cell_type.cell_adhesion_affinities = { 1.0 };
	cell_type.chemotaxis_sensitivities = { 0.0 };
	mechanics_builder.add_agent_type(std::move(cell_type));
	auto mech_env = mechanics_builder.build();

	auto base_data = std::make_unique<physicore::base_agent_data>(mesh.dims);
	auto mech_data = std::make_unique<mechanics::physicell::mechanical_agent_data>(
		*base_data, mech_env->agent_types_count, micro_env->substrates_count);
	auto biofvm_data =
		std::make_unique<reactions_diffusion::biofvm::agent_data>(*base_data, micro_env->substrates_count);
	auto core_data = std::make_unique<physicore_agent_data>();
	auto container = std::make_shared<core_agent_container>(std::move(base_data), std::move(biofvm_data),
															std::move(mech_data), std::move(core_data));
	micro_env->agents = container;
	mech_env->agents = container;
	mech_env->diffusion = micro_env;

	mech_env->create_with_type(0);
	auto* agent = container->get_agent_at(0);
	// Wall repulsion moves the agent across a diffusion voxel boundary.
	agent->position()[0] = 19.0;
	agent->position()[1] = 500.0;
	agent->position()[2] = 500.0;
	agent->volume() = (4.0 / 3.0) * std::numbers::pi_v<real_t> * agent->radius() * agent->radius() * agent->radius();
	agent->uptake_rates()[0] = 0.1;

	micro_env->solver->initialize(*micro_env);
	mech_env->solver->initialize(*mech_env);

	for (index_t step = 0; step < steps; ++step)
	{
		micro_env->solver->transfer_to_device(*micro_env);
		micro_env->run_single_timestep();
		micro_env->solver->transfer_to_host(*micro_env);

		mech_env->run_single_timestep();
		micro_env->solver->recompute_positional_data(*micro_env);
	}

	std::cout << "time=" << steps * timestep << " agents=" << container->size() << " x=" << agent->position()[0]
			  << " oxygen=" << micro_env->get_substrate_density(0, agent->position()) << '\n';
	return 0;
}
