#include <biofvm/microenvironment.h>
#include <biofvm/microenvironment_builder.h>
#include <common/generic_agent_container.h>
#include <common/generic_agent_solver.h>
#include <gtest/gtest.h>
#include <noarr/structures/interop/bag.hpp>
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>

#include "cell_solver.h"
#include "diffusion_solver.h"
#include "namespace_config.h"

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
	#define PREPEND_TEST_NAME(name) cuda##name
#else
	#define PREPEND_TEST_NAME(name) tbb##name
#endif

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm;

using namespace physicore::reactions_diffusion::biofvm::kernels::PHYSICORE_THRUST_SOLVER_NAMESPACE;

namespace {
std::unique_ptr<microenvironment> default_microenv(cartesian_mesh mesh, bool compute_interalized)
{
	const real_t timestep = 0.01;
	const index_t substrates_count = 2;

	auto diff_coefs = std::make_unique<real_t[]>(2);
	diff_coefs[0] = 4;
	diff_coefs[1] = 2;
	auto decay_rates = std::make_unique<real_t[]>(2);
	decay_rates[0] = 5;
	decay_rates[1] = 3;

	auto initial_conds = std::make_unique<real_t[]>(2);
	initial_conds[0] = 1;
	initial_conds[1] = 1;

	auto m = std::make_unique<microenvironment>(mesh, substrates_count, timestep);
	m->diffusion_coefficients = std::move(diff_coefs);
	m->decay_rates = std::move(decay_rates);
	m->initial_conditions = std::move(initial_conds);

	m->compute_internalized_substrates = compute_interalized;

	return m;
}

void compute_expected_agent_internalized_1d(auto&& densities, microenvironment& m, agent_data& agent_data,
											std::vector<real_t>& expected_internalized)
{
	for (index_t i = 0; i < agent_data.base_data.agents_count; i++)
	{
		for (index_t s = 0; s < m.substrates_count; s++)
		{
			auto num = agent_data.secretion_rates[i * m.substrates_count + s]
					   * agent_data.saturation_densities[i * m.substrates_count + s] * m.diffusion_timestep
					   * agent_data.volumes[i];

			auto denom = (agent_data.secretion_rates[i * m.substrates_count + s]
						  + agent_data.uptake_rates[i * m.substrates_count + s])
						 * m.diffusion_timestep * agent_data.volumes[i] / (real_t)m.mesh.voxel_volume();
			auto factor = agent_data.net_export_rates[i * m.substrates_count + s] * m.diffusion_timestep;

			auto mesh_idx =
				m.mesh.voxel_position(std::span<const real_t>(agent_data.base_data.positions.data() + i, 1));

			expected_internalized[i * m.substrates_count + s] -=
				((real_t)m.mesh.voxel_volume() * -denom * densities.template at<'x', 's'>(mesh_idx[0], s) + num)
				+ factor;
		}
	}
}

std::vector<real_t> compute_expected_agent_densities_1d(auto densities, microenvironment& m, agent_data& agent_data)
{
	std::vector<real_t> expected_densities(m.mesh.voxel_count() * m.substrates_count, 0);

	for (index_t s = 0; s < m.substrates_count; s++)
	{
		for (index_t x = 0; x < m.mesh.grid_shape[0]; x++)
		{
			real_t num = 0;
			real_t denom = 0;
			real_t factor = 0;

			for (index_t i = 0; i < agent_data.base_data.agents_count; i++)
			{
				if (m.mesh.voxel_position(std::span(agent_data.base_data.positions.data() + i, 1))[0] == x)
				{
					num += agent_data.secretion_rates[i * m.substrates_count + s]
						   * agent_data.saturation_densities[i * m.substrates_count + s] * m.diffusion_timestep
						   * agent_data.volumes[i] / (real_t)m.mesh.voxel_volume();

					denom += (agent_data.secretion_rates[i * m.substrates_count + s]
							  + agent_data.uptake_rates[i * m.substrates_count + s])
							 * m.diffusion_timestep * agent_data.volumes[i] / (real_t)m.mesh.voxel_volume();

					factor += agent_data.net_export_rates[i * m.substrates_count + s] * m.diffusion_timestep
							  / (real_t)m.mesh.voxel_volume();
				}
			}
			expected_densities[x * m.substrates_count + s] =
				((densities.template at<'x', 's'>(x, s) + num) / (1 + denom) + factor);
		}
	}

	return expected_densities;
}

void set_default_agent_values(agent_interface* a, index_t rates_offset, index_t volume, std::array<real_t, 3> position,
							  index_t dims)
{
	a->secretion_rates()[0] = static_cast<real_t>(rates_offset + 100);
	a->secretion_rates()[1] = 0;

	a->uptake_rates()[0] = static_cast<real_t>(rates_offset + 200);
	a->uptake_rates()[1] = 0;

	a->saturation_densities()[0] = static_cast<real_t>(rates_offset + 300);
	a->saturation_densities()[1] = 0;

	a->net_export_rates()[0] = 0;
	a->net_export_rates()[1] = static_cast<real_t>(rates_offset + 400);

	a->fraction_released_at_death()[0] = 1;
	a->fraction_released_at_death()[1] = 1;

	a->volume() = static_cast<real_t>(volume);

	for (index_t i = 0; i < dims; ++i)
		a->position()[i] = position[i];
}

class RecomputeTest : public testing::TestWithParam<std::tuple<bool, bool>>
{};
} // namespace

#if THRUST_DEVICE_SYSTEM == THRUST_DEVICE_SYSTEM_CUDA
INSTANTIATE_TEST_SUITE_P(cudaThrustCellSolverTest, RecomputeTest,
						 testing::Combine(testing::Values(true, false), testing::Values(true, false)));
#else
INSTANTIATE_TEST_SUITE_P(tbbThrustCellSolverTest, RecomputeTest,
						 testing::Combine(testing::Values(true, false), testing::Values(true, false)));
#endif


TEST_P(RecomputeTest, Simple1D)
{
	const bool compute_internalized = std::get<0>(GetParam());
	const bool recompute = std::get<1>(GetParam());

	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 60, 20, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	auto* a1 = m->agents->create();
	auto* a2 = m->agents->create();
	auto* a3 = m->agents->create();

	set_default_agent_values(a1, 0, 1000, { 10, 0, 0 }, 1);
	set_default_agent_values(a2, 400, 1000, { 30, 0, 0 }, 1);
	set_default_agent_values(a3, 800, 1000, { 50, 0, 0 }, 1);

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);

	mgr.transfer_to_device();
	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	auto dens_l = d_s.get_substrates_layout<1>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	if (compute_internalized)
	{
		EXPECT_NEAR(a1->internalized_substrates()[0], -216000.000000, 1e-6);
		EXPECT_NEAR(a1->internalized_substrates()[1], -4, 1e-6);

		EXPECT_NEAR(a2->internalized_substrates()[0], -1469052.6, 0.1);
		EXPECT_NEAR(a2->internalized_substrates()[1], -8, 1e-6);

		EXPECT_NEAR(a3->internalized_substrates()[0], -2927703.8, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -12, 1e-6);
	}

	EXPECT_NEAR((densities.template at<'x', 's'>(0, 0)), 28, 1e-6);
	EXPECT_NEAR((densities.template at<'x', 's'>(0, 1)), 1.0005, 1e-6);

	EXPECT_NEAR((densities.template at<'x', 's'>(1, 0)), 184.63158, 1e-5);
	EXPECT_NEAR((densities.template at<'x', 's'>(1, 1)), 1.001, 1e-6);

	EXPECT_NEAR((densities.template at<'x', 's'>(2, 0)), 366.963, 1e-3);
	EXPECT_NEAR((densities.template at<'x', 's'>(2, 1)), 1.0015, 1e-6);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, recompute);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		EXPECT_NEAR(a1->internalized_substrates()[0], -373091, 0.1);
		EXPECT_NEAR(a1->internalized_substrates()[1], -8, 1e-6);

		EXPECT_NEAR(a2->internalized_substrates()[0], -2087601.1, 0.1);
		EXPECT_NEAR(a2->internalized_substrates()[1], -16, 1e-6);

		EXPECT_NEAR(a3->internalized_substrates()[0], -3795171.5, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -24, 1e-6);
	}

	EXPECT_NEAR((densities.at<'x', 's'>(0, 0)), 47.636364, 1e-4);
	EXPECT_NEAR((densities.at<'x', 's'>(0, 1)), 1.001, 1e-6);

	EXPECT_NEAR((densities.at<'x', 's'>(1, 0)), 261.95, 1e-2);
	EXPECT_NEAR((densities.at<'x', 's'>(1, 1)), 1.002, 1e-6);

	EXPECT_NEAR((densities.at<'x', 's'>(2, 0)), 475.39642, 1e-4);
	EXPECT_NEAR((densities.at<'x', 's'>(2, 1)), 1.003, 1e-6);

	s.release_internalized_substrates(*m, d_s, mgr, 0);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		EXPECT_DOUBLE_EQ((densities.at<'x', 's'>(0, 0)), 1);
		EXPECT_DOUBLE_EQ((densities.at<'x', 's'>(0, 1)), 1);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[0], 0);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[1], 0);
	}
}

TEST_P(RecomputeTest, Simple2D)
{
	const bool compute_internalized = std::get<0>(GetParam());
	const bool recompute = std::get<1>(GetParam());

	const cartesian_mesh mesh(2, { 0, 0, 0 }, { 60, 60, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	auto* a1 = m->agents->create();
	auto* a2 = m->agents->create();
	auto* a3 = m->agents->create();

	set_default_agent_values(a1, 0, 1000, { 10, 10, 0 }, 2);
	set_default_agent_values(a2, 400, 1000, { 30, 30, 0 }, 2);
	set_default_agent_values(a3, 800, 1000, { 50, 50, 0 }, 2);

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);

	mgr.transfer_to_device();
	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	auto dens_l = d_s.get_substrates_layout<2>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	if (compute_internalized)
	{
		EXPECT_NEAR(a1->internalized_substrates()[0], -216000.000000, 1e-6);
		EXPECT_NEAR(a1->internalized_substrates()[1], -4, 1e-6);

		EXPECT_NEAR(a2->internalized_substrates()[0], -1469052.6, 0.1);
		EXPECT_NEAR(a2->internalized_substrates()[1], -8, 1e-6);

		EXPECT_NEAR(a3->internalized_substrates()[0], -2927703.8, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -12, 1e-6);
	}

	EXPECT_NEAR((densities.at<'x', 'y', 's'>(0, 0, 0)), 28, 1e-6);
	EXPECT_NEAR((densities.at<'x', 'y', 's'>(0, 0, 1)), 1.0005, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 's'>(1, 1, 0)), 184.63158, 1e-5);
	EXPECT_NEAR((densities.at<'x', 'y', 's'>(1, 1, 1)), 1.001, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 's'>(2, 2, 0)), 366.963, 1e-3);
	EXPECT_NEAR((densities.at<'x', 'y', 's'>(2, 2, 1)), 1.0015, 1e-6);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, recompute);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		EXPECT_NEAR(a1->internalized_substrates()[0], -373091, 0.1);
		EXPECT_NEAR(a1->internalized_substrates()[1], -8, 1e-6);

		EXPECT_NEAR(a2->internalized_substrates()[0], -2087601.1, 0.1);
		EXPECT_NEAR(a2->internalized_substrates()[1], -16, 1e-6);

		EXPECT_NEAR(a3->internalized_substrates()[0], -3795171.5, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -24, 1e-6);
	}

	EXPECT_NEAR((densities.at<'x', 'y', 's'>(0, 0, 0)), 47.636364, 1e-6);
	EXPECT_NEAR((densities.at<'x', 'y', 's'>(0, 0, 1)), 1.001, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 's'>(1, 1, 0)), 261.95, 1e-2);
	EXPECT_NEAR((densities.at<'x', 'y', 's'>(1, 1, 1)), 1.002, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 's'>(2, 2, 0)), 475.39642, 1e-4);
	EXPECT_NEAR((densities.at<'x', 'y', 's'>(2, 2, 1)), 1.003, 1e-6);

	s.release_internalized_substrates(*m, d_s, mgr, 0);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		EXPECT_DOUBLE_EQ((densities.at<'x', 'y', 's'>(0, 0, 0)), 1);
		EXPECT_DOUBLE_EQ((densities.at<'x', 'y', 's'>(0, 0, 1)), 1);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[0], 0);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[1], 0);
	}
}

TEST_P(RecomputeTest, Simple3D)
{
	const bool compute_internalized = std::get<0>(GetParam());
	const bool recompute = std::get<1>(GetParam());

	const cartesian_mesh mesh(3, { 0, 0, 0 }, { 60, 60, 60 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	auto* a1 = m->agents->create();
	auto* a2 = m->agents->create();
	auto* a3 = m->agents->create();

	set_default_agent_values(a1, 0, 1000, { 10, 10, 10 }, 3);
	set_default_agent_values(a2, 400, 1000, { 30, 30, 30 }, 3);
	set_default_agent_values(a3, 800, 1000, { 50, 50, 50 }, 3);

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);

	mgr.transfer_to_device();
	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	auto dens_l = d_s.get_substrates_layout<3>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	if (compute_internalized)
	{
		EXPECT_NEAR(a1->internalized_substrates()[0], -216000.000000, 1e-6);
		EXPECT_NEAR(a1->internalized_substrates()[1], -4, 1e-6);

		EXPECT_NEAR(a2->internalized_substrates()[0], -1469052.6, 0.1);
		EXPECT_NEAR(a2->internalized_substrates()[1], -8, 1e-6);

		EXPECT_NEAR(a3->internalized_substrates()[0], -2927703.8, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -12, 1e-6);
	}

	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(0, 0, 0, 0)), 28, 1e-6);
	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(0, 0, 0, 1)), 1.0005, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(1, 1, 1, 0)), 184.63158, 1e-5);
	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(1, 1, 1, 1)), 1.001, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(2, 2, 2, 0)), 366.963, 1e-3);
	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(2, 2, 2, 1)), 1.0015, 1e-6);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, recompute);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		EXPECT_NEAR(a1->internalized_substrates()[0], -373091, 0.1);
		EXPECT_NEAR(a1->internalized_substrates()[1], -8, 1e-6);

		EXPECT_NEAR(a2->internalized_substrates()[0], -2087601.1, 0.1);
		EXPECT_NEAR(a2->internalized_substrates()[1], -16, 1e-6);

		EXPECT_NEAR(a3->internalized_substrates()[0], -3795171.5, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -24, 1e-6);
	}

	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(0, 0, 0, 0)), 47.636364, 1e-6);
	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(0, 0, 0, 1)), 1.001, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(1, 1, 1, 0)), 261.95, 1e-2);
	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(1, 1, 1, 1)), 1.002, 1e-6);

	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(2, 2, 2, 0)), 475.39642, 1e-4);
	EXPECT_NEAR((densities.at<'x', 'y', 'z', 's'>(2, 2, 2, 1)), 1.003, 1e-6);

	s.release_internalized_substrates(*m, d_s, mgr, 0);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		EXPECT_DOUBLE_EQ((densities.at<'x', 'y', 'z', 's'>(0, 0, 0, 0)), 1);
		EXPECT_DOUBLE_EQ((densities.at<'x', 'y', 'z', 's'>(0, 0, 0, 1)), 1);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[0], 0);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[1], 0);
	}
}

namespace {
class agent_retriever : public generic_agent_solver<agent>
{
public:
	using generic_agent_solver<agent>::retrieve_agent_data;
};
} // namespace

TEST_P(RecomputeTest, Conflict)
{
	const bool compute_internalized = std::get<0>(GetParam());
	const bool recompute = std::get<1>(GetParam());

	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 60, 20, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	std::vector<agent_interface*> agents;

	agents.reserve(6);
	for (int i = 0; i < 6; i++)
		agents.push_back(m->agents->create());

	set_default_agent_values(agents[0], 0, 500, { 10, 0, 0 }, 1);

	set_default_agent_values(agents[1], 600, 1000, { 30, 0, 0 }, 1);
	set_default_agent_values(agents[2], 1100, 1500, { 30, 0, 0 }, 1);

	set_default_agent_values(agents[3], 1600, 2000, { 50, 0, 0 }, 1);
	set_default_agent_values(agents[4], 2100, 2500, { 50, 0, 0 }, 1);
	set_default_agent_values(agents[5], 2600, 3000, { 50, 0, 0 }, 1);

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);
	mgr.transfer_to_device();

	auto dens_l = d_s.get_substrates_layout<1>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	auto& agent_data = agent_retriever().retrieve_agent_data(*m->agents);

	std::vector<real_t> expected_internalized(agent_data.base_data.agents_count * m->substrates_count, 0);
	auto expected_densities = compute_expected_agent_densities_1d(densities, *m, agent_data);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	compute_expected_agent_internalized_1d(densities, *m, agent_data, expected_internalized);

	if (compute_internalized)
	{
		for (std::size_t i = 0; i < agents.size(); i++)
		{
			EXPECT_NEAR(agents[i]->internalized_substrates()[0], expected_internalized[2 * i], 1e-6);
			EXPECT_NEAR(agents[i]->internalized_substrates()[1], expected_internalized[2 * i + 1], 1e-6);
		}
	}

	for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
	{
		EXPECT_NEAR((densities.at<'x', 's'>(x, 0)), expected_densities[2 * x], 1e-6);
		EXPECT_NEAR((densities.at<'x', 's'>(x, 1)), expected_densities[2 * x + 1], 1e-6);
	}

	expected_densities = compute_expected_agent_densities_1d(densities, *m, agent_data);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, recompute);
	mgr.transfer_to_host();

	compute_expected_agent_internalized_1d(densities, *m, agent_data, expected_internalized);

	if (compute_internalized)
	{
		for (std::size_t i = 0; i < agents.size(); i++)
		{
			EXPECT_NEAR(agents[i]->internalized_substrates()[0], expected_internalized[2 * i], 1e-6);
			EXPECT_NEAR(agents[i]->internalized_substrates()[1], expected_internalized[2 * i + 1], 1e-6);
		}
	}

	for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
	{
		EXPECT_NEAR((densities.at<'x', 's'>(x, 0)), expected_densities[2 * x], 1e-6);
		EXPECT_NEAR((densities.at<'x', 's'>(x, 1)), expected_densities[2 * x + 1], 1e-6);
	}

	s.release_internalized_substrates(*m, d_s, mgr);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
		{
			EXPECT_NEAR((densities.at<'x', 's'>(x, 0)), 1, 1e-6);
			EXPECT_NEAR((densities.at<'x', 's'>(x, 1)), 1, 1e-6);
		}
	}
}

TEST_P(RecomputeTest, ConflictBig)
{
	const bool compute_internalized = std::get<0>(GetParam());
	const bool recompute = std::get<1>(GetParam());
	const index_t conflict_in_each_voxel = 50;

	cartesian_mesh mesh(1, { 0, 0, 0 }, { 2000, 20, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	std::vector<agent_interface*> agents;

	for (index_t i = 0; i < mesh.grid_shape[0]; i++)
	{
		for (index_t j = 0; j < conflict_in_each_voxel; j++)
		{
			agents.push_back(m->agents->create());
			set_default_agent_values(agents.back(), 0, 500, mesh.voxel_center({ i, 0, 0 }), 1);
		}
	}

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);
	mgr.transfer_to_device();

	auto dens_l = d_s.get_substrates_layout<1>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	auto& agent_data = agent_retriever().retrieve_agent_data(*m->agents);

	std::vector<real_t> expected_internalized(agent_data.base_data.agents_count * m->substrates_count, 0);
	auto expected_densities = compute_expected_agent_densities_1d(densities, *m, agent_data);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	compute_expected_agent_internalized_1d(densities, *m, agent_data, expected_internalized);

	if (compute_internalized)
	{
		for (std::size_t i = 0; i < agents.size(); i++)
		{
			EXPECT_NEAR(agents[i]->internalized_substrates()[0], expected_internalized[2 * i], 1e-6);
			EXPECT_NEAR(agents[i]->internalized_substrates()[1], expected_internalized[2 * i + 1], 1e-6);
		}
	}

	for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
	{
		EXPECT_NEAR((densities.at<'x', 's'>(x, 0)), expected_densities[2 * x], 1e-6);
		EXPECT_NEAR((densities.at<'x', 's'>(x, 1)), expected_densities[2 * x + 1], 1e-6);
	}

	expected_densities = compute_expected_agent_densities_1d(densities, *m, agent_data);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, recompute);
	mgr.transfer_to_host();

	compute_expected_agent_internalized_1d(densities, *m, agent_data, expected_internalized);

	if (compute_internalized)
	{
		for (std::size_t i = 0; i < agents.size(); i++)
		{
			EXPECT_NEAR(agents[i]->internalized_substrates()[0], expected_internalized[2 * i], 1e-6);
			EXPECT_NEAR(agents[i]->internalized_substrates()[1], expected_internalized[2 * i + 1], 1e-6);
		}
	}

	for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
	{
		EXPECT_NEAR((densities.at<'x', 's'>(x, 0)), expected_densities[2 * x], 1e-6);
		EXPECT_NEAR((densities.at<'x', 's'>(x, 1)), expected_densities[2 * x + 1], 1e-6);
	}

	s.release_internalized_substrates(*m, d_s, mgr);
	mgr.transfer_to_host();

	if (compute_internalized)
	{
		for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
		{
			EXPECT_NEAR((densities.at<'x', 's'>(x, 0)), 1, 1e-6);
			EXPECT_NEAR((densities.at<'x', 's'>(x, 1)), 1, 1e-6);
		}
	}
}

TEST(PREPEND_TEST_NAME(ThrustCellSolverTest), InactiveAgentsSkipSecretion)
{
	// Test that inactive agents do not contribute to secretion/uptake
	const bool compute_internalized = true;

	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 60, 20, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	// Create three agents: active, inactive, active
	auto* a1 = m->agents->create();
	auto* a2 = m->agents->create();
	auto* a3 = m->agents->create();

	set_default_agent_values(a1, 0, 1000, { 10, 0, 0 }, 1);
	set_default_agent_values(a2, 400, 1000, { 30, 0, 0 }, 1);
	set_default_agent_values(a3, 800, 1000, { 50, 0, 0 }, 1);

	// Set agent 2 (middle agent) to inactive
	a2->is_active() = 0;

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);
	mgr.transfer_to_device();

	// Store initial substrate densities
	auto dens_l = d_s.get_substrates_layout<1>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	const real_t initial_density_x1_s0 = densities.template at<'x', 's'>(1, 0);
	const real_t initial_density_x1_s1 = densities.template at<'x', 's'>(1, 1);

	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	// Agent 1 (active) should affect voxel 0
	EXPECT_NEAR((densities.template at<'x', 's'>(0, 0)), 28, 1e-6);
	EXPECT_NEAR((densities.template at<'x', 's'>(0, 1)), 1.0005, 1e-6);

	// Agent 2 (inactive) should NOT affect voxel 1 - should remain at initial conditions
	EXPECT_DOUBLE_EQ((densities.template at<'x', 's'>(1, 0)), initial_density_x1_s0);
	EXPECT_DOUBLE_EQ((densities.template at<'x', 's'>(1, 1)), initial_density_x1_s1);

	// Agent 3 (active) should affect voxel 2
	EXPECT_NEAR((densities.template at<'x', 's'>(2, 0)), 366.963, 1e-3);
	EXPECT_NEAR((densities.template at<'x', 's'>(2, 1)), 1.0015, 1e-6);

	// Verify internalized substrates
	if (compute_internalized)
	{
		// Agent 1 (active) should have updated internalized substrates
		EXPECT_NEAR(a1->internalized_substrates()[0], -216000.000000, 1e-6);
		EXPECT_NEAR(a1->internalized_substrates()[1], -4, 1e-6);

		// Agent 2 (inactive) should have NO change to internalized substrates
		EXPECT_DOUBLE_EQ(a2->internalized_substrates()[0], 0.0);
		EXPECT_DOUBLE_EQ(a2->internalized_substrates()[1], 0.0);

		// Agent 3 (active) should have updated internalized substrates
		EXPECT_NEAR(a3->internalized_substrates()[0], -2927703.8, 0.1);
		EXPECT_NEAR(a3->internalized_substrates()[1], -12, 1e-6);
	}
}

TEST(PREPEND_TEST_NAME(ThrustCellSolverTest), AllInactiveAgentsNoSecretion)
{
	// Test that when all agents are inactive, no secretion occurs
	const bool compute_internalized = true;

	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 60, 20, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	auto* a1 = m->agents->create();
	auto* a2 = m->agents->create();

	set_default_agent_values(a1, 0, 1000, { 10, 0, 0 }, 1);
	set_default_agent_values(a2, 400, 1000, { 30, 0, 0 }, 1);

	// Set all agents to inactive
	a1->is_active() = 0;
	a2->is_active() = 0;

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);
	mgr.transfer_to_device();

	auto dens_l = d_s.get_substrates_layout<1>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	// Store initial conditions
	std::vector<real_t> initial_densities(m->mesh.voxel_count() * m->substrates_count);
	for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
	{
		for (index_t s = 0; s < m->substrates_count; s++)
		{
			initial_densities[x * m->substrates_count + s] = densities.template at<'x', 's'>(x, s);
		}
	}

	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	// All substrate densities should remain unchanged
	for (index_t x = 0; x < m->mesh.grid_shape[0]; x++)
	{
		for (index_t s = 0; s < m->substrates_count; s++)
		{
			EXPECT_DOUBLE_EQ((densities.template at<'x', 's'>(x, s)), initial_densities[x * m->substrates_count + s]);
		}
	}

	// All internalized substrates should remain at 0
	if (compute_internalized)
	{
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[0], 0.0);
		EXPECT_DOUBLE_EQ(a1->internalized_substrates()[1], 0.0);
		EXPECT_DOUBLE_EQ(a2->internalized_substrates()[0], 0.0);
		EXPECT_DOUBLE_EQ(a2->internalized_substrates()[1], 0.0);
	}
}

TEST(PREPEND_TEST_NAME(ThrustCellSolverTest), InactiveAgentReactivation)
{
	// Test that agents can be deactivated and reactivated
	const bool compute_internalized = true;

	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 40, 20, 20 }, { 20, 20, 20 });

	auto m = default_microenv(mesh, compute_internalized);

	auto* agent = m->agents->create();
	set_default_agent_values(agent, 0, 1000, { 10, 0, 0 }, 1);

	diffusion_solver d_s;
	cell_solver s;
	data_manager mgr;

	d_s.initialize(*m);
	s.initialize(*m);
	mgr.initialize(*m, d_s);
	mgr.transfer_to_device();

	auto dens_l = d_s.get_substrates_layout<1>();
	auto densities = noarr::make_bag(dens_l, mgr.substrate_densities);

	// First run with active agent
	agent->is_active() = 1;

	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	EXPECT_NEAR((densities.template at<'x', 's'>(0, 0)), 28, 1e-6);
	EXPECT_NEAR((densities.template at<'x', 's'>(0, 1)), 1.0005, 1e-6);

	// Deactivate agent and reinitialize solvers
	agent->is_active() = 0;

	mgr.transfer_to_device();
	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	EXPECT_NEAR((densities.template at<'x', 's'>(0, 0)), 28, 1e-6);
	EXPECT_NEAR((densities.template at<'x', 's'>(0, 1)), 1.0005, 1e-6);

	// Reactivate agent and reinitialize solvers
	agent->is_active() = 1;

	mgr.transfer_to_device();
	s.simulate_secretion_and_uptake(*m, d_s, mgr, true);
	mgr.transfer_to_host();

	EXPECT_NEAR((densities.at<'x', 's'>(0, 0)), 47.636364, 1e-4);
	EXPECT_NEAR((densities.at<'x', 's'>(0, 1)), 1.001, 1e-6);
}

namespace {
std::unique_ptr<microenvironment> timestep_parts_microenv()
{
	microenvironment_builder builder;
	builder.set_time_step(0.01);
	builder.add_density("A", "", 4, 5, 1);
	builder.add_density("B", "", 2, 3, 1);
	builder.resize(1, { 0, 0, 0 }, { 60, 20, 20 }, { 20, 20, 20 });
	builder.do_compute_internalized_substrates();
	builder.select_solver(PHYSICORE_THRUST_SOLVER_REGISTRY_NAME);

	auto m = builder.build();

	set_default_agent_values(m->agents->create(), 0, 1000, { 10, 0, 0 }, 1);
	set_default_agent_values(m->agents->create(), 400, 1000, { 30, 0, 0 }, 1);

	m->solver->initialize(*m);

	return m;
}

void expect_same_state(microenvironment& actual, microenvironment& expected)
{
	for (index_t s = 0; s < expected.substrates_count; s++)
	{
		for (index_t x = 0; x < expected.mesh.grid_shape[0]; x++)
			EXPECT_DOUBLE_EQ(actual.solver->get_substrate_density(s, x, 0, 0),
							 expected.solver->get_substrate_density(s, x, 0, 0));

		for (index_t i = 0; i < expected.agents->size(); i++)
			EXPECT_DOUBLE_EQ(actual.agents->get_agent_at(i)->internalized_substrates()[s],
							 expected.agents->get_agent_at(i)->internalized_substrates()[s]);
	}
}
} // namespace

TEST(PREPEND_TEST_NAME(TimestepPartsTest), SecretionAndUptakeRunsAlone)
{
	auto m = timestep_parts_microenv();

	m->solver->transfer_to_device(*m);
	m->simulate_secretion_and_uptake();
	m->solver->transfer_to_host(*m);

	// Occupied voxels are updated
	EXPECT_NEAR(m->solver->get_substrate_density(0, 0, 0, 0), 28, 1e-6);
	EXPECT_NEAR(m->solver->get_substrate_density(1, 0, 0, 0), 1.0005, 1e-6);
	EXPECT_NEAR(m->solver->get_substrate_density(0, 1, 0, 0), 184.63158, 1e-5);
	EXPECT_NEAR(m->solver->get_substrate_density(1, 1, 0, 0), 1.001, 1e-6);
	EXPECT_NEAR(m->agents->get_agent_at(0)->internalized_substrates()[0], -216000, 1e-6);

	// The voxel without an agent neither decays nor receives anything from its neighbor
	EXPECT_DOUBLE_EQ(m->solver->get_substrate_density(0, 2, 0, 0), 1);
	EXPECT_DOUBLE_EQ(m->solver->get_substrate_density(1, 2, 0, 0), 1);
}

TEST(PREPEND_TEST_NAME(TimestepPartsTest), DiffusionDecayDoesNotInvolveAgents)
{
	auto m = timestep_parts_microenv();

	m->solver->transfer_to_device(*m);
	m->simulate_diffusion_decay();
	m->solver->transfer_to_host(*m);

	// Uniform densities only decay
	for (index_t x = 0; x < 3; x++)
	{
		EXPECT_NEAR(m->solver->get_substrate_density(0, x, 0, 0), 1 / (1 + 0.01 * 5), 1e-6);
		EXPECT_NEAR(m->solver->get_substrate_density(1, x, 0, 0), 1 / (1 + 0.01 * 3), 1e-6);
	}

	for (index_t i = 0; i < 2; i++)
		for (index_t s = 0; s < 2; s++)
			EXPECT_DOUBLE_EQ(m->agents->get_agent_at(i)->internalized_substrates()[s], 0);
}

TEST(PREPEND_TEST_NAME(TimestepPartsTest), PartsMatchFullTimestep)
{
	auto full = timestep_parts_microenv();
	auto parts = timestep_parts_microenv();

	auto run = [&](index_t steps) {
		full->solver->transfer_to_device(*full);
		parts->solver->transfer_to_device(*parts);
		full->solver->solve(*full, steps);
		for (index_t i = 0; i < steps; i++)
		{
			parts->simulate_diffusion_decay();
			parts->simulate_secretion_and_uptake();
		}
		full->solver->transfer_to_host(*full);
		parts->solver->transfer_to_host(*parts);
	};

	run(3);
	expect_same_state(*parts, *full);

	// Moving and adding agents has to be picked up by the secretion even though the diffusion runs first
	for (auto* m : { full.get(), parts.get() })
	{
		m->agents->get_agent_at(0)->position()[0] = 50;
		set_default_agent_values(m->agents->create(), 800, 1000, { 10, 0, 0 }, 1);
		m->solver->recompute_positional_data(*m);
	}

	run(3);
	expect_same_state(*parts, *full);
	EXPECT_NE(parts->agents->get_agent_at(2)->internalized_substrates()[0], 0);
}
