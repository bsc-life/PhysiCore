#pragma once

#include <filesystem>

#include <common/mesh.h>
#include <common/timestep_executor.h>
#include <common/types.h>
#include <physicell/physicell_export.h>
#include <reactions_diffusion/reactions_diffusion_interface.h>

#include "mechanical_agent_container.h"
#include "mechanical_parameters.h"
#include "serializer.h"
#include "solver.h"

namespace physicore::mechanics::physicell {

class PHYSICELL_EXPORT environment : public timestep_executor
{
public:
	environment(const cartesian_mesh& mesh, index_t agent_types_count, index_t substrates_count, real_t timestep);

	void run_single_timestep() override;

	void serialize_state(real_t current_time) override;

	static std::unique_ptr<environment> create_from_config(const std::filesystem::path& config_file);

	mechanical_agent_interface* create_with_type(index_t agent_type_index);

	mechanical_container_ptr agents;
	solver_ptr solver;
	serializer_ptr serializer;

	reactions_diffusion::reactions_diffusion_interface_ptr diffusion;

	real_t mechanics_timestep;
	real_t simulation_time = 0.0;
	cartesian_mesh mesh;

	index_t agent_types_count;
	std::vector<mechanical_parameters> agent_types;

	bool automated_spring_adhesion = true;
	bool virtual_wall_at_domain_edges = true;

	index_t divisions_count = 0;
	index_t removals_count = 0;
};

} // namespace physicore::mechanics::physicell
