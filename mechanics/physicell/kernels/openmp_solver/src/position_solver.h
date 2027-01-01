#pragma once

#include <common/generic_agent_solver.h>
#include <physicell/environment.h>

#include "grid_space_partitioner.h"
#include "random.h"

namespace physicore::mechanics::physicell::kernels::openmp_solver {

class position_solver : private generic_agent_solver<mechanical_agent>
{
	grid_space_partitioner partitioner;
	thread_random_generators random_generators;

public:
	void initialize(environment& e);

	std::vector<index_t> get_agents_in_voxel(std::array<index_t, 3> voxel_position) const;

	migration_bias_func_ptr create_migration_bias_functor(environment& e, migration_bias_type type);

	void update_cell_forces(environment& e);

	void update_cell_neighbors(environment& e);

	void update_motility(environment& e);

	void update_basement_membrane_interactions(environment& e);

	void update_spring_attachments(environment& e);

	void update_positions(environment& e);
};

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
