#include "openmp_solver.h"


namespace physicore::mechanics::physicell::kernels::openmp_solver {

void openmp_solver::initialize(environment& e) { mechanics_position_solver.initialize(e); }

std::vector<index_t> openmp_solver::get_agents_in_voxel(std::array<index_t, 3> voxel_position) const
{
	return mechanics_position_solver.get_agents_in_voxel(voxel_position);
}

void openmp_solver::solve(environment& e, index_t iterations)
{
	for (index_t i = 0; i < iterations; ++i)
	{
		compute_velocities(e);
		compute_spring_attachments(e);
		update_positions(e);
		remove_flagged_cells(e, {});
	}
}

void openmp_solver::compute_velocities(environment& e)
{
	mechanics_position_solver.update_cell_neighbors(e);
	mechanics_position_solver.update_cell_forces(e);
	mechanics_position_solver.update_motility(e);
	mechanics_position_solver.update_basement_membrane_interactions(e);
}

void openmp_solver::compute_spring_attachments(environment& e)
{
	mechanics_position_solver.update_spring_attachments(e);
}

index_t openmp_solver::remove_flagged_cells(environment& e, const removal_callback& callback)
{
	return mechanics_container_solver.remove_flagged(e, callback);
}

void openmp_solver::update_positions(environment& e) { mechanics_position_solver.update_positions(e); }

migration_bias_func_ptr openmp_solver::create_migration_bias_functor(environment& e, migration_bias_type type)
{
	return mechanics_position_solver.create_migration_bias_functor(e, type);
}

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
