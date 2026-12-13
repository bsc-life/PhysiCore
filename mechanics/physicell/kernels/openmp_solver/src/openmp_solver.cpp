#include "openmp_solver.h"


namespace physicore::mechanics::physicell::kernels::openmp_solver {

void openmp_solver::initialize(environment& e)
{
	mechanics_position_solver.initialize(e);
	initialized = true;
}

void openmp_solver::solve(environment& e, index_t iterations)
{
	if (!initialized)
	{
		initialize(e);
	}

	for (index_t i = 0; i < iterations; ++i)
	{
		mechanics_position_solver.update_cell_neighbors(e);

		mechanics_position_solver.update_cell_forces(e);

		mechanics_position_solver.update_motility(e);

		mechanics_position_solver.update_basement_membrane_interactions(e);

		mechanics_position_solver.update_spring_attachments(e);

		mechanics_position_solver.update_positions(e);

		mechanics_container_solver.remove_flagged(e);
	}
}

migration_bias_func_ptr openmp_solver::create_migration_bias_functor(environment& e, migration_bias_type type)
{
	return mechanics_position_solver.create_migration_bias_functor(e, type);
}

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
