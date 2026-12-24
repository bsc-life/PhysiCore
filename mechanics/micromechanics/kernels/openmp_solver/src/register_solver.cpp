#include "openmp_solver/register_solver.h"

#include <micromechanics/solver_registry.h>

#include "openmp_solver.h"

void physicore::mechanics::micromechanics::kernels::openmp_solver::register_solver(solver_registry& registry)
{
	registry.register_type<openmp_solver>("openmp_solver");
}
