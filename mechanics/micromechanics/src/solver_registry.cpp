#include "micromechanics/solver_registry.h"

#include "openmp_solver/register_solver.h"

namespace physicore::mechanics::micromechanics {

namespace {

// To add a new built-in solver, add one line here.
void register_builtin_solvers(solver_registry& registry) { kernels::openmp_solver::register_solver(registry); }

} // namespace

solver_registry& solver_registry::instance()
{
	static solver_registry r = [] {
		solver_registry registry;
		register_builtin_solvers(registry);
		return registry;
	}();
	return r;
}

} // namespace physicore::mechanics::micromechanics
