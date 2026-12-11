#include "solver_registry.h"

#include "openmp_solver/register_solver.h"

#if defined(PHYSICORE_HAS_TBB_THRUST) or defined(PHYSICORE_HAS_CUDA_THRUST)
	#include "thrust_solver/register_solver.h"
#endif

using namespace physicore::reactions_diffusion::biofvm;

namespace {

// To add a new built-in solver, add one line here.
void register_builtin_solvers(solver_registry& registry)
{
	kernels::openmp_solver::register_solver(registry);
#ifdef PHYSICORE_HAS_TBB_THRUST
	kernels::tbb_thrust_solver::register_solver(registry);
#endif
#ifdef PHYSICORE_HAS_CUDA_THRUST
	kernels::cuda_thrust_solver::register_solver(registry);
#endif
}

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
