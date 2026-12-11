#include "solver_registry.h"

#include <mutex>

#include "openmp_solver/register_solver.h"

#if defined(PHYSICORE_HAS_TBB_THRUST) or defined(PHYSICORE_HAS_CUDA_THRUST)
	#include "thrust_solver/register_solver.h"
#endif

using namespace physicore::reactions_diffusion::biofvm;

solver_registry& solver_registry::instance()
{
	static solver_registry r;
	return r;
}

solver_registry::ptr_t solver_registry::get(const std::string& name)
{
	if (this == &instance())
	{
		static std::once_flag attach_flag;
		std::call_once(attach_flag, [] {
			kernels::openmp_solver::attach_to_registry();
#ifdef PHYSICORE_HAS_TBB_THRUST
			kernels::tbb_thrust_solver::attach_to_registry();
#endif
#ifdef PHYSICORE_HAS_CUDA_THRUST
			kernels::cuda_thrust_solver::attach_to_registry();
#endif
		});
	}
	return factory_registry<solver>::get_from_registry(name);
}
