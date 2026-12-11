#include "solver_registry.h"

#include <mutex>

#include "openmp_solver/register_solver.h"

namespace physicore::mechanics::physicell {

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
		std::call_once(attach_flag, [] { kernels::openmp_solver::attach_to_registry(); });
	}
	return factory_registry<solver>::get_from_registry(name);
}

} // namespace physicore::mechanics::physicell
