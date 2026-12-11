#include "thrust_solver/register_solver.h"

#include <biofvm/solver_registry.h>

#include "namespace_config.h"
#include "thrust_solver.h"

void physicore::reactions_diffusion::biofvm::kernels::PHYSICORE_THRUST_SOLVER_NAMESPACE::register_solver(
	solver_registry& registry)
{
	registry.register_type<thrust_solver>(PHYSICORE_THRUST_SOLVER_REGISTRY_NAME);
}
