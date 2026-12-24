#pragma once

namespace physicore::mechanics::micromechanics {
class solver_registry;
}

namespace physicore::mechanics::micromechanics::kernels::openmp_solver {

void register_solver(solver_registry& registry);

} // namespace physicore::mechanics::micromechanics::kernels::openmp_solver
