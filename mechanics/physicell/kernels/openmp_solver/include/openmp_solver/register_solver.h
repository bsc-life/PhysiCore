#pragma once

namespace physicore::mechanics::physicell {
class solver_registry;
}

namespace physicore::mechanics::physicell::kernels::openmp_solver {

void register_solver(solver_registry& registry);

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
