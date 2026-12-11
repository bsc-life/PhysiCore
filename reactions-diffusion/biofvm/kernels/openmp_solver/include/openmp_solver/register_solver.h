#pragma once

namespace physicore::reactions_diffusion::biofvm {
class solver_registry;
}

namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver {

void register_solver(solver_registry& registry);

} // namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver
