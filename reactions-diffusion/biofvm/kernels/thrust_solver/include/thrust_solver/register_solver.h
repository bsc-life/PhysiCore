#pragma once

namespace physicore::reactions_diffusion::biofvm {
class solver_registry;
}

// Declarations for both TBB and CUDA thrust solver backends
namespace physicore::reactions_diffusion::biofvm::kernels::tbb_thrust_solver {
void register_solver(solver_registry& registry);
}

namespace physicore::reactions_diffusion::biofvm::kernels::cuda_thrust_solver {
void register_solver(solver_registry& registry);
}
