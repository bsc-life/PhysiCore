#pragma once

#include <biofvm/solver.h>

#include "bulk_solver.h"
#include "cell_solver.h"
#include "diffusion_solver.h"

namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver {

class openmp_solver : public solver
{
	bool recompute_cells = true;

	bulk_solver b_solver;
	cell_solver c_solver;
	diffusion_solver d_solver;

	// Has to be called from within a parallel region
	void diffusion_decay_step(microenvironment& m);

public:
	void initialize(microenvironment& m) override;
	void solve(microenvironment& m, index_t iterations) override;
	void simulate_diffusion_decay(microenvironment& m) override;
	void simulate_secretion_and_uptake(microenvironment& m) override;
	void release_internalized_substrates(microenvironment& m, index_t agent_index) override;
	real_t get_substrate_density(index_t s, index_t x, index_t y, index_t z) const override;
	real_t& get_substrate_density(index_t s, index_t x, index_t y, index_t z) override;
	std::array<real_t, 3> get_substrate_gradient(const microenvironment& m, index_t s, index_t x, index_t y,
												 index_t z) const override;
	void reinitialize_dirichlet(microenvironment& m) override;
	void recompute_positional_data(microenvironment& m) override;
};

} // namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver
