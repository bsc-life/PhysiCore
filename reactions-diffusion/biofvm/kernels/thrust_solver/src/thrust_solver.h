#pragma once

#include <biofvm/solver.h>

#include "bulk_solver.h"
#include "cell_solver.h"
#include "data_manager.h"
#include "diffusion_solver.h"
#include "dirichlet_solver.h"
#include "namespace_config.h"

namespace physicore::reactions_diffusion::biofvm::kernels::PHYSICORE_THRUST_SOLVER_NAMESPACE {

class thrust_solver : public solver
{
	bool recompute_cells = true;

	bulk_solver b_solver;
	cell_solver c_solver;
	diffusion_solver d_solver;
	dirichlet_solver dir_solver;

	data_manager mgr;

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
	void transfer_to_device(microenvironment& m) override;
	void transfer_to_host(microenvironment& m) override;
	void reinitialize_dirichlet(microenvironment& m) override;
	void recompute_positional_data(microenvironment& m) override;
};

} // namespace physicore::reactions_diffusion::biofvm::kernels::PHYSICORE_THRUST_SOLVER_NAMESPACE
