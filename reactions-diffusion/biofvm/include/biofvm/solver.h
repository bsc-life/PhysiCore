#pragma once

#include <array>
#include <memory>

#include <biofvm/biofvm_export.h>
#include <common/types.h>

namespace physicore::reactions_diffusion::biofvm {

class microenvironment;

class BIOFVM_EXPORT solver
{
public:
	solver() = default;
	solver(const solver&) = delete;
	solver(solver&&) = delete;
	solver& operator=(const solver&) = delete;
	solver& operator=(solver&&) = delete;

	// Set initial values (such as substrate densities) in the microenvironment
	virtual void initialize(microenvironment& m) = 0;

	// Solve the diffusion-decay equations; initialize(m) must be called first, outside parallel regions.
	virtual void solve(microenvironment& m, index_t iterations) = 0;

	// Release a cell's internalized substrates into the microenvironment
	virtual void release_internalized_substrates(microenvironment& m, index_t agent_index) = 0;

	// Get the substrate density at a given voxel
	virtual real_t get_substrate_density(index_t s, index_t x, index_t y, index_t z) const = 0;
	virtual real_t& get_substrate_density(index_t s, index_t x, index_t y, index_t z) = 0;

	// Get the substrate gradient at a given voxel
	virtual std::array<real_t, 3> get_substrate_gradient(const microenvironment& m, index_t s, index_t x, index_t y,
														 index_t z) const = 0;
	// Transfer data to/from device (if applicable)
	virtual void transfer_to_device([[maybe_unused]] microenvironment& m) { /* Default host solver */ }
	virtual void transfer_to_host([[maybe_unused]] microenvironment& m) { /* Default host solver */ }

	// Reinitialize Dirichlet conditions (e.g., after modifying boundary or interior conditions)
	virtual void reinitialize_dirichlet(microenvironment& m) = 0;

	// Recompute any agent-specific positional data
	// (should be called after agent movement was triggered by another module)
	virtual void recompute_positional_data(microenvironment& m) = 0;

	virtual ~solver() = default;
};

using solver_ptr = std::unique_ptr<solver>;

} // namespace physicore::reactions_diffusion::biofvm
