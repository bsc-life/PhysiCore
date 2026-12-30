#include "thrust_solver.h"

#include <biofvm/microenvironment.h>

#include "namespace_config.h"
using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm::kernels::PHYSICORE_THRUST_SOLVER_NAMESPACE;

void thrust_solver::initialize(biofvm::microenvironment& m)
{
	d_solver.initialize(m);

	dir_solver.initialize(m);

	c_solver.initialize(m);

	mgr.initialize(m, d_solver);
}

void thrust_solver::solve(biofvm::microenvironment& m, index_t iterations)
{
	for (index_t it = 0; it < iterations; it++)
	{
		simulate_diffusion_decay(m);

		simulate_secretion_and_uptake(m);
	}
}

void thrust_solver::simulate_diffusion_decay(biofvm::microenvironment& m)
{
	d_solver.solve();

	dir_solver.solve(m, d_solver);

	b_solver.solve(m, d_solver);
}

void thrust_solver::simulate_secretion_and_uptake(biofvm::microenvironment& m)
{
	c_solver.simulate_secretion_and_uptake(m, d_solver, mgr, recompute_cells);

	recompute_cells = false;
}

void thrust_solver::release_internalized_substrates(biofvm::microenvironment& m, index_t agent_index)
{
	c_solver.release_internalized_substrates(m, d_solver, mgr, agent_index);
}

real_t thrust_solver::get_substrate_density(index_t s, index_t x, index_t y, index_t z) const
{
	auto dens_l = d_solver.get_substrates_layout<3>();
	auto* densities = mgr.substrate_densities;

	return dens_l | noarr::get_at<'s', 'x', 'y', 'z'>(densities, s, x, y, z);
}

real_t& thrust_solver::get_substrate_density(index_t s, index_t x, index_t y, index_t z)
{
	auto dens_l = d_solver.get_substrates_layout<3>();
	auto* densities = mgr.substrate_densities;

	return dens_l | noarr::get_at<'s', 'x', 'y', 'z'>(densities, s, x, y, z);
}

std::array<real_t, 3> thrust_solver::get_substrate_gradient(const microenvironment& m, index_t s, index_t x, index_t y,
															index_t z) const
{
	std::array<real_t, 3> gradient = { 0.0, 0.0, 0.0 };

	std::array<index_t, 3> coords = { x, y, z };

	for (index_t dim = 0; dim < m.mesh.dims; ++dim)
	{
		auto lower = coords;
		auto upper = coords;

		real_t distance = 2.0 * (real_t)m.mesh.voxel_shape[dim];

		if (coords[dim] > 0)
			lower[dim] -= 1;
		else
			distance = (real_t)m.mesh.voxel_shape[dim];

		if (coords[dim] < m.mesh.grid_shape[dim] - 1)
			upper[dim] += 1;
		else
			distance = (real_t)m.mesh.voxel_shape[dim];

		gradient[dim] = (get_substrate_density(s, upper[0], upper[1], upper[2])
						 - get_substrate_density(s, lower[0], lower[1], lower[2]))
						/ distance;
	}

	return gradient;
}

void thrust_solver::transfer_to_device(microenvironment& /*m*/) { mgr.transfer_to_device(); }

void thrust_solver::transfer_to_host(microenvironment& /*m*/) { mgr.transfer_to_host(); }

void thrust_solver::reinitialize_dirichlet(microenvironment& m) { dir_solver.initialize(m); }

void thrust_solver::recompute_positional_data([[maybe_unused]] microenvironment& m) { recompute_cells = true; }
