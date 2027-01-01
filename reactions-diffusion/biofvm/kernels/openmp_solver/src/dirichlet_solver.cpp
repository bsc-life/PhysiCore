#include "dirichlet_solver.h"

#include "diffusion_solver.h"
#include "omp_helper.h"

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm;
using namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver;

namespace {
auto fix_dims(const index_t* voxel_index, index_t dims)
{
	if (dims == 1)
		return noarr::fix<'x', 'y', 'z'>(voxel_index[0], 0, 0);
	if (dims == 2)
		return noarr::fix<'x'>(voxel_index[0]) ^ noarr::fix<'y'>(voxel_index[1]) ^ noarr::fix<'z'>(0);
	if (dims == 3)
		return noarr::fix<'x'>(voxel_index[0]) ^ noarr::fix<'y'>(voxel_index[1]) ^ noarr::fix<'z'>(voxel_index[2]);
	return noarr::fix<'x', 'y', 'z'>(0, 0, 0);
}

void solve_interior(const auto dens_l, real_t* HWY_RESTRICT substrate_densities,
					const index_t* HWY_RESTRICT dirichlet_voxels, const real_t* HWY_RESTRICT dirichlet_values,
					const bool* HWY_RESTRICT dirichlet_conditions, index_t substrates_count,
					index_t dirichlet_voxels_count, index_t dims)
{
	if (dirichlet_voxels_count == 0)
		return;

#pragma omp for
	for (index_t voxel_idx = 0; voxel_idx < dirichlet_voxels_count; ++voxel_idx)
	{
		auto subs_l = dens_l ^ fix_dims(dirichlet_voxels + dims * voxel_idx, dims);

		for (index_t s = 0; s < substrates_count; ++s)
		{
			if (dirichlet_conditions[voxel_idx * substrates_count + s])
				(subs_l | noarr::get_at<'s'>(substrate_densities, s)) =
					dirichlet_values[voxel_idx * substrates_count + s];
		}
	}
}

void solve_boundaries(const auto dens_l, real_t* HWY_RESTRICT substrate_densities, const microenvironment& m)
{
	const index_t dims = m.mesh.dims;

	bool has_boundary = false;
	for (index_t d = 0; d < dims; ++d)
		has_boundary |= m.dirichlet_min_boundary_values[d] || m.dirichlet_max_boundary_values[d];

	if (!has_boundary)
		return;

	const index_t substrates_count = dens_l | noarr::get_length<'s'>();
	const index_t x_len = dens_l | noarr::get_length<'x'>();
	const index_t y_len = dens_l | noarr::get_length<'y'>();
	const index_t z_len = dens_l | noarr::get_length<'z'>();

	const auto set_voxels = [=](const auto& values, const auto& conditions, index_t x_begin, index_t x_end, index_t y,
								index_t z) {
		if (!values)
			return;

		for (index_t x = x_begin; x < x_end; ++x)
			for (index_t s = 0; s < substrates_count; ++s)
				if (conditions[s])
					(dens_l | noarr::get_at<'s', 'x', 'y', 'z'>(substrate_densities, s, x, y, z)) = values[s];
	};

	// Boundaries share voxels at corners and edges, where the last one applies. Solving all boundaries of a row
	// together keeps this order without synchronizing threads after each boundary.
#pragma omp for collapse(2)
	for (index_t z = 0; z < z_len; ++z)
	{
		for (index_t y = 0; y < y_len; ++y)
		{
			const auto& min_values = m.dirichlet_min_boundary_values;
			const auto& max_values = m.dirichlet_max_boundary_values;
			const auto& min_conditions = m.dirichlet_min_boundary_conditions;
			const auto& max_conditions = m.dirichlet_max_boundary_conditions;

			set_voxels(min_values[0], min_conditions[0], 0, 1, y, z);
			set_voxels(max_values[0], max_conditions[0], x_len - 1, x_len, y, z);

			if (dims > 1 && y == 0)
				set_voxels(min_values[1], min_conditions[1], 0, x_len, y, z);
			if (dims > 1 && y == y_len - 1)
				set_voxels(max_values[1], max_conditions[1], 0, x_len, y, z);

			if (dims > 2 && z == 0)
				set_voxels(min_values[2], min_conditions[2], 0, x_len, y, z);
			if (dims > 2 && z == z_len - 1)
				set_voxels(max_values[2], max_conditions[2], 0, x_len, y, z);
		}
	}
}
} // namespace

void dirichlet_solver::solve(microenvironment& m, diffusion_solver& d_solver)
{
	solve_boundaries(d_solver.get_substrates_layout(), d_solver.get_substrates_pointer(), m);
	solve_interior(d_solver.get_substrates_layout(), d_solver.get_substrates_pointer(),
				   m.dirichlet_interior_voxels.get(), m.dirichlet_interior_values.get(),
				   m.dirichlet_interior_conditions.get(), m.substrates_count, m.dirichlet_interior_voxels_count,
				   m.mesh.dims);
}
