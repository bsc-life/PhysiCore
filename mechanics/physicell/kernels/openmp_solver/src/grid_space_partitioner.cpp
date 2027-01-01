#include "grid_space_partitioner.h"

#include <stdexcept>

#include <common/macros.h>
#include <noarr/structures/extra/shortcuts.hpp>

namespace physicore::mechanics::physicell::kernels::openmp_solver {

namespace {

void update_maximum(std::atomic<real_t>& maximum, real_t value)
{
	real_t current = maximum.load(std::memory_order_relaxed);
	while (current < value && !maximum.compare_exchange_weak(current, value, std::memory_order_relaxed))
	{
	}
}

} // namespace

void grid_space_partitioner::initialize(index_t voxel_size, const cartesian_mesh& microenv_mesh)
{
	partitioning_mesh = cartesian_mesh(microenv_mesh.dims, microenv_mesh.bounding_box_mins,
									   microenv_mesh.bounding_box_maxs, { voxel_size, voxel_size, voxel_size });
	const index_t voxels_count = partitioning_mesh.voxel_count();
	agents_in_voxels_sizes = std::make_unique<std::atomic<index_t>[]>(voxels_count);
	agents_in_voxels = std::make_unique<std::vector<index_t>[]>(voxels_count);
	max_reach_in_voxels = std::make_unique<std::atomic<real_t>[]>(voxels_count);
}

template <>
index_t grid_space_partitioner::get_mesh_index<1>(std::array<index_t, 3> point) const
{
	auto mesh_l = noarr::scalar<uint8_t>() ^ noarr::vectors<'x'>(partitioning_mesh.grid_shape[0]);
	return mesh_l | noarr::offset<'x'>(point[0]);
}

template <>
index_t grid_space_partitioner::get_mesh_index<2>(std::array<index_t, 3> point) const
{
	auto mesh_l = noarr::scalar<uint8_t>()
				  ^ noarr::vectors<'x', 'y'>(partitioning_mesh.grid_shape[0], partitioning_mesh.grid_shape[1]);
	return mesh_l | noarr::offset<'x', 'y'>(point[0], point[1]);
}

template <>
index_t grid_space_partitioner::get_mesh_index<3>(std::array<index_t, 3> point) const
{
	auto mesh_l = noarr::scalar<uint8_t>()
				  ^ noarr::vectors<'x', 'y', 'z'>(partitioning_mesh.grid_shape[0], partitioning_mesh.grid_shape[1],
												  partitioning_mesh.grid_shape[2]);
	return mesh_l | noarr::offset<'x', 'y', 'z'>(point[0], point[1], point[2]);
}

std::vector<index_t> grid_space_partitioner::get_agents_in_voxel(std::array<index_t, 3> voxel_position) const
{
	if (!agents_in_voxels)
		throw std::logic_error("grid space partitioner has not been initialized");

	for (index_t d = 0; d < partitioning_mesh.dims; ++d)
	{
		assert(voxel_position[d] >= 0);
		assert(voxel_position[d] < partitioning_mesh.grid_shape[d]);
	}

	index_t voxel_index {};
	if (partitioning_mesh.dims == 1)
		voxel_index = get_mesh_index<1>(voxel_position);
	else if (partitioning_mesh.dims == 2)
		voxel_index = get_mesh_index<2>(voxel_position);
	else
		voxel_index = get_mesh_index<3>(voxel_position);

	return agents_in_voxels[voxel_index];
}

index_t grid_space_partitioner::get_mesh_index(const real_t* position) const
{
	if (partitioning_mesh.dims == 1)
	{
		auto voxel_pos = partitioning_mesh.voxel_position({ position, 1 });

		return get_mesh_index<1>(voxel_pos);
	}
	if (partitioning_mesh.dims == 2)
	{
		auto voxel_pos = partitioning_mesh.voxel_position({ position, 2 });

		return get_mesh_index<2>(voxel_pos);
	}
	{
		auto voxel_pos = partitioning_mesh.voxel_position({ position, 3 });

		return get_mesh_index<3>(voxel_pos);
	}
}

bool grid_space_partitioner::is_indexable(const real_t* position) const
{
	for (index_t d = 0; d < partitioning_mesh.dims; ++d)
		if (position[d] < (real_t)partitioning_mesh.bounding_box_mins[d]
			|| position[d] > (real_t)partitioning_mesh.bounding_box_maxs[d])
			return false;
	return true;
}

void grid_space_partitioner::update_partitioning(const real_t* PHYSICORE_RESTRICT positions,
												 const real_t* PHYSICORE_RESTRICT radius,
												 const real_t* PHYSICORE_RESTRICT relative_maximum_adhesion_distance,
												 index_t agents_count)
{
#pragma omp for
	for (std::size_t i = 0; i < partitioning_mesh.voxel_count(); i++)
	{
		agents_in_voxels[i].clear();
		agents_in_voxels_sizes[i].store(0, std::memory_order_relaxed);
		max_reach_in_voxels[i].store(0, std::memory_order_relaxed);
	}

	// first we count how many cells are in each voxel and find the maximum of their reaches
#pragma omp for
	for (index_t i = 0; i < agents_count; i++)
	{
		if (!is_indexable(positions + i * partitioning_mesh.dims))
			continue;
		const index_t voxel_index = get_mesh_index(positions + i * partitioning_mesh.dims);
		agents_in_voxels_sizes[voxel_index].fetch_add(1, std::memory_order_relaxed);
		update_maximum(max_reach_in_voxels[voxel_index], get_reach(radius[i], relative_maximum_adhesion_distance[i]));
	}

	// second we allocate memory for each voxel
#pragma omp for
	for (std::size_t i = 0; i < partitioning_mesh.voxel_count(); i++)
	{
		agents_in_voxels[i].resize(agents_in_voxels_sizes[i].load(std::memory_order_relaxed));
	}

	// third we assign cells to voxels
#pragma omp for
	for (index_t i = 0; i < agents_count; i++)
	{
		if (!is_indexable(positions + i * partitioning_mesh.dims))
			continue;
		auto mech_idx = get_mesh_index(positions + i * partitioning_mesh.dims);

		auto in_voxel_index = agents_in_voxels_sizes[mech_idx].fetch_sub(1, std::memory_order_relaxed) - 1;

		agents_in_voxels[mech_idx][in_voxel_index] = i;
	}
}

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
