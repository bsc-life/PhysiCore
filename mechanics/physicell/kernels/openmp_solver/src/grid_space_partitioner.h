#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <memory>
#include <vector>

#include <common/mesh.h>

namespace physicore::mechanics::physicell::kernels::openmp_solver {

class grid_space_partitioner
{
	cartesian_mesh partitioning_mesh {};

	std::unique_ptr<std::atomic<index_t>[]> agents_in_voxels_sizes;
	std::unique_ptr<std::vector<index_t>[]> agents_in_voxels;
	std::unique_ptr<std::atomic<real_t>[]> max_reach_in_voxels;

	template <index_t dims>
	index_t get_mesh_index(std::array<index_t, 3> point) const;
	index_t get_mesh_index(const real_t* position) const;

	// Squared distances from the agent to the previous, its own and the next voxel in each dimension
	template <index_t dims>
	std::array<std::array<real_t, 3>, 3> get_squared_distances_to_voxels(const real_t* agent_position,
																		 const std::array<index_t, 3>& voxel) const
	{
		std::array<std::array<real_t, 3>, 3> squared_distances {};
		for (index_t d = 0; d < dims; d++)
		{
			const auto voxel_size = (real_t)partitioning_mesh.voxel_shape[d];
			const real_t voxel_min = (real_t)partitioning_mesh.bounding_box_mins[d] + (real_t)voxel[d] * voxel_size;
			const real_t to_previous = std::max<real_t>(agent_position[d] - voxel_min, 0);
			const real_t to_next = std::max<real_t>(voxel_min + voxel_size - agent_position[d], 0);

			squared_distances[d] = { to_previous * to_previous, 0, to_next * to_next };
		}
		return squared_distances;
	}

	bool is_in_reach(real_t squared_distance, real_t agent_reach, index_t voxel_index) const
	{
		// An agent next to the edge of a voxel can belong to the other voxel because of rounding.
		constexpr real_t rounding_tolerance = 1 + 1e-6;

		const real_t reach =
			(agent_reach + max_reach_in_voxels[voxel_index].load(std::memory_order_relaxed)) * rounding_tolerance;
		return squared_distance <= reach * reach;
	}

public:
	void initialize(index_t voxel_size, const cartesian_mesh& microenv_mesh);

	std::vector<index_t> get_agents_in_voxel(std::array<index_t, 3> voxel_position) const;

	bool is_indexable(const real_t* position) const;
	void update_partitioning(const real_t* positions, const real_t* radius,
							 const real_t* relative_maximum_adhesion_distance, index_t agents_count);

	// Two agents interact only if their distance is not greater than the sum of their reaches.
	static real_t get_reach(real_t radius, real_t relative_maximum_adhesion_distance)
	{
		return radius * std::max<real_t>(relative_maximum_adhesion_distance, 1);
	}

	// Calls f for the agents in the same and in the adjacent voxels. Skips voxels without any agent in reach.
	template <index_t dims, typename func_t>
	void for_each_in_neighborhood(const real_t* agent_position, real_t agent_reach, index_t i, func_t f) const
	{
		auto position = partitioning_mesh.voxel_position({ agent_position, dims });
		const auto squared_distances = get_squared_distances_to_voxels<dims>(agent_position, position);

		for (sindex_t z = -1; z <= 1; z++)
		{
			if (position[2] + z >= partitioning_mesh.grid_shape[2] || (sindex_t)position[2] + z < 0)
				continue;

			for (sindex_t y = -1; y <= 1; y++)
			{
				if (position[1] + y >= partitioning_mesh.grid_shape[1] || (sindex_t)position[1] + y < 0)
					continue;

				for (sindex_t x = -1; x <= 1; x++)
				{
					if (position[0] + x >= partitioning_mesh.grid_shape[0] || (sindex_t)position[0] + x < 0)
						continue;

					const index_t voxel_index =
						get_mesh_index<dims>({ position[0] + x, position[1] + y, position[2] + z });

					if (!is_in_reach(squared_distances[0][x + 1] + squared_distances[1][y + 1]
										 + squared_distances[2][z + 1],
									 agent_reach, voxel_index))
						continue;

					for (auto& cell_idx : agents_in_voxels[voxel_index])
					{
						if (i != cell_idx)
							f(cell_idx);
					}
				}
			}
		}
	}
};

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
