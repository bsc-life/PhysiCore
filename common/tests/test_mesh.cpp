#include <array>
#include <cmath>

#include <gtest/gtest.h>

#include "mesh.h"

using namespace physicore;

using voxel_t = std::array<index_t, 3>;

TEST(CartesianMeshTest, VoxelPositionInside)
{
	const cartesian_mesh mesh(3, { -100, -60, -40 }, { 100, 60, 40 }, { 20, 20, 20 });

	EXPECT_EQ(mesh.voxel_position(std::array<real_t, 3> { -90, -50, -30 }), (voxel_t { 0, 0, 0 }));
	EXPECT_EQ(mesh.voxel_position(std::array<real_t, 3> { 5, 5, 5 }), (voxel_t { 5, 3, 2 }));

	// Inner voxel borders belong to the upper voxel
	EXPECT_EQ(mesh.voxel_position(std::array<real_t, 3> { -80, -40, -20 }), (voxel_t { 1, 1, 1 }));
}

TEST(CartesianMeshTest, VoxelPositionOnLowerBoundary)
{
	const cartesian_mesh mesh(3, { -100, -60, -40 }, { 100, 60, 40 }, { 20, 20, 20 });

	EXPECT_EQ(mesh.voxel_position(std::array<real_t, 3> { -100, -60, -40 }), (voxel_t { 0, 0, 0 }));
}

TEST(CartesianMeshTest, VoxelPositionOnUpperBoundary)
{
	const cartesian_mesh mesh_1d(1, { -100, 0, 0 }, { 100, 0, 0 }, { 20, 20, 20 });
	const cartesian_mesh mesh_2d(2, { -100, -60, 0 }, { 100, 60, 0 }, { 20, 20, 20 });
	const cartesian_mesh mesh_3d(3, { -100, -60, -40 }, { 100, 60, 40 }, { 20, 20, 20 });

	EXPECT_EQ(mesh_1d.voxel_position(std::array<real_t, 1> { 100 }), (voxel_t { 9, 0, 0 }));

	EXPECT_EQ(mesh_2d.voxel_position(std::array<real_t, 2> { 100, 5 }), (voxel_t { 9, 3, 0 }));
	EXPECT_EQ(mesh_2d.voxel_position(std::array<real_t, 2> { 5, 60 }), (voxel_t { 5, 5, 0 }));

	EXPECT_EQ(mesh_3d.voxel_position(std::array<real_t, 3> { 100, 5, 5 }), (voxel_t { 9, 3, 2 }));
	EXPECT_EQ(mesh_3d.voxel_position(std::array<real_t, 3> { 5, 60, 5 }), (voxel_t { 5, 5, 2 }));
	EXPECT_EQ(mesh_3d.voxel_position(std::array<real_t, 3> { 5, 5, 40 }), (voxel_t { 5, 3, 3 }));
	EXPECT_EQ(mesh_3d.voxel_position(std::array<real_t, 3> { 100, 60, 40 }), (voxel_t { 9, 5, 3 }));
}

TEST(CartesianMeshTest, VoxelPositionJustBelowUpperBoundary)
{
	const cartesian_mesh mesh(1, { -500, 0, 0 }, { 500, 0, 0 }, { 20, 20, 20 });

	// The distance from the lower boundary may round up to the domain size
	EXPECT_EQ(mesh.voxel_position(std::array<real_t, 1> { std::nextafter(500.0, 0.0) }), (voxel_t { 49, 0, 0 }));
}

TEST(CartesianMeshTest, VoxelPositionWithPartialLastVoxel)
{
	// The last voxel reaches beyond the domain
	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 50, 0, 0 }, { 20, 20, 20 });

	ASSERT_EQ(mesh.grid_shape[0], 3);
	EXPECT_EQ(mesh.voxel_position(std::array<real_t, 1> { 50 }), (voxel_t { 2, 0, 0 }));
}
