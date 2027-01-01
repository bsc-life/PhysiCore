#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <stdexcept>
#include <tuple>

#include <gtest/gtest.h>

#include "grid_space_partitioner.h"
#include "omp_threads.h"
#include "openmp_solver.h"
#include "physicell/environment.h"
#include "position_solver.h"

using namespace physicore::mechanics::physicell;
using physicore::cartesian_mesh;
using physicore::index_t;
using physicore::real_t;
using physicore::sindex_t;

namespace {

class agent_retriever : public physicore::generic_agent_solver<mechanical_agent>
{
public:
	using physicore::generic_agent_solver<mechanical_agent>::retrieve_agent_data;
};

mechanical_agent_data& retrieve_environment_agent_data(environment& env)
{
	if (env.agents == nullptr)
	{
		throw std::runtime_error("environment has no agents");
	}

	return agent_retriever().retrieve_agent_data(*env.agents);
}

kernels::openmp_solver::position_solver& position_solver_instance(environment& env)
{
	static kernels::openmp_solver::position_solver solver;
	solver.initialize(env);
	return solver;
}

void add_agent(environment& env, std::initializer_list<real_t> pos, real_t radius = 1, std::uint8_t movable = 1,
			   real_t rel_max_adhesion_dist = 1)
{
	ASSERT_TRUE(env.agents != nullptr);
	env.agents->create();

	auto& data = retrieve_environment_agent_data(env);
	const index_t dims = data.base_data.dims;
	const index_t idx = data.agents_count - 1;

	std::vector<real_t> p(pos);
	p.resize(static_cast<std::size_t>(dims), 0);
	for (index_t d = 0; d < dims; ++d)
		data.base_data.positions[idx * dims + d] = p[d];

	data.radius[idx] = radius;
	data.state_data.is_movable[idx] = movable;
	data.mechanics_data.relative_maximum_adhesion_distance[idx] = rel_max_adhesion_dist;

	data.mechanics_data.cell_cell_repulsion_strength[idx] = 1;
	data.mechanics_data.cell_cell_adhesion_strength[idx] = 1;

	for (index_t t = 0; t < std::max<index_t>(data.agent_types_count, 1); ++t)
		data.mechanics_data.cell_adhesion_affinities[idx * data.agent_types_count + t] = 1;
}

std::vector<index_t> sorted_neighbors(environment& env, index_t i)
{
	auto neighbors = retrieve_environment_agent_data(env).state_data.neighbors[i];
	std::ranges::sort(neighbors);
	return neighbors;
}

cartesian_mesh make_mesh(index_t dims)
{
	return cartesian_mesh(dims, std::array<sindex_t, 3> { 0, 0, 0 }, std::array<sindex_t, 3> { 10, 10, 0 },
						  std::array<index_t, 3> { 2, 2, 1 });
}

} // namespace

TEST(UpdateCellNeighborsTest, NoAgentsDoesNotCrash)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	position_solver_instance(env).update_cell_neighbors(env);
	EXPECT_EQ(retrieve_environment_agent_data(env).agents_count, 0);
}

TEST(UpdateCellNeighborsTest, SingleAgentHasNoNeighbors)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	add_agent(env, { 0, 0 });

	position_solver_instance(env).update_cell_neighbors(env);

	ASSERT_EQ(retrieve_environment_agent_data(env).agents_count, 1);
	EXPECT_TRUE(retrieve_environment_agent_data(env).state_data.neighbors[0].empty());
}

TEST(UpdateCellNeighborsTest, SolverReturnsAgentsInRequestedMechanicalVoxel)
{
	environment env(cartesian_mesh(2, { 0, 0, 0 }, { 60, 60, 0 }, { 2, 2, 1 }), 1, 1, 0.1);
	add_agent(env, { 5, 5 });
	add_agent(env, { 20, 10 });
	add_agent(env, { 35, 5 });

	kernels::openmp_solver::openmp_solver solver;
	solver.initialize(env);
	solver.compute_velocities(env);

	auto first_voxel_agents = solver.get_agents_in_voxel({ 0, 0, 0 });
	auto second_voxel_agents = solver.get_agents_in_voxel({ 1, 0, 0 });
	std::ranges::sort(first_voxel_agents);
	std::ranges::sort(second_voxel_agents);
	EXPECT_EQ(first_voxel_agents, (std::vector<index_t> { 0, 1 }));
	EXPECT_EQ(second_voxel_agents, (std::vector<index_t> { 2 }));
}

TEST(UpdateCellNeighborsTest, LargeAgentsAreNeighborsWithLargerVoxels)
{
	environment env(cartesian_mesh(2, { 0, 0, 0 }, { 400, 400, 0 }, { 20, 20, 1 }), 1, 1, 0.1);
	env.mechanics_voxel_size = 80;
	add_agent(env, { 25, 5 }, 40);
	add_agent(env, { 95, 5 }, 40); // not in adjacent voxels if their size is 30

	auto& solver = position_solver_instance(env);
	solver.update_cell_neighbors(env);

	EXPECT_EQ(sorted_neighbors(env, 0), (std::vector<index_t> { 1 }));
	EXPECT_EQ(sorted_neighbors(env, 1), (std::vector<index_t> { 0 }));
	EXPECT_EQ(solver.get_agents_in_voxel({ 0, 0, 0 }), (std::vector<index_t> { 0 }));
	EXPECT_EQ(solver.get_agents_in_voxel({ 1, 0, 0 }), (std::vector<index_t> { 1 }));
}

TEST(UpdateCellNeighborsTest, ZeroVoxelSizeIsRejected)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	env.mechanics_voxel_size = 0;

	kernels::openmp_solver::position_solver solver;
	EXPECT_THROW(solver.initialize(env), std::invalid_argument);
}

TEST(UpdateCellNeighborsTest, DistanceEqualThresholdCountsAsNeighbor)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	add_agent(env, { 0, 0 }, 1, 1, 1);
	add_agent(env, { 2, 0 }, 1, 1, 1); // adhesion_distance = 1*1 + 1*1 = 2

	position_solver_instance(env).update_cell_neighbors(env);

	EXPECT_EQ(sorted_neighbors(env, 0), (std::vector<index_t> { 1 }));
	EXPECT_EQ(sorted_neighbors(env, 1), (std::vector<index_t> { 0 }));
}

TEST(UpdateCellNeighborsTest, DistanceAboveThresholdIsNotNeighbor)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	add_agent(env, { 0, 0 }, 1, 1, 1);
	add_agent(env, { 2.0001, 0 }, 1, 1, 1);

	position_solver_instance(env).update_cell_neighbors(env);

	EXPECT_TRUE(retrieve_environment_agent_data(env).state_data.neighbors[0].empty());
	EXPECT_TRUE(retrieve_environment_agent_data(env).state_data.neighbors[1].empty());
}

TEST(UpdateCellNeighborsTest, OverlappingAgentsBeyondAdhesionDistanceAreNotNeighbors)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	add_agent(env, { 0, 0 }, 1, 1, 0.5);
	add_agent(env, { 1.5, 0 }, 1, 1, 0.5); // adhesion distance is 1, the agents overlap up to 2

	position_solver_instance(env).update_cell_neighbors(env);

	EXPECT_TRUE(retrieve_environment_agent_data(env).state_data.neighbors[0].empty());
	EXPECT_TRUE(retrieve_environment_agent_data(env).state_data.neighbors[1].empty());
}

TEST(UpdateCellNeighborsTest, ClearsPreviousNeighborsAndIncludesImmovableAgents)
{
	environment env(make_mesh(2), 1, 1, 0.1);
	add_agent(env, { 0, 0 }, 1, 1, 1); // movable
	add_agent(env, { 1, 0 }, 1, 0, 1); // immovable but within threshold
	add_agent(env, { 10, 0 }, 1, 1, 1);

	auto& data = retrieve_environment_agent_data(env);
	data.state_data.neighbors[0] = { 2, 12345 }; // garbage to prove clear
	data.state_data.neighbors[1] = { 0, 2 };	 // immovable agents are cleared and searched as well

	position_solver_instance(env).update_cell_neighbors(env);

	EXPECT_EQ(sorted_neighbors(env, 0), (std::vector<index_t> { 1 }));
	EXPECT_EQ(sorted_neighbors(env, 1), (std::vector<index_t> { 0 }));
	EXPECT_TRUE(retrieve_environment_agent_data(env).state_data.neighbors[2].empty());

	// Integration: neighbor list should drive a non-zero force.
	std::ranges::fill(data.velocity, static_cast<real_t>(0));
	position_solver_instance(env).update_cell_forces(env);
	EXPECT_NEAR(data.velocity[0], -data.velocity[2], 1e-6);
}

TEST(UpdateCellNeighborsTest, AgentAssignedToNextVoxelByRoundingIsFound)
{
	environment env(cartesian_mesh(1, { -1000, 0, 0 }, { 1000, 0, 0 }, { 30, 1, 1 }), 1, 1, 0.1);

	// The second agent is just below the edge between two voxels at 20, but it is assigned to the upper one. The sum of
	// radii is exactly the distance of the agents, which is less than the distance of the first agent to the edge.
	const real_t below_edge = std::nextafter(static_cast<real_t>(20), static_cast<real_t>(0));
	add_agent(env, { 10 }, 5);
	add_agent(env, { below_edge }, below_edge - 15);

	auto& solver = position_solver_instance(env);
	solver.update_cell_neighbors(env);

	ASSERT_EQ(solver.get_agents_in_voxel({ 33, 0, 0 }), (std::vector<index_t> { 0 }));
	ASSERT_EQ(solver.get_agents_in_voxel({ 34, 0, 0 }), (std::vector<index_t> { 1 }));
	EXPECT_EQ(sorted_neighbors(env, 0), (std::vector<index_t> { 1 }));
	EXPECT_EQ(sorted_neighbors(env, 1), (std::vector<index_t> { 0 }));
}

TEST(GridSpacePartitionerTest, SkipsVoxelsOutOfReach)
{
	kernels::openmp_solver::grid_space_partitioner partitioner;
	partitioner.initialize(30, cartesian_mesh(2, { 0, 0, 0 }, { 90, 90, 0 }, { 30, 30, 1 }));

	// Distances of the first agent: 10 to the right voxel, 20 to the left and the lower one, 28.3 to the lower left one
	const std::vector<real_t> positions { 50, 50, 65, 45, 5, 45, 45, 5, 5, 5, 48, 52 };
	std::vector<real_t> radius { 5, 5, 5, 5, 5, 5 };
	std::vector<real_t> relative_adhesion_distance(6, 1);

	const auto searched_agents = [&] {
		partitioner.update_partitioning(positions.data(), radius.data(), relative_adhesion_distance.data(), 6);

		std::vector<index_t> agents;
		partitioner.for_each_in_neighborhood<2>(
			positions.data(),
			kernels::openmp_solver::grid_space_partitioner::get_reach(radius[0], relative_adhesion_distance[0]), 0,
			[&](index_t agent) { agents.push_back(agent); });
		std::ranges::sort(agents);
		return agents;
	};

	// Agents in the same voxel are always searched.
	EXPECT_EQ(searched_agents(), (std::vector<index_t> { 1, 5 }));

	// The reach of the searching agent
	radius[0] = 15;
	EXPECT_EQ(searched_agents(), (std::vector<index_t> { 1, 2, 3, 5 }));
	radius[0] = 5;
	relative_adhesion_distance[0] = 3;
	EXPECT_EQ(searched_agents(), (std::vector<index_t> { 1, 2, 3, 5 }));
	relative_adhesion_distance[0] = 1;

	// The reach of agents in the other voxel
	radius[4] = 24;
	EXPECT_EQ(searched_agents(), (std::vector<index_t> { 1, 4, 5 }));

	// The reach is not kept from the previous update, and agents overlap regardless of their adhesion distance.
	radius[4] = 5;
	relative_adhesion_distance.assign(6, 0);
	EXPECT_EQ(searched_agents(), (std::vector<index_t> { 1, 5 }));
}

namespace {

// Compares the search with a comparison of all pairs of agents.
class UpdateCellNeighborsReferenceTest : public ::testing::TestWithParam<std::tuple<index_t, int>>
{};

} // namespace

TEST_P(UpdateCellNeighborsReferenceTest, FindsTheSameAgentsAsAllPairs)
{
	const auto [dims, threads] = GetParam();
	const scoped_num_threads scope(threads_or_serial(threads));

	// The upper voxels in y and z are cut by the domain.
	const std::array<sindex_t, 3> mins { -60, -30, 0 };
	const std::array<sindex_t, 3> maxs { 90, 80, 70 };
	environment env(cartesian_mesh(dims, mins, maxs, { 10, 10, 10 }), 1, 1, 0.1);
	auto& solver = position_solver_instance(env);

	std::mt19937 generator(dims);
	const auto random_number = [&generator](real_t from, real_t to) {
		return std::uniform_real_distribution<real_t>(from, to)(generator);
	};

	// The voxel size is 30, so the reaches of two agents can be 30 in total.
	const index_t agents_count = 300;
	for (index_t i = 0; i < agents_count; i++)
		add_agent(env, {});

	auto& data = retrieve_environment_agent_data(env);
	auto& relative_distance = data.mechanics_data.relative_maximum_adhesion_distance;

	// Repeat the search, so that the agents move and their reaches change.
	for (int step = 0; step < 5; step++)
	{
		for (index_t i = 0; i < agents_count; i++)
		{
			// Some agents are at the edges of voxels and of the domain.
			const real_t grid = i % 3 == 0 ? 10 : 0;
			for (index_t d = 0; d < dims; d++)
			{
				const real_t position = random_number(static_cast<real_t>(mins[d]), static_cast<real_t>(maxs[d]));
				data.base_data.positions[i * dims + d] = grid == 0 ? position : std::round(position / grid) * grid;
			}

			// Few agents are large, so most voxels have a small reach.
			relative_distance[i] = i % 4 == 0 ? random_number(0, 1) : random_number(1, 1.5);
			data.radius[i] = i % 10 == 0 ? 10 : random_number(0.5, 4);
		}

#pragma omp parallel
		solver.update_cell_neighbors(env);

		for (index_t i = 0; i < agents_count; i++)
		{
			std::vector<index_t> neighbors;
			std::vector<index_t> overlapping_non_neighbors;
			for (index_t j = 0; j < agents_count; j++)
			{
				if (i == j)
					continue;

				real_t squared_distance = 0;
				for (index_t d = 0; d < dims; d++)
				{
					const real_t difference =
						data.base_data.positions[i * dims + d] - data.base_data.positions[j * dims + d];
					squared_distance += difference * difference;
				}

				const real_t distance = std::sqrt(squared_distance);
				if (distance <= relative_distance[i] * data.radius[i] + relative_distance[j] * data.radius[j])
					neighbors.push_back(j);
				else if (distance < data.radius[i] + data.radius[j])
					overlapping_non_neighbors.push_back(j);
			}

			auto& found_overlapping = data.state_data.overlapping_non_neighbors[i];
			std::ranges::sort(found_overlapping);
			ASSERT_EQ(sorted_neighbors(env, i), neighbors) << "agent " << i << " in step " << step;
			ASSERT_EQ(found_overlapping, overlapping_non_neighbors) << "agent " << i << " in step " << step;
		}
	}
}

INSTANTIATE_TEST_SUITE_P(DimsAndThreads, UpdateCellNeighborsReferenceTest,
						 ::testing::Combine(::testing::Values<index_t>(1, 2, 3), ::testing::Values(1, 4)));
