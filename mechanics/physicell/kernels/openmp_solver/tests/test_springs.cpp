#include <algorithm>

#include <gtest/gtest.h>

#include "omp_threads.h"
#include "openmp_solver.h"
#include "position_solver.h"

using namespace physicore;
using namespace physicore::mechanics::physicell;

namespace {
class UpdateSpringAttachmentsComplexTest : public ::testing::TestWithParam<index_t>
{};

class agent_retriever : public physicore::generic_agent_solver<mechanical_agent>
{
public:
	using physicore::generic_agent_solver<mechanical_agent>::retrieve_agent_data;
};
} // namespace

TEST(PairRelationsTest, SymmetricIdempotentOperations)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	for (int i = 0; i < 3; ++i)
		env.agents->create();
	auto& state = agent_retriever().retrieve_agent_data(*env.agents).state_data;

	state.neighbors[0] = { 1, 2 };
	env.add_neighbor(0, 1);
	env.add_neighbor(1, 0);
	EXPECT_EQ(state.neighbors[0], (std::vector<index_t> { 1, 2 }));
	EXPECT_EQ(state.neighbors[1], (std::vector<index_t> { 0 }));
	env.remove_neighbor(1, 0);
	env.remove_neighbor(0, 1);
	EXPECT_EQ(state.neighbors[0], (std::vector<index_t> { 2 }));
	EXPECT_TRUE(state.neighbors[1].empty());

	state.springs[0] = { { 1, true }, { 2, false } };
	state.springs[2] = { { 0, false } };
	env.add_spring(0, 1);
	env.add_spring(1, 0);
	EXPECT_EQ(state.springs[0], (std::vector<std::pair<index_t, bool>> { { 1, true }, { 2, false } }));
	EXPECT_EQ(state.springs[1], (std::vector<std::pair<index_t, bool>> { { 0, false } }));
	env.remove_spring(1, 0);
	env.remove_spring(0, 1);
	EXPECT_EQ(state.springs[0], (std::vector<std::pair<index_t, bool>> { { 2, false } }));
	EXPECT_TRUE(state.springs[1].empty());
	EXPECT_EQ(state.springs[2], (std::vector<std::pair<index_t, bool>> { { 0, false } }));
}

TEST(PairRelationsTest, AttackingFlagIsAppliedToNewSpringEntries)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	env.agents->create();
	env.agents->create();
	auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;

	env.add_spring(0, 1, true);
	EXPECT_EQ(springs[0], (std::vector<std::pair<index_t, bool>> { { 1, true } }));
	EXPECT_EQ(springs[1], (std::vector<std::pair<index_t, bool>> { { 0, true } }));
	env.add_spring(0, 1, false);
	EXPECT_EQ(springs[0], (std::vector<std::pair<index_t, bool>> { { 1, true } }));
	EXPECT_EQ(springs[1], (std::vector<std::pair<index_t, bool>> { { 0, true } }));
	env.remove_spring(0, 1);
	env.add_spring(0, 1, false);
	EXPECT_EQ(springs[0], (std::vector<std::pair<index_t, bool>> { { 1, false } }));
	EXPECT_EQ(springs[1], (std::vector<std::pair<index_t, bool>> { { 0, false } }));
}

TEST(PairRelationsTest, RemoveAgentFromSpringsPreservesOtherAttachments)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	for (int i = 0; i < 4; ++i)
		env.agents->create();
	env.add_spring(0, 1, true);
	env.add_spring(0, 2);
	env.add_spring(1, 3, true);

	env.remove_agent_from_springs(0);
	env.remove_agent_from_springs(0);

	auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;
	EXPECT_TRUE(springs[0].empty());
	EXPECT_EQ(springs[1], (std::vector<std::pair<index_t, bool>> { { 3, true } }));
	EXPECT_TRUE(springs[2].empty());
	EXPECT_EQ(springs[3], (std::vector<std::pair<index_t, bool>> { { 1, true } }));
}

TEST(PairRelationsTest, RemoveAgentFromNeighborsHandlesAsymmetricLists)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	for (int i = 0; i < 4; ++i)
		env.agents->create();
	auto& neighbors = agent_retriever().retrieve_agent_data(*env.agents).state_data.neighbors;
	neighbors[0] = { 1 };
	neighbors[1] = { 0, 2, 0 };
	neighbors[2] = { 0, 3 };
	neighbors[3] = { 2 };

	env.remove_agent_from_neighbors(0);
	env.remove_agent_from_neighbors(0);

	EXPECT_TRUE(neighbors[0].empty());
	EXPECT_EQ(neighbors[1], (std::vector<index_t> { 2 }));
	EXPECT_EQ(neighbors[2], (std::vector<index_t> { 3 }));
	EXPECT_EQ(neighbors[3], (std::vector<index_t> { 2 }));
}

TEST(PairRelationsTest, RemovingFlaggedAgentRetainsMovedAgentSprings)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	for (int i = 0; i < 3; ++i)
		env.agents->create();
	env.add_spring(0, 2);
	env.add_spring(1, 2, true);
	env.agents->get_agent_at(0)->flag() = cell_flag_t::REMOVE;

	EXPECT_EQ(env.remove_flagged_cells(), 1);
	auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;
	ASSERT_EQ(springs.size(), 2);
	EXPECT_EQ(springs[0], (std::vector<std::pair<index_t, bool>> { { 1, true } }));
	EXPECT_EQ(springs[1], (std::vector<std::pair<index_t, bool>> { { 0, true } }));
}

#ifndef NDEBUG
TEST(PairRelationsTest, AssertsOnInvalidPairs)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	env.agents->create();
	EXPECT_DEATH(env.add_spring(0, 1), "Agent index out of range");
	EXPECT_DEATH(env.remove_spring(1, 0), "Agent index out of range");
	EXPECT_DEATH(env.add_neighbor(0, 1), "Agent index out of range");
	EXPECT_DEATH(env.remove_neighbor(1, 0), "Agent index out of range");
	EXPECT_DEATH(env.remove_agent_from_springs(1), "Agent index out of range");
	EXPECT_DEATH(env.remove_agent_from_neighbors(1), "Agent index out of range");
	EXPECT_DEATH(env.add_spring(0, 0), "Agent pair must contain distinct indices");
	EXPECT_DEATH(env.remove_spring(0, 0), "Agent pair must contain distinct indices");
	EXPECT_DEATH(env.add_neighbor(0, 0), "Agent pair must contain distinct indices");
	EXPECT_DEATH(env.remove_neighbor(0, 0), "Agent pair must contain distinct indices");
}
#endif

TEST(PairRelationsTest, AutomaticAttachmentDoesNotDuplicateExplicitSpring)
{
	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	for (int i = 0; i < 2; ++i)
	{
		auto* agent = env.agents->create();
		agent->is_movable() = 1;
		agent->attachment_rate() = 1000;
		agent->detachment_rate() = 0;
		agent->maximum_number_of_attachments() = 3;
		agent->cell_adhesion_affinities()[0] = 1;
		agent->agent_type_index() = 0;
		agent->position()[0] = i * 10;
		agent->position()[1] = 0;
	}
	env.add_neighbor(0, 1);
	env.add_spring(0, 1);
	env.compute_spring_attachments();
	auto& state = agent_retriever().retrieve_agent_data(*env.agents).state_data;
	EXPECT_EQ(state.springs[0], (std::vector<std::pair<index_t, bool>> { { 1, false } }));
	EXPECT_EQ(state.springs[1], (std::vector<std::pair<index_t, bool>> { { 0, false } }));
}

TEST(UpdateSpringAttachmentsTest, RandomSeedDeterminesAttachments)
{
	constexpr index_t pairs_count = 1000;

	// Pairs of neighboring agents, each attaches with a probability of 0.75
	const auto attach = [](unsigned int seed) {
		environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
		env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
		for (index_t i = 0; i < 2 * pairs_count; ++i)
		{
			auto* agent = env.agents->create();
			agent->attachment_rate() = 5;
			agent->maximum_number_of_attachments() = 1;
			agent->cell_adhesion_affinities()[0] = 1;
		}
		for (index_t i = 0; i < pairs_count; ++i)
			env.add_neighbor(2 * i, 2 * i + 1);

		env.random_seed = seed;
		env.solver->initialize(env);
#pragma omp parallel
		env.compute_spring_attachments();

		std::vector<bool> attached;
		attached.reserve(pairs_count);
		for (index_t i = 0; i < pairs_count; ++i)
			attached.push_back(!agent_retriever().retrieve_agent_data(*env.agents).state_data.springs[2 * i].empty());
		return attached;
	};

	const scoped_num_threads threads(4);

	const auto attached = attach(1);
	EXPECT_EQ(attached, attach(1));
	EXPECT_NE(attached, attach(2));

	// Each of the 4 threads processes a quarter of the pairs and must not repeat the numbers of another thread
	constexpr std::ptrdiff_t chunk = pairs_count / 4;
	for (std::ptrdiff_t i = 0; i < 4; ++i)
		for (std::ptrdiff_t j = i + 1; j < 4; ++j)
			EXPECT_FALSE(std::equal(attached.begin() + i * chunk, attached.begin() + (i + 1) * chunk,
									attached.begin() + j * chunk))
				<< "threads " << i << " and " << j;
}

// Both agents of each pair belong to different threads, which detach the spring at the same time
TEST(UpdateSpringAttachmentsTest, ThreadsDetachSpringsFromBothAgents)
{
	constexpr index_t pairs_count = 1000;

	const scoped_num_threads threads(2);

	environment env({ 2, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	for (index_t i = 0; i < 2 * pairs_count; ++i)
		env.agents->create()->detachment_rate() = 5;
	for (index_t i = 0; i < pairs_count; ++i)
		env.add_spring(i, pairs_count + i);

#pragma omp parallel
	env.compute_spring_attachments();

	const auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;
	index_t attached = 0;
	for (index_t i = 0; i < pairs_count; ++i)
	{
		ASSERT_EQ(springs[i].size(), springs[pairs_count + i].size()) << "pair " << i;
		attached += springs[i].size();
	}

	// A spring stays if none of its agents detaches it, each with a probability of 0.5
	EXPECT_NEAR(static_cast<double>(attached), 0.25 * pairs_count, 100);
}

TEST(UpdateSpringAttachmentsTest, Simple2D)
{
	const index_t dims = 2;
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto create_agent = [&](real_t x, real_t y) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->detachment_rate() = 0;
		agent->cell_adhesion_affinities()[0] = 2;
		agent->position()[0] = x;
		agent->position()[1] = y;
		return agent;
	};
	auto* a1 = create_agent(0, 0);
	auto* a2 = create_agent(0, 100);
	auto* a3 = create_agent(100, 0);

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.springs[0] = { { 1, false }, { 2, false } };
	data.state_data.springs[1] = { { 0, false }, { 2, false } };
	data.state_data.springs[2] = { { 0, false }, { 1, false } };

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	EXPECT_DOUBLE_EQ(a1->position()[0], 0.3);
	EXPECT_DOUBLE_EQ(a1->position()[1], 0.3);

	EXPECT_DOUBLE_EQ(a2->position()[0], 0.3);
	EXPECT_DOUBLE_EQ(a2->position()[1], 99.4);

	EXPECT_DOUBLE_EQ(a3->position()[0], 99.4);
	EXPECT_DOUBLE_EQ(a3->position()[1], 0.3);

	solver.update_spring_attachments(env);
	solver.update_positions(env);

	EXPECT_DOUBLE_EQ(a1->position()[0], 0.4973);
	EXPECT_DOUBLE_EQ(a1->position()[1], 0.4973);

	EXPECT_DOUBLE_EQ(a2->position()[0], 0.4973);
	EXPECT_DOUBLE_EQ(a2->position()[1], 99.0054);

	EXPECT_DOUBLE_EQ(a3->position()[0], 99.0054);
	EXPECT_DOUBLE_EQ(a3->position()[1], 0.4973);
}

TEST(UpdateSpringAttachmentsTest, Complex2D)
{
	const index_t dims = 2;
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 2, 1, 0.1);

	auto create_agent = [&](real_t x, real_t y, index_t type) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = type == 0 ? 0.01 : 0.02;
		agent->detachment_rate() = 0;
		agent->cell_adhesion_affinities()[0] = (real_t)type * 2 + 2;
		agent->cell_adhesion_affinities()[1] = (real_t)type * 2 + 3;
		agent->position()[0] = x;
		agent->position()[1] = y;
		agent->agent_type_index() = type;
		return agent;
	};
	auto* a1 = create_agent(0, 0, 0);
	auto* a2 = create_agent(0, 100, 0);
	auto* a3 = create_agent(100, 0, 1);

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.springs[0] = { { 1, false }, { 2, false } };
	data.state_data.springs[1] = { { 0, false }, { 2, false } };
	data.state_data.springs[2] = { { 0, false }, { 1, false } };

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	EXPECT_DOUBLE_EQ(a1->position()[0], 0.73484692283495356);
	EXPECT_DOUBLE_EQ(a1->position()[1], 0.3);

	EXPECT_DOUBLE_EQ(a2->position()[0], 0.73484692283495356);
	EXPECT_DOUBLE_EQ(a2->position()[1], 98.965153077165041);

	EXPECT_DOUBLE_EQ(a3->position()[0], 98.530306154330091);
	EXPECT_DOUBLE_EQ(a3->position()[1], 0.73484692283495356);
}

TEST(UpdateSpringAttachmentsTest, Simple3D)
{
	const index_t dims = 3;
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto create_agent = [&](real_t x, real_t y, real_t z) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->detachment_rate() = 0;
		agent->cell_adhesion_affinities()[0] = 2;
		agent->position()[0] = x;
		agent->position()[1] = y;
		agent->position()[2] = z;
		return agent;
	};
	auto* a1 = create_agent(0, 0, 0);
	auto* a2 = create_agent(0, 100, 0);
	auto* a3 = create_agent(100, 0, 0);
	auto* a4 = create_agent(0, 0, 100);

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.springs[0] = { { 1, false }, { 2, false }, { 3, false } };
	data.state_data.springs[1] = { { 0, false }, { 2, false }, { 3, false } };
	data.state_data.springs[2] = { { 0, false }, { 1, false }, { 3, false } };
	data.state_data.springs[3] = { { 0, false }, { 1, false }, { 2, false } };

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	EXPECT_DOUBLE_EQ(a1->position()[0], 0.3);
	EXPECT_DOUBLE_EQ(a1->position()[1], 0.3);
	EXPECT_DOUBLE_EQ(a1->position()[2], 0.3);

	EXPECT_DOUBLE_EQ(a2->position()[0], 0.3);
	EXPECT_DOUBLE_EQ(a2->position()[1], 99.1);
	EXPECT_DOUBLE_EQ(a2->position()[2], 0.3);

	EXPECT_DOUBLE_EQ(a3->position()[0], 99.1);
	EXPECT_DOUBLE_EQ(a3->position()[1], 0.3);
	EXPECT_DOUBLE_EQ(a3->position()[2], 0.3);

	EXPECT_DOUBLE_EQ(a4->position()[0], 0.3);
	EXPECT_DOUBLE_EQ(a4->position()[1], 0.3);
	EXPECT_DOUBLE_EQ(a4->position()[2], 99.1);

	solver.update_spring_attachments(env);
	solver.update_positions(env);

	EXPECT_DOUBLE_EQ(a1->position()[0], 0.4964);
	EXPECT_DOUBLE_EQ(a1->position()[1], 0.4964);
	EXPECT_DOUBLE_EQ(a1->position()[2], 0.4964);

	EXPECT_DOUBLE_EQ(a2->position()[0], 0.4964);
	EXPECT_DOUBLE_EQ(a2->position()[1], 98.5108);
	EXPECT_DOUBLE_EQ(a2->position()[2], 0.4964);

	EXPECT_DOUBLE_EQ(a3->position()[0], 98.5108);
	EXPECT_DOUBLE_EQ(a3->position()[1], 0.4964);
	EXPECT_DOUBLE_EQ(a3->position()[2], 0.4964);

	EXPECT_DOUBLE_EQ(a4->position()[0], 0.4964);
	EXPECT_DOUBLE_EQ(a4->position()[1], 0.4964);
	EXPECT_DOUBLE_EQ(a4->position()[2], 98.5108);
}

TEST_P(UpdateSpringAttachmentsComplexTest, NoMove)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto create_agent = [&](real_t x) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->detachment_rate() = 0;
		agent->cell_adhesion_affinities()[0] = 2;
		for (index_t d = 0; d < dims; ++d)
			agent->position()[d] = x;
		return agent;
	};

	auto* a1 = create_agent(0);
	auto* a2 = create_agent(100);

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.springs[0] = { { 1, false } };
	data.state_data.springs[1] = { { 0, false } };

	env.automated_spring_adhesion = false;

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
	{
		EXPECT_DOUBLE_EQ(a1->position()[d], 0);
		EXPECT_DOUBLE_EQ(a2->position()[d], 100);
	}

	env.automated_spring_adhesion = true;
	a1->is_movable() = 0;
	a2->is_movable() = 0;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
	{
		EXPECT_DOUBLE_EQ(a1->position()[d], 0);
		EXPECT_DOUBLE_EQ(a2->position()[d], 100);
	}
}

// Neighbors come from the neighbor search here, so that attaching does not depend on which agent has the lower index
TEST_P(UpdateSpringAttachmentsComplexTest, ImmovableAgentsAttachRegardlessOfIndexOrder)
{
	const index_t dims = GetParam();

	for (const auto& [first_movable, second_movable] :
		 std::vector<std::pair<std::uint8_t, std::uint8_t>> { { 1, 0 }, { 0, 1 }, { 0, 0 } })
	{
		SCOPED_TRACE(::testing::Message()
					 << "is_movable: " << static_cast<int>(first_movable) << ", " << static_cast<int>(second_movable));

		environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

		for (index_t i = 0; i < 2; ++i)
		{
			auto* agent = env.agents->create();
			agent->radius() = 9;
			agent->relative_maximum_adhesion_distance() = 1.25;
			agent->is_movable() = i == 0 ? first_movable : second_movable;
			agent->attachment_elastic_constant() = 0.01;
			agent->attachment_rate() = 1000;
			agent->detachment_rate() = 0;
			agent->cell_adhesion_affinities()[0] = 1;
			agent->maximum_number_of_attachments() = 1;
			for (index_t d = 0; d < dims; ++d)
				agent->position()[d] = static_cast<real_t>(i) * 10;
		}

		kernels::openmp_solver::position_solver solver;
		solver.initialize(env);
		solver.update_cell_neighbors(env);
		solver.update_spring_attachments(env);

		const auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;
		EXPECT_EQ(springs[0], (std::vector<std::pair<index_t, bool>> { { 1, false } }));
		EXPECT_EQ(springs[1], (std::vector<std::pair<index_t, bool>> { { 0, false } }));
	}
}

TEST_P(UpdateSpringAttachmentsComplexTest, AttachAndDetach)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto create_agent = [&](real_t x) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->attachment_rate() = 0;
		agent->detachment_rate() = 0;
		agent->cell_adhesion_affinities()[0] = 2;
		agent->maximum_number_of_attachments() = 1;
		for (index_t d = 0; d < dims; ++d)
			agent->position()[d] = x;
		return agent;
	};

	auto* a1 = create_agent(0);
	auto* a2 = create_agent(100);

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.neighbors[0] = { 1 };
	data.state_data.neighbors[1] = { 0 };

	a1->attachment_rate() = 1000;

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	// Just one cell has attachment rate set, but both cells should attach
	ASSERT_EQ(data.state_data.springs[0].size(), 1);
	ASSERT_EQ(data.state_data.springs[1].size(), 1);
	EXPECT_EQ(data.state_data.springs[0][0].first, 1);
	EXPECT_EQ(data.state_data.springs[1][0].first, 0);

	for (index_t d = 0; d < dims; ++d)
	{
		EXPECT_DOUBLE_EQ(a1->position()[d], 0.3);
		EXPECT_DOUBLE_EQ(a2->position()[d], 99.7);
	}

	a1->attachment_rate() = 0;
	a2->detachment_rate() = 1000;

	solver.update_spring_attachments(env);
	solver.update_positions(env);

	EXPECT_EQ(data.state_data.springs[0].size(), 0);
	EXPECT_EQ(data.state_data.springs[1].size(), 0);

	for (index_t d = 0; d < dims; ++d)
	{
		EXPECT_DOUBLE_EQ(a1->position()[d], 0.2);
		EXPECT_DOUBLE_EQ(a2->position()[d], 99.8);
	}
}

TEST_P(UpdateSpringAttachmentsComplexTest, AttackerSpringCannotDetach)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto create_agent = [&](real_t x) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->attachment_rate() = 0;
		agent->detachment_rate() = 1000;
		agent->cell_adhesion_affinities()[0] = 2;
		for (index_t d = 0; d < dims; ++d)
			agent->position()[d] = x;
		return agent;
	};

	create_agent(0);
	create_agent(100);

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.springs[0] = { { 1, true } };
	data.state_data.springs[1] = { { 0, false } };
	env.automated_spring_adhesion = false;

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);

	ASSERT_EQ(data.state_data.springs[0].size(), 1);
	ASSERT_EQ(data.state_data.springs[1].size(), 1);
	EXPECT_EQ(data.state_data.springs[0][0].first, 1);
	EXPECT_TRUE(data.state_data.springs[0][0].second);
	EXPECT_EQ(data.state_data.springs[1][0].first, 0);
	EXPECT_FALSE(data.state_data.springs[1][0].second);
}

namespace {
using spring_list = std::vector<std::pair<index_t, bool>>;

// Two neighboring agents with a spring that only one of them knows about
void create_one_sided_spring(environment& env, index_t owner, real_t attachment_rate, real_t detachment_rate)
{
	for (index_t i = 0; i < 2; ++i)
	{
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->attachment_rate() = attachment_rate;
		agent->detachment_rate() = detachment_rate;
		agent->maximum_number_of_attachments() = 3;
		agent->cell_adhesion_affinities()[0] = 1;
		for (real_t& x : agent->position())
			x = static_cast<real_t>(i) * 10;
	}

	auto& state = agent_retriever().retrieve_agent_data(*env.agents).state_data;
	state.neighbors[0] = { 1 };
	state.neighbors[1] = { 0 };
	state.springs[owner] = { { 1 - owner, false } };
}
} // namespace

TEST_P(UpdateSpringAttachmentsComplexTest, OneSidedSpringDetaches)
{
	for (index_t owner = 0; owner < 2; ++owner)
	{
		SCOPED_TRACE(::testing::Message() << "owner: " << owner);
		environment env({ GetParam(), { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
		create_one_sided_spring(env, owner, 0, 1000);

		kernels::openmp_solver::position_solver solver;
		solver.update_spring_attachments(env);

		const auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;
		EXPECT_TRUE(springs[0].empty());
		EXPECT_TRUE(springs[1].empty());
	}
}

TEST_P(UpdateSpringAttachmentsComplexTest, AttachingCompletesOneSidedSpring)
{
	for (index_t owner = 0; owner < 2; ++owner)
	{
		SCOPED_TRACE(::testing::Message() << "owner: " << owner);
		environment env({ GetParam(), { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);
		create_one_sided_spring(env, owner, 1000, 0);

		kernels::openmp_solver::position_solver solver;
		solver.update_spring_attachments(env);

		const auto& springs = agent_retriever().retrieve_agent_data(*env.agents).state_data.springs;
		EXPECT_EQ(springs[0], (spring_list { { 1, false } }));
		EXPECT_EQ(springs[1], (spring_list { { 0, false } }));
	}
}

TEST_P(UpdateSpringAttachmentsComplexTest, MaxAttachmentsLimit)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto create_agent = [&](real_t x) {
		auto* agent = env.agents->create();
		agent->radius() = 9;
		agent->is_movable() = 1;
		agent->attachment_elastic_constant() = 0.01;
		agent->attachment_rate() = 1000;
		agent->detachment_rate() = 0;
		agent->cell_adhesion_affinities()[0] = 2;
		for (index_t d = 0; d < dims; ++d)
			agent->position()[d] = x;
		return agent;
	};

	auto* a1 = create_agent(0);
	auto* a2 = create_agent(100);
	auto* a3 = create_agent(200);

	a1->maximum_number_of_attachments() = 2;
	a2->maximum_number_of_attachments() = 2;
	a3->maximum_number_of_attachments() = 1;

	auto& data = agent_retriever().retrieve_agent_data(*env.agents);
	data.state_data.neighbors[0] = { 1, 2 };
	data.state_data.neighbors[1] = { 0, 2 };
	data.state_data.neighbors[2] = { 0, 1 };

	kernels::openmp_solver::position_solver solver;
	solver.update_spring_attachments(env);
	solver.update_positions(env);

	ASSERT_EQ(data.state_data.springs[2].size(), 1);
	ASSERT_GE(data.state_data.springs[0].size(), 1);
	ASSERT_GE(data.state_data.springs[1].size(), 1);
	ASSERT_EQ(data.state_data.springs[0].size() + data.state_data.springs[1].size(), 3);
}

INSTANTIATE_TEST_SUITE_P(Dimensions, UpdateSpringAttachmentsComplexTest, ::testing::Values(index_t(2), index_t(3)));
