#include <omp.h>

#include <gtest/gtest.h>

#include "openmp_solver.h"
#include "position_solver.h"

using namespace physicore;
using namespace physicore::mechanics::physicell;

namespace {
class UpdateBasementMembraneTest : public ::testing::TestWithParam<index_t>
{};
} // namespace

TEST_P(UpdateBasementMembraneTest, SimpleEdge)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto* a1 = env.agents->create();
	a1->cell_BM_repulsion_strength() = 100;
	a1->radius() = 9;
	a1->is_movable() = 1;

	for (index_t d = 0; d < dims; ++d)
		a1->position()[d] = -500;

	kernels::openmp_solver::position_solver solver;
	solver.update_basement_membrane_interactions(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
		EXPECT_DOUBLE_EQ(a1->position()[d], -485);

	for (index_t i = 0; i < 10; ++i)
	{
		solver.update_basement_membrane_interactions(env);
		solver.update_positions(env);

		for (index_t d = 0; d < dims; ++d)
			EXPECT_DOUBLE_EQ(a1->position()[d], -490);
	}
}

TEST_P(UpdateBasementMembraneTest, MultipleEdge)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto* a1 = env.agents->create();
	a1->cell_BM_repulsion_strength() = 100;
	a1->radius() = 9;
	a1->is_movable() = 1;

	auto* a2 = env.agents->create();
	a2->cell_BM_repulsion_strength() = 100;
	a2->radius() = 9;
	a2->is_movable() = 1;

	for (index_t d = 0; d < dims; ++d)
	{
		a1->position()[d] = -500;
		a2->position()[d] = 500;
	}

	kernels::openmp_solver::position_solver solver;
	solver.update_basement_membrane_interactions(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
	{
		EXPECT_DOUBLE_EQ(a1->position()[d], -485);
		EXPECT_DOUBLE_EQ(a2->position()[d], 485);
	}

	for (index_t i = 0; i < 10; ++i)
	{
		solver.update_basement_membrane_interactions(env);
		solver.update_positions(env);

		for (index_t d = 0; d < dims; ++d)
		{
			EXPECT_DOUBLE_EQ(a1->position()[d], -490);
			EXPECT_DOUBLE_EQ(a2->position()[d], 490);
		}
	}
}

TEST_P(UpdateBasementMembraneTest, SimpleCenter)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto* a1 = env.agents->create();
	a1->cell_BM_repulsion_strength() = 100;
	a1->radius() = 9;
	a1->is_movable() = 1;

	for (index_t d = 0; d < dims; ++d)
		a1->position()[d] = 0;

	kernels::openmp_solver::position_solver solver;

	for (index_t i = 0; i < 10; ++i)
	{
		solver.update_basement_membrane_interactions(env);
		solver.update_positions(env);

		for (index_t d = 0; d < dims; ++d)
			EXPECT_DOUBLE_EQ(a1->position()[d], 0);
	}
}

TEST_P(UpdateBasementMembraneTest, SimpleOneOff)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto* a1 = env.agents->create();
	a1->cell_BM_repulsion_strength() = 100;
	a1->radius() = 9;
	a1->is_movable() = 1;

	for (index_t d = 0; d < dims; ++d)
		a1->position()[d] = d == dims - 1 ? 0 : -500;

	kernels::openmp_solver::position_solver solver;
	solver.update_basement_membrane_interactions(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
		EXPECT_DOUBLE_EQ(a1->position()[d], d == dims - 1 ? 0 : -485);

	for (index_t i = 0; i < 10; ++i)
	{
		solver.update_basement_membrane_interactions(env);
		solver.update_positions(env);

		for (index_t d = 0; d < dims; ++d)
			EXPECT_DOUBLE_EQ(a1->position()[d], d == dims - 1 ? 0 : -490);
	}
}

TEST_P(UpdateBasementMembraneTest, NoMove)
{
	const index_t dims = GetParam();
	environment env({ dims, { -500, -500, -500 }, { 500, 500, 500 }, { 20, 20, 20 } }, 1, 1, 0.1);

	auto* a1 = env.agents->create();
	a1->cell_BM_repulsion_strength() = 100;
	a1->radius() = 9;
	a1->is_movable() = 1;

	for (index_t d = 0; d < dims; ++d)
		a1->position()[d] = -500;

	kernels::openmp_solver::position_solver solver;
	env.virtual_wall_at_domain_edges = false;
	solver.update_basement_membrane_interactions(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
		EXPECT_DOUBLE_EQ(a1->position()[d], -500);

	env.virtual_wall_at_domain_edges = true;
	a1->is_movable() = 0;
	solver.update_basement_membrane_interactions(env);
	solver.update_positions(env);

	for (index_t d = 0; d < dims; ++d)
		EXPECT_DOUBLE_EQ(a1->position()[d], -500);
}

TEST_P(UpdateBasementMembraneTest, PositionUpdateStopsAgentsOutsideDomain)
{
	const index_t dims = GetParam();
	for (index_t axis = 0; axis < dims; ++axis)
	{
		for (const real_t direction : { -1.0, 1.0 })
		{
			environment env({ dims, { -10, -10, -10 }, { 10, 10, 10 }, { 2, 2, 2 } }, 1, 1, 2);
			auto* agent = env.agents->create();
			agent->is_movable() = 1;
			agent->flag() = cell_flag_t::DIVIDE;
			for (index_t d = 0; d < dims; ++d)
			{
				agent->position()[d] = d == axis ? direction * 8 : 0;
				agent->velocity()[d] = d == axis ? direction : 1;
				agent->previous_velocity()[d] = 0;
			}

			kernels::openmp_solver::position_solver solver;
			solver.update_positions(env);

			EXPECT_EQ(agent->is_movable(), 0);
			EXPECT_EQ(agent->flag(), cell_flag_t::REMOVE);
			for (index_t d = 0; d < dims; ++d)
			{
				EXPECT_DOUBLE_EQ(agent->position()[d], d == axis ? direction * 11 : 3);
				EXPECT_DOUBLE_EQ(agent->previous_velocity()[d], d == axis ? direction : 1);
				EXPECT_DOUBLE_EQ(agent->velocity()[d], 0);
			}

			solver.update_positions(env);
			EXPECT_DOUBLE_EQ(agent->position()[axis], direction * 11);
		}
	}
}

TEST_P(UpdateBasementMembraneTest, PositionUpdateKeepsDomainBoundsMovable)
{
	const index_t dims = GetParam();
	for (index_t axis = 0; axis < dims; ++axis)
	{
		for (const real_t direction : { -1.0, 1.0 })
		{
			environment env({ dims, { -10, -10, -10 }, { 10, 10, 10 }, { 2, 2, 2 } }, 1, 1, 2);
			auto* agent = env.agents->create();
			agent->is_movable() = 1;
			agent->position()[axis] = direction * 7;
			agent->velocity()[axis] = direction;
			agent->previous_velocity()[axis] = 0;
			agent->flag() = cell_flag_t::DIVIDE;

			kernels::openmp_solver::position_solver solver;
			solver.update_positions(env);

			EXPECT_DOUBLE_EQ(agent->position()[axis], direction * 10);
			EXPECT_EQ(agent->is_movable(), 1);
			EXPECT_EQ(agent->flag(), cell_flag_t::DIVIDE);
		}
	}
}

TEST_P(UpdateBasementMembraneTest, SolverRemovesOutOfDomainAgentsBeforeNextIteration)
{
	const index_t dims = GetParam();
	environment env({ dims, { -10, -10, -10 }, { 10, 10, 10 }, { 2, 2, 2 } }, 1, 1, 2);
	auto* departing = env.agents->create();
	departing->position()[0] = 8;
	departing->velocity()[0] = 1;
	departing->radius() = 1;
	departing->is_movable() = 1;

	auto* remaining = env.agents->create();
	remaining->position()[0] = -8;
	remaining->radius() = 1;
	remaining->is_movable() = 1;

	const int max_threads = omp_get_max_threads();
	omp_set_num_threads(2);

	kernels::openmp_solver::openmp_solver solver;
	solver.initialize(env);
#pragma omp parallel
	{
		solver.solve(env, 2);
	}

	omp_set_num_threads(max_threads);

	ASSERT_EQ(env.agents->size(), 1);
	EXPECT_DOUBLE_EQ(env.agents->get_agent_at(0)->position()[0], -8);
	EXPECT_EQ(env.agents->get_agent_at(0)->flag(), cell_flag_t::NONE);
}

TEST(MechanicsStagesTest, RemovalNotifiesBeforeCompactionAndUpdatesAfterDomainExit)
{
	environment env({ 1, { -10, -10, -10 }, { 10, 10, 10 }, { 2, 2, 2 } }, 1, 1, 1);
	env.solver = std::make_unique<kernels::openmp_solver::openmp_solver>();
	env.solver->initialize(env);
	auto* removed = env.agents->create();
	auto* remaining = env.agents->create();
	removed->flag() = cell_flag_t::REMOVE;
	removed->radius() = remaining->radius() = 1;
	removed->is_movable() = remaining->is_movable() = 1;
	remaining->position()[0] = 9;
	remaining->velocity()[0] = 2;
	int calls = 0;
	const removal_callback callback = [&](mechanical_agent_interface* agent) {
		EXPECT_EQ(agent, removed);
		EXPECT_EQ(env.agents->size(), 2);
		++calls;
	};

#pragma omp parallel num_threads(2)
	{
		EXPECT_EQ(env.remove_flagged_cells(callback), 1);
		env.update_positions();
	}
	EXPECT_EQ(calls, 1);
	ASSERT_EQ(env.agents->size(), 1);
	EXPECT_EQ(env.agents->get_agent_at(0), remaining);
	EXPECT_EQ(remaining->flag(), cell_flag_t::REMOVE);
	EXPECT_TRUE(remaining->neighbors().empty());

	EXPECT_EQ(env.remove_flagged_cells(), 1);
	EXPECT_EQ(env.agents->size(), 0);
	EXPECT_EQ(env.remove_flagged_cells(), 0);
}

TEST(MechanicsStagesTest, RemovalCountIsReturnedToEveryThread)
{
	environment env({ 1, { -10, -10, -10 }, { 10, 10, 10 }, { 2, 2, 2 } }, 1, 1, 1);
	kernels::openmp_solver::container_solver solver;
	auto* first = env.agents->create();
	auto* remaining = env.agents->create();
	auto* last = env.agents->create();
	first->flag() = cell_flag_t::REMOVE;
	last->flag() = cell_flag_t::REMOVE;

#pragma omp parallel num_threads(2)
	{
		EXPECT_EQ(solver.remove_flagged(env, {}), 2);
	}
	ASSERT_EQ(env.agents->size(), 1);
	EXPECT_EQ(env.agents->get_agent_at(0), remaining);
	EXPECT_EQ(solver.remove_flagged(env, {}), 0);
}

INSTANTIATE_TEST_SUITE_P(Dimensions, UpdateBasementMembraneTest, ::testing::Values(index_t(1), index_t(2), index_t(3)));
