#include <memory>

#include <gtest/gtest.h>

#include "environment.h"
#include "serializer.h"
#include "solver.h"

namespace physicore::mechanics::physicell::tests {

using namespace physicore;
using namespace physicore::mechanics::physicell;

namespace {
// Mock solver for testing
class MockSolver : public solver
{
public:
	void initialize(environment& /* e */) override {}
	void set_random_seed(unsigned int seed) override { random_seed = seed; }
	void solve(environment& /* e */, index_t /* iterations */) override { solve_called = true; }
	std::vector<index_t> get_agents_in_voxel(std::array<index_t, 3> /* voxel_position */) const override { return {}; }
	void compute_velocities(environment& /*e*/) override {}
	void compute_spring_attachments(environment& /*e*/) override {}
	void add_spring(environment& /*e*/, index_t /*first*/, index_t /*second*/, bool /*attacking*/) override {}
	void remove_spring(environment& /*e*/, index_t /*first*/, index_t /*second*/) override {}
	void add_neighbor(environment& /*e*/, index_t /*first*/, index_t /*second*/) override {}
	void remove_neighbor(environment& /*e*/, index_t /*first*/, index_t /*second*/) override {}
	void remove_agent_from_springs(environment& /*e*/, index_t /*agent*/) override {}
	void remove_agent_from_neighbors(environment& /*e*/, index_t /*agent*/) override {}
	index_t remove_flagged_cells(environment& /*e*/, const removal_callback& /*callback*/) override { return 0; }
	void update_positions(environment& /*e*/) override {}
	migration_bias_func_ptr create_migration_bias_functor(environment& /* e */, migration_bias_type /* type */) override
	{
		return nullptr;
	}
	bool solve_called = false;
	unsigned int random_seed = 0;
};

// Mock serializer for testing
class MockSerializer : public serializer
{
public:
	void serialize(const environment& /* env */, real_t /* current_time */) override { serialize_called = true; }
	bool serialize_called = false;
};

class EnvironmentTest : public ::testing::Test
{};
} // namespace

// Test constructor and basic initialization
TEST_F(EnvironmentTest, ConstructorInitializesEnvironment)
{
	const environment env({ 3, { -100, -100, -100 }, { 100, 100, 100 }, { 20, 20, 20 } }, 2, 3, 0.1);
	EXPECT_DOUBLE_EQ(env.mechanics_timestep, 0.1);
	EXPECT_EQ(env.mechanics_voxel_size, 30);
	EXPECT_TRUE(env.automated_spring_adhesion);
	EXPECT_TRUE(env.virtual_wall_at_domain_edges);
	ASSERT_NE(env.agents, nullptr);
	EXPECT_EQ(env.agents->size(), 0);
}

// Test run_single_timestep calls solver and serialize_state calls serializer
TEST_F(EnvironmentTest, RunSingleTimestepAndSerializeState)
{
	environment env({ 3, { -100, -100, -100 }, { 100, 100, 100 }, { 20, 20, 20 } }, 2, 3, 0.1);

	auto mock_solver = std::make_unique<MockSolver>();
	auto mock_serializer = std::make_unique<MockSerializer>();

	auto* solver_ptr = mock_solver.get();
	auto* serializer_ptr = mock_serializer.get();

	env.solver = std::move(mock_solver);
	env.serializer = std::move(mock_serializer);

	env.run_single_timestep();
	EXPECT_TRUE(solver_ptr->solve_called);

	env.serialize_state(1.5);
	EXPECT_TRUE(serializer_ptr->serialize_called);
}

TEST_F(EnvironmentTest, SetRandomSeedIsPassedToSolver)
{
	environment env({ 3, { -100, -100, -100 }, { 100, 100, 100 }, { 20, 20, 20 } }, 2, 3, 0.1);

	auto mock_solver = std::make_unique<MockSolver>();
	auto* solver_ptr = mock_solver.get();
	env.solver = std::move(mock_solver);

	env.set_random_seed(42);
	EXPECT_EQ(solver_ptr->random_seed, 42);
}

} // namespace physicore::mechanics::physicell::tests
