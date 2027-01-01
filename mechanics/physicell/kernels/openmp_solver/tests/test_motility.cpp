#include <array>
#include <cmath>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "position_solver.h"
#include "reactions_diffusion/reactions_diffusion_interface.h"

using namespace physicore;
using namespace physicore::mechanics::physicell;

namespace {
class mock_diffusion_interface : public reactions_diffusion::reactions_diffusion_interface
{
public:
	std::array<std::array<real_t, 3>, 2> gradients {};

	std::span<const std::string> get_substrate_names() const override { return {}; }
	std::span<const std::string> get_substrate_units() const override { return {}; }

	real_t get_substrate_density(index_t /*s*/, std::span<const real_t> /*position*/) const override { return 0; }

	std::array<real_t, 3> get_substrate_gradient(index_t substrate, std::span<const real_t> /*position*/) const override
	{
		return gradients[substrate];
	}

	void run_single_timestep() override {}
	void serialize_state(real_t /*current_time*/) override {}
};

// An environment with a single agent that changes its direction randomly in every step
class random_walker
{
	environment env;
	kernels::openmp_solver::position_solver solver;
	mechanical_agent_interface* agent;

public:
	explicit random_walker(unsigned int seed)
		: env({ 2, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 1, 0.1), agent(env.agents->create())
	{
		agent->migration_speed() = 1;
		agent->persistence_time() = 0;
		agent->migration_bias() = 0;
		agent->is_motile() = 1;

		env.random_seed = seed;
		solver.initialize(env);
	}

	real_t step()
	{
		solver.update_motility(env);
		return agent->motility_vector()[0];
	}
};

mechanical_agent_interface* setup_chemotaxis_environment(environment& env,
														 std::shared_ptr<mock_diffusion_interface>& diffusion)
{
	diffusion = std::make_shared<mock_diffusion_interface>();
	env.diffusion = diffusion;
	return env.agents->create();
}

class agent_retriever : public generic_agent_solver<mechanical_agent>
{
public:
	using generic_agent_solver<mechanical_agent>::retrieve_agent_data;
};

class UpdateMotilityTest : public ::testing::TestWithParam<index_t>
{};
} // namespace

TEST_P(UpdateMotilityTest, NonMotileAgentIsUnchanged)
{
	const index_t dims = GetParam();
	environment env({ dims, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 1, 0);
	auto* agent = env.agents->create();

	for (index_t d = 0; d < dims; ++d)
	{
		agent->motility_vector()[d] = static_cast<real_t>(d + 1);
		agent->velocity()[d] = static_cast<real_t>(10 + d);
	}

	kernels::openmp_solver::position_solver solver;
	solver.update_motility(env);

	for (index_t d = 0; d < dims; ++d)
	{
		EXPECT_DOUBLE_EQ(agent->motility_vector()[d], static_cast<real_t>(d + 1));
		EXPECT_DOUBLE_EQ(agent->velocity()[d], static_cast<real_t>(10 + d));
	}
}

TEST(MigrationBiasFunctorTest, NoneReturnsNull)
{
	environment env({ 2, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	setup_chemotaxis_environment(env, diffusion);

	kernels::openmp_solver::position_solver solver;

	EXPECT_EQ(solver.create_migration_bias_functor(env, migration_bias_type::NONE), nullptr);
}

TEST(UpdateMotilityTest, SimpleChemotaxis2D)
{
	environment env({ 2, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0.1);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	auto* agent = setup_chemotaxis_environment(env, diffusion);
	diffusion->gradients[1] = { 1, 2, 3 };
	agent->chemotaxis_index() = 1;
	agent->chemotaxis_direction() = 1;
	agent->migration_speed() = 4;
	agent->persistence_time() = 0;
	agent->migration_bias() = 1;
	agent->is_motile() = 1;

	kernels::openmp_solver::position_solver solver;
	agent->migration_bias_functor() = solver.create_migration_bias_functor(env, migration_bias_type::SIMPLE);

	for (index_t iters = 0; iters < 4; iters++)
	{
		solver.update_motility(env);
		EXPECT_DOUBLE_EQ(agent->motility_vector()[0], 1.7888543819998319);
		EXPECT_DOUBLE_EQ(agent->motility_vector()[1], 3.5777087639996639);
	}
}

TEST(UpdateMotilityTest, SimpleChemotaxis3D)
{
	environment env({ 3, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0.1);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	auto* agent = setup_chemotaxis_environment(env, diffusion);
	diffusion->gradients[1] = { 1, 2, 3 };
	agent->chemotaxis_index() = 1;
	agent->chemotaxis_direction() = -1;
	agent->migration_speed() = 4;
	agent->persistence_time() = 0;
	agent->migration_bias() = 1;
	agent->is_motile() = 1;

	kernels::openmp_solver::position_solver solver;
	agent->migration_bias_functor() = solver.create_migration_bias_functor(env, migration_bias_type::SIMPLE);

	for (index_t iters = 0; iters < 4; iters++)
	{
		solver.update_motility(env);
		EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -1.0690449676496976);
		EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.1380899352993952);
		EXPECT_DOUBLE_EQ(agent->motility_vector()[2], -3.2071349029490928);
	}
}

TEST(UpdateMotilityTest, AdvancedChemotaxis2D)
{
	environment env({ 2, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0.1);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	auto* agent = setup_chemotaxis_environment(env, diffusion);
	diffusion->gradients[0] = { 1, 2, 3 };
	diffusion->gradients[1] = { 4, 5, 6 };
	agent->chemotactic_sensitivities()[0] = 7;
	agent->chemotactic_sensitivities()[1] = -8;
	agent->chemotaxis_direction() = 1;
	agent->migration_speed() = 4;
	agent->persistence_time() = 0;
	agent->migration_bias() = 1;
	agent->is_motile() = 1;

	kernels::openmp_solver::position_solver solver;
	agent->migration_bias_functor() = solver.create_migration_bias_functor(env, migration_bias_type::ADVANCED);

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -2.7724348650071384);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.8833322596074238);

	diffusion->gradients[0] = { 7, 8, 9 };
	diffusion->gradients[1] = { 10, 11, 12 };

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -2.7831808633080484);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.8729608911566951);
}

TEST(UpdateMotilityTest, AdvancedChemotaxis3D)
{
	environment env({ 3, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0.1);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	auto* agent = setup_chemotaxis_environment(env, diffusion);
	diffusion->gradients[0] = { 1, 2, 3 };
	diffusion->gradients[1] = { 4, 5, 6 };
	agent->chemotactic_sensitivities()[0] = 7;
	agent->chemotactic_sensitivities()[1] = -8;
	agent->chemotaxis_direction() = 1;
	agent->migration_speed() = 4;
	agent->persistence_time() = 0;
	agent->migration_bias() = 1;
	agent->is_motile() = 1;

	kernels::openmp_solver::position_solver solver;
	agent->migration_bias_functor() = solver.create_migration_bias_functor(env, migration_bias_type::ADVANCED);

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -2.2194838080923764);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.3082631604160713);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[2], -2.3970425127397665);

	diffusion->gradients[0] = { 7, 8, 9 };
	diffusion->gradients[1] = { 10, 11, 12 };

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -2.2365043827950686);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.3086496854658769);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[2], -2.3807949881366857);
}

TEST(UpdateMotilityTest, AdvancedChemotaxisNormalized2D)
{
	environment env({ 2, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0.1);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	auto* agent = setup_chemotaxis_environment(env, diffusion);
	diffusion->gradients[0] = { 1, 2, 3 };
	diffusion->gradients[1] = { 4, 5, 6 };
	agent->chemotactic_sensitivities()[0] = 7;
	agent->chemotactic_sensitivities()[1] = -8;
	agent->chemotaxis_direction() = 1;
	agent->migration_speed() = 4;
	agent->persistence_time() = 0;
	agent->migration_bias() = 1;
	agent->is_motile() = 1;

	kernels::openmp_solver::position_solver solver;
	agent->migration_bias_functor() =
		solver.create_migration_bias_functor(env, migration_bias_type::ADVANCED_NORMALIZED);

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -3.9998869115509263);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], 0.03007814494936302);

	diffusion->gradients[0] = { 7, 8, 9 };
	diffusion->gradients[1] = { 10, 11, 12 };

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -3.0567067942346622);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.5800278242840045);
}

TEST(UpdateMotilityTest, AdvancedChemotaxisNormalized3D)
{
	environment env({ 3, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 2, 0.1);
	std::shared_ptr<mock_diffusion_interface> diffusion;
	auto* agent = setup_chemotaxis_environment(env, diffusion);
	diffusion->gradients[0] = { 1, 2, 3 };
	diffusion->gradients[1] = { 4, 5, 6 };
	agent->chemotactic_sensitivities()[0] = 7;
	agent->chemotactic_sensitivities()[1] = -8;
	agent->chemotaxis_direction() = 1;
	agent->migration_speed() = 4;
	agent->persistence_time() = 0;
	agent->migration_bias() = 1;
	agent->is_motile() = 1;

	kernels::openmp_solver::position_solver solver;
	agent->migration_bias_functor() =
		solver.create_migration_bias_functor(env, migration_bias_type::ADVANCED_NORMALIZED);

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -3.6244786454349001);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -1.6669482948352403);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[2], 0.29058205576442014);

	diffusion->gradients[0] = { 7, 8, 9 };
	diffusion->gradients[1] = { 10, 11, 12 };

	solver.update_motility(env);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[0], -2.6221695411266128);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[1], -2.2937832575232844);
	EXPECT_DOUBLE_EQ(agent->motility_vector()[2], -1.9653969739199562);
}

TEST(UpdateMotilityTest, RandomWalk3DRespectsRestrictTo2DPerAgent)
{
	constexpr index_t agents_count = 32;
	constexpr real_t speed = 4;

	environment env({ 3, { 0, 0, 0 }, { 10, 10, 10 }, { 1, 1, 1 } }, 1, 1, 0.1);

	std::vector<mechanical_agent_interface*> agents;
	for (index_t i = 0; i < agents_count; ++i)
	{
		auto* agent = env.agents->create();
		agent->restrict_to_2d() = static_cast<std::uint8_t>(i % 2);
		agent->migration_speed() = speed;
		agent->persistence_time() = 0; // new direction in every step
		agent->migration_bias() = 0;   // random walk only
		agent->is_motile() = 1;
		agents.push_back(agent);
	}

	kernels::openmp_solver::position_solver solver;
	solver.update_motility(env);

	for (index_t i = 0; i < agents_count; ++i)
	{
		const auto motility = agents[i]->motility_vector();

		if (i % 2 == 1)
			EXPECT_EQ(motility[2], 0) << "restricted agent " << i;
		else
			EXPECT_NE(motility[2], 0) << "unrestricted agent " << i;

		EXPECT_NEAR(std::hypot(motility[0], motility[1], motility[2]), speed, 1e-9) << "agent " << i;
	}
}

TEST(UpdateMotilityTest, EnvironmentsDoNotShareRandomNumbers)
{
	constexpr int steps = 8;

	random_walker alone(1);
	random_walker same_seed(1);
	random_walker other_seed(2);

	for (int i = 0; i < steps; ++i)
	{
		const real_t expected = alone.step();

		// Neither other environments nor their initialization affect the numbers
		EXPECT_NE(other_seed.step(), expected) << "step " << i;
		random_walker(3).step();
		EXPECT_EQ(same_seed.step(), expected) << "step " << i;
	}
}

INSTANTIATE_TEST_SUITE_P(Dimensions, UpdateMotilityTest, ::testing::Values(index_t(1), index_t(2), index_t(3)));
