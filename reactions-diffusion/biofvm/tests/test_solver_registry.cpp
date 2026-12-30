#include <biofvm/microenvironment.h>
#include <gtest/gtest.h>

#include "solver.h"
#include "solver_registry.h"

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm;

namespace {
class mock_solver : public solver
{
public:
	index_t released_agent_index = 0;
	index_t solve_calls = 0;
	index_t diffusion_calls = 0;
	index_t secretion_calls = 0;

	void initialize(microenvironment& /*m*/) override {}
	void solve(microenvironment& /*m*/, index_t /*iterations*/) override { solve_calls++; }
	void simulate_diffusion_decay(microenvironment& /*m*/) override { diffusion_calls++; }
	void simulate_secretion_and_uptake(microenvironment& /*m*/) override { secretion_calls++; }
	void release_internalized_substrates(microenvironment& /*m*/, index_t agent_index) override
	{
		released_agent_index = agent_index;
	}
	real_t get_substrate_density(index_t /*s*/, index_t /*x*/, index_t /*y*/, index_t /*z*/) const override
	{
		return 0;
	}
	real_t& get_substrate_density(index_t /*s*/, index_t /*x*/, index_t /*y*/, index_t /*z*/) override
	{
		static real_t dummy = 0;
		return dummy;
	}
	std::array<real_t, 3> get_substrate_gradient(const microenvironment& /*m*/, index_t /*s*/, index_t /*x*/,
												 index_t /*y*/, index_t /*z*/) const override
	{
		return { 0, 0, 0 };
	}
	void reinitialize_dirichlet(microenvironment& /*m*/) override {}
	void recompute_positional_data(microenvironment& /*m*/) override {}
};
} // namespace

TEST(MicroenvironmentTest, ReleaseInternalizedSubstratesDelegatesToSolver)
{
	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 1, 1, 1 }, { 1, 1, 1 });
	microenvironment environment(mesh, 0, 1.0);
	auto mock = std::make_unique<mock_solver>();
	auto* mock_ptr = mock.get();
	environment.solver = std::move(mock);

	environment.release_internalized_substrates(7);

	EXPECT_EQ(mock_ptr->released_agent_index, 7);
}

TEST(MicroenvironmentTest, TimestepPartsDelegateToSolver)
{
	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 1, 1, 1 }, { 1, 1, 1 });
	microenvironment environment(mesh, 0, 1.0);
	auto mock = std::make_unique<mock_solver>();
	auto* mock_ptr = mock.get();
	environment.solver = std::move(mock);

	environment.simulate_secretion_and_uptake();

	EXPECT_EQ(mock_ptr->secretion_calls, 1);
	EXPECT_EQ(mock_ptr->diffusion_calls, 0);

	environment.simulate_diffusion_decay();

	EXPECT_EQ(mock_ptr->secretion_calls, 1);
	EXPECT_EQ(mock_ptr->diffusion_calls, 1);
	EXPECT_EQ(mock_ptr->solve_calls, 0);
}

TEST(SolverRegistryTest, CheckPresentSolvers)
{
	auto& registry = solver_registry::instance();

	EXPECT_NE(registry.get("openmp_solver"), nullptr);

#ifdef PHYSICORE_HAS_TBB_THRUST
	EXPECT_NE(registry.get("tbb_thrust_solver"), nullptr);
#endif
#ifdef PHYSICORE_HAS_CUDA_THRUST
	EXPECT_NE(registry.get("cuda_thrust_solver"), nullptr);
#endif
}

TEST(SolverRegistryTest, GetAndSet)
{
	solver_registry registry;

	// Add a new one
	{
		EXPECT_EQ(registry.register_factory("solver_x", []() { return std::make_unique<mock_solver>(); }), true);

		EXPECT_NE(registry.get("solver_x"), nullptr);
	}

	// Try to add the same one again
	{
		EXPECT_EQ(registry.register_factory("solver_x", []() { return std::make_unique<mock_solver>(); }), false);
	}

	// Test non-existing
	{
#ifdef NDEBUG
		EXPECT_EQ(registry.get("solver_y"), nullptr);
#endif
	}
}

TEST(SolverRegistryTest, RegistryAdder)
{
	auto& registry = solver_registry::instance();

	const registry_adder<mock_solver> openmp_solver_adder("solver_x");

	EXPECT_NE(registry.get("solver_x"), nullptr);
}
