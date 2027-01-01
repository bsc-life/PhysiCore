#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <vector>

#include <biofvm/microenvironment.h>
#include <gtest/gtest.h>

#include "diffusion_solver.h"

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm;

using namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver;

namespace {
std::unique_ptr<microenvironment> default_microenv(cartesian_mesh mesh)
{
	const real_t timestep = 5;
	const index_t substrates_count = 2;

	auto diff_coefs = std::make_unique<real_t[]>(2);
	diff_coefs[0] = 4;
	diff_coefs[1] = 2;
	auto decay_rates = std::make_unique<real_t[]>(2);
	decay_rates[0] = 5;
	decay_rates[1] = 3;

	auto initial_conds = std::make_unique<real_t[]>(2);
	initial_conds[0] = 1;
	initial_conds[1] = 1;

	auto m = std::make_unique<microenvironment>(mesh, substrates_count, timestep);
	m->diffusion_coefficients = std::move(diff_coefs);
	m->decay_rates = std::move(decay_rates);
	m->initial_conditions = std::move(initial_conds);

	return m;
}

std::unique_ptr<microenvironment> biorobots_microenv(cartesian_mesh mesh)
{
	const real_t timestep = 0.01;
	const index_t substrates_count = 2;

	auto diff_coefs = std::make_unique<real_t[]>(2);
	diff_coefs[0] = 1000;
	diff_coefs[1] = 1000;
	auto decay_rates = std::make_unique<real_t[]>(2);
	decay_rates[0] = 0.1;
	decay_rates[1] = 0.4;

	auto initial_conds = std::make_unique<real_t[]>(2);
	initial_conds[0] = 0;
	initial_conds[1] = 0;

	auto m = std::make_unique<microenvironment>(mesh, substrates_count, timestep);
	m->diffusion_coefficients = std::move(diff_coefs);
	m->decay_rates = std::move(decay_rates);
	m->initial_conditions = std::move(initial_conds);

	return m;
}

constexpr real_t substrates_timestep = 0.01;

real_t diffusion_coefficient(index_t global_s) { return 1000 + 3000 * static_cast<real_t>(global_s); }

real_t decay_rate(index_t global_s) { return 0.1 + 2 * static_cast<real_t>(global_s); }

real_t initial_density(index_t x, index_t y, index_t z, index_t global_s)
{
	return static_cast<real_t>(1 + (7 * x + 13 * y + 29 * z + 3 * global_s) % 31);
}

// Solves substrates [first_substrate, first_substrate + substrates_count) together. Coefficients and initial densities
// depend only on the global substrate index and the voxel, so the result for a substrate must not depend on which other
// substrates it is solved with. Densities are returned in the s, x, y, z order (s is the fastest). The iterations are
// solved once for each of the numbers of threads, all by the same solver.
std::vector<real_t> solve_substrates(const cartesian_mesh& mesh, index_t first_substrate, index_t substrates_count,
									 index_t iterations, const std::vector<int>& threads_counts = { 4 })
{
	microenvironment m(mesh, substrates_count, substrates_timestep);
	m.diffusion_coefficients = std::make_unique<real_t[]>(substrates_count);
	m.decay_rates = std::make_unique<real_t[]>(substrates_count);
	m.initial_conditions = std::make_unique<real_t[]>(substrates_count);

	for (index_t s = 0; s < substrates_count; ++s)
	{
		m.diffusion_coefficients[s] = diffusion_coefficient(first_substrate + s);
		m.decay_rates[s] = decay_rate(first_substrate + s);
		m.initial_conditions[s] = 0;
	}

	diffusion_solver solver;

	solver.prepare(m, iterations);
	solver.initialize();

	auto dens_l = solver.get_substrates_layout<3>();
	real_t* densities = solver.get_substrates_pointer();

	for (index_t z = 0; z < mesh.grid_shape[2]; ++z)
		for (index_t y = 0; y < mesh.grid_shape[1]; ++y)
			for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
				for (index_t s = 0; s < substrates_count; ++s)
					(dens_l | noarr::get_at<'x', 'y', 'z', 's'>(densities, x, y, z, s)) =
						initial_density(x, y, z, first_substrate + s);

	for ([[maybe_unused]] const int threads_count : threads_counts)
	{
#pragma omp parallel num_threads(threads_count)
		solver.solve();
	}

	std::vector<real_t> result;
	result.reserve(mesh.voxel_count() * substrates_count);

	for (index_t z = 0; z < mesh.grid_shape[2]; ++z)
		for (index_t y = 0; y < mesh.grid_shape[1]; ++y)
			for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
				for (index_t s = 0; s < substrates_count; ++s)
					result.push_back(dens_l | noarr::get_at<'x', 'y', 'z', 's'>(densities, x, y, z, s));

	return result;
}

void expect_same_as_solved_alone(const cartesian_mesh& mesh, index_t substrates_count, index_t iterations)
{
	const auto together = solve_substrates(mesh, 0, substrates_count, iterations);

	for (index_t s = 0; s < substrates_count; ++s)
	{
		const auto alone = solve_substrates(mesh, s, 1, iterations);

		real_t max_relative_error = 0;
		for (std::size_t voxel = 0; voxel < alone.size(); ++voxel)
			max_relative_error =
				std::max(max_relative_error,
						 std::abs(together[voxel * substrates_count + s] - alone[voxel]) / std::abs(alone[voxel]));

		EXPECT_LT(max_relative_error, 1e-10) << "substrate " << s << " of " << substrates_count;
	}
}

// Solves the substrates one line of voxels after another with the textbook tridiagonal (Thomas) algorithm.
// Uses the same problem and order of densities as solve_substrates.
std::vector<real_t> solve_reference(const cartesian_mesh& mesh, index_t substrates_count, index_t iterations)
{
	const auto& shape = mesh.grid_shape;
	const std::array<index_t, 3> strides = { substrates_count, substrates_count * shape[0],
											 substrates_count * shape[0] * shape[1] };

	std::vector<real_t> densities;
	for (index_t z = 0; z < shape[2]; ++z)
		for (index_t y = 0; y < shape[1]; ++y)
			for (index_t x = 0; x < shape[0]; ++x)
				for (index_t s = 0; s < substrates_count; ++s)
					densities.push_back(initial_density(x, y, z, s));

	const auto solve_line = [&](index_t start, index_t d, index_t s) {
		const index_t n = shape[d];
		const auto voxel_size = static_cast<real_t>(mesh.voxel_shape[d]);
		const real_t off_diagonal = -substrates_timestep * diffusion_coefficient(s) / (voxel_size * voxel_size);

		std::vector<real_t> upper(n);
		real_t previous = 0;
		for (index_t i = 0; i < n; ++i)
		{
			const real_t neighbors = (i == 0 ? 0 : 1) + (i == n - 1 ? 0 : 1);
			const real_t diagonal = 1 + substrates_timestep * decay_rate(s) / static_cast<real_t>(mesh.dims)
									- neighbors * off_diagonal - (i == 0 ? 0 : off_diagonal * upper[i - 1]);
			upper[i] = off_diagonal / diagonal;

			real_t& density = densities[start + i * strides[d]];
			density = (density - (i == 0 ? 0 : off_diagonal * previous)) / diagonal;
			previous = density;
		}

		for (index_t i = n - 1; i > 0; --i)
			densities[start + (i - 1) * strides[d]] -= upper[i - 1] * densities[start + i * strides[d]];
	};

	for (index_t iteration = 0; iteration < iterations; ++iteration)
		for (index_t d = 0; d < mesh.dims; ++d)
			for (index_t z = 0; z < (d == 2 ? 1 : shape[2]); ++z)
				for (index_t y = 0; y < (d == 1 ? 1 : shape[1]); ++y)
					for (index_t x = 0; x < (d == 0 ? 1 : shape[0]); ++x)
						for (index_t s = 0; s < substrates_count; ++s)
							solve_line(s + x * strides[0] + y * strides[1] + z * strides[2], d, s);

	return densities;
}

real_t max_relative_error(const std::vector<real_t>& densities, const std::vector<real_t>& expected)
{
	real_t max_error = 0;
	for (std::size_t i = 0; i < expected.size(); ++i)
		max_error = std::max(max_error, std::abs(densities[i] - expected[i]) / std::abs(expected[i]));
	return max_error;
}

class DiffusionSolverReferenceTest : public testing::TestWithParam<std::vector<sindex_t>>
{};

class DiffusionSolverSubstratesTest : public testing::TestWithParam<index_t>
{};
} // namespace

TEST(DiffusionSolverTest, Uniform1D)
{
	const cartesian_mesh mesh(1, { 0, 0, 0 }, { 80, 0, 0 }, { 20, 0, 0 });

	auto m = default_microenv(mesh);

	diffusion_solver solver;

	solver.prepare(*m, 1);
	solver.initialize();

#pragma omp parallel
	solver.solve();

	auto dens_l = solver.get_substrates_layout<1>();
	real_t* densities = solver.get_substrates_pointer();

	noarr::traverser(dens_l).for_dims<'x'>([&](auto s) {
		auto l = dens_l ^ noarr::fix(s);

		EXPECT_NEAR(l | noarr::get_at<'s'>(densities, 0), 0.03846154, 1e-6);
		EXPECT_NEAR(l | noarr::get_at<'s'>(densities, 1), 0.0625, 1e-6);
	});
}

TEST(DiffusionSolverTest, Uniform2D)
{
	const cartesian_mesh mesh(2, { 0, 0, 0 }, { 800, 800, 0 }, { 20, 20, 0 });

	auto m = default_microenv(mesh);

	diffusion_solver solver;

	solver.prepare(*m, 1);
	solver.initialize();

#pragma omp parallel
	solver.solve();

	auto dens_l = solver.get_substrates_layout<2>();
	real_t* densities = solver.get_substrates_pointer();

	noarr::traverser(dens_l).for_dims<'x', 'y'>([&](auto s) {
		auto l = dens_l ^ noarr::fix(s);

		EXPECT_NEAR(l | noarr::get_at<'s'>(densities, 0), 0.0054869675, 1e-6);
		EXPECT_NEAR(l | noarr::get_at<'s'>(densities, 1), 0.013840831, 1e-6);
	});
}

TEST(DiffusionSolverTest, Uniform3D)
{
	const cartesian_mesh mesh(3, { 0, 0, 0 }, { 200, 200, 200 }, { 20, 20, 20 });

	auto m = default_microenv(mesh);

	diffusion_solver solver;

	solver.prepare(*m, 1);
	solver.initialize();

#pragma omp parallel
	solver.solve();

	auto dens_l = solver.get_substrates_layout();
	real_t* densities = solver.get_substrates_pointer();

	noarr::traverser(dens_l).for_dims<'x', 'y', 'z'>([&](auto s) {
		auto l = dens_l ^ noarr::fix(s);

		EXPECT_NEAR(l | noarr::get_at<'s'>(densities, 0), 0.0012299563, 1e-6);
		EXPECT_NEAR(l | noarr::get_at<'s'>(densities, 1), 0.0046296306, 1e-6);
	});
}

TEST(DiffusionSolverTest, Random1D)
{
	cartesian_mesh mesh(1, { 0, 0, 0 }, { 60, 0, 0 }, { 20, 20, 20 });

	auto m = biorobots_microenv(mesh);

	diffusion_solver solver;

	solver.prepare(*m, 1);
	solver.initialize();

	auto dens_l = solver.get_substrates_layout<1>();
	real_t* densities = solver.get_substrates_pointer();

	// fill with random values
	for (index_t s = 0; s < m->substrates_count; ++s)
		for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
		{
			const index_t index = s + x * m->substrates_count;
			(dens_l | noarr::get_at<'x', 's'>(densities, x, s)) = static_cast<real_t>(index);
		}

#pragma omp parallel
	solver.solve();

	std::vector<double> expected = {
		0.0486842592, 1.0444132121, 1.9980019980, 2.9880478088, 3.9473197368, 4.9316824055
	};

	for (index_t s = 0; s < m->substrates_count; ++s)
		for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
		{
			const index_t index = s + x * m->substrates_count;

			EXPECT_NEAR((dens_l | noarr::get_at<'x', 's'>(densities, x, s)), expected[index], 1e-6);
		}
}

TEST(DiffusionSolverTest, Random2D)
{
	cartesian_mesh mesh(2, { 0, 0, 0 }, { 60, 60, 0 }, { 20, 20, 20 });

	auto m = biorobots_microenv(mesh);

	diffusion_solver solver;

	solver.prepare(*m, 1);
	solver.initialize();

	auto dens_l = solver.get_substrates_layout<2>();
	real_t* densities = solver.get_substrates_pointer();

	// fill with random values
	for (index_t s = 0; s < m->substrates_count; ++s)
		for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
			for (index_t y = 0; y < mesh.grid_shape[1]; ++y)
			{
				const index_t index = s + x * m->substrates_count + y * m->substrates_count * mesh.grid_shape[0];
				(dens_l | noarr::get_at<'x', 'y', 's'>(densities, x, y, s)) = static_cast<real_t>(index);
			}

#pragma omp parallel
	solver.solve();

	std::vector<double> expected = { 0.1948319355,	1.1899772978,  2.1441254507,  3.1335099015,	 4.0934189658,
									 5.0770425053,	6.0427124809,  7.0205751090,  7.9920058,	 8.9641077127,
									 9.9412995111,	10.9076403164, 11.8905930262, 12.8511729202, 13.8398865413,
									 14.7947055239, 15.7891800565, 16.7382381276 };

	for (index_t s = 0; s < m->substrates_count; ++s)
		for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
			for (index_t y = 0; y < mesh.grid_shape[1]; ++y)
			{
				const index_t index = s + x * m->substrates_count + y * m->substrates_count * mesh.grid_shape[0];

				EXPECT_NEAR((dens_l | noarr::get_at<'x', 'y', 's'>(densities, x, y, s)), expected[index], 1e-6);
			}
}

TEST(DiffusionSolverTest, Random3D)
{
	cartesian_mesh mesh(3, { 0, 0, 0 }, { 60, 60, 60 }, { 20, 20, 20 });

	auto m = biorobots_microenv(mesh);

	diffusion_solver solver;

	solver.prepare(*m, 1);
	solver.initialize();

	auto dens_l = solver.get_substrates_layout<3>();
	real_t* densities = solver.get_substrates_pointer();

	// fill with random values
	for (index_t s = 0; s < m->substrates_count; ++s)
		for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
			for (index_t y = 0; y < mesh.grid_shape[1]; ++y)
				for (index_t z = 0; z < mesh.grid_shape[2]; ++z)
				{
					const index_t index = s + x * m->substrates_count + y * m->substrates_count * mesh.grid_shape[0]
										  + z * m->substrates_count * mesh.grid_shape[0] * mesh.grid_shape[1];
					(dens_l | noarr::get_at<'x', 'y', 'z', 's'>(densities, x, y, z, s)) = static_cast<real_t>(index);
				}

#pragma omp parallel
	solver.solve();

	std::vector<double> expected = {
		0.6333066643,  1.6268066007,  2.5825920996,	 3.5703051208,	4.5318775349,  5.5138036408,  6.4811629703,
		7.4573021609,  8.4304484056,  9.4008006809,	 10.3797338410, 11.3442992010, 12.3290192763, 13.2877977210,
		14.2783047117, 15.2312962410, 16.2275901470, 17.1747947611, 18.1768755823, 19.1182932811, 20.1261610177,
		21.0617918012, 22.0754464530, 23.0052903212, 24.0247318884, 24.9487888412, 25.9740173237, 26.8922873613,
		27.9233027591, 28.8357858813, 29.8725881944, 30.7792844014, 31.8218736297, 32.7227829214, 33.7711590651,
		34.6662814414, 35.7204445004, 36.6097799615, 37.6697299358, 38.5532784815, 39.6190153711, 40.4967770016,
		41.5683008064, 42.4402755216, 43.5175862418, 44.3837740416, 45.4668716771, 46.3272725617, 47.4161571125,
		48.2707710817, 49.3654425478, 50.2142696018, 51.3147279832, 52.1577681218
	};

	for (index_t s = 0; s < m->substrates_count; ++s)
		for (index_t x = 0; x < mesh.grid_shape[0]; ++x)
			for (index_t y = 0; y < mesh.grid_shape[1]; ++y)
				for (index_t z = 0; z < mesh.grid_shape[2]; ++z)
				{
					const index_t index = s + x * m->substrates_count + y * m->substrates_count * mesh.grid_shape[0]
										  + z * m->substrates_count * mesh.grid_shape[0] * mesh.grid_shape[1];

					EXPECT_NEAR((dens_l | noarr::get_at<'x', 'y', 'z', 's'>(densities, x, y, z, s)), expected[index],
								1e-6);
				}
}

// The xs row is solved in tiles whose size is generally not a multiple of the substrates count, so a tile does not have
// to start with substrate 0. The mesh sizes are chosen so the row contains both full and partial blocks of tiles.
TEST_P(DiffusionSolverSubstratesTest, SameAsSolvedAlone2D)
{
	const cartesian_mesh mesh(2, { 0, 0, 0 }, { 1000, 120, 0 }, { 20, 20, 20 });

	expect_same_as_solved_alone(mesh, GetParam(), 3);
}

TEST_P(DiffusionSolverSubstratesTest, SameAsSolvedAlone3D)
{
	const cartesian_mesh mesh(3, { 0, 0, 0 }, { 300, 120, 100 }, { 20, 20, 20 });

	expect_same_as_solved_alone(mesh, GetParam(), 3);
}

INSTANTIATE_TEST_SUITE_P(SubstratesCount, DiffusionSolverSubstratesTest, testing::Range<index_t>(1, 9));

// More substrates than twice the tile size, so a single voxel spans multiple full tiles and a remainder
TEST(DiffusionSolverTest, SubstratesSpanMultipleTiles2D)
{
	const cartesian_mesh mesh(2, { 0, 0, 0 }, { 40, 100, 0 }, { 20, 20, 20 });

	expect_same_as_solved_alone(mesh, 100, 1);
}

TEST(DiffusionSolverTest, SubstratesSpanMultipleTiles3D)
{
	const cartesian_mesh mesh(3, { 0, 0, 0 }, { 40, 100, 80 }, { 20, 20, 20 });

	expect_same_as_solved_alone(mesh, 100, 1);
}

// The solver divides rows, substrates and cache lines among threads and into groups of different sizes. The numbers of
// voxels, substrates and threads are chosen so that all group sizes are used and some threads have no work. In 3D, they
// also cover both ways of solving the z dimension, which depend on the number of planes per thread.
TEST_P(DiffusionSolverReferenceTest, MatchesReference)
{
	const auto& shape = GetParam();
	const auto dims = static_cast<index_t>(shape.size());
	const cartesian_mesh mesh(dims, { 0, 0, 0 }, { shape[0] * 20, shape[1] * 10, dims == 3 ? shape[2] * 25 : 0 },
							  { 20, 10, 25 });

	for (const index_t substrates_count : { 1, 3, 15, 50 })
	{
		const auto expected = solve_reference(mesh, substrates_count, 1);

		for (const int threads : { 1, 3, 16 })
		{
			const auto densities = solve_substrates(mesh, 0, substrates_count, 1, { threads });

			ASSERT_EQ(densities.size(), expected.size());
			EXPECT_LT(max_relative_error(densities, expected), 1e-10)
				<< substrates_count << " substrates, " << threads << " threads";
		}
	}
}

INSTANTIATE_TEST_SUITE_P(GridShapes, DiffusionSolverReferenceTest,
						 testing::Values(std::vector<sindex_t> { 2, 2 }, std::vector<sindex_t> { 9, 15 },
										 std::vector<sindex_t> { 35, 23 }, std::vector<sindex_t> { 18, 3, 5 },
										 std::vector<sindex_t> { 5, 9, 11 }, std::vector<sindex_t> { 3, 4, 50 }));

// Threads with adjacent z planes wait for each other's rows, in each iteration and for any number of threads.
TEST(DiffusionSolverTest, NumberOfThreadsChangesBetweenSolves3D)
{
	const cartesian_mesh mesh(3, { 0, 0, 0 }, { 100, 180, 500 }, { 20, 20, 20 });
	const std::vector<int> threads_counts = { 8, 3, 1, 5, 16, 2, 8, 8 };

	const auto densities = solve_substrates(mesh, 0, 3, 4, threads_counts);
	const auto expected = solve_reference(mesh, 3, 4 * threads_counts.size());

	ASSERT_EQ(densities.size(), expected.size());
	EXPECT_LT(max_relative_error(densities, expected), 1e-10);
}
