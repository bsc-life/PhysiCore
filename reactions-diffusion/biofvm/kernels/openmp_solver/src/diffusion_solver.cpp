#include "diffusion_solver.h"

#include <algorithm>
#include <array>

#include <common/types.h>
#include <hwy/aligned_allocator.h>
#include <hwy/base.h>
#include <noarr/structures/interop/bag.hpp>

#include "omp_helper.h"
#include "solver_utils.h"

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver;

namespace {
auto get_diagonal_layout(const problem_t& problem, index_t n)
{
	return noarr::scalar<real_t>() ^ noarr::vectors<'s', 'i'>(problem.substrates_count, n);
}

auto get_diagonal_layout_c(const problem_t& problem, index_t n, index_t copies)
{
	return noarr::scalar<real_t>() ^ noarr::vectors<'c', 'i'>(problem.substrates_count * copies, n);
}
} // namespace

real_t* diffusion_solver::get_substrates_pointer() { return substrates_.get(); }

const real_t* diffusion_solver::get_substrates_pointer() const { return substrates_.get(); }

void diffusion_solver::precompute_values(std::unique_ptr<real_t[]>& b, std::unique_ptr<real_t[]>& c,
										 std::unique_ptr<real_t[]>& e, index_t shape, index_t dims, index_t n,
										 index_t copies)
{
	b = std::make_unique<real_t[]>(n * problem.substrates_count * copies);
	e = std::make_unique<real_t[]>((n - 1) * problem.substrates_count * copies);
	c = std::make_unique<real_t[]>(problem.substrates_count * copies);

	auto layout = noarr::scalar<real_t>() ^ noarr::vector<'s'>(problem.substrates_count) ^ noarr::vector<'c'>(copies)
				  ^ noarr::vector<'i'>(n);

	auto b_diag = noarr::make_bag(layout, b.get());
	auto e_diag = noarr::make_bag(layout, e.get());

	// compute c_i
	for (index_t x = 0; x < copies; x++)
		for (index_t s = 0; s < problem.substrates_count; s++)
			c[x * problem.substrates_count + s] =
				-1 * -problem.dt * problem.diffusion_coefficients[s] / (real_t)(shape * shape);

	// compute b_i
	{
		for (index_t i = 0; i < n; i++)
			for (index_t x = 0; x < copies; x++)
				for (index_t s = 0; s < problem.substrates_count; s++)
				{
					b_diag.template at<'i', 'c', 's'>(i, x, s) =
						1 + problem.decay_rates[s] * problem.dt / (real_t)dims
						+ 2 * problem.dt * problem.diffusion_coefficients[s] / (real_t)(shape * shape);

					if (i == 0 || i == n - 1)
						b_diag.template at<'i', 'c', 's'>(i, x, s) -=
							problem.dt * problem.diffusion_coefficients[s] / (real_t)(shape * shape);
				}
	}

	// compute b_i' and e_i
	{
		for (index_t copy_idx = 0; copy_idx < copies; copy_idx++)
			for (index_t s = 0; s < problem.substrates_count; s++)
				b_diag.template at<'i', 'c', 's'>(0, copy_idx, s) =
					1 / b_diag.template at<'i', 'c', 's'>(0, copy_idx, s);

		for (index_t i = 1; i < n; i++)
			for (index_t x = 0; x < copies; x++)
				for (index_t s = 0; s < problem.substrates_count; s++)
				{
					b_diag.template at<'i', 'c', 's'>(i, x, s) =
						1
						/ (b_diag.template at<'i', 'c', 's'>(i, x, s)
						   - c[x * problem.substrates_count + s] * c[x * problem.substrates_count + s]
								 * b_diag.template at<'i', 'c', 's'>(i - 1, x, s));

					e_diag.template at<'i', 'c', 's'>(i - 1, x, s) =
						c[x * problem.substrates_count + s] * b_diag.template at<'i', 'c', 's'>(i - 1, x, s);
				}
	}
}


void diffusion_solver::prepare(const microenvironment& m, index_t iterations)
{
	problem = problem_t::construct(m, iterations);

	auto substrates_layout = get_substrates_layout<3>();

	this->substrates_ = hwy::MakeUniqueAlignedArray<real_t>((substrates_layout | noarr::get_size()) / sizeof(real_t));

	// Initialize substrates
	solver_utils::initialize_substrate_constant(substrates_layout, this->substrates_.get(),
												problem.initial_conditions.data());
}


void diffusion_solver::initialize()
{
	substrate_copies_ = (xs_tile_size_ + problem.substrates_count - 1) / problem.substrates_count;

	if (problem.dims >= 1)
		precompute_values(bx_, cx_, ex_, problem.dx, problem.dims, problem.nx, 1);
	if (problem.dims >= 2)
		precompute_values(by_, cy_, ey_, problem.dy, problem.dims, problem.ny, substrate_copies_);
	if (problem.dims >= 3)
	{
		precompute_values(bz_, cz_, ez_, problem.dz, problem.dims, problem.nz, substrate_copies_);
		plane_boundaries_ = std::make_unique<plane_boundary[]>(problem.nz);
	}
}

namespace {
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_slice_x_1d(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
					  const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l)
{
	const index_t substrates_count = dens_l | noarr::get_length<'s'>();
	const index_t n = dens_l | noarr::get_length<'x'>();

	for (index_t i = 1; i < n; i++)
	{
#pragma omp for schedule(static) nowait
		for (index_t s = 0; s < substrates_count; s++)
		{
			(dens_l | noarr::get_at<'x', 's'>(densities, i, s)) =
				(dens_l | noarr::get_at<'x', 's'>(densities, i, s))
				+ (diag_l | noarr::get_at<'i', 's'>(e, i - 1, s))
					  * (dens_l | noarr::get_at<'x', 's'>(densities, i - 1, s));

			// std::cout << i << ": " << (dens_l | noarr::get_at<'x', 's'>(densities, i, s)) << std::endl;
		}
	}

#pragma omp for schedule(static) nowait
	for (index_t s = 0; s < substrates_count; s++)
	{
		(dens_l | noarr::get_at<'x', 's'>(densities, n - 1, s)) =
			(dens_l | noarr::get_at<'x', 's'>(densities, n - 1, s)) * (diag_l | noarr::get_at<'i', 's'>(b, n - 1, s));

		// std::cout << "n-1: " << (dens_l | noarr::get_at<'x', 's'>(densities, n - 1, s)) << std::endl;
	}

	for (index_t i = n - 2; i >= 0; i--)
	{
#pragma omp for schedule(static) nowait
		for (index_t s = 0; s < substrates_count; s++)
		{
			(dens_l | noarr::get_at<'x', 's'>(densities, i, s)) =
				((dens_l | noarr::get_at<'x', 's'>(densities, i, s))
				 + c[s] * (dens_l | noarr::get_at<'x', 's'>(densities, i + 1, s)))
				* (diag_l | noarr::get_at<'i', 's'>(b, i, s));

			// std::cout << i << ": " << (dens_l | noarr::get_at<'x', 's'>(densities, i, s)) << std::endl;
		}
	}
}

// In the x dimension, each value depends on the previous one in its row, so a solver of a single row mostly waits for
// the results of its previous operations. Rows and substrates are independent, so this many of them are solved
// together.
constexpr int lanes = 8;

// With fewer planes, waiting for the adjacent threads takes longer than moving values between the caches of threads.
constexpr sindex_t min_planes_per_thread = 3;

// This function and the functions of single rows below are not inlined, because that makes their loops slower.
template <int rows, int substrates, typename index_t, typename real_t, typename density_layout_t,
		  typename diagonal_layout_t>
HWY_NOINLINE void solve_lanes_x(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b,
								const real_t* HWY_RESTRICT c, const real_t* HWY_RESTRICT e,
								const density_layout_t dens_l, const diagonal_layout_t diag_l, index_t first_row,
								index_t first_substrate)
{
	const index_t n = dens_l | noarr::get_length<'x'>();

	// The last solved value of each lane. Reading it back from densities would be slower.
	std::array<real_t, (std::size_t)rows * substrates> last {};

	const auto for_each_lane = [=](auto f) {
		for (int row = 0; row < rows; row++)
			for (int s = 0; s < substrates; s++)
				f(row * substrates + s, first_row + row, first_substrate + s);
	};

	for_each_lane([&](int lane, index_t yz, index_t s) {
		last[lane] = dens_l | noarr::get_at<'m', 'x', 's'>(densities, yz, 0, s);
	});

	for (index_t i = 1; i < n; i++)
	{
		for_each_lane([&](int lane, index_t yz, index_t s) {
			last[lane] = (dens_l | noarr::get_at<'m', 'x', 's'>(densities, yz, i, s))
						 + (diag_l | noarr::get_at<'i', 's'>(e, i - 1, s)) * last[lane];
		});
		for_each_lane([&](int lane, index_t yz, index_t s) {
			(dens_l | noarr::get_at<'m', 'x', 's'>(densities, yz, i, s)) = last[lane];
		});
	}

	for_each_lane([&](int lane, index_t yz, index_t s) {
		last[lane] *= diag_l | noarr::get_at<'i', 's'>(b, n - 1, s);
		(dens_l | noarr::get_at<'m', 'x', 's'>(densities, yz, n - 1, s)) = last[lane];
	});

	for (index_t i = n - 2; i >= 0; i--)
	{
		for_each_lane([&](int lane, index_t yz, index_t s) {
			last[lane] = ((dens_l | noarr::get_at<'m', 'x', 's'>(densities, yz, i, s)) + c[s] * last[lane])
						 * (diag_l | noarr::get_at<'i', 's'>(b, i, s));
		});
		for_each_lane([&](int lane, index_t yz, index_t s) {
			(dens_l | noarr::get_at<'m', 'x', 's'>(densities, yz, i, s)) = last[lane];
		});
	}
}

// Divides the remaining substrates of the rows into groups, starting with the largest ones.
template <int rows, int substrates, typename index_t, typename real_t, typename density_layout_t,
		  typename diagonal_layout_t>
void solve_rows_x(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
				  const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
				  index_t first_row, index_t first_substrate)
{
	constexpr int rows_together = std::min(rows, lanes / substrates);
	const index_t substrates_count = dens_l | noarr::get_length<'s'>();

	for (; first_substrate + substrates <= substrates_count; first_substrate += substrates)
		for (index_t row = first_row; row < first_row + rows; row += rows_together)
			solve_lanes_x<rows_together, substrates>(densities, b, c, e, dens_l, diag_l, row, first_substrate);

	if constexpr (substrates > 1)
		solve_rows_x<rows, substrates / 2>(densities, b, c, e, dens_l, diag_l, first_row, first_substrate);
}

// Divides the remaining rows into groups, starting with the largest ones.
template <int rows, typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_range_x(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
				   const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
				   index_t row, index_t end)
{
	for (; row + rows <= end; row += rows)
		solve_rows_x<rows, lanes, index_t>(densities, b, c, e, dens_l, diag_l, row, 0);

	if constexpr (rows > 1)
		solve_range_x<rows / 2>(densities, b, c, e, dens_l, diag_l, row, end);
}

template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_slice_x_2d(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
					  const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l)
{
	const index_t m = dens_l | noarr::get_length<'m'>();

	const auto [begin, end] = evened_work_distribution<index_t>(m, get_num_threads(), get_thread_num());
	solve_range_x<lanes>(densities, b, c, e, dens_l, diag_l, begin, end);
}

// Solves the dimension i for the values [begin, end) of the xs dimension, divided into tiles.
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_tiles(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c_,
				 const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
				 index_t substrates_count, index_t xs_tile_size, index_t begin, index_t end)
{
	const index_t n = dens_l | noarr::get_length<'i'>();
	const index_t coefficients_count = diag_l | noarr::get_length<'c'>();

	index_t tile_len = 0;
	for (index_t tile = begin; tile < end; tile += tile_len)
	{
		// A tile may start with any substrate, and the coefficients start with the first one.
		const index_t first_substrate = tile % substrates_count;
		tile_len = std::min({ xs_tile_size, end - tile, coefficients_count - first_substrate });

		for (index_t i = 1; i < n; i++)
		{
			for (index_t s = 0; s < tile_len; s++)
			{
				(dens_l | noarr::get_at<'i', 'c'>(densities, i, tile + s)) =
					(dens_l | noarr::get_at<'i', 'c'>(densities, i, tile + s))
					+ (diag_l | noarr::get_at<'i', 'c'>(e, i - 1, first_substrate + s))
						  * (dens_l | noarr::get_at<'i', 'c'>(densities, i - 1, tile + s));
			}
		}

		for (index_t s = 0; s < tile_len; s++)
		{
			(dens_l | noarr::get_at<'i', 'c'>(densities, n - 1, tile + s)) =
				(dens_l | noarr::get_at<'i', 'c'>(densities, n - 1, tile + s))
				* (diag_l | noarr::get_at<'i', 'c'>(b, n - 1, first_substrate + s));
		}

		for (index_t i = n - 2; i >= 0; i--)
		{
			for (index_t s = 0; s < tile_len; s++)
			{
				(dens_l | noarr::get_at<'i', 'c'>(densities, i, tile + s)) =
					((dens_l | noarr::get_at<'i', 'c'>(densities, i, tile + s))
					 + c_[first_substrate + s] * (dens_l | noarr::get_at<'i', 'c'>(densities, i + 1, tile + s)))
					* (diag_l | noarr::get_at<'i', 'c'>(b, i, first_substrate + s));
			}
		}
	}
}

template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_slice_y_2d(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
					  const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
					  index_t xs_tile_size)
{
	const index_t substrates_count = dens_l | noarr::get_length<'s'>();

	const auto xs_dens_l = dens_l ^ noarr::merge_blocks<'x', 's', 'c'>() ^ noarr::rename<'y', 'i'>();
	const index_t xs_len = xs_dens_l | noarr::get_length<'c'>();

	// The values of a row are divided evenly among threads in whole cache lines. Dividing tiles would leave most
	// threads without work, because a row usually has only a few of them.
	constexpr index_t line_size = 64 / sizeof(real_t);
	const auto [first_line, last_line] =
		evened_work_distribution<index_t>((xs_len + line_size - 1) / line_size, get_num_threads(), get_thread_num());

	solve_tiles<index_t>(densities, b, c, e, xs_dens_l, diag_l, substrates_count, xs_tile_size, first_line * line_size,
						 std::min(last_line * line_size, xs_len));
}

// The functions below solve whole xs rows, one step of the algorithm at a time. The rows of all steps are passed
// separately, so the compiler knows that they do not overlap. The coefficients cover only a part of a row and repeat.
template <typename index_t, typename func_t>
void for_each_in_row(index_t row_len, index_t coefficients_count, func_t f)
{
	for (index_t block = 0; block < row_len; block += coefficients_count)
	{
		const index_t block_len = std::min(coefficients_count, row_len - block);
		for (index_t c = 0; c < block_len; c++)
			f(block + c, c);
	}
}

template <typename index_t, typename real_t>
HWY_NOINLINE void substitute_row(real_t* HWY_RESTRICT row, const real_t* HWY_RESTRICT previous_row,
								 const real_t* HWY_RESTRICT e, index_t row_len, index_t coefficients_count)
{
	for_each_in_row(row_len, coefficients_count, [=](index_t i, index_t c) { row[i] += e[c] * previous_row[i]; });
}

template <typename index_t, typename real_t>
void propagate_last_row(real_t* HWY_RESTRICT row, const real_t* HWY_RESTRICT b, index_t row_len,
						index_t coefficients_count)
{
	for_each_in_row(row_len, coefficients_count, [=](index_t i, index_t c) { row[i] *= b[c]; });
}

template <typename index_t, typename real_t>
HWY_NOINLINE void propagate_row(real_t* HWY_RESTRICT row, const real_t* HWY_RESTRICT next_row,
								const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c_, index_t row_len,
								index_t coefficients_count)
{
	for_each_in_row(row_len, coefficients_count,
					[=](index_t i, index_t c) { row[i] = (row[i] + c_[c] * next_row[i]) * b[c]; });
}

// The forward substitution of the rows [begin, end) of the dimension i
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void substitute_rows(real_t* densities, const real_t* e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
					 index_t begin, index_t end)
{
	for (index_t i = std::max<index_t>(begin, 1); i < end; i++)
		substitute_row<index_t>(&(dens_l | noarr::get_at<'i', 'c'>(densities, i, 0)),
								&(dens_l | noarr::get_at<'i', 'c'>(densities, i - 1, 0)),
								&(diag_l | noarr::get_at<'i', 'c'>(e, i - 1, 0)), dens_l | noarr::get_length<'c'>(),
								diag_l | noarr::get_length<'c'>());
}

// The backpropagation of the rows [begin, end) of the dimension i
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void propagate_rows(real_t* densities, const real_t* b, const real_t* c, const density_layout_t dens_l,
					const diagonal_layout_t diag_l, index_t begin, index_t end)
{
	const index_t n = dens_l | noarr::get_length<'i'>();
	const index_t row_len = dens_l | noarr::get_length<'c'>();
	const index_t coefficients_count = diag_l | noarr::get_length<'c'>();

	if (end == n)
	{
		end--;
		propagate_last_row(&(dens_l | noarr::get_at<'i', 'c'>(densities, end, 0)),
						   &(diag_l | noarr::get_at<'i', 'c'>(b, end, 0)), row_len, coefficients_count);
	}

	for (index_t i = end - 1; i >= begin; i--)
		propagate_row(&(dens_l | noarr::get_at<'i', 'c'>(densities, i, 0)),
					  &(dens_l | noarr::get_at<'i', 'c'>(densities, i + 1, 0)),
					  &(diag_l | noarr::get_at<'i', 'c'>(b, i, 0)), c, row_len, coefficients_count);
}

// Solves the x and y dimensions of the z planes [begin, end). The forward substitution in y closely follows the
// solution of x, while the rows are still in the cache.
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_x_layout_t,
		  typename diagonal_y_layout_t>
void solve_planes_xy_3d(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT bx, const real_t* HWY_RESTRICT cx,
						const real_t* HWY_RESTRICT ex, const real_t* HWY_RESTRICT by, const real_t* HWY_RESTRICT cy,
						const real_t* HWY_RESTRICT ey, const density_layout_t dens_l,
						const diagonal_x_layout_t diag_x_l, const diagonal_y_layout_t diag_y_l, index_t begin,
						index_t end)
{
	const index_t y_len = dens_l | noarr::get_length<'y'>();
	const auto rows_l = dens_l ^ noarr::merge_blocks<'z', 'y', 'm'>();

	for (index_t z = begin; z < end; z++)
	{
		const auto plane_l =
			dens_l ^ noarr::merge_blocks<'x', 's', 'c'>() ^ noarr::fix<'z'>(z) ^ noarr::rename<'y', 'i'>();

		for (index_t y = 0; y < y_len; y += lanes)
		{
			const index_t y_end = std::min<index_t>(y + lanes, y_len);

			solve_range_x<lanes>(densities, bx, cx, ex, rows_l, diag_x_l, z * y_len + y, z * y_len + y_end);
			substitute_rows(densities, ey, plane_l, diag_y_l, y, y_end);
		}

		propagate_rows<index_t>(densities, by, cy, plane_l, diag_y_l, 0, y_len);
	}
}

// Divides the y dimension among threads, so each thread needs values of all z planes.
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_slice_z_3d(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
					  const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
					  index_t xs_tile_size)
{
	const index_t substrates_count = dens_l | noarr::get_length<'s'>();
	const index_t y_len = dens_l | noarr::get_length<'y'>();

	const auto [begin, end] = evened_work_distribution<index_t>(y_len, get_num_threads(), get_thread_num());
	for (index_t y = begin; y < end; y++)
	{
		const auto xs_dens_l =
			dens_l ^ noarr::merge_blocks<'x', 's', 'c'>() ^ noarr::fix<'y'>(y) ^ noarr::rename<'z', 'i'>();

		solve_tiles<index_t>(densities, b, c, e, xs_dens_l, diag_l, substrates_count, xs_tile_size, 0,
							 xs_dens_l | noarr::get_length<'c'>());
	}
}

// Each thread solves only its z planes [begin, end) and passes the xs rows one by one to the threads with the adjacent
// planes. Most values thus stay in the cache of the thread that solved their x and y dimensions.
template <typename index_t, typename real_t, typename density_layout_t, typename diagonal_layout_t>
void solve_planes_z_3d(real_t* HWY_RESTRICT densities, const real_t* HWY_RESTRICT b, const real_t* HWY_RESTRICT c,
					   const real_t* HWY_RESTRICT e, const density_layout_t dens_l, const diagonal_layout_t diag_l,
					   plane_boundary* boundaries, index_t begin, index_t end)
{
	const index_t y_len = dens_l | noarr::get_length<'y'>();
	const index_t n = dens_l | noarr::get_length<'z'>();

	plane_boundary* const lower = begin == 0 ? nullptr : boundaries + get_thread_num() - 1;
	plane_boundary* const upper = end == n ? nullptr : boundaries + get_thread_num();

	const auto xs_dens_l = [=](index_t y) {
		return dens_l ^ noarr::merge_blocks<'x', 's', 'c'>() ^ noarr::fix<'y'>(y) ^ noarr::rename<'z', 'i'>();
	};

	const auto propagate_y_row = [=](index_t y) {
		propagate_rows(densities, b, c, xs_dens_l(y), diag_l, begin, end);

		if (lower != nullptr)
			lower->propagated_rows.publish(y + 1);
	};

	for (index_t y = 0; y < y_len; y++)
	{
		if (lower != nullptr)
			lower->substituted_rows.wait_for(y + 1, y_len);

		substitute_rows(densities, e, xs_dens_l(y), diag_l, begin, end);

		if (upper != nullptr)
			upper->substituted_rows.publish(y + 1);
		else
			propagate_y_row(y);
	}

	if (upper != nullptr)
		for (index_t y = 0; y < y_len; y++)
		{
			upper->propagated_rows.wait_for(y + 1, y_len);
			propagate_y_row(y);
		}
}
} // namespace

void diffusion_solver::solve()
{
	if (problem.dims == 1)
	{
		for (index_t i = 0; i < problem.iterations; i++)
		{
			solve_slice_x_1d<sindex_t>(this->substrates_.get(), bx_.get(), cx_.get(), ex_.get(),
									   get_substrates_layout<1>(), get_diagonal_layout(problem, problem.nx));
#pragma omp barrier
		}
	}
	else if (problem.dims == 2)
	{
		for (index_t i = 0; i < problem.iterations; i++)
		{
			solve_slice_x_2d<sindex_t>(this->substrates_.get(), bx_.get(), cx_.get(), ex_.get(),
									   get_substrates_layout<2>() ^ noarr::rename<'y', 'm'>(),
									   get_diagonal_layout(problem, problem.nx));
#pragma omp barrier
			solve_slice_y_2d<sindex_t>(
				this->substrates_.get(), by_.get(), cy_.get(), ey_.get(), get_substrates_layout<2>(),
				get_diagonal_layout_c(problem, problem.ny, (index_t)substrate_copies_), (sindex_t)xs_tile_size_);
#pragma omp barrier
		}
	}
	else if (problem.dims == 3)
	{
		const auto dens_l = get_substrates_layout<3>();
		const auto diag_z_l = get_diagonal_layout_c(problem, problem.nz, (index_t)substrate_copies_);

		const auto planes_count = (sindex_t)problem.nz;
		const sindex_t threads_count = get_num_threads();
		const auto [begin, end] = evened_work_distribution<sindex_t>(planes_count, threads_count, get_thread_num());

		for (index_t i = 0; i < problem.iterations; i++)
		{
			solve_planes_xy_3d<sindex_t>(this->substrates_.get(), bx_.get(), cx_.get(), ex_.get(), by_.get(), cy_.get(),
										 ey_.get(), dens_l, get_diagonal_layout(problem, problem.nx),
										 get_diagonal_layout_c(problem, problem.ny, (index_t)substrate_copies_), begin,
										 end);

			if (planes_count / threads_count >= min_planes_per_thread)
			{
				// No barrier is needed here, because threads wait for the rows of the adjacent planes.
				solve_planes_z_3d<sindex_t>(this->substrates_.get(), bz_.get(), cz_.get(), ez_.get(), dens_l, diag_z_l,
											plane_boundaries_.get(), begin, end);
			}
			else
			{
#pragma omp barrier
				solve_slice_z_3d<sindex_t>(this->substrates_.get(), bz_.get(), cz_.get(), ez_.get(), dens_l, diag_z_l,
										   (sindex_t)xs_tile_size_);
			}
#pragma omp barrier
		}
	}
}
