#include <algorithm>
#include <array>
#include <omp.h>
#include <set>
#include <vector>

#include <gtest/gtest.h>

#include "random.h"

using physicore::real_t;

namespace {
constexpr int kThreads = 4;
constexpr int kDraws = 8;

// Numbers drawn by each thread of one parallel region
std::vector<std::array<real_t, kDraws>> draw(int threads = kThreads)
{
	std::vector<std::array<real_t, kDraws>> numbers(static_cast<std::size_t>(threads));

#pragma omp parallel num_threads(threads)
	std::ranges::generate(numbers[static_cast<std::size_t>(omp_get_thread_num())],
						  [] { return physicore::random::uniform(); });

	return numbers;
}

std::size_t distinct_streams(const std::vector<std::array<real_t, kDraws>>& numbers)
{
	return std::set(numbers.begin(), numbers.end()).size();
}
} // namespace

TEST(RandomTest, ThreadsDrawDifferentNumbersWithoutSeed) { EXPECT_EQ(distinct_streams(draw()), kThreads); }

TEST(RandomTest, ThreadsDrawDifferentNumbersWithSeed)
{
	physicore::random::set_seed(42);
	EXPECT_EQ(distinct_streams(draw()), kThreads);
}

TEST(RandomTest, SeedDeterminesNumbersOfAllThreads)
{
	physicore::random::set_seed(1);
	const auto first = draw();
	const auto continued = draw();

	physicore::random::set_seed(1);
	const auto repeated = draw();

	physicore::random::set_seed(2);
	const auto other = draw();

	EXPECT_EQ(first, repeated);
	for (std::size_t thread = 0; thread < kThreads; ++thread)
	{
		EXPECT_NE(first[thread], continued[thread]) << "thread " << thread;
		EXPECT_NE(first[thread], other[thread]) << "thread " << thread;
	}
}

// The number of threads may be set only after the seed
TEST(RandomTest, SeedAppliesToThreadsAddedLater)
{
	const int max_threads = omp_get_max_threads();

	omp_set_num_threads(1);
	physicore::random::set_seed(3);
	const auto first = draw();

	physicore::random::set_seed(3);
	const auto repeated = draw();
	omp_set_num_threads(max_threads);

	EXPECT_EQ(distinct_streams(first), kThreads);
	EXPECT_EQ(first, repeated);
}
