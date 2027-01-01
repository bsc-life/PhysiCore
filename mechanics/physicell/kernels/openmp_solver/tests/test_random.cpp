#include <algorithm>
#include <array>
#include <omp.h>
#include <set>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "random.h"

using physicore::real_t;
using physicore::thread_random_generators;

namespace {
constexpr int kThreads = 4;
constexpr int kDraws = 8;

// Numbers drawn by each thread of one parallel region
std::vector<std::array<real_t, kDraws>> draw(thread_random_generators& generators, int threads = kThreads)
{
	std::vector<std::array<real_t, kDraws>> numbers(static_cast<std::size_t>(threads));

#pragma omp parallel num_threads(threads)
	{
		auto& rng = generators.local();
		std::ranges::generate(numbers[static_cast<std::size_t>(omp_get_thread_num())],
							  [&rng] { return rng.uniform(); });
	}

	return numbers;
}

std::size_t distinct_streams(const std::vector<std::array<real_t, kDraws>>& numbers)
{
	return std::set(numbers.begin(), numbers.end()).size();
}

class RandomTest : public ::testing::Test
{
	int max_threads = omp_get_max_threads();

protected:
	void SetUp() override { omp_set_num_threads(kThreads); }
	void TearDown() override { omp_set_num_threads(max_threads); }
};
} // namespace

TEST_F(RandomTest, ThreadsDrawDifferentNumbersWithoutSeed)
{
	thread_random_generators generators;
	EXPECT_EQ(distinct_streams(draw(generators)), kThreads);
}

TEST_F(RandomTest, ThreadsDrawDifferentNumbersWithSeed)
{
	thread_random_generators generators;
	generators.set_seed(42);
	EXPECT_EQ(distinct_streams(draw(generators)), kThreads);
}

TEST_F(RandomTest, SeedDeterminesNumbersOfAllThreads)
{
	thread_random_generators generators;
	generators.set_seed(1);
	const auto first = draw(generators);
	const auto continued = draw(generators);

	generators.set_seed(1);
	const auto repeated = draw(generators);

	generators.set_seed(2);
	const auto other = draw(generators);

	EXPECT_EQ(first, repeated);
	for (std::size_t thread = 0; thread < kThreads; ++thread)
	{
		EXPECT_NE(first[thread], continued[thread]) << "thread " << thread;
		EXPECT_NE(first[thread], other[thread]) << "thread " << thread;
	}
}

// The size of parallel regions may vary
TEST_F(RandomTest, IdleThreadsKeepTheirSequences)
{
	thread_random_generators generators;
	const auto single = draw(generators, 1);
	const auto team = draw(generators);

	thread_random_generators full;
	const auto first = draw(full);
	const auto second = draw(full);

	// The first thread continues its sequence, the other threads start theirs
	EXPECT_EQ(single[0], first[0]);
	EXPECT_EQ(team[0], second[0]);
	for (std::size_t thread = 1; thread < kThreads; ++thread)
		EXPECT_EQ(team[thread], first[thread]) << "thread " << thread;
}

TEST_F(RandomTest, MoreThreadsThanAtSeedingAreRejected)
{
	omp_set_num_threads(1);
	thread_random_generators generators;

	int rejected = 0;
#pragma omp parallel num_threads(kThreads) reduction(+ : rejected)
	{
		try
		{
			generators.local();
		}
		catch (const std::out_of_range&)
		{
			++rejected;
		}
	}
	EXPECT_EQ(rejected, kThreads - 1);
}

TEST_F(RandomTest, InstancesAreIndependent)
{
	thread_random_generators alone;
	alone.set_seed(1);
	const auto first = draw(alone);
	const auto second = draw(alone);

	thread_random_generators generators;
	generators.set_seed(1);
	thread_random_generators other;
	other.set_seed(2);

	EXPECT_EQ(draw(generators), first);
	draw(other);
	other.set_seed(3);
	EXPECT_EQ(draw(generators), second);
}
