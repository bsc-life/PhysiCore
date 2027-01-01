#include "random.h"

#include <atomic>
#include <cstdint>
#include <random>

#ifdef _OPENMP
	#include <omp.h>
#endif

namespace {
std::atomic<unsigned int> current_seed { 0 };
std::atomic<std::uint64_t> seed_version { 1 };

unsigned int thread_index()
{
#ifdef _OPENMP
	return static_cast<unsigned int>(omp_get_thread_num());
#else
	return 0;
#endif
}

// Each thread seeds its generator when it first draws a number after a seed change. The seed therefore applies to
// all threads, including those that did not exist when it was set.
std::mt19937& thread_local_generator()
{
	static thread_local std::mt19937 generator;
	static thread_local std::uint64_t generator_version = 0;

	const std::uint64_t version = seed_version.load(std::memory_order_acquire);
	if (generator_version != version)
	{
		std::seed_seq sequence { current_seed.load(std::memory_order_relaxed), thread_index() };
		generator.seed(sequence);
		generator_version = version;
	}
	return generator;
}
} // namespace

physicore::real_t physicore::random::uniform(const physicore::real_t min, const physicore::real_t max)
{
	std::uniform_real_distribution<physicore::real_t> distribution(min, max);
	return distribution(thread_local_generator());
}

physicore::real_t physicore::random::normal(const physicore::real_t mean, const physicore::real_t std)
{
	std::normal_distribution<physicore::real_t> distribution(mean, std);
	return distribution(thread_local_generator());
}

void physicore::random::set_seed(unsigned int seed)
{
	current_seed.store(seed, std::memory_order_relaxed);
	seed_version.fetch_add(1, std::memory_order_release);
}
