#pragma once

#include <random>
#include <vector>

#include <common/types.h>

namespace physicore {

// A sequence of random numbers given by the seed and the stream number. Must not be shared among threads.
// The alignment keeps the generators of different threads on separate cache lines.
class alignas(64) random_generator
{
	std::mt19937 engine;

public:
	random_generator(unsigned int seed, unsigned int stream);

	real_t uniform(real_t min = 0, real_t max = 1);

	real_t normal(real_t mean = 0, real_t std = 1);
};

// Random numbers of a single solver. Each thread has its own generator, given by the seed and the OpenMP thread number.
class thread_random_generators
{
	std::vector<random_generator> generators;

public:
	explicit thread_random_generators(unsigned int seed = 0);

	// Restarts the sequences of all threads. Creates generators for omp_get_max_threads() threads, so the numbers must
	// not be drawn by more threads later. Must be called outside of a parallel region.
	void set_seed(unsigned int seed);

	// Returns the generator of the calling thread. Throws if there are more threads than when the seed was set.
	random_generator& local();
};

} // namespace physicore
