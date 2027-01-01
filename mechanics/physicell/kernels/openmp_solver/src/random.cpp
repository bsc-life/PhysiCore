#include "random.h"

#include <stdexcept>

#ifdef _OPENMP
	#include <omp.h>
#endif

namespace {
unsigned int thread_index()
{
#ifdef _OPENMP
	return static_cast<unsigned int>(omp_get_thread_num());
#else
	return 0;
#endif
}

unsigned int max_threads_count()
{
#ifdef _OPENMP
	return static_cast<unsigned int>(omp_get_max_threads());
#else
	return 1;
#endif
}
} // namespace

physicore::random_generator::random_generator(unsigned int seed, unsigned int stream)
{
	std::seed_seq sequence { seed, stream };
	engine.seed(sequence);
}

physicore::real_t physicore::random_generator::uniform(const physicore::real_t min, const physicore::real_t max)
{
	std::uniform_real_distribution<physicore::real_t> distribution(min, max);
	return distribution(engine);
}

physicore::real_t physicore::random_generator::normal(const physicore::real_t mean, const physicore::real_t std)
{
	std::normal_distribution<physicore::real_t> distribution(mean, std);
	return distribution(engine);
}

physicore::thread_random_generators::thread_random_generators(unsigned int seed) { set_seed(seed); }

void physicore::thread_random_generators::set_seed(unsigned int seed)
{
	const unsigned int count = max_threads_count();

	generators.clear();
	generators.reserve(count);
	for (unsigned int stream = 0; stream < count; ++stream)
		generators.emplace_back(seed, stream);
}

physicore::random_generator& physicore::thread_random_generators::local()
{
	const unsigned int index = thread_index();
	if (index >= generators.size())
		throw std::out_of_range("The solver runs on more threads than were available when it was initialized");

	return generators[index];
}
