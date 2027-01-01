#pragma once

#ifdef _OPENMP
	#include <omp.h>
#endif

// OpenMP is optional. Without it, parallel regions run on a single thread.

// Returns the given number of threads if it is available in parallel regions, otherwise 1.
constexpr int threads_or_serial([[maybe_unused]] int threads)
{
#ifdef _OPENMP
	return threads;
#else
	return 1;
#endif
}

inline int get_thread_num()
{
#ifdef _OPENMP
	return omp_get_thread_num();
#else
	return 0;
#endif
}

// Sets the number of threads of parallel regions until the end of the scope.
class scoped_num_threads
{
#ifdef _OPENMP
	int previous = omp_get_max_threads();
#endif

public:
	explicit scoped_num_threads([[maybe_unused]] int threads)
	{
#ifdef _OPENMP
		omp_set_num_threads(threads);
#endif
	}

	~scoped_num_threads()
	{
#ifdef _OPENMP
		omp_set_num_threads(previous);
#endif
	}

	scoped_num_threads(const scoped_num_threads&) = delete;
	scoped_num_threads& operator=(const scoped_num_threads&) = delete;
	scoped_num_threads(scoped_num_threads&&) = delete;
	scoped_num_threads& operator=(scoped_num_threads&&) = delete;
};
