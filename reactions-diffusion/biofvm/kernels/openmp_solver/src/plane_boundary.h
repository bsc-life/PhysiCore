#pragma once

#include <atomic>
#include <thread>

#include <common/types.h>
#include <hwy/cache_control.h>

namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver {

// Counts rows finished by one thread for another one, which waits for them.
class alignas(128) row_counter
{
	std::atomic<sindex_t> finished_rows_ { 0 };

public:
	void publish(sindex_t rows) { finished_rows_.store(rows, std::memory_order_release); }

	// The counter is cleared after waiting for the last row, so it is ready for the next use. Threads must synchronize
	// between the uses.
	void wait_for(sindex_t rows, sindex_t rows_count)
	{
		constexpr int attempts_before_yield = 1000;

		// The wait is usually shorter than putting the thread to sleep and waking it up.
		for (int attempt = 0; finished_rows_.load(std::memory_order_acquire) < rows; attempt++)
		{
			if (attempt < attempts_before_yield)
				hwy::Pause();
			else
				std::this_thread::yield();
		}

		if (rows == rows_count)
			finished_rows_.store(0, std::memory_order_relaxed);
	}
};

// Synchronizes two threads that solve adjacent planes in the z dimension.
struct plane_boundary
{
	row_counter substituted_rows; // by the thread with the lower planes
	row_counter propagated_rows;  // by the thread with the upper planes
};

} // namespace physicore::reactions_diffusion::biofvm::kernels::openmp_solver
