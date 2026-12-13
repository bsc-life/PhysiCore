#pragma once

#include <common/generic_agent_solver.h>
#include <physicell/environment.h>

namespace physicore::mechanics::physicell::kernels::openmp_solver {

class container_solver : private generic_agent_solver<mechanical_agent>
{
public:
	index_t remove_flagged(environment& e, const removal_callback& callback);
};

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
