#pragma once

#include <common/generic_agent_solver.h>
#include <physicell/environment.h>

namespace physicore::mechanics::physicell::kernels::openmp_solver {

class container_solver : private generic_agent_solver<mechanical_agent>
{
public:
	index_t remove_flagged(environment& e, const removal_callback& callback);
	void remove_agent_from_springs(environment& e, index_t agent);
	void remove_agent_from_neighbors(environment& e, index_t agent);
};

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
