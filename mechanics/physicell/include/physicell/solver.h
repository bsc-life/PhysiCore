#pragma once

#include <array>
#include <functional>
#include <memory>
#include <vector>

#include <common/types.h>
#include <physicell/migration_bias_functor.h>
#include <physicell/physicell_export.h>

namespace physicore::mechanics::physicell {

class environment;
class mechanical_agent_interface;

using removal_callback = std::function<void(mechanical_agent_interface*)>;

class PHYSICELL_EXPORT solver
{
public:
	solver() = default;
	solver(const solver&) = delete;
	solver& operator=(const solver&) = delete;
	solver(solver&&) = delete;
	solver& operator=(solver&&) = delete;

	// Call before solving or invoking mechanics stages for the environment.
	// The OpenMP solver must not run on more threads than omp_get_max_threads() returns at the time of this call.
	virtual void initialize(environment& e) = 0;

	virtual void solve(environment& e, index_t iterations) = 0;

	// Returns the indices of agents in the voxel after the partitioning data has been refreshed.
	virtual std::vector<index_t> get_agents_in_voxel(std::array<index_t, 3> voxel_position) const = 0;

	virtual void compute_velocities(environment& e) = 0;
	virtual void compute_spring_attachments(environment& e) = 0;
	virtual index_t remove_flagged_cells(environment& e, const removal_callback& callback) = 0;
	virtual void update_positions(environment& e) = 0;

	virtual void add_spring(environment& e, index_t first, index_t second, bool attacking) = 0;
	virtual void remove_spring(environment& e, index_t first, index_t second) = 0;
	virtual void add_neighbor(environment& e, index_t first, index_t second) = 0;
	virtual void remove_neighbor(environment& e, index_t first, index_t second) = 0;
	virtual void remove_agent_from_springs(environment& e, index_t agent) = 0;
	virtual void remove_agent_from_neighbors(environment& e, index_t agent) = 0;

	virtual migration_bias_func_ptr create_migration_bias_functor(environment& e, migration_bias_type type) = 0;

	virtual ~solver() = default;
};

using solver_ptr = std::unique_ptr<solver>;

} // namespace physicore::mechanics::physicell
