#pragma once

#include <physicell/solver.h>

#include "container_solver.h"
#include "position_solver.h"

namespace physicore::mechanics::physicell::kernels::openmp_solver {

class openmp_solver : public solver, private generic_agent_solver<mechanical_agent>
{
	position_solver mechanics_position_solver;
	container_solver mechanics_container_solver;

	// Has to be called from within a parallel region
	void velocities_step(environment& e);

public:
	void initialize(environment& e) override;
	void solve(environment& e, index_t iterations) override;
	std::vector<index_t> get_agents_in_voxel(std::array<index_t, 3> voxel_position) const override;
	void compute_velocities(environment& e) override;
	void compute_spring_attachments(environment& e) override;
	void add_spring(environment& e, index_t first, index_t second, bool attacking) override;
	void remove_spring(environment& e, index_t first, index_t second) override;
	void add_neighbor(environment& e, index_t first, index_t second) override;
	void remove_neighbor(environment& e, index_t first, index_t second) override;
	void remove_agent_from_springs(environment& e, index_t agent) override;
	void remove_agent_from_neighbors(environment& e, index_t agent) override;
	index_t remove_flagged_cells(environment& e, const removal_callback& callback) override;
	void update_positions(environment& e) override;
	migration_bias_func_ptr create_migration_bias_functor(environment& e, migration_bias_type type) override;
};

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
