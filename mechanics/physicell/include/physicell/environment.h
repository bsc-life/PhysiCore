#pragma once

#include <filesystem>

#include <common/mesh.h>
#include <common/timestep_executor.h>
#include <common/types.h>
#include <physicell/physicell_export.h>
#include <reactions_diffusion/reactions_diffusion_interface.h>

#include "mechanical_agent_container.h"
#include "mechanical_parameters.h"
#include "serializer.h"
#include "solver.h"

namespace physicore::mechanics::physicell {

class PHYSICELL_EXPORT environment : public timestep_executor
{
public:
	environment(const cartesian_mesh& mesh, index_t agent_types_count, index_t substrates_count, real_t timestep);

	void run_single_timestep() override;

	void serialize_state(real_t current_time) override;

	static std::unique_ptr<environment> create_from_config(const std::filesystem::path& config_file);

	mechanical_agent_interface* create_with_type(index_t agent_type_index);

	// Set the seed of the random numbers used by motility and spring attachments. The default seed is 0.
	// Must not be called while a stage runs. The OpenMP solver shares the random numbers among all environments. It
	// repeats a simulation exactly only on a single thread, because the order of neighbors depends on thread timing.
	void set_random_seed(unsigned int seed);

	// Stages may be interleaved with application-specific cell interactions.
	void compute_velocities();
	void compute_spring_attachments();
	// Returns the number removed. The callback observes each agent before removal and must not throw or modify the
	// container.
	index_t remove_flagged_cells(const removal_callback& callback = {});
	void update_positions();

	// Pair operations require distinct, current agent indices and external synchronization.
	// The OpenMP solver checks the indices with assertions, which are disabled in release builds.
	// Neighbor changes last until the next compute_velocities(); spring changes persist until removed or detached.
	// attacking applies to new entries on both agents; existing entries are not changed.
	void add_spring(index_t first, index_t second, bool attacking = false);
	void remove_spring(index_t first, index_t second);
	void add_neighbor(index_t first, index_t second);
	void remove_neighbor(index_t first, index_t second);
	// Remove all relations involving a current agent index; requires external synchronization.
	// The OpenMP solver asserts that the index is valid.
	void remove_agent_from_springs(index_t agent);
	void remove_agent_from_neighbors(index_t agent);

	mechanical_container_ptr agents;
	solver_ptr solver;
	serializer_ptr serializer;

	reactions_diffusion::reactions_diffusion_interface_ptr diffusion;

	real_t mechanics_timestep;
	real_t simulation_time = 0.0;
	cartesian_mesh mesh;

	// Size of the voxels in which agents are searched for neighbors. The solver uses it when it is initialized.
	// Agents that are farther apart than this size are not guaranteed to be found.
	index_t mechanics_voxel_size = 30;

	index_t agent_types_count;
	std::vector<mechanical_parameters> agent_types;

	bool automated_spring_adhesion = true;
	bool virtual_wall_at_domain_edges = true;
};

} // namespace physicore::mechanics::physicell
