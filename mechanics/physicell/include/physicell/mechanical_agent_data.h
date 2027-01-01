#pragma once

#include <utility>

#include <common/base_agent_data.h>
#include <common/types.h>
#include <physicell/migration_bias_functor.h>
#include <physicell/physicell_export.h>

#include "mechanical_agent_interface.h"

namespace physicore::mechanics::physicell {

/**
 * @brief Mechanics-related properties for agents
 * Includes adhesion, repulsion, and attachment mechanics
 */
struct mechanics_properties
{
	// Adhesion forces
	std::vector<real_t> cell_cell_adhesion_strength;
	std::vector<real_t> cell_BM_adhesion_strength;

	// Repulsion forces
	std::vector<real_t> cell_cell_repulsion_strength;
	std::vector<real_t> cell_BM_repulsion_strength;

	// Affinity-based interaction (per agent type)
	std::vector<real_t> cell_adhesion_affinities; // flattened: agents x agent_types_count
	std::vector<real_t> relative_maximum_adhesion_distance;

	// Attachment mechanics
	std::vector<index_t> maximum_number_of_attachments;
	std::vector<real_t> attachment_elastic_constant;
	std::vector<real_t> attachment_rate;
	std::vector<real_t> detachment_rate;
};

/**
 * @brief Motility-related properties for agents
 * Includes migration speed, persistence, and chemotaxis
 */
struct motility_properties
{
	// Migration parameters
	std::vector<std::uint8_t> is_motile;
	std::vector<real_t> persistence_time;
	std::vector<real_t> migration_speed;
	std::vector<real_t> migration_bias_direction; // dims per agent
	std::vector<real_t> migration_bias;
	std::vector<real_t> motility_vector; // dims per agent
	std::vector<std::uint8_t> restrict_to_2d;
	std::vector<migration_bias_func_ptr> migration_bias_functors;

	// Chemotaxis parameters
	std::vector<index_t> chemotaxis_index;
	std::vector<int8_t> chemotaxis_direction;
	std::vector<real_t> chemotactic_sensitivities; // flattened: agents x substrates_count
};

/**
 * @brief State-related properties for agents
 * Includes neighbor tracking, attachments, orientation, and mobility
 */
struct state_properties
{
	// Spatial relationships
	std::vector<std::vector<index_t>> neighbors;				 // neighbor indices for mechanics
	std::vector<std::vector<index_t>> overlapping_non_neighbors; // overlapping agents beyond the adhesion distance
	std::vector<std::vector<std::pair<index_t, bool>>> springs;	 // spring attachments (index, attacking)

	std::vector<real_t> simple_pressure; // scalar mechanics pressure proxy

	// Cell metadata
	std::vector<index_t> agent_type_index; // link to cell definition
	std::vector<std::uint8_t> is_movable;  // mobility toggle per agent

	std::vector<cell_flag_t> flags; // state flag per agent
};

struct PHYSICELL_EXPORT mechanical_agent_data
{
public:
	mechanical_agent_data(const mechanical_agent_data&) = delete;
	mechanical_agent_data(mechanical_agent_data&&) = delete;
	mechanical_agent_data& operator=(const mechanical_agent_data&) = delete;
	mechanical_agent_data& operator=(mechanical_agent_data&&) = delete;
	~mechanical_agent_data() = default;

	physicore::base_agent_data_generic_storage<std::vector>& base_data;

	// Metadata
	index_t agents_count = 0;
	index_t agent_types_count = 1;
	index_t substrates_count = 1;

	// Geometry / kinematics (separate from mechanics/motility/state)
	std::vector<real_t> velocity;		   // current velocity per axis
	std::vector<real_t> previous_velocity; // previous velocity per axis
	std::vector<real_t> radius;			   // cell radius

	// Organized sub-structures
	mechanics_properties mechanics_data;
	motility_properties motility_data;
	state_properties state_data;

	explicit mechanical_agent_data(physicore::base_agent_data_generic_storage<std::vector>& base_data,
								   index_t agent_types_count = 1, index_t substrates_count = 1);

	void add();
	void remove_at(index_t position);

private:
	void resize_storage();
};

using agent_data = mechanical_agent_data;

} // namespace physicore::mechanics::physicell
