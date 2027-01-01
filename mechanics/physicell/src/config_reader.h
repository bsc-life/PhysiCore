#pragma once

#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include "mechanical_parameters.h"

namespace physicore::mechanics::physicell {

struct domain_config
{
	real_t x_min;
	real_t x_max;
	real_t y_min;
	real_t y_max;
	real_t z_min;
	real_t z_max;
	real_t dx;
	real_t dy;
	real_t dz;
	bool use_2D;
};

struct overall_config
{
	real_t max_time {};
	std::string time_units;
	std::string space_units;
	real_t dt_mechanics {};
};

// The defaults are used if the whole <options> tag is missing
struct options_config
{
	bool virtual_wall_at_domain_edge = true;
	bool disable_automated_spring_adhesions = false;
	index_t mechanics_voxel_size = 30; // Optional in the XML
};

struct initial_conditions_config
{
	std::optional<std::filesystem::path> cell_positions_file;
};

struct mechanics_config
{
	domain_config domain;
	overall_config overall;
	options_config options;
	initial_conditions_config initial_conditions;
	std::vector<mechanical_parameters> cell_types; // One entry per cell type, indexed by ID
};

/**
 * @brief Parse mechanics-related settings from a PhysiCell_settings.xml file.
 *
 * Reads the mechanics / motility sections for each <cell_definition> and creates
 * mechanical_parameters entries indexed by the ID declared in the XML.
 *
 * @param config_file Path to PhysiCell_settings.xml
 * @return mechanics_config containing cell type parameters and substrate names
 * @throws std::runtime_error if the file is missing, malformed, or references unknown cell types / substrates
 */
mechanics_config parse_simulation_parameters(const std::filesystem::path& config_file);

} // namespace physicore::mechanics::physicell
