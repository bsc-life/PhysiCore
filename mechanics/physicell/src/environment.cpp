#include "environment.h"

#include "config_reader.h"
#include "environment_builder.h"
#include "mechanical_parameters.h"

using namespace physicore::mechanics::physicell;

environment::environment(const cartesian_mesh& mesh, index_t agent_types_count, index_t substrates_count,
						 real_t timestep)
	: mechanics_timestep(timestep), mesh(mesh), agent_types_count(agent_types_count)
{
	auto base_data = std::make_unique<physicore::base_agent_data>(mesh.dims);
	auto data = std::make_unique<mechanical_agent_data>(*base_data, agent_types_count, substrates_count);
	agents = std::make_unique<mechanical_agent_container>(std::move(base_data), std::move(data));
}

void environment::run_single_timestep() { solver->solve(*this, 1); }

void environment::set_random_seed(unsigned int seed) { solver->set_random_seed(seed); }

void environment::compute_velocities() { solver->compute_velocities(*this); }

void environment::compute_spring_attachments() { solver->compute_spring_attachments(*this); }

void environment::add_spring(index_t first, index_t second, bool attacking)
{
	solver->add_spring(*this, first, second, attacking);
}

void environment::remove_spring(index_t first, index_t second) { solver->remove_spring(*this, first, second); }

void environment::add_neighbor(index_t first, index_t second) { solver->add_neighbor(*this, first, second); }

void environment::remove_neighbor(index_t first, index_t second) { solver->remove_neighbor(*this, first, second); }

void environment::remove_agent_from_springs(index_t agent) { solver->remove_agent_from_springs(*this, agent); }

void environment::remove_agent_from_neighbors(index_t agent) { solver->remove_agent_from_neighbors(*this, agent); }

physicore::index_t environment::remove_flagged_cells(const removal_callback& callback)
{
	return solver->remove_flagged_cells(*this, callback);
}

void environment::update_positions() { solver->update_positions(*this); }

void environment::serialize_state(real_t current_time)
{
	if (serializer)
	{
		serializer->serialize(*this, current_time);
	}
}

std::unique_ptr<environment> environment::create_from_config(const std::filesystem::path& config_file)
{
	// Parse the XML configuration file
	mechanics_config config = parse_simulation_parameters(config_file);

	// Create builder
	environment_builder builder;

	// Set metadata from <overall>
	builder.set_time_step(config.overall.dt_mechanics);
	builder.set_simulation_time(config.overall.max_time);

	// Configure mesh from <domain>
	const auto& domain = config.domain;
	const index_t dims = domain.use_2D ? 2 : 3;

	const std::array<sindex_t, 3> bounding_box_mins = { static_cast<sindex_t>(domain.x_min),
														static_cast<sindex_t>(domain.y_min),
														static_cast<sindex_t>(domain.z_min) };

	const std::array<sindex_t, 3> bounding_box_maxs = { static_cast<sindex_t>(domain.x_max),
														static_cast<sindex_t>(domain.y_max),
														static_cast<sindex_t>(domain.z_max) };

	if (domain.dx <= 0 || domain.dy <= 0 || (!domain.use_2D && domain.dz <= 0))
	{
		throw std::runtime_error("Voxel dimensions must be positive");
	}

	const std::array<index_t, 3> voxel_shape = { static_cast<index_t>(domain.dx), static_cast<index_t>(domain.dy),
												 static_cast<index_t>(domain.dz) };

	builder.resize(dims, bounding_box_mins, bounding_box_maxs, voxel_shape);

	// Set options from <options>
	builder.set_mechanics_voxel_size(config.options.mechanics_voxel_size);
	builder.set_virtual_wall_at_domain_edges(config.options.virtual_wall_at_domain_edge);
	builder.set_automated_spring_adhesion(!config.options.disable_automated_spring_adhesions);

	for (auto&& type : config.cell_types)
	{
		builder.add_agent_type(std::move(type));
	}

	// Build and return
	return builder.build();
}

mechanical_agent_interface* environment::create_with_type(index_t agent_type_index)
{
	if (!agents)
	{
		throw std::runtime_error("Agent container is not initialized");
	}
	auto* agent = agents->create();

	if (agent_type_index >= agent_types.size())
	{
		throw std::out_of_range("Invalid agent type index");
	}

	const auto& type = agent_types[agent_type_index];

	std::ranges::fill(agent->velocity(), 0.0);
	std::ranges::fill(agent->previous_velocity(), 0.0);
	agent->radius() = type.radius;

	agent->cell_cell_adhesion_strength() = type.cell_cell_adhesion_strength;
	agent->cell_cell_repulsion_strength() = type.cell_cell_repulsion_strength;
	agent->cell_BM_adhesion_strength() = type.cell_BM_adhesion_strength;
	agent->cell_BM_repulsion_strength() = type.cell_BM_repulsion_strength;

	std::ranges::copy(type.cell_adhesion_affinities, agent->cell_adhesion_affinities().begin());
	agent->relative_maximum_adhesion_distance() = type.relative_maximum_adhesion_distance;
	agent->maximum_number_of_attachments() = type.maximum_number_of_attachments;
	agent->attachment_elastic_constant() = type.attachment_elastic_constant;
	agent->attachment_rate() = type.attachment_rate;
	agent->detachment_rate() = type.detachment_rate;

	agent->is_motile() = type.is_motile;
	agent->persistence_time() = type.persistence_time;
	agent->migration_speed() = type.migration_speed;
	std::ranges::fill(agent->migration_bias_direction(), 0.0);
	agent->migration_bias() = type.migration_bias;
	std::ranges::fill(agent->motility_vector(), 0.0);
	agent->restrict_to_2d() = type.restrict_to_2d;

	agent->chemotaxis_index() = type.simple_chemotaxis_substrate;
	agent->chemotaxis_direction() = (int8_t)type.simple_chemotaxis_direction;
	std::ranges::copy(type.chemotaxis_sensitivities, agent->chemotactic_sensitivities().begin());

	{
		migration_bias_type bias_type = migration_bias_type::NONE;
		if (type.simple_chemotaxis_direction != chemotaxis_direction_kind::NONE)
		{
			bias_type = migration_bias_type::SIMPLE;
		}
		else if (type.advanced_chemotaxis_enabled)
		{
			bias_type = migration_bias_type::ADVANCED;
			if (type.advanced_chemotaxis_normalize_each_gradient)
				bias_type = migration_bias_type::ADVANCED_NORMALIZED;
		}

		agent->migration_bias_functor() = solver->create_migration_bias_functor(*this, bias_type);
	}

	agent->simple_pressure() = 0.0;
	agent->agent_type_index() = agent_type_index;
	agent->is_movable() = 1;

	return agent;
}
