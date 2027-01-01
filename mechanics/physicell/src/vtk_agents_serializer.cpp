#include "vtk_agents_serializer.h"

#include <filesystem>
#include <iomanip>
#include <ranges>
#include <sstream>
#include <utility>

#include "vtk_writer.h"

using namespace physicore;
using namespace physicore::mechanics::physicell;

vtk_agents_serializer::vtk_agents_serializer(std::string_view output_dir, environment& e,
											 std::vector<std::string> substrate_names)
	: vtk_serializer_base(output_dir, "vtk_mechanics_agents", "mechanics_agents.pvd"),
	  substrate_names(std::move(substrate_names))
{
	std::ranges::copy(e.agent_types
						  | std::ranges::views::transform([](const mechanical_parameters& type) { return type.name; }),
					  std::back_inserter(agent_type_names));
}

std::string vtk_agents_serializer::make_substrate_name(index_t index) const
{
	if (index < substrate_names.size() && !substrate_names[index].empty())
		return substrate_names[index];

	std::ostringstream ss;
	ss << "substrate_" << index;
	return ss.str();
}

std::string vtk_agents_serializer::make_cell_type_name(index_t index) const
{
	if (index < agent_type_names.size() && !agent_type_names[index].empty())
		return agent_type_names[index];

	std::ostringstream ss;
	ss << "cell_type_" << index;
	return ss.str();
}

void vtk_agents_serializer::serialize(const environment& e, real_t current_time)
{
	const auto& data = retrieve_agent_data(*e.agents);
	const auto& mechanics = data.mechanics_data;
	const auto& motility = data.motility_data;
	const auto& state = data.state_data;
	const index_t dims = data.base_data.dims;

	std::vector<vtk_writer::data_array> arrays;

	auto add_scalar = [&arrays](std::string name, const auto& values, index_t stride = 1, index_t offset = 0) {
		arrays.push_back(
			{ .name = std::move(name), .components = 1, .value = [&values, stride, offset](index_t i, index_t) {
				 return static_cast<real_t>(values[i * stride + offset]);
			 } });
	};
	auto add_vector = [&arrays, dims](std::string name, const std::vector<real_t>& values) {
		arrays.push_back({ .name = std::move(name), .components = 3, .value = [&values, dims](index_t i, index_t d) {
							  return d < dims ? values[i * dims + d] : 0;
						  } });
	};

	add_scalar("radius", data.radius);
	add_scalar("cell_cell_adhesion_strength", mechanics.cell_cell_adhesion_strength);
	add_scalar("cell_BM_adhesion_strength", mechanics.cell_BM_adhesion_strength);
	add_scalar("cell_cell_repulsion_strength", mechanics.cell_cell_repulsion_strength);
	add_scalar("cell_BM_repulsion_strength", mechanics.cell_BM_repulsion_strength);
	add_scalar("relative_maximum_adhesion_distance", mechanics.relative_maximum_adhesion_distance);
	add_scalar("maximum_number_of_attachments", mechanics.maximum_number_of_attachments);
	add_scalar("attachment_elastic_constant", mechanics.attachment_elastic_constant);
	add_scalar("attachment_rate", mechanics.attachment_rate);
	add_scalar("detachment_rate", mechanics.detachment_rate);

	add_scalar("is_motile", motility.is_motile);
	add_scalar("persistence_time", motility.persistence_time);
	add_scalar("migration_speed", motility.migration_speed);
	add_scalar("migration_bias", motility.migration_bias);
	add_scalar("restrict_to_2d", motility.restrict_to_2d);
	add_scalar("chemotaxis_index", motility.chemotaxis_index);
	add_scalar("chemotaxis_direction", motility.chemotaxis_direction);

	add_scalar("simple_pressure", state.simple_pressure);
	add_scalar("cell_definition_index", state.agent_type_index);
	add_scalar("is_movable", state.is_movable);

	add_vector("velocity", data.velocity);
	add_vector("previous_velocity", data.previous_velocity);
	add_vector("migration_bias_direction", motility.migration_bias_direction);
	add_vector("motility_vector", motility.motility_vector);

	for (index_t t = 0; t < data.agent_types_count; ++t)
		add_scalar(make_cell_type_name(t) + "_cell_adhesion_affinity", mechanics.cell_adhesion_affinities,
				   data.agent_types_count, t);

	for (index_t s = 0; s < data.substrates_count; ++s)
		add_scalar(make_substrate_name(s) + "_chemotactic_sensitivity", motility.chemotactic_sensitivities,
				   data.substrates_count, s);

	std::ostringstream ss;
	ss << "mechanics_agents_" << std::setw(6) << std::setfill('0') << iteration << ".vtu";

	auto file_name = ss.str();

	vtk_writer::write_points(std::filesystem::path(vtks_dir) / file_name,
							 { data.base_data.positions.data(), data.agents_count * dims }, dims, arrays);

	append_to_pvd(file_name, current_time);

	iteration++;
}
