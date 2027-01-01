#include "vtk_agents_serializer.h"

#include <filesystem>
#include <iomanip>
#include <sstream>

#include "microenvironment.h"
#include "vtk_writer.h"

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm;

vtk_agents_serializer::vtk_agents_serializer(std::string_view output_dir, const microenvironment& m)
	: vtk_serializer_base(output_dir, "vtk_agents", "agents.pvd"), substrates_names(m.substrates_names)
{}

void vtk_agents_serializer::serialize(const microenvironment& m, real_t current_time)
{
	const auto& data = retrieve_agent_data(*m.agents);
	const index_t dims = data.base_data.dims;
	const index_t substrates_count = substrates_names.size();

	std::vector<vtk_writer::data_array> arrays;

	arrays.push_back(
		{ .name = "volume", .components = 1, .value = [&data](index_t i, index_t) { return data.volumes[i]; } });

	// One array per substrate
	for (index_t s = 0; s < substrates_count; ++s)
	{
		auto add_array = [&](const char* suffix, const std::vector<real_t>& values) {
			arrays.push_back({ .name = substrates_names[s] + suffix,
							   .components = 1,
							   .value = [&values, substrates_count, s](index_t i, index_t) {
								   return values[i * substrates_count + s];
							   } });
		};

		add_array("_secretion_rate", data.secretion_rates);
		add_array("_saturation_density", data.saturation_densities);
		add_array("_uptake_rate", data.uptake_rates);
		add_array("_net_export_rate", data.net_export_rates);
		add_array("_internalized_substrate", data.internalized_substrates);
		add_array("_fraction_released_at_death", data.fraction_released_at_death);
		add_array("_fraction_transferred_when_ingested", data.fraction_transferred_when_ingested);
	}

	std::ostringstream ss;
	ss << "agents_" << std::setw(6) << std::setfill('0') << iteration << ".vtu";

	auto file_name = ss.str();

	vtk_writer::write_points(std::filesystem::path(vtks_dir) / file_name,
							 { data.base_data.positions.data(), data.agents_count * dims }, dims, arrays);

	append_to_pvd(file_name, current_time);

	iteration++;
}
