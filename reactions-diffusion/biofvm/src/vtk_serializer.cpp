#include "vtk_serializer.h"

#include <cassert>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <utility>

#include "microenvironment.h"
#include "vtk_writer.h"

using namespace physicore;
using namespace physicore::reactions_diffusion::biofvm;

vtk_serializer::vtk_serializer(std::string_view output_dir, microenvironment& m)
	: vtk_serializer_base(output_dir, "vtk_microenvironment", "microenvironment.pvd"),
	  substrates_names(m.substrates_names)
{
	assert(m.substrates_names.size() == m.substrates_count);
}

void vtk_serializer::serialize(const microenvironment& m, real_t current_time)
{
	const auto& grid_shape = m.mesh.grid_shape;

	std::vector<vtk_writer::data_array> arrays;
	for (index_t s = 0; s < substrates_names.size(); ++s)
		arrays.push_back({ .name = substrates_names[s],
						   .components = 1,
						   .value = [&solver = std::as_const(*m.solver), &grid_shape, s](index_t voxel, index_t) {
							   const index_t x = voxel % grid_shape[0];
							   const index_t y = voxel / grid_shape[0] % grid_shape[1];
							   const index_t z = voxel / grid_shape[0] / grid_shape[1];
							   return solver.get_substrate_density(s, x, y, z);
						   } });

	std::ostringstream ss;

	ss << "microenvironment_" << std::setw(6) << std::setfill('0') << iteration << ".vti";

	auto file_name = ss.str();

	vtk_writer::write_image(std::filesystem::path(vtks_dir) / file_name, m.mesh, arrays);

	append_to_pvd(file_name, current_time);

	iteration++;
}
