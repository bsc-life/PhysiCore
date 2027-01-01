#include "vtk_reader.h"

#include <span>

#include <gridformat/vtk/vti_reader.hpp>
#include <gridformat/vtk/vtu_reader.hpp>

using namespace physicore;

namespace {

vtk_reader::data_array read_array(const GridFormat::Field& field)
{
	const auto layout = field.layout();

	vtk_reader::data_array array;
	array.tuples = layout.extent(0);
	array.components = layout.dimension() > 1 ? layout.extent(1) : 1;
	array.is_real_t = field.precision().is<real_t>();
	field.visit_field_values([&array](auto values) { array.values.assign(values.begin(), values.end()); });
	return array;
}

vtk_reader::data_arrays read_arrays(auto&& fields)
{
	vtk_reader::data_arrays arrays;
	for (const auto& [name, field] : fields)
		arrays.emplace(name, read_array(*field));
	return arrays;
}

} // namespace

vtk_reader::image vtk_reader::read_image(const std::filesystem::path& file)
{
	GridFormat::VTIReader reader;
	reader.open(file.string());

	image result;
	for (unsigned int d = 0; d < 3; ++d)
	{
		result.extents[d] = reader.extents()[d];
		result.origin[d] = reader.origin()[d];
		result.spacing[d] = reader.spacing()[d];
		result.direction[d] = reader.basis_vector(d);
	}
	result.cells_count = reader.number_of_cells();
	result.cell_data = read_arrays(cell_fields(reader));
	return result;
}

vtk_reader::points vtk_reader::read_points(const std::filesystem::path& file)
{
	GridFormat::VTUReader reader;
	reader.open(file.string());

	points result;
	result.positions.resize(reader.number_of_points());
	if (!result.positions.empty())
	{
		const auto coordinates = read_array(*reader.points());
		for (index_t i = 0; i < result.positions.size(); ++i)
			result.positions[i] = { coordinates.at(i, 0), coordinates.at(i, 1), coordinates.at(i, 2) };
	}
	result.point_data = read_arrays(point_fields(reader));
	return result;
}
