#include "vtk_writer.h"

#include <array>
#include <cassert>
#include <functional>
#include <ranges>
#include <utility>

#include <gridformat/grid/cell_type.hpp>
#include <gridformat/grid/grid.hpp>
#include <gridformat/grid/image_grid.hpp>
#include <gridformat/vtk/vti_writer.hpp>
#include <gridformat/vtk/vtu_writer.hpp>

using namespace physicore;
using physicore::vtk_writer::data_array;

namespace {

struct point_grid
{
	std::span<const real_t> positions;
	index_t dims;

	index_t size() const { return positions.size() / dims; }
};

} // namespace

// The traits tell GridFormat how to access the grid. Both points and cells are represented by their index.
namespace GridFormat::Traits {

template <>
struct Points<point_grid>
{
	static auto get(const point_grid& grid) { return std::views::iota(index_t { 0 }, grid.size()); }
};

template <>
struct Cells<point_grid>
{
	static auto get(const point_grid& grid) { return std::views::iota(index_t { 0 }, grid.size()); }
};

template <>
struct NumberOfPoints<point_grid>
{
	static index_t get(const point_grid& grid) { return grid.size(); }
};

template <>
struct NumberOfCells<point_grid>
{
	static index_t get(const point_grid& grid) { return grid.size(); }
};

template <>
struct PointCoordinates<point_grid, index_t>
{
	static auto get(const point_grid& grid, index_t point)
	{
		std::array<real_t, 3> coordinates = { 0, 0, 0 };
		for (index_t d = 0; d < grid.dims; ++d)
			coordinates[d] = grid.positions[point * grid.dims + d];
		return coordinates;
	}
};

template <>
struct PointId<point_grid, index_t>
{
	static index_t get(const point_grid& /*grid*/, index_t point) { return point; }
};

template <>
struct CellType<point_grid, index_t>
{
	static auto get(const point_grid& /*grid*/, index_t /*cell*/) { return GridFormat::CellType::vertex; }
};

template <>
struct CellPoints<point_grid, index_t>
{
	static auto get(const point_grid& /*grid*/, index_t cell) { return std::array { cell }; }
};

} // namespace GridFormat::Traits

namespace {

GridFormat::VTK::XMLOptions xml_options()
{
	return { .encoder = GridFormat::Encoding::base64,
			 .compressor = GridFormat::none,
			 .data_format = GridFormat::VTK::DataFormat::appended };
}

// GridFormat appends the extension itself.
void write_file(const auto& writer, std::filesystem::path file) { writer.write(file.replace_extension().string()); }

// Calls set_field with a function that maps an entity (a point or a cell) to its value.
void add_field(const data_array& array, auto entity_index, auto set_field)
{
	assert(array.components == 1 || array.components == 3);

	if (array.components == 1)
		set_field(array.name,
				  [&array, entity_index](const auto& entity) { return array.value(entity_index(entity), 0); });
	else
		set_field(array.name, [&array, entity_index](const auto& entity) {
			const index_t i = entity_index(entity);
			return std::array<real_t, 3> { array.value(i, 0), array.value(i, 1), array.value(i, 2) };
		});
}

template <std::size_t dims>
void write_image_impl(const std::filesystem::path& file, const cartesian_mesh& mesh,
					  std::span<const data_array> cell_data)
{
	std::array<real_t, dims> origin {};
	std::array<real_t, dims> size {};
	std::array<std::size_t, dims> cells {};
	for (std::size_t d = 0; d < dims; ++d)
	{
		origin[d] = static_cast<real_t>(mesh.bounding_box_mins[d]);
		size[d] = static_cast<real_t>(mesh.grid_shape[d] * mesh.voxel_shape[d]);
		cells[d] = mesh.grid_shape[d];
	}

	const GridFormat::ImageGrid<dims, real_t> grid { origin, size, cells };
	GridFormat::VTIWriter writer { grid, xml_options() };

	auto voxel_index = [&mesh](const auto& cell) {
		if constexpr (dims == 3)
			return mesh.linearize(cell.location[0], cell.location[1], cell.location[2]);
		else
			return mesh.linearize(cell.location[0], cell.location[1], 0);
	};

	for (const auto& array : cell_data)
		add_field(array, voxel_index,
				  [&writer](const std::string& name, auto field) { writer.set_cell_field(name, std::move(field)); });

	write_file(writer, file);
}

} // namespace

void vtk_writer::write_image(const std::filesystem::path& file, const cartesian_mesh& mesh,
							 std::span<const data_array> cell_data)
{
	if (mesh.dims == 3)
		write_image_impl<3>(file, mesh, cell_data);
	else
		write_image_impl<2>(file, mesh, cell_data);
}

void vtk_writer::write_points(const std::filesystem::path& file, std::span<const real_t> positions, index_t dims,
							  std::span<const data_array> point_data)
{
	const point_grid grid { .positions = positions, .dims = dims };
	GridFormat::VTUWriter writer { grid, xml_options() };

	for (const auto& array : point_data)
		add_field(array, std::identity {},
				  [&writer](const std::string& name, auto field) { writer.set_point_field(name, std::move(field)); });

	write_file(writer, file);
}
