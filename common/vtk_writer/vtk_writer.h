#pragma once

#include <cstddef>
#include <filesystem>
#include <functional>
#include <span>
#include <string>

#include <common/mesh.h>
#include <common/types.h>

/**
 * Internal writers of the VTK XML file formats.
 *
 * The implementation is the only place that includes GridFormat, because its headers are expensive to compile.
 */
namespace physicore::vtk_writer {

/// A named data array with one tuple per point or per cell.
struct data_array
{
	std::string name;
	index_t components = 1; // 1 or 3
	std::function<real_t(index_t tuple, index_t component)> value;
};

/// Writes a mesh with one value per voxel to an ImageData (.vti) file.
void write_image(const std::filesystem::path& file, const cartesian_mesh& mesh, std::span<const data_array> cell_data);

/// Writes points, each of them as a vertex cell, to an UnstructuredGrid (.vtu) file.
/// @param positions dims coordinates per point, the missing ones are written as zeros
void write_points(const std::filesystem::path& file, std::span<const real_t> positions, index_t dims,
				  std::span<const data_array> point_data);

} // namespace physicore::vtk_writer
