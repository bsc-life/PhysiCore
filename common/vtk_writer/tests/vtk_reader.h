#pragma once

#include <array>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include <common/types.h>

/// Readers of the VTK XML files for the tests of the serializers.
namespace physicore::vtk_reader {

struct data_array
{
	index_t components = 0;
	index_t tuples = 0;
	bool is_real_t = false; // whether the values are stored in the precision of real_t
	std::vector<real_t> values;

	real_t at(index_t tuple, index_t component = 0) const { return values.at(tuple * components + component); }
};

using data_arrays = std::map<std::string, data_array>;

struct image
{
	std::array<index_t, 3> extents {};
	std::array<real_t, 3> origin {};
	std::array<real_t, 3> spacing {};
	std::array<std::array<real_t, 3>, 3> direction {};
	index_t cells_count = 0;
	data_arrays cell_data;
};

struct points
{
	std::vector<std::array<real_t, 3>> positions;
	data_arrays point_data;
};

image read_image(const std::filesystem::path& file);
points read_points(const std::filesystem::path& file);

} // namespace physicore::vtk_reader
