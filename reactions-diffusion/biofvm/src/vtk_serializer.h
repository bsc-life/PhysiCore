#pragma once

#include <string>
#include <string_view>
#include <vector>

#include <common/types.h>

#include "serializer.h"
#include "vtk_serializer_base.h"

namespace physicore::reactions_diffusion::biofvm {

class vtk_serializer : public vtk_serializer_base, public serializer
{
	std::vector<std::string> substrates_names;

public:
	vtk_serializer(std::string_view output_dir, microenvironment& m);

	void serialize(const microenvironment& m, real_t current_time) override;
};

} // namespace physicore::reactions_diffusion::biofvm
