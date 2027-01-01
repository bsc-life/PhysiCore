#pragma once

#include <string>
#include <string_view>
#include <vector>

#include <common/generic_agent_solver.h>
#include <common/types.h>

#include "environment.h"
#include "mechanical_agent.h"
#include "serializer.h"
#include "vtk_serializer_base.h"

namespace physicore::mechanics::physicell {

class vtk_agents_serializer : public vtk_serializer_base,
							  public serializer,
							  private generic_agent_solver<mechanical_agent>
{
	std::vector<std::string> substrate_names;
	std::vector<std::string> agent_type_names;

	std::string make_substrate_name(index_t index) const;
	std::string make_cell_type_name(index_t index) const;

public:
	vtk_agents_serializer(std::string_view output_dir, environment& e, std::vector<std::string> substrate_names);

	void serialize(const environment& e, real_t current_time) override;
};

} // namespace physicore::mechanics::physicell
