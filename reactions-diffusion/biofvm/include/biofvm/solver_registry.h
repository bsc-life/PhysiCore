#pragma once

#include <string>

#include <common/registry.h>

#include "solver.h"

namespace physicore::reactions_diffusion::biofvm {

class solver_registry : public physicore::factory_registry<solver>
{
public:
	static solver_registry& instance();
	ptr_t get(const std::string& name);
};

template <typename T>
concept derived_from_solver = std::derived_from<T, solver>;

template <derived_from_solver SolverT>
using registry_adder = physicore::generic_registry_adder<SolverT, solver_registry>;
} // namespace physicore::reactions_diffusion::biofvm
