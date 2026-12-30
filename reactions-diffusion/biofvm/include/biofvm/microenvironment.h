#pragma once

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include <biofvm/biofvm_export.h>
#include <common/mesh.h>
#include <common/types.h>
#include <reactions_diffusion/reactions_diffusion_interface.h>

#include "agent_container.h"
#include "bulk_functor.h"
#include "serializer.h"
#include "solver.h"

namespace physicore::reactions_diffusion::biofvm {

class BIOFVM_EXPORT microenvironment : public reactions_diffusion_interface
{
public:
	microenvironment(const cartesian_mesh& mesh, index_t substrates_count, real_t timestep);

	microenvironment(microenvironment&&) = delete;
	microenvironment(const microenvironment&) = delete;
	microenvironment& operator=(const microenvironment&) = delete;
	microenvironment& operator=(microenvironment&&) = delete;
	~microenvironment() override = default;

	static std::unique_ptr<microenvironment> create_from_config(const std::filesystem::path& config_file);

	void run_single_timestep() override;
	void serialize_state(real_t current_time) override;

	// The two parts of run_single_timestep, to be used instead of it when they need to be scheduled separately
	void simulate_diffusion_decay();
	void simulate_secretion_and_uptake();

	void release_internalized_substrates(index_t agent_index);

	real_t get_substrate_density(index_t s, std::span<const real_t> position) const override;

	std::array<real_t, 3> get_substrate_gradient(index_t s, std::span<const real_t> position) const override;

	void print_info(std::ostream& os) const;

	// Dirichlet condition modification methods
	void update_dirichlet_interior_voxel(std::array<index_t, 3> voxel, index_t substrate_idx, real_t value,
										 bool condition);
	void update_dirichlet_boundary_min(char dimension, index_t substrate_idx, real_t value, bool condition);
	void update_dirichlet_boundary_max(char dimension, index_t substrate_idx, real_t value, bool condition);
	void update_dirichlet_conditions();

	std::span<const std::string> get_substrate_names() const override;
	std::span<const std::string> get_substrate_units() const override;

	container_ptr agents;
	solver_ptr solver;
	serializer_ptr serializer;
	serializer_ptr agents_serializer;

	// environment configuration parameters
	std::string name, time_units, space_units;
	real_t diffusion_timestep;
	real_t simulation_time = 0.0;
	cartesian_mesh mesh;

	// diffusion-decay configuration parameters
	index_t substrates_count;
	std::vector<std::string> substrates_names;
	std::vector<std::string> substrates_units;
	std::unique_ptr<real_t[]> initial_conditions;
	std::unique_ptr<real_t[]> diffusion_coefficients;
	std::unique_ptr<real_t[]> decay_rates;

	// dirichlet interior configuration parameters
	index_t dirichlet_interior_voxels_count = 0;
	std::unique_ptr<index_t[]> dirichlet_interior_voxels;
	std::unique_ptr<real_t[]> dirichlet_interior_values;
	std::unique_ptr<bool[]> dirichlet_interior_conditions;

	// dirichlet boundary configuration parameters
	std::array<std::unique_ptr<real_t[]>, 3> dirichlet_min_boundary_values = { nullptr, nullptr, nullptr };
	std::array<std::unique_ptr<real_t[]>, 3> dirichlet_max_boundary_values = { nullptr, nullptr, nullptr };
	std::array<std::unique_ptr<bool[]>, 3> dirichlet_min_boundary_conditions = { nullptr, nullptr, nullptr };
	std::array<std::unique_ptr<bool[]>, 3> dirichlet_max_boundary_conditions = { nullptr, nullptr, nullptr };

	// bulk saturation-uptake configuration parameters
	std::unique_ptr<bulk_functor> bulk_fnc;

	// cell saturation-uptake configuration parameters
	bool compute_internalized_substrates = false;
};

} // namespace physicore::reactions_diffusion::biofvm
