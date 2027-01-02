#include "openmp_solver.h"

#include <algorithm>
#include <cassert>

namespace physicore::mechanics::physicell::kernels::openmp_solver {

namespace {
void validate_pair([[maybe_unused]] const environment& e, [[maybe_unused]] index_t first,
				   [[maybe_unused]] index_t second)
{
	assert((first < e.agents->size() && second < e.agents->size()) && "Agent index out of range");
	assert(first != second && "Agent pair must contain distinct indices");
}
} // namespace

void openmp_solver::initialize(environment& e) { mechanics_position_solver.initialize(e); }

std::vector<index_t> openmp_solver::get_agents_in_voxel(std::array<index_t, 3> voxel_position) const
{
	return mechanics_position_solver.get_agents_in_voxel(voxel_position);
}

void openmp_solver::solve(environment& e, index_t iterations)
{
#pragma omp parallel
	for (index_t i = 0; i < iterations; ++i)
	{
		velocities_step(e);
		mechanics_position_solver.update_spring_attachments(e);
		mechanics_position_solver.update_positions(e);
		mechanics_container_solver.remove_flagged(e, {});
	}
}

void openmp_solver::velocities_step(environment& e)
{
	mechanics_position_solver.update_cell_neighbors(e);
	mechanics_position_solver.update_cell_forces(e);
	mechanics_position_solver.update_motility(e);
	mechanics_position_solver.update_basement_membrane_interactions(e);
}

void openmp_solver::compute_velocities(environment& e)
{
#pragma omp parallel
	velocities_step(e);
}

void openmp_solver::compute_spring_attachments(environment& e)
{
#pragma omp parallel
	mechanics_position_solver.update_spring_attachments(e);
}

void openmp_solver::add_spring(environment& e, index_t first, index_t second, bool attacking)
{
	validate_pair(e, first, second);
	auto& springs = retrieve_agent_data(*e.agents).state_data.springs;
	auto& left = springs[first];
	auto& right = springs[second];
	const bool add_left = std::ranges::find(left, second, &std::pair<index_t, bool>::first) == left.end();
	const bool add_right = std::ranges::find(right, first, &std::pair<index_t, bool>::first) == right.end();
	if (add_left)
		left.reserve(left.size() + 1);
	if (add_right)
		right.reserve(right.size() + 1);
	if (add_left)
		left.emplace_back(second, attacking);
	if (add_right)
		right.emplace_back(first, attacking);
}

void openmp_solver::remove_spring(environment& e, index_t first, index_t second)
{
	validate_pair(e, first, second);
	auto& springs = retrieve_agent_data(*e.agents).state_data.springs;
	std::erase_if(springs[first], [second](const auto& spring) { return spring.first == second; });
	std::erase_if(springs[second], [first](const auto& spring) { return spring.first == first; });
}

void openmp_solver::add_neighbor(environment& e, index_t first, index_t second)
{
	validate_pair(e, first, second);
	auto& neighbors = retrieve_agent_data(*e.agents).state_data.neighbors;
	auto& left = neighbors[first];
	auto& right = neighbors[second];
	const bool add_left = std::ranges::find(left, second) == left.end();
	const bool add_right = std::ranges::find(right, first) == right.end();
	if (add_left)
		left.reserve(left.size() + 1);
	if (add_right)
		right.reserve(right.size() + 1);
	if (add_left)
		left.push_back(second);
	if (add_right)
		right.push_back(first);
}

void openmp_solver::remove_neighbor(environment& e, index_t first, index_t second)
{
	validate_pair(e, first, second);
	auto& neighbors = retrieve_agent_data(*e.agents).state_data.neighbors;
	std::erase(neighbors[first], second);
	std::erase(neighbors[second], first);
}

void openmp_solver::remove_agent_from_springs(environment& e, index_t agent)
{
	mechanics_container_solver.remove_agent_from_springs(e, agent);
}

void openmp_solver::remove_agent_from_neighbors(environment& e, index_t agent)
{
	mechanics_container_solver.remove_agent_from_neighbors(e, agent);
}

index_t openmp_solver::remove_flagged_cells(environment& e, const removal_callback& callback)
{
	// Agents are removed by a single thread. Without a parallel region, the callback runs on the calling one.
	return mechanics_container_solver.remove_flagged(e, callback);
}

void openmp_solver::update_positions(environment& e)
{
#pragma omp parallel
	mechanics_position_solver.update_positions(e);
}

migration_bias_func_ptr openmp_solver::create_migration_bias_functor(environment& e, migration_bias_type type)
{
	return mechanics_position_solver.create_migration_bias_functor(e, type);
}

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
