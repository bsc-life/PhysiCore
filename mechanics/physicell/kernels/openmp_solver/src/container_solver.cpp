#include "container_solver.h"

#include <algorithm>
#include <cassert>

#include <common/macros.h>

#include "physicell/mechanical_agent_interface.h"

namespace physicore::mechanics::physicell::kernels::openmp_solver {

namespace {
void remove_attached(index_t to_remove, std::vector<std::pair<index_t, bool>>* PHYSICORE_RESTRICT attached)
{
	for (auto spring : attached[to_remove])
	{
		auto it = std::ranges::find(attached[spring.first], to_remove, &std::pair<index_t, bool>::first);

		assert(it != attached[spring.first].end());

		*it = attached[spring.first].back();
		attached[spring.first].pop_back();
	}
	attached[to_remove].clear();
}

void rename_attached(index_t old_index, index_t new_index,
					 std::vector<std::pair<index_t, bool>>* PHYSICORE_RESTRICT attached)
{
	for (auto spring : attached[old_index])
	{
		auto it = std::ranges::find(attached[spring.first], old_index, &std::pair<index_t, bool>::first);

		assert(it != attached[spring.first].end());

		it->first = new_index;
	}
}

void remove_single(index_t i, const cell_flag_t* PHYSICORE_RESTRICT flag,
				   std::vector<std::pair<index_t, bool>>* PHYSICORE_RESTRICT springs,
				   mechanical_container_ptr& container, index_t& counter, const removal_callback& callback)
{
	if (flag[i] != cell_flag_t::REMOVE)
		return;

	if (callback)
		callback(container->get_agent_at(i));

	remove_attached(i, springs);
	rename_attached(container->size() - 1, i, springs);

	container->remove_at(i);
	counter++;
}

} // namespace

void container_solver::remove_agent_from_springs(environment& e, index_t agent)
{
	assert(agent < e.agents->size() && "Agent index out of range");
	auto& springs = retrieve_agent_data(*e.agents).state_data.springs;
	remove_attached(agent, springs.data());
}

void container_solver::remove_agent_from_neighbors(environment& e, index_t agent)
{
	assert(agent < e.agents->size() && "Agent index out of range");
	auto& neighbors = retrieve_agent_data(*e.agents).state_data.neighbors;
	for (auto& entries : neighbors)
		std::erase(entries, agent);
	neighbors[agent].clear();
}

index_t container_solver::remove_flagged(environment& e, const removal_callback& callback)
{
	auto& data = retrieve_agent_data(*e.agents);
	index_t removed_count = 0;

#pragma omp single copyprivate(removed_count)
	{
		for (std::size_t i = e.agents->size(); i > 0; i--)
		{
			remove_single(i - 1, data.state_data.flags.data(), data.state_data.springs.data(), e.agents, removed_count,
						  callback);
		}
	}
	return removed_count;
}

} // namespace physicore::mechanics::physicell::kernels::openmp_solver
