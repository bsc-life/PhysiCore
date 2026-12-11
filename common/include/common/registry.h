#pragma once

#include <cassert>
#include <concepts>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>

namespace physicore {
template <class Base>
class factory_registry
{
public:
	using ptr_t = std::unique_ptr<Base>;
	using factory_func_t = std::function<ptr_t()>;
	using map_t = std::unordered_map<std::string, factory_func_t>;

	bool register_factory(std::string name, factory_func_t&& f);
	ptr_t get(const std::string& name);

	template <std::derived_from<Base> Derived>
	bool register_type(std::string name)
	{
		return register_factory(std::move(name), []() -> ptr_t { return std::make_unique<Derived>(); });
	}

private:
	map_t factories_;
};

template <class Base>
bool factory_registry<Base>::register_factory(std::string name, factory_func_t&& f)
{
	auto [it, emplaced] = factories_.try_emplace(std::move(name), std::move(f));
	return emplaced;
}

template <class Base>
factory_registry<Base>::ptr_t factory_registry<Base>::get(const std::string& name)
{
	auto it = factories_.find(name);
	if (it == factories_.end())
	{
		return nullptr;
	}

	return it->second();
}

template <class Derived, class Registry>
struct generic_registry_adder
{
	explicit generic_registry_adder(std::string name)
	{
		Registry::instance().template register_type<Derived>(std::move(name));
	}
};

} // namespace physicore
