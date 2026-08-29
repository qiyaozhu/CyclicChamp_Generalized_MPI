// Internal model construction declarations.
#pragma once

#include "types.hpp"

#include <array>
#include <filesystem>
#include <map>

namespace cc {

using AtomProperties = std::map<std::string, std::array<double, 2>>;

AtomProperties load_atom_properties(const std::filesystem::path& asset_dir);
Model build_model(const Config& config, const std::filesystem::path& asset_dir);

} // namespace cc
