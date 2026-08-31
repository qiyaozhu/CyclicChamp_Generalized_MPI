// Declares construction of the residue-level molecular model from a resolved configuration. The resulting
// topology supplies atoms, connectivity, residue identities, and steric parameters to the runtime builder.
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
