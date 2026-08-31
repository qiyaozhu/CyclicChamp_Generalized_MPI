// Declares construction of the immutable, flattened runtime consumed by trajectory kernels. Runtime packing
// converts descriptive model data and assets into arrays that are inexpensive to access inside SA loops.
#pragma once

#include "types.hpp"

#include <filesystem>

namespace cc {

Runtime build_runtime(const Model& model,
                      const Config& config,
                      const std::filesystem::path& asset_dir);

} // namespace cc
