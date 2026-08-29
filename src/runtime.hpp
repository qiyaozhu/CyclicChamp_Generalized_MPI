// Build flat scoring and proposal data used by trajectory kernels.
#pragma once

#include "types.hpp"

#include <filesystem>

namespace cc {

Runtime build_runtime(const Model& model,
                      const Config& config,
                      const std::filesystem::path& asset_dir);

} // namespace cc
