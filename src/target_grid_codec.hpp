// Portable metadata codec shared by target-grid cache and MPI transport.
#pragma once

#include "target_grid.hpp"

#include <span>
#include <vector>

namespace cc {

std::vector<char> encode_target_grid_metadata(const TargetGridData& grid);
TargetGridData decode_target_grid_metadata(std::span<const char> bytes);

} // namespace cc
