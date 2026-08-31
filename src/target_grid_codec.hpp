// Declares the portable metadata codec shared by target-grid caches and MPI transport. Keeping one codec
// ensures disk-loaded and rank-broadcast grids reconstruct identical non-voxel metadata.
#pragma once

#include "target_grid.hpp"

#include <span>
#include <vector>

namespace cc {

std::vector<char> encode_target_grid_metadata(const TargetGridData& grid);
TargetGridData decode_target_grid_metadata(std::span<const char> bytes);

} // namespace cc
