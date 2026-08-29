// Repulsive score kernel interface.
#pragma once

#include "types.hpp"

#include <span>
#include <vector>

namespace cc {

double fa_rep(const std::vector<Vec3>& coordinates, const Runtime& core);
double fa_rep_subset(const std::vector<Vec3>& coordinates,
                     const Runtime& core,
                     std::span<const unsigned char> atom_mask);

} // namespace cc
