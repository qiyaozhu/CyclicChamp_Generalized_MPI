// Repulsive score kernel interface.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

double fa_rep(const std::vector<Vec3>& coordinates, const Runtime& core);

} // namespace cc
