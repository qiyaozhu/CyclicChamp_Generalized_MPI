// Disulfide score kernel interface.
#pragma once

#include "types.hpp"

#include <array>
#include <vector>

namespace cc {

std::array<double, 2> disulfide_score(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp);

} // namespace cc
