// Declares the centroid disulfide geometry score. The model rewards compatible C-beta separation, local
// C-alpha/C-beta angles, and two orientational dihedrals without explicitly constructing sulfur atoms.
#pragma once

#include "types.hpp"

#include <array>
#include <vector>

namespace cc {

std::array<double, 2> disulfide_score(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp);

} // namespace cc
