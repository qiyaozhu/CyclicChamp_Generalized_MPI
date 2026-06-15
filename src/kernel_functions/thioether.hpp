// Thioether score kernel interface.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

double thioether_dihedral_score(const std::vector<Vec3>& coordinates, const Runtime& core);

} // namespace cc
