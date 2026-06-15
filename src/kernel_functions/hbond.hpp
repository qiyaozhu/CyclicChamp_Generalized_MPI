// Hydrogen-bond score kernel interface.
#pragma once

#include "types.hpp"

#include <array>
#include <vector>

namespace cc {

std::array<double, 3> E_hbond(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp);

} // namespace cc
