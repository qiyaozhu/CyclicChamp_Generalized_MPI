// Declares the backbone hydrogen-bond energy and its structural diagnostics. The model evaluates smooth
// distance and orientation terms, then reports favorable bond count and acceptor oversaturation with the energy.
#pragma once

#include "types.hpp"

#include <array>
#include <vector>

namespace cc {

std::array<double, 3> E_hbond(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp);

} // namespace cc
