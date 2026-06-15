// Omega score kernel interface.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

double omega_score_state(const State& state, const Runtime& core, const std::vector<Vec3>& coordinates);

} // namespace cc
