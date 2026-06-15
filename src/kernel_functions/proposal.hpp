// State initialization and proposal kernel interface.
#pragma once

#include "types.hpp"
#include "utility.hpp"

namespace cc {

State initialize_state(const Runtime& core, Rng& rng);
State propose_state_move(const State& state, const Runtime& core, int step_index, Rng& rng);

} // namespace cc
