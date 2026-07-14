// State initialization and proposal kernel interface.
#pragma once

#include "types.hpp"
#include "utility.hpp"

namespace cc {

struct OmegaClamp {
    double omega = 0.0;
    double target = 0.0;
    double bound = 0.0;
};

State initialize_state(const Runtime& core, Rng& rng);
State native_state_from_reference(const NativeReference& native_ref, const Runtime& core);
State initialize_perturbed_state(const State& native_state, const Runtime& core, double perturb_deg, Rng& rng);
State propose_state_move(const State& state, const Runtime& core, int step_index, Rng& rng);
OmegaClamp clamp_omega_to_allowed(double omega, bool is_nsub, bool is_pro);

} // namespace cc
