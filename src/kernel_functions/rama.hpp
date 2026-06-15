// Rama score kernel interface.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

bool rama_allowed(double phi, double psi, const Runtime& core, int r);
double rama_score_state(const State& state, const Runtime& core);
std::vector<double> rama_score_by_residue(const State& state, const Runtime& core);

} // namespace cc
