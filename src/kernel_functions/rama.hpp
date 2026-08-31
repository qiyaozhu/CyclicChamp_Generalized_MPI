// Declares Ramachandran allowed-space checks and statistical energies. De novo initialization uses the allowed
// map, while every workflow can use the continuous energy to favor residue-appropriate phi/psi combinations.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

bool rama_allowed(double phi, double psi, const Runtime& core, int r);
double rama_score_state(const State& state, const Runtime& core);
std::vector<double> rama_score_by_residue(const State& state, const Runtime& core);

} // namespace cc
