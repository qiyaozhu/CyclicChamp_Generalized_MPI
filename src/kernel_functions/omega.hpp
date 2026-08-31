// Declares the peptide-bond omega statistical energy. Each omega is evaluated against a residue- and
// phi/psi-dependent distribution, including the coordinate-derived closing omega for amide macrocycles.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

double omega_score_state(const State& state, const Runtime& core, const std::vector<Vec3>& coordinates);

} // namespace cc
