// Declares the learned thioether linker-dihedral energy. The model evaluates three coupled geometric dihedrals so
// sampled closures favor arrangements represented in the fitted cyclic-peptide reference distribution.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

double thioether_dihedral_score(const std::vector<Vec3>& coordinates, const Runtime& core);

} // namespace cc
