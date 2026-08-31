// Declares the internal-coordinate builders that convert a torsion state into Cartesian atoms. The full-chain
// builder also reports closure geometry, while fragment builders support target-bound de novo placement.
#pragma once

#include "types.hpp"

#include <utility>
#include <vector>

namespace cc {

std::pair<std::vector<Vec3>, CoordinateGeometry> build_general_coordinates(const State& state, const Runtime& core);
std::vector<Vec3> build_middle_fragment_coordinates(const State& state,
                                                    const Runtime& core,
                                                    int first_residue,
                                                    int last_residue);
double amide_closing_omega_from_coordinates(const std::vector<Vec3>& coordinates, const Runtime& core);

} // namespace cc
