// Stores Cartesian source data used to initialize and evaluate native perturbation. The reference retains
// builder-aligned coordinates, RMSD atom selection, and the transform needed to preserve a bound pose.
#pragma once

#include "math_types.hpp"

#include <filesystem>
#include <vector>

namespace cc {

struct NativeReference {
    bool enabled = false;
    std::filesystem::path path;
    std::vector<int> atom_indices;
    std::vector<Vec3> coordinates;
    std::vector<Vec3> model_coordinates;
    std::vector<unsigned char> has_model_coordinate;
};

} // namespace cc
