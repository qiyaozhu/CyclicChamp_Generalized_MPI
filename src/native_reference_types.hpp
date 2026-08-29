// Cartesian source data used only to initialize and evaluate native perturbation.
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
