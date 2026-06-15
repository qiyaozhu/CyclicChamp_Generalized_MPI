// Internal score aggregation declarations.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

Scores score_backbone(const std::vector<Vec3>& coordinates, const State& state, const CoordinateGeometry& geom,
                      const Runtime& core, double ramp);
bool satisfies_criteria(const Scores& scores, const Runtime& core);

} // namespace cc
