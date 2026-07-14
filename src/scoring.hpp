// Internal score aggregation declarations.
#pragma once

#include "types.hpp"

#include <vector>

namespace cc {

Scores score_backbone(const std::vector<Vec3>& coordinates, const State& state, const CoordinateGeometry& geom,
                      const Runtime& core, double ramp);
Scores score_perturbation_backbone(const std::vector<Vec3>& coordinates,
                                   const State& state,
                                   const CoordinateGeometry& geom,
                                   const Runtime& core,
                                   double ramp,
                                   double rmsd,
                                   double rmsd_weight);
bool satisfies_criteria(const Scores& scores, const Runtime& core);
bool satisfies_perturbation_criteria(const Scores& scores, const Runtime& core, double rmsd_threshold);

} // namespace cc
