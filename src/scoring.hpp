// Declares score aggregation, native RMSD evaluation, and final criteria checks. Individual kernels return
// raw diagnostics; this layer combines active terms into the objective used for Metropolis acceptance.
#pragma once

#include "types.hpp"

#include <string>
#include <optional>
#include <vector>

namespace cc {

double candidate_native_rmsd(const std::vector<Vec3>& coordinates,
                             const NativeReference& native_ref);
Scores score_backbone(const std::vector<Vec3>& coordinates, const State& state, const CoordinateGeometry& geom,
                      const Runtime& core, double ramp);
Scores add_target_scores(Scores scores,
                         double target_rep,
                         double target_reward,
                         double rep_weight,
                         double reward_weight);
Scores add_rmsd_score(Scores scores, double rmsd, double rmsd_weight);

struct TargetCriterionState {
    int contacts_above_threshold = 0;
    int target_count = 0;
    double required_contact_fraction = 0.0;
    bool enforce = true;
};

std::vector<std::string> failed_criteria(
    const Scores& scores,
    const Runtime& core,
    std::optional<TargetCriterionState> target = std::nullopt,
    std::optional<double> rmsd_maximum = std::nullopt);
bool satisfies_criteria(
    const Scores& scores,
    const Runtime& core,
    std::optional<TargetCriterionState> target = std::nullopt,
    std::optional<double> rmsd_maximum = std::nullopt);

} // namespace cc
