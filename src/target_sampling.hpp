// Declares target-bound de novo placement and peptide-target scoring helpers. Placement mixes middle-fragment
// torsion moves with rigid translation and rotation before full-chain SA continues from the selected pose.
#pragma once

#include "target_grid.hpp"
#include "types.hpp"
#include "utility.hpp"

#include <functional>
#include <vector>

namespace cc {

// Rigid pose and pre-ranked initial sites used only by target-bound de novo placement.
struct RigidPose {
    // Unit quaternion in (w, x, y, z) order and the fixed target-frame
    // position of the middle residue CA.
    std::array<double, 4> rotation{1.0, 0.0, 0.0, 0.0};
    Vec3 root_ca_position;
};

struct TargetSite {
    Vec3 coordinate;
    double cumulative_weight = 0.0;
};

// Immutable target-scoring selections and weights shared by all trajectories.
struct TargetSamplingContext {
    TargetGridView grid;
    TargetBindingConfig config;
    double rep_weight = 0.0;
    double reward_weight = 0.0;
    double contact_fraction = 0.6;
    double contact_threshold = 0.7;
    bool enforce_contact_criteria = true;
    int root_residue = 0;
    std::vector<int> fragment_residues;
    int root_ca_atom = -1;
    int site_anchor_ca_atom = -1;
    std::vector<std::size_t> probe_channels;
    std::vector<int> all_atoms;
    std::vector<int> eligible_ca_atoms;
    std::vector<int> fragment_atoms;
    std::vector<int> fragment_eligible_ca_atoms;
    std::vector<unsigned char> fragment_atom_mask;
    std::vector<TargetSite> initial_sites;
};

// Best qualified placement or diagnostic fallback returned by middle-fragment SA.
struct PlacementResult {
    bool has_pose = false;
    bool valid = false;
    State state;
    RigidPose pose;
    double score = 0.0;
    double fragment_rep = 0.0;
    double target_rep = 0.0;
    double target_reward = 0.0;
    int contacts_above_threshold = 0;
    int contact_count = 0;
    double contact_fraction = 0.0;
    int best_step = 0;
    int attempts = 0;
    int accept_count = 0;
    int proposal_count = 0;
};

using PlacementTraceCallback = std::function<void(const std::vector<Vec3>& coordinates,
                                                   const Scores& scores,
                                                   const std::string& stage,
                                                   int attempt,
                                                   int step)>;

// Context construction, pose transforms, target evaluation, placement, and full-chain handoff.
std::vector<int> half_chain_fragment_residues(int n_res);
bool placement_contact_qualified(int contacts_above_threshold,
                                 int target_count,
                                 double required_fraction);
TargetSamplingContext build_target_sampling_context(const TargetGridView& grid,
                                                    const Config& config,
                                                    const Model& model);
std::vector<Vec3> apply_target_pose(const std::vector<Vec3>& local_coordinates,
                                    int root_ca_atom,
                                    const RigidPose& pose);
RigidPose native_target_pose(const std::vector<Vec3>& local_coordinates,
                             const NativeReference& native_reference,
                             const TargetSamplingContext& target,
                             const Runtime& core);
TargetScoreResult score_target_coordinates(const TargetSamplingContext& target,
                                           const std::vector<Vec3>& target_frame_coordinates,
                                           bool include_contacts = false);
PlacementResult place_target_fragment(const Config& config,
                                      const Model& model,
                                      const Runtime& core,
                                      const TargetSamplingContext& target,
                                      Rng& rng,
                                      const PlacementTraceCallback& trace = {});
State initialize_full_state_from_placement(const PlacementResult& placement,
                                           const Runtime& core,
                                           Rng& rng);

} // namespace cc
