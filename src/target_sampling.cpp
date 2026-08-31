// Places a de novo peptide near a target before full-chain simulated annealing. A middle-chain fragment explores
// torsion and rigid-body moves under steric-grid and contact-reward terms, then anchors the complete-chain build.
#include "target_sampling.hpp"

#include "config.hpp"
#include "kernel_functions/coordinates.hpp"
#include "kernel_functions/proposal.hpp"
#include "kernel_functions/repulsion.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <tuple>

namespace cc {
namespace {

constexpr std::size_t kMaximumInitialSites = 8192;

// Placement records and quaternion helpers represent rigid peptide motion without altering locally built geometry.
struct RankedSite {
    double score = 0.0;
    Vec3 coordinate;
    bool operator<(const RankedSite& other) const { return score < other.score; }
};

struct FragmentEvaluation {
    double total = 0.0;
    double fragment_rep = 0.0;
    TargetScoreResult target;
    std::vector<Vec3> placed_coordinates;
};

std::array<double, 4> quaternion_multiply(const std::array<double, 4>& a,
                                          const std::array<double, 4>& b)
{
    return {
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    };
}

std::array<double, 4> normalize_quaternion(std::array<double, 4> q)
{
    const double length = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    require(length > 0.0, "Cannot normalize a zero quaternion");
    for (double& value : q) value /= length;
    return q;
}

Vec3 rotate_vector(const std::array<double, 4>& q, const Vec3& point)
{
    const Vec3 axis{q[1], q[2], q[3]};
    return point * (q[0] * q[0] - dot(axis, axis)) +
           axis * (2.0 * dot(axis, point)) + cross(axis, point) * (2.0 * q[0]);
}

Mat3 backbone_frame(const Vec3& n, const Vec3& ca, const Vec3& c)
{
    const Vec3 x = normalized(n - ca);
    const Vec3 z = normalized(cross(x, c - ca));
    const Vec3 y = cross(z, x);
    Mat3 frame;
    mat_at(frame, 0, 0) = x.x; mat_at(frame, 1, 0) = x.y; mat_at(frame, 2, 0) = x.z;
    mat_at(frame, 0, 1) = y.x; mat_at(frame, 1, 1) = y.y; mat_at(frame, 2, 1) = y.z;
    mat_at(frame, 0, 2) = z.x; mat_at(frame, 1, 2) = z.y; mat_at(frame, 2, 2) = z.z;
    return frame;
}

std::array<double, 4> quaternion_from_rotation(const Mat3& rotation)
{
    const double m00 = mat_at(rotation, 0, 0);
    const double m11 = mat_at(rotation, 1, 1);
    const double m22 = mat_at(rotation, 2, 2);
    std::array<double, 4> q{};
    const double trace = m00 + m11 + m22;
    if (trace > 0.0) {
        const double s = 2.0 * std::sqrt(trace + 1.0);
        q = {0.25 * s,
             (mat_at(rotation, 2, 1) - mat_at(rotation, 1, 2)) / s,
             (mat_at(rotation, 0, 2) - mat_at(rotation, 2, 0)) / s,
             (mat_at(rotation, 1, 0) - mat_at(rotation, 0, 1)) / s};
    } else if (m00 > m11 && m00 > m22) {
        const double s = 2.0 * std::sqrt(1.0 + m00 - m11 - m22);
        q = {(mat_at(rotation, 2, 1) - mat_at(rotation, 1, 2)) / s,
             0.25 * s,
             (mat_at(rotation, 0, 1) + mat_at(rotation, 1, 0)) / s,
             (mat_at(rotation, 0, 2) + mat_at(rotation, 2, 0)) / s};
    } else if (m11 > m22) {
        const double s = 2.0 * std::sqrt(1.0 + m11 - m00 - m22);
        q = {(mat_at(rotation, 0, 2) - mat_at(rotation, 2, 0)) / s,
             (mat_at(rotation, 0, 1) + mat_at(rotation, 1, 0)) / s,
             0.25 * s,
             (mat_at(rotation, 1, 2) + mat_at(rotation, 2, 1)) / s};
    } else {
        const double s = 2.0 * std::sqrt(1.0 + m22 - m00 - m11);
        q = {(mat_at(rotation, 1, 0) - mat_at(rotation, 0, 1)) / s,
             (mat_at(rotation, 0, 2) + mat_at(rotation, 2, 0)) / s,
             (mat_at(rotation, 1, 2) + mat_at(rotation, 2, 1)) / s,
             0.25 * s};
    }
    return normalize_quaternion(q);
}

// Random rigid-body moves are uniform in direction; translations sample volume uniformly inside a ball.
Vec3 random_unit_vector(Rng& rng)
{
    const double z = 2.0 * rng.uniform() - 1.0;
    const double azimuth = kTwoPi * rng.uniform();
    const double radial = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {radial * std::cos(azimuth), radial * std::sin(azimuth), z};
}

std::array<double, 4> random_unit_quaternion(Rng& rng)
{
    const double u1 = rng.uniform();
    const double u2 = rng.uniform();
    const double u3 = rng.uniform();
    const double a = std::sqrt(1.0 - u1);
    const double b = std::sqrt(u1);
    return normalize_quaternion({b * std::cos(kTwoPi * u3),
                                 a * std::sin(kTwoPi * u2),
                                 a * std::cos(kTwoPi * u2),
                                 b * std::sin(kTwoPi * u3)});
}

std::array<double, 4> random_rotation_delta(double radius, Rng& rng)
{
    const Vec3 axis = random_unit_vector(rng);
    const double half_angle = 0.5 * (2.0 * rng.uniform() - 1.0) * radius;
    const double sine = std::sin(half_angle);
    return {std::cos(half_angle), axis.x * sine, axis.y * sine, axis.z * sine};
}

Vec3 random_ball_delta(double radius, Rng& rng)
{
    return random_unit_vector(rng) * (radius * std::cbrt(rng.uniform()));
}

// Rank grid cells for the fragment's anchor CA using the same steric and reward model as placement. Initial sites are
// Boltzmann-weighted among the best cells instead of starting uniformly throughout the grid volume.
double one_ca_reward(const TargetSamplingContext& target, const Vec3& coordinate, std::size_t channel)
{
    const double rep = sample_target_repulsion(target.grid, coordinate, channel);
    const double gate = rep <= target.config.reward.gate_center
                            ? 1.0
                            : std::exp(-(rep - target.config.reward.gate_center) /
                                       target.config.reward.gate_width);
    double reward = 0.0;
    for (const Vec3& target_ca : target.grid.metadata->target_ca) {
        const double radial = (norm(target_ca - coordinate) - target.config.reward.radius) /
                              target.config.reward.sigma;
        const double accumulation = std::exp(-0.5 * radial * radial) * gate;
        reward -= 1.0 - std::exp(-accumulation / target.config.reward.saturation_scale);
    }
    return reward;
}

void build_initial_sites(TargetSamplingContext& target)
{
    const TargetGridData& grid = *target.grid.metadata;
    const std::size_t channel = target.probe_channels[static_cast<std::size_t>(target.site_anchor_ca_atom)];
    std::priority_queue<RankedSite> best;
    for (std::uint32_t z = 0; z < grid.nz; ++z) {
        for (std::uint32_t y = 0; y < grid.ny; ++y) {
            for (std::uint32_t x = 0; x < grid.nx; ++x) {
                const Vec3 point{grid.edge_min.x + (static_cast<double>(x) + 0.5) * grid.spacing,
                                 grid.edge_min.y + (static_cast<double>(y) + 0.5) * grid.spacing,
                                 grid.edge_min.z + (static_cast<double>(z) + 0.5) * grid.spacing};
                const double rep = sample_target_repulsion(target.grid, point, channel);
                const double score = target.rep_weight * rep + target.reward_weight * one_ca_reward(target, point, channel);
                if (best.size() < kMaximumInitialSites) best.push({score, point});
                else if (score < best.top().score) {
                    best.pop();
                    best.push({score, point});
                }
            }
        }
    }
    require(!best.empty(), "Target grid has no cells for fragment placement");
    std::vector<RankedSite> ranked;
    ranked.reserve(best.size());
    while (!best.empty()) {
        ranked.push_back(best.top());
        best.pop();
    }
    std::sort(ranked.begin(), ranked.end(), [](const RankedSite& a, const RankedSite& b) {
        return a.score < b.score;
    });
    const double minimum = ranked.front().score;
    double cumulative = 0.0;
    target.initial_sites.reserve(ranked.size());
    for (const RankedSite& site : ranked) {
        cumulative += std::exp(-(site.score - minimum) / target.config.placement.temperature);
        target.initial_sites.push_back({site.coordinate, cumulative});
    }
}

Vec3 sample_initial_site(const TargetSamplingContext& target, Rng& rng)
{
    const double draw = rng.uniform() * target.initial_sites.back().cumulative_weight;
    const auto found = std::lower_bound(target.initial_sites.begin(), target.initial_sites.end(), draw,
                                        [](const TargetSite& site, double value) {
                                            return site.cumulative_weight < value;
                                        });
    Vec3 point = found == target.initial_sites.end() ? target.initial_sites.back().coordinate : found->coordinate;
    const double half = 0.5 * target.grid.metadata->spacing;
    point.x += (2.0 * rng.uniform() - 1.0) * half;
    point.y += (2.0 * rng.uniform() - 1.0) * half;
    point.z += (2.0 * rng.uniform() - 1.0) * half;
    return point;
}

// Combine a sampled anchor site with a random orientation, expressed around the middle-residue root CA.
RigidPose initial_pose(const TargetSamplingContext& target,
                       const std::vector<Vec3>& local_coordinates,
                       Rng& rng)
{
    RigidPose pose;
    pose.rotation = random_unit_quaternion(rng);
    const Vec3 site = sample_initial_site(target, rng);
    const Vec3 local_root = local_coordinates[static_cast<std::size_t>(target.root_ca_atom)];
    const Vec3 local_anchor = local_coordinates[static_cast<std::size_t>(target.site_anchor_ca_atom)];
    pose.root_ca_position = site - rotate_vector(pose.rotation, local_anchor - local_root);
    return pose;
}

// Placement scores only the represented middle fragment: its internal repulsion, target-grid repulsion, and target
// contact reward. Closure and remaining backbone objectives wait until the complete chain is initialized.
FragmentEvaluation evaluate_fragment(const State& state,
                                     const RigidPose& pose,
                                     const Runtime& core,
                                     const TargetSamplingContext& target)
{
    const std::vector<Vec3> local = build_middle_fragment_coordinates(
        state, core, target.fragment_residues.front(), target.fragment_residues.back());
    FragmentEvaluation evaluation;
    evaluation.fragment_rep = fa_rep_subset(local, core, target.fragment_atom_mask);
    evaluation.placed_coordinates = apply_target_pose(local, target.root_ca_atom, pose);
    evaluation.target = score_target_binding_subset(target.grid, target.config, evaluation.placed_coordinates,
                                                    target.probe_channels, target.fragment_atoms,
                                                    target.fragment_eligible_ca_atoms, false,
                                                    target.config.placement.contact_strength_threshold);
    evaluation.total = target.rep_weight * (evaluation.fragment_rep + evaluation.target.target_rep) +
                       target.reward_weight * evaluation.target.target_reward;
    return evaluation;
}

bool metropolis(double current, double proposed, double temperature, Rng& rng)
{
    if (proposed <= current) return true;
    return rng.uniform() <= std::exp((current - proposed) / temperature);
}

Scores placement_trace_scores(const FragmentEvaluation& evaluation)
{
    Scores scores;
    scores.total = evaluation.total;
    scores.rep = evaluation.fragment_rep;
    scores.target_rep = evaluation.target.target_rep;
    scores.target_reward = evaluation.target.target_reward;
    return scores;
}

} // namespace

// Use a contiguous half-chain centered on the builder root so torsion and rigid-body placement remain inexpensive.
std::vector<int> half_chain_fragment_residues(int n_res)
{
    require(n_res >= 2, "Target placement requires at least two residues");
    const int root = n_res / 2;
    const int count = n_res / 2;
    const int first = root - count / 2;
    std::vector<int> residues(static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) residues[static_cast<std::size_t>(i)] = first + i;
    return residues;
}

bool placement_contact_qualified(int contacts_above_threshold,
                                 int target_count,
                                 double required_fraction)
{
    return target_count > 0 &&
           static_cast<double>(contacts_above_threshold) / target_count > required_fraction;
}

// Prepare atom selections, weights, and initial docking sites once for all trajectories. Perturbation modes skip site
// construction because their target-relative pose comes directly from the native complex.
TargetSamplingContext build_target_sampling_context(const TargetGridView& grid,
                                                    const Config& config,
                                                    const Model& model)
{
    require(grid.metadata != nullptr, "Cannot build target sampling context without a grid");
    TargetSamplingContext target;
    target.grid = grid;
    target.config = config.target_binding;
    target.rep_weight = config.weights.rep;
    target.reward_weight = config.weights.target_reward;
    target.contact_fraction = config.target_binding.required_contact_fraction;
    target.contact_threshold = config.target_binding.contact_strength_threshold;
    target.enforce_contact_criteria = config.weights.target_reward != 0.0;
    target.fragment_residues = half_chain_fragment_residues(model.n_res);
    target.root_residue = model.n_res / 2;
    target.root_ca_atom = model.idx[static_cast<std::size_t>(target.root_residue)].CA;
    target.probe_channels = peptide_probe_channels(model, grid.metadata->probes);
    target.eligible_ca_atoms = reward_eligible_ca_atoms(model);
    target.all_atoms.resize(static_cast<std::size_t>(model.n_atoms));
    target.fragment_atom_mask.assign(static_cast<std::size_t>(model.n_atoms), 0);
    for (int atom = 0; atom < model.n_atoms; ++atom) {
        target.all_atoms[static_cast<std::size_t>(atom)] = atom;
        const int residue = model.atoms[static_cast<std::size_t>(atom)].res_index;
        if (residue >= target.fragment_residues.front() && residue <= target.fragment_residues.back()) {
            target.fragment_atoms.push_back(atom);
            target.fragment_atom_mask[static_cast<std::size_t>(atom)] = 1;
        }
    }
    for (int ca : target.eligible_ca_atoms) {
        const int residue = model.atoms[static_cast<std::size_t>(ca)].res_index;
        if (residue >= target.fragment_residues.front() && residue <= target.fragment_residues.back()) {
            target.fragment_eligible_ca_atoms.push_back(ca);
        }
    }
    if (!is_perturbation_mode(config.mode)) {
        require(!target.fragment_eligible_ca_atoms.empty(),
                "Target placement fragment has no reward-eligible CA atoms after bond exclusions");
        target.site_anchor_ca_atom = target.fragment_eligible_ca_atoms.front();
        int best_distance = model.n_res;
        for (int ca : target.fragment_eligible_ca_atoms) {
            const int residue = model.atoms[static_cast<std::size_t>(ca)].res_index;
            const int distance = std::abs(residue - target.root_residue);
            if (distance < best_distance) {
                best_distance = distance;
                target.site_anchor_ca_atom = ca;
            }
        }
        build_initial_sites(target);
    }
    return target;
}

// Apply one rigid pose to locally built coordinates without changing internal geometry.
std::vector<Vec3> apply_target_pose(const std::vector<Vec3>& local_coordinates,
                                    int root_ca_atom,
                                    const RigidPose& pose)
{
    require(root_ca_atom >= 0 && static_cast<std::size_t>(root_ca_atom) < local_coordinates.size(),
            "Target rigid-pose root CA index is out of range");
    const Vec3 pivot = local_coordinates[static_cast<std::size_t>(root_ca_atom)];
    std::vector<Vec3> placed(local_coordinates.size());
    for (std::size_t atom = 0; atom < local_coordinates.size(); ++atom) {
        placed[atom] = pose.root_ca_position + rotate_vector(pose.rotation, local_coordinates[atom] - pivot);
    }
    return placed;
}

// Recover the native rigid pose by aligning the builder's middle N-CA-C frame to chain B in the centered target frame.
RigidPose native_target_pose(const std::vector<Vec3>& local_coordinates,
                             const NativeReference& native_reference,
                             const TargetSamplingContext& target)
{
    require(native_reference.enabled, "Native target pose requires a native reference");
    require(target.grid.metadata != nullptr, "Native target pose requires target-grid metadata");
    const int residue = target.root_residue;
    require(residue >= 0 && static_cast<std::size_t>(4 * residue + 2) < native_reference.atom_indices.size(),
            "Native target pose root residue is out of range");
    const int n_index = native_reference.atom_indices[static_cast<std::size_t>(4 * residue)];
    const int ca_index = native_reference.atom_indices[static_cast<std::size_t>(4 * residue + 1)];
    const int c_index = native_reference.atom_indices[static_cast<std::size_t>(4 * residue + 2)];
    require(ca_index == target.root_ca_atom,
            "Native reference and target model disagree on the middle-residue CA atom");
    require(n_index >= 0 && ca_index >= 0 && c_index >= 0,
            "Native target pose requires middle-residue N, CA, and C atoms");
    require(static_cast<std::size_t>(c_index) < local_coordinates.size(),
            "Native target pose atom index is out of range");
    require(static_cast<std::size_t>(c_index) < native_reference.has_model_coordinate.size() &&
                native_reference.has_model_coordinate[static_cast<std::size_t>(n_index)] &&
                native_reference.has_model_coordinate[static_cast<std::size_t>(ca_index)] &&
                native_reference.has_model_coordinate[static_cast<std::size_t>(c_index)],
            "Native PDB is missing the middle-residue backbone frame");

    const Vec3 center = target.grid.metadata->center_translation;
    const Vec3 native_n = native_reference.model_coordinates[static_cast<std::size_t>(n_index)] - center;
    const Vec3 native_ca = native_reference.model_coordinates[static_cast<std::size_t>(ca_index)] - center;
    const Vec3 native_c = native_reference.model_coordinates[static_cast<std::size_t>(c_index)] - center;
    const Mat3 local_frame = backbone_frame(local_coordinates[static_cast<std::size_t>(n_index)],
                                            local_coordinates[static_cast<std::size_t>(ca_index)],
                                            local_coordinates[static_cast<std::size_t>(c_index)]);
    const Mat3 native_frame = backbone_frame(native_n, native_ca, native_c);
    RigidPose pose;
    pose.rotation = quaternion_from_rotation(mat_mul(native_frame, mat_transpose(local_frame)));
    pose.root_ca_position = native_ca;
    return pose;
}

TargetScoreResult score_target_coordinates(const TargetSamplingContext& target,
                                           const std::vector<Vec3>& target_frame_coordinates,
                                           bool include_contacts)
{
    return score_target_binding_subset(target.grid, target.config, target_frame_coordinates,
                                       target.probe_channels, target.all_atoms,
                                       target.eligible_ca_atoms, include_contacts,
                                       target.contact_threshold);
}

// Mixed placement SA proposes fragment torsions, translations, or rotations according to configured probabilities.
// It returns the best contact-qualified pose, or the best diagnostic fallback if no attempt qualifies.
PlacementResult place_target_fragment(const Config& config,
                                      const Model&,
                                      const Runtime& core,
                                      const TargetSamplingContext& target,
                                      Rng& rng,
                                      const PlacementTraceCallback& trace)
{
    PlacementResult progress;
    PlacementResult fallback;
    const TargetPlacementConfig& placement = target.config.placement;
    for (int attempt = 1; attempt <= placement.max_attempts; ++attempt) {
        progress.attempts = attempt;
        State state = initialize_state(core, rng);
        const std::vector<Vec3> initial_local = build_middle_fragment_coordinates(
            state, core, target.fragment_residues.front(), target.fragment_residues.back());
        RigidPose pose = initial_pose(target, initial_local, rng);
        FragmentEvaluation current = evaluate_fragment(state, pose, core, target);
        if (trace) {
            trace(current.placed_coordinates, placement_trace_scores(current),
                  "HALF_CHAIN_INITIALIZATION", attempt, 0);
        }
        PlacementResult attempt_best;
        auto save = [](PlacementResult& destination,
                       const State& candidate_state,
                       const RigidPose& candidate_pose,
                       const FragmentEvaluation& evaluation,
                       bool valid,
                       int step) {
            destination.has_pose = true;
            destination.valid = valid;
            destination.state = candidate_state;
            destination.pose = candidate_pose;
            destination.score = evaluation.total;
            destination.fragment_rep = evaluation.fragment_rep;
            destination.target_rep = evaluation.target.target_rep;
            destination.target_reward = evaluation.target.target_reward;
            destination.contacts_above_threshold = evaluation.target.contacts_above_threshold;
            destination.contact_count = evaluation.target.contact_count;
            destination.contact_fraction = evaluation.target.contact_count > 0
                ? static_cast<double>(evaluation.target.contacts_above_threshold) /
                      evaluation.target.contact_count
                : 0.0;
            destination.best_step = step;
        };
        auto consider = [&](const State& candidate_state,
                            const RigidPose& candidate_pose,
                            const FragmentEvaluation& evaluation,
                            int accepted_step,
                            bool can_qualify) {
            if (!fallback.has_pose || evaluation.total < fallback.score) {
                save(fallback, candidate_state, candidate_pose, evaluation, false, accepted_step);
            }
            if (!can_qualify) return;
            const bool valid = placement_contact_qualified(
                evaluation.target.contacts_above_threshold,
                evaluation.target.contact_count,
                placement.required_contact_fraction);
            if (valid && (!attempt_best.has_pose || evaluation.total < attempt_best.score)) {
                save(attempt_best, candidate_state, candidate_pose, evaluation, true, accepted_step);
            }
        };
        consider(state, pose, current, 0, false);

        for (int step = 1; step <= placement.steps; ++step) {
            const double fraction = static_cast<double>(step) / placement.steps;
            const double scale = 1.0 / (1.0 + config.schedule.b * fraction);
            const double temperature = placement.temperature / (1.0 + config.schedule.c * fraction);
            State proposed_state = state;
            RigidPose proposed_pose = pose;
            const double move = rng.uniform();
            if (move < placement.move_probabilities.torsion) {
                proposed_state = propose_residue_torsion_move(
                    state, core, target.fragment_residues, config.schedule.phi_psi_k0 * scale,
                    config.schedule.omega_k0 * scale, config.schedule.omega_nsub_k0 * scale, rng);
            } else if (move < placement.move_probabilities.torsion +
                               placement.move_probabilities.translation) {
                proposed_pose.root_ca_position = proposed_pose.root_ca_position +
                                                 random_ball_delta(placement.translation_k0 * scale, rng);
            } else {
                proposed_pose.rotation = normalize_quaternion(quaternion_multiply(
                    random_rotation_delta(placement.rotation_k0 * scale, rng), proposed_pose.rotation));
            }
            FragmentEvaluation proposed = evaluate_fragment(proposed_state, proposed_pose, core, target);
            ++progress.proposal_count;
            if (metropolis(current.total, proposed.total, temperature, rng)) {
                state = std::move(proposed_state);
                pose = proposed_pose;
                current = std::move(proposed);
                ++progress.accept_count;
                consider(state, pose, current, progress.accept_count, true);
                if (trace) {
                    trace(current.placed_coordinates, placement_trace_scores(current),
                          "HALF_CHAIN_ACCEPTED", attempt, progress.accept_count);
                }
            }
        }
        if (attempt_best.valid) {
            attempt_best.attempts = progress.attempts;
            attempt_best.accept_count = progress.accept_count;
            attempt_best.proposal_count = progress.proposal_count;
            return attempt_best;
        }
    }
    fallback.attempts = progress.attempts;
    fallback.accept_count = progress.accept_count;
    fallback.proposal_count = progress.proposal_count;
    return fallback;
}

// Preserve placed middle-fragment torsions and randomly initialize the missing residues before full-chain SA.
State initialize_full_state_from_placement(const PlacementResult& placement,
                                           const Runtime& core,
                                           Rng& rng)
{
    require(placement.has_pose, "Cannot initialize a full chain without a target placement pose");
    State state = initialize_state(core, rng);
    for (const int residue : half_chain_fragment_residues(core.n_res)) {
        const std::size_t r = static_cast<std::size_t>(residue);
        state.phi[r] = placement.state.phi[r];
        state.psi[r] = placement.state.psi[r];
        state.omega[r] = placement.state.omega[r];
        state.omega_target[r] = placement.state.omega_target[r];
        state.omega_bound[r] = placement.state.omega_bound[r];
    }
    if (core.is_thioether) state.thioether_chi = placement.state.thioether_chi;
    return state;
}

} // namespace cc
