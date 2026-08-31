// Executes one full-chain simulated-annealing trajectory for any supported workflow mode. Each proposal rebuilds
// the peptide, evaluates active backbone, target, and RMSD terms, and uses their weighted total for acceptance.
#include "sampler.hpp"

#include "config.hpp"
#include "io.hpp"
#include "kernel_functions/coordinates.hpp"
#include "kernel_functions/proposal.hpp"
#include "scoring.hpp"
#include "target_sampling.hpp"
#include "utility.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>

namespace cc {
namespace fs = std::filesystem;
namespace {
constexpr std::uint64_t kNativePerturbationSeedStream = 1;

// Internal records and output helpers keep candidate selection, trajectory traces, and failure reporting independent
// of whether initialization came from de novo placement or a native structure.
struct EvaluatedState {
    std::vector<Vec3> coordinates;
    Scores scores;
    std::optional<TargetScoreResult> target;
};

void save_candidate(Candidate& destination,
                    const Scores& scores,
                    const std::vector<Vec3>& coordinates,
                    int step)
{
    destination.has_candidate = true;
    destination.step = step;
    destination.scores = scores;
    destination.coordinates = coordinates;
}

std::string join_failures(const std::vector<std::string>& failures)
{
    std::ostringstream out;
    for (std::size_t i = 0; i < failures.size(); ++i) {
        if (i != 0) out << ';';
        out << failures[i];
    }
    return out.str();
}

void copy_placement_metadata(TrajectoryResult& result, const PlacementResult& placement)
{
    result.placement_attempts = placement.attempts;
    result.placement_accept_count = placement.accept_count;
    result.placement_best_step = placement.best_step;
    result.placement_contact_fraction = placement.contact_fraction;
}

Scores placement_output_scores(const PlacementResult& placement)
{
    const double unavailable = std::numeric_limits<double>::quiet_NaN();
    Scores scores;
    scores.total = placement.score;
    scores.cyc = unavailable;
    scores.rep = placement.fragment_rep;
    scores.hbond_count = unavailable;
    scores.hbond = unavailable;
    scores.oversat = unavailable;
    scores.rama = unavailable;
    scores.omega = unavailable;
    scores.thioether = unavailable;
    scores.disulfide_ramp = unavailable;
    scores.disulfide = unavailable;
    scores.target_rep = placement.target_rep;
    scores.target_reward = placement.target_reward;
    scores.rmsd = unavailable;
    return scores;
}

std::unique_ptr<AcceptedTrajectoryWriter> make_trajectory_writer(
    const Config& config,
    const Model& model,
    const TargetSamplingContext* target,
    const char* filename_prefix,
    int trajectory_id)
{
    if (!config.write_trajectory) return {};
    char name[80];
    std::snprintf(name, sizeof(name), "%s%06d_trajectory.pdb", filename_prefix, trajectory_id);
    return std::make_unique<AcceptedTrajectoryWriter>(
        fs::path(config.outdir) / name, model, target ? target->grid.metadata : nullptr);
}

TrajectoryResult finalize_best_structure(
    int trajectory_id,
    const char* filename_prefix,
    const Config& config,
    const Model& model,
    const Candidate& best,
    bool passes_criteria,
    const std::vector<std::string>& failures,
    int accept_count,
    double sa_seconds,
    const TargetSamplingContext* target = nullptr,
    const PlacementResult* placement = nullptr)
{
    TrajectoryResult result;
    result.mode = config.mode;
    result.trajectory_id = trajectory_id;
    result.has_candidate = passes_criteria;
    result.accept_count = accept_count;
    if (placement) copy_placement_metadata(result, *placement);
    result.failed_criteria = join_failures(failures);
    result.sa_seconds = sa_seconds;
    if (!best.has_candidate) return result;

    result.best_step = best.step;
    result.scores = best.scores;
    if (target) {
        const TargetScoreResult target_scores = score_target_coordinates(*target, best.coordinates, false);
        result.target_contact_fraction = target_scores.contact_count > 0
            ? static_cast<double>(target_scores.contacts_above_threshold) /
                  target_scores.contact_count
            : 0.0;
    }
    if (config.write_pdb && passes_criteria) {
        char name[64];
        std::snprintf(name, sizeof(name), "%s%06d_best.pdb", filename_prefix, trajectory_id);
        const fs::path path = fs::path(config.outdir) / name;
        const auto p0 = std::chrono::steady_clock::now();
        if (target) write_complex_pdb(best.coordinates, model, *target->grid.metadata, path);
        else write_pdb(best.coordinates, model, path);
        const auto p1 = std::chrono::steady_clock::now();
        result.pdb_seconds = std::chrono::duration<double>(p1 - p0).count();
    }
    return result;
}

TrajectoryResult finalize_failed_initialization(
    int trajectory_id,
    const Config& config,
    const PlacementResult& placement,
    double sa_seconds)
{
    TrajectoryResult result;
    result.mode = config.mode;
    result.trajectory_id = trajectory_id;
    result.has_candidate = false;
    result.best_stage = "initialization";
    result.failed_criteria = "placement_target_contact_fraction";
    result.scores = placement_output_scores(placement);
    result.sa_seconds = sa_seconds;
    copy_placement_metadata(result, placement);
    return result;
}

// Optional criteria adapters make inactive target and RMSD checks disappear from the common criteria evaluator.
std::optional<double> rmsd_maximum(const Config& config)
{
    if (!config.perturbation.rmsd) return std::nullopt;
    return config.perturbation.rmsd->maximum;
}

std::optional<TargetCriterionState> target_criterion(
    const TargetSamplingContext* target,
    const std::optional<TargetScoreResult>& score)
{
    if (!target || !score) return std::nullopt;
    return TargetCriterionState{score->contacts_above_threshold,
                                score->contact_count,
                                target->contact_fraction,
                                target->enforce_contact_criteria};
}

// Every state follows the same evaluation path: internal-coordinate build, backbone scoring, optional rigid pose and
// target terms, then optional native RMSD. The returned coordinates are always in the scoring/output frame.
EvaluatedState evaluate_state(
    const State& state,
    const Config& config,
    const Runtime& core,
    double ramp,
    const TargetSamplingContext* target,
    const RigidPose* pose,
    const NativeReference* native_ref)
{
    auto [local_coordinates, geometry] = build_general_coordinates(state, core);
    EvaluatedState evaluation;
    evaluation.coordinates = local_coordinates;
    evaluation.scores = score_backbone(local_coordinates, state, geometry, core, ramp);
    if (target) {
        require(pose != nullptr, "Target full-chain scoring requires a rigid pose");
        evaluation.coordinates = apply_target_pose(local_coordinates, target->root_ca_atom, *pose);
        evaluation.target = score_target_coordinates(*target, evaluation.coordinates, false);
        evaluation.scores = add_target_scores(
            evaluation.scores, evaluation.target->target_rep, evaluation.target->target_reward,
            target->rep_weight, target->reward_weight);
    }
    if (native_ref && config.perturbation.rmsd) {
        evaluation.scores = add_rmsd_score(
            evaluation.scores,
            candidate_native_rmsd(evaluation.coordinates, *native_ref),
            config.perturbation.rmsd->weight);
    }
    return evaluation;
}

// Standard Metropolis acceptance always accepts downhill moves and thermally samples uphill moves.
bool metropolis_accept(double current_total, double proposed_total, double temperature, Rng& rng)
{
    if (proposed_total <= current_total) return true;
    return rng.uniform() <= std::exp((current_total - proposed_total) / temperature);
}

// The shared full-chain engine tracks the best passing candidate separately from the best objective observed. This
// preserves a useful diagnostic structure when no sampled state satisfies every final criterion.
TrajectoryResult run_full_chain_sa(
    int trajectory_id,
    const Config& config,
    const Model& model,
    const Runtime& core,
    State state,
    Rng& rng,
    const TargetSamplingContext* target,
    const RigidPose* pose,
    const NativeReference* native_ref,
    const PlacementResult* placement,
    AcceptedTrajectoryWriter* trajectory,
    const char* filename_prefix,
    const char* initialization_stage,
    const char* accepted_stage,
    const std::chrono::steady_clock::time_point& start)
{
    const RunSpecification spec = derive_run_spec(config);
    const bool perturbation = spec.perturbation;
    require(perturbation == (native_ref != nullptr),
            "Run specification and native evaluator disagree");
    EvaluatedState current = evaluate_state(
        state, config, core, config.ramp0, target, pose, native_ref);
    double current_total = current.scores.total;
    Candidate best_observed;
    Candidate best_passing;
    int accept_count = 0;
    if (trajectory) trajectory->write_frame(
        current.coordinates, current.scores, initialization_stage, 0);

    auto consider = [&](int accepted_step) {
        if (!best_observed.has_candidate || current.scores.total < best_observed.scores.total) {
            save_candidate(best_observed, current.scores, current.coordinates, accepted_step);
        }
        if (satisfies_criteria(current.scores, core,
                               target_criterion(target, current.target),
                               perturbation ? rmsd_maximum(config) : std::nullopt) &&
            (!best_passing.has_candidate || current.scores.total < best_passing.scores.total)) {
            save_candidate(best_passing, current.scores, current.coordinates, accepted_step);
        }
    };
    consider(0);

    for (int step = 0; step < config.steps; ++step) {
        State proposed_state = perturbation
            ? propose_state_move(state, core, step, rng, RamaProposalPolicy::ScoreOnly,
                                 OmegaProposalPolicy::Unconstrained)
            : propose_state_move(state, core, step, rng);
        EvaluatedState proposed = evaluate_state(
            proposed_state, config, core,
            core.schedule.ramp[static_cast<std::size_t>(step)],
            target, pose, native_ref);
        if (!metropolis_accept(current_total, proposed.scores.total,
                               core.schedule.temp[static_cast<std::size_t>(step)], rng)) {
            continue;
        }
        state = std::move(proposed_state);
        current = std::move(proposed);
        current_total = current.scores.total;
        ++accept_count;
        if (trajectory) trajectory->write_frame(
            current.coordinates, current.scores, accepted_stage, accept_count);
        consider(accept_count);
    }

    if (trajectory) trajectory->finish();
    const Candidate& selected = best_passing.has_candidate ? best_passing : best_observed;
    std::optional<TargetCriterionState> selected_target;
    if (target) {
        const TargetScoreResult score = score_target_coordinates(*target, selected.coordinates, false);
        selected_target = TargetCriterionState{score.contacts_above_threshold,
                                               score.contact_count,
                                               target->contact_fraction,
                                               target->enforce_contact_criteria};
    }
    const std::vector<std::string> failures = failed_criteria(
        selected.scores, core, selected_target,
        perturbation ? rmsd_maximum(config) : std::nullopt);
    const auto end = std::chrono::steady_clock::now();
    return finalize_best_structure(
        trajectory_id, filename_prefix, config, model, selected,
        best_passing.has_candidate, failures, accept_count,
        std::chrono::duration<double>(end - start).count(), target, placement);
}
} // namespace

// De novo trajectories either start directly from a random full-chain state or first place a middle fragment against
// the target. Successful placement supplies the fixed rigid pose used by the subsequent full-chain torsion search.
TrajectoryResult run_trajectory(int trajectory_id,
                                const Config& config,
                                const Model& model,
                                const Runtime& core,
                                const TargetSamplingContext* target)
{
    require(!derive_run_spec(config).perturbation, "run_trajectory requires de_novo mode");
    const auto start = std::chrono::steady_clock::now();
    Rng rng(derive_trajectory_seed(*config.seed, trajectory_id));
    auto trajectory = make_trajectory_writer(config, model, target, "SA", trajectory_id);
    if (!target) {
        return run_full_chain_sa(
            trajectory_id, config, model, core, initialize_state(core, rng), rng,
            nullptr, nullptr, nullptr, nullptr, trajectory.get(), "SA",
            "INITIALIZATION", "SA_ACCEPTED", start);
    }

    PlacementTraceCallback placement_trace;
    if (trajectory) {
        placement_trace = [&](const std::vector<Vec3>& fragment_coordinates,
                              const Scores& fragment_scores,
                              const std::string& stage,
                              int attempt,
                              int step) {
            trajectory->write_frame_subset(fragment_coordinates, target->fragment_atoms,
                                           fragment_scores, stage, step, attempt);
        };
    }
    const PlacementResult placement = place_target_fragment(
        config, model, core, *target, rng, placement_trace);
    require(placement.has_pose, "Target placement did not produce a pose");
    if (!placement.valid) {
        if (trajectory) trajectory->finish();
        const auto end = std::chrono::steady_clock::now();
        return finalize_failed_initialization(
            trajectory_id, config, placement,
            std::chrono::duration<double>(end - start).count());
    }
    State state = initialize_full_state_from_placement(placement, core, rng);
    return run_full_chain_sa(
        trajectory_id, config, model, core, std::move(state), rng,
        target, &placement.pose, nullptr, &placement, trajectory.get(), "SA",
        "FULL_CHAIN_INITIALIZATION", "FULL_CHAIN_SA_ACCEPTED", start);
}

// Perturbation trajectories preserve the reference target-relative pose, initialize near extracted native torsions,
// and use unconstrained Rama/omega proposals while the same energy model guides refinement.
TrajectoryResult run_perturbation_trajectory(
    int trajectory_id,
    const Config& config,
    const Model& model,
    const Runtime& core,
    const NativeReference& native_ref,
    const State& native_state,
    const TargetSamplingContext* target,
    const RigidPose* native_pose)
{
    require(derive_run_spec(config).perturbation,
            "run_perturbation_trajectory requires a perturbation mode");
    require((target == nullptr) == (native_pose == nullptr),
            "Target perturbation requires both target context and native pose");
    const auto start = std::chrono::steady_clock::now();
    Rng rng(derive_stream_trajectory_seed(
        *config.seed, trajectory_id, kNativePerturbationSeedStream));
    State state = initialize_perturbed_state(
        native_state, core, config.perturbation.initial_torsion_perturb,
        rng, core.is_thioether);
    auto trajectory = make_trajectory_writer(config, model, target, "PERT", trajectory_id);
    return run_full_chain_sa(
        trajectory_id, config, model, core, std::move(state), rng,
        target, native_pose, &native_ref, nullptr, trajectory.get(), "PERT",
        "PERTURBATION_INITIALIZATION", "PERTURBATION_SA_ACCEPTED", start);
}
} // namespace cc
