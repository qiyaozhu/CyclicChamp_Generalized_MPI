// Simulated annealing trajectory driver.
#include "sampler.hpp"

#include "io.hpp"
#include "kernel_functions/coordinates.hpp"
#include "kernel_functions/proposal.hpp"
#include "scoring.hpp"
#include "utility.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>

namespace cc {
namespace fs = std::filesystem;

TrajectoryResult run_trajectory(int trajectory_id,
                                int rank,
                                const Config& config,
                                const Model& model,
                                const Runtime& core,
                                const NativeReference& native_ref)
{
    const auto t0 = std::chrono::steady_clock::now();

    // Trajectory seeds depend only on the global seed and trajectory id, so MPI
    // rank count does not change the sampled random stream for a given id.
    Rng rng(derive_trajectory_seed(*config.seed, trajectory_id));
    State state = initialize_state(core, rng);
    auto [coordinates, geom] = build_general_coordinates(state, core);
    Scores scores = score_backbone(coordinates, state, geom, core, config.ramp0);
    double current_total = scores.total;
    Candidate best;
    int accept_count = 0;

    // Standard Metropolis simulated annealing loop over torsion proposals.
    for (int step = 0; step < config.steps; ++step) {
        State state_new = propose_state_move(state, core, step, rng);
        auto [coordinates_new, geom_new] = build_general_coordinates(state_new, core);
        Scores scores_new = score_backbone(coordinates_new, state_new, geom_new, core, core.schedule.ramp[static_cast<std::size_t>(step)]);
        bool accept = false;
        if (scores_new.total <= current_total) accept = true;
        else {
            const double prob = std::exp((current_total - scores_new.total) / core.schedule.temp[static_cast<std::size_t>(step)]);
            accept = rng.uniform() <= prob;
        }
        if (accept) {
            state = std::move(state_new);
            coordinates = std::move(coordinates_new);
            scores = scores_new;
            current_total = scores_new.total;
            ++accept_count;

            // Only candidates satisfying output criteria compete for the saved
            // best structure; accepted non-candidates still advance the chain.
            if (satisfies_criteria(scores, core)) {
                if (!best.has_candidate || scores.total < best.scores.total) {
                    best.has_candidate = true;
                    best.scores = scores;
                    best.state = state;
                    best.coordinates = coordinates;
                }
            }
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    TrajectoryResult result;
    result.trajectory_id = trajectory_id;
    result.rank = rank;
    result.accept_count = accept_count;
    result.accept_rate = static_cast<double>(accept_count) / config.steps;
    result.sa_seconds = std::chrono::duration<double>(t1 - t0).count();
    result.native_rmsd = std::numeric_limits<double>::quiet_NaN();

    // Failed trajectories return timing and acceptance metadata to the caller,
    // but only successful candidates are written to results.csv by main.cpp.
    if (best.has_candidate) {
        result.has_candidate = true;
        result.scores = best.scores;
        result.native_rmsd = candidate_native_rmsd(best.coordinates, native_ref);
        if (config.write_pdb) {
            char name[64];
            std::snprintf(name, sizeof(name), "SA%06d_best.pdb", trajectory_id);
            fs::path path = fs::path(config.outdir) / name;
            const auto p0 = std::chrono::steady_clock::now();
            write_pdb(best.coordinates, model, path);
            const auto p1 = std::chrono::steady_clock::now();
            result.pdb_seconds = std::chrono::duration<double>(p1 - p0).count();
            result.filename = path.string();
        }
    }
    return result;
}
} // namespace cc
