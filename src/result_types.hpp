// Defines the mutable torsion state and the result records passed through sampling and output. Raw score
// components remain separate from their weighted total so acceptance failures can be diagnosed directly.
#pragma once

#include "config_types.hpp"
#include "math_types.hpp"

#include <limits>
#include <string>
#include <vector>

namespace cc {

// Raw energy diagnostics plus the weighted objective used by Metropolis acceptance.
struct Scores {
    double total = 0.0;
    double cyc = 0.0;
    double rep = 0.0;
    double hbond_count = 0.0;
    double hbond = 0.0;
    double oversat = 0.0;
    double rama = 0.0;
    double omega = 0.0;
    double thioether = 0.0;
    double disulfide_ramp = 0.0;
    double disulfide = 0.0;
    double target_rep = std::numeric_limits<double>::quiet_NaN();
    double target_reward = std::numeric_limits<double>::quiet_NaN();
    double rmsd = std::numeric_limits<double>::quiet_NaN();
};

// Complete torsion state consumed by the internal-coordinate builder.
struct State {
    std::vector<double> phi;
    std::vector<double> psi;
    std::vector<double> omega;
    std::vector<double> omega_target;
    std::vector<double> omega_bound;
    std::vector<double> thioether_chi;
};

// Closure diagnostics and virtual atoms produced alongside Cartesian coordinates.
struct CoordinateGeometry {
    double cyc = 0.0;
    Vec3 virtual_S;
    Vec3 virtual_N;
    Vec3 virtual_CA;
    Vec3 virtual_CP2;
    Vec3 virtual_CO;
};

// One fully evaluated state and its Cartesian realization.
struct Candidate {
    bool has_candidate = false;
    int step = 0;
    Scores scores;
    std::vector<Vec3> coordinates;
};

// Final outcome and diagnostics for one independent SA trajectory.
struct TrajectoryResult {
    RunMode mode = RunMode::DeNovo;
    int trajectory_id = 0;
    bool has_candidate = false;
    std::string best_stage = "full_chain";
    int best_step = -1;
    std::string failed_criteria;
    Scores scores;
    int accept_count = 0;
    int placement_attempts = -1;
    int placement_accept_count = -1;
    int placement_best_step = -1;
    double placement_contact_fraction = std::numeric_limits<double>::quiet_NaN();
    double target_contact_fraction = std::numeric_limits<double>::quiet_NaN();
    double sa_seconds = 0.0;
    double pdb_seconds = std::numeric_limits<double>::quiet_NaN();
};

} // namespace cc
