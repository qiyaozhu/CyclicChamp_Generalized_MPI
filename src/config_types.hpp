// Defines the canonical user-facing configuration and command-line option types. The parsed values in
// these structures are resolved and validated before model or runtime construction begins.
#pragma once

#include "math_types.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace cc {

// Workflow selection and the capabilities derived from it.
enum class RunMode {
    DeNovo,
    NativePerturbation,
    AmideToThioetherPerturbation,
    ThioetherToAmidePerturbation,
};

// Mode-derived runtime capabilities, computed only after canonical validation.
struct RunSpecification {
    RunMode mode = RunMode::DeNovo;
    bool perturbation = false;
    bool target_scoring = false;
    bool target_placement = false;
    bool preserve_target_pose = false;
    bool rmsd = false;
};
// Weights applied when raw energy terms are combined into the SA objective.
struct Weights {
    double cyc = 10.0;
    double rep = 0.55;
    std::optional<double> hbond;
    double rama = 0.2;
    double omega = 0.4;
    double thioether_dihedral = 1.0;
    double disulfide = 12.0;
    double target_reward = 10.0;
};

// Cooling and proposal-radius schedules shared by all full-chain workflows.
struct ScheduleConfig {
    std::optional<double> t0;
    double c = 60.0;
    double b = 20.0;
    double phi_psi_k0 = 20.0 * kPi / 180.0;
    double omega_k0 = 3.0 * kPi / 180.0;
    double omega_nsub_k0 = 5.0 * kPi / 180.0;
    std::optional<double> thioether_chi_k0;
    double t0_coeff_cyc = 2.0;
    double t0_coeff_rep = 5.0;
    double t0_coeff_hbond = 2.0;
    double t0_coeff_rama = 3.0;
    double t0_coeff_target_reward = 2.0;
};

// Final acceptance thresholds, evaluated on raw rather than weighted scores.
struct Criteria {
    double cyc = 1.0;
    double rep_factor = 4.0;
    double rama_factor = 4.0;
    std::optional<int> hbond_count;
    double oversat = 0.0;
    std::optional<double> disulfide;
};

// Target-binding input, grid, reward, placement, and final-contact controls.
struct TargetResidueSelector {
    std::string chain;
    int residue = 0;
    std::string insertion_code;
};

struct TargetGridConfig {
    double spacing = 1.0;
    double padding = 15.0;
    std::optional<std::array<Vec3, 2>> bounds;
    double sidechain_scale = 0.5;
    double boundary_margin = 2.0;
    double boundary_edge_penalty = 50.0;
};

struct TargetRewardConfig {
    double radius = 8.5;
    double sigma = 1.5;
    double saturation_scale = 1.0;
    double gate_center = 1.0;
    double gate_width = 0.5;
};

struct TargetPlacementMoveProbabilities {
    double torsion = 0.3;
    double translation = 0.35;
    double rotation = 0.35;
};

struct TargetPlacementConfig {
    int steps = 10000;
    double temperature = 5.0;
    int max_attempts = 1;
    double translation_k0 = 1.0;
    double rotation_k0 = 5.0 * kPi / 180.0;
    double required_contact_fraction = 0.7;
    double contact_strength_threshold = 0.7;
    TargetPlacementMoveProbabilities move_probabilities;
};

struct TargetBindingConfig {
    std::string target_pdb;
    std::vector<TargetResidueSelector> target_residues;
    TargetGridConfig grid;
    TargetRewardConfig reward;
    double required_contact_fraction = 0.7;
    double contact_strength_threshold = 0.7;
    TargetPlacementConfig placement;
    bool placement_configured = false;
};

// Native perturbation controls and its optional RMSD restraint.
struct RmsdConfig {
    double weight = 300.0;
    double maximum = 2.0;
};

struct PerturbationConfig {
    std::string native_pdb;
    double initial_torsion_perturb = 10.0;
    std::optional<RmsdConfig> rmsd;
};

// Fully parsed configuration before runtime tables are derived.
struct Config {
    RunMode mode = RunMode::DeNovo;
    bool mode_explicit = false;
    std::vector<std::string> sequence{"GLY", "GLY", "GLY", "GLY", "GLY", "GLY", "GLY"};
    bool sequence_explicit = false;
    std::vector<int> d_positions;
    std::vector<int> n_methyl_positions;
    std::vector<std::array<std::string, 2>> backbone_fallback;
    std::string cyclization_type = "amide";
    std::optional<int> thioether_res;
    std::vector<std::array<int, 2>> disulfides;
    int num_trajectories = 10;
    int steps = 10000;
    std::string outdir = "Backbones_generalized";
    std::optional<std::uint64_t> seed;
    bool write_pdb = true;
    bool write_trajectory = false;
    bool verbose = true;
    double rama_cutoff = 12.0;
    double rama_cutoff_methyl = 4.0;
    double ramp0 = 1.0;
    Weights weights;
    ScheduleConfig schedule;
    double hbond_penalty = 2.0;
    double hbond_reward = 2.0;
    double thioether_closure_w_s = 3.0;
    double thioether_closure_w_cp2 = 1.0;
    double thioether_closure_w_co = 1.0;
    Criteria criteria;
    PerturbationConfig perturbation;
    bool perturbation_configured = false;
    TargetBindingConfig target_binding;
    bool target_binding_configured = false;
    std::string asset_dir = "assets/v1";
};

// Overrides and utility actions accepted by the command-line interface.
struct CliOptions {
    std::string config_path;
    std::optional<std::string> outdir;
    std::optional<std::uint64_t> seed;
    std::optional<int> num_trajectories;
    std::optional<int> steps;
    std::optional<std::string> asset_dir;
    bool help = false;
    bool validate_config_only = false;
    bool print_resolved_config = false;
};

} // namespace cc
