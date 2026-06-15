#pragma once

#include "json.hpp"

#include <array>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace cc {

constexpr double kPi = 3.141592653589793238462643383279502884;

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

struct Mat3 {
    std::array<double, 9> m{};
};

struct Weights {
    double cyc = 10.0;
    double rep = 0.55;
    std::optional<double> hbond;
    double rama = 0.2;
    double omega = 0.4;
    double thioether_dihedral = 1.0;
    double disulfide = 12.0;
};

struct ScheduleConfig {
    std::optional<double> t0;
    double c = 60.0;
    double k0 = 0.4;
    double b = 20.0;
    std::optional<double> phi_psi_k0;
    double omega_k0 = 0.05;
    double omega_nsub_k0 = 0.1;
    std::optional<double> thioether_chi_k0;
    double t0_coeff_cyc = 2.0;
    double t0_coeff_rep = 5.0;
    double t0_coeff_hbond = 2.0;
    double t0_coeff_rama = 3.0;
};

struct Criteria {
    double cyc = 1.0;
    double rep_factor = 4.0;
    double rama_factor = 4.0;
    std::optional<int> hbond_count;
    double oversat = 0.0;
    std::optional<double> disulfide;
};

struct Config {
    std::vector<std::string> sequence{"GLY", "GLY", "GLY", "GLY", "GLY", "GLY", "GLY"};
    std::vector<int> d_positions;
    std::vector<int> n_methyl_positions;
    std::vector<std::array<std::string, 2>> backbone_fallback;
    std::vector<std::string> pdb_sequence;
    std::string cyclization_type = "amide";
    std::optional<int> thioether_res;
    std::vector<std::array<int, 2>> disulfides;
    int num_trajectories = 10;
    int steps = 10000;
    std::string outdir = "Backbones_generalized";
    std::optional<std::uint64_t> seed;
    bool write_pdb = true;
    bool verbose = true;
    std::string native_pdb;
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
    std::string asset_dir = "assets/v1";
};

struct CliOptions {
    std::string config_path;
    std::optional<std::string> outdir;
    std::optional<std::uint64_t> seed;
    std::optional<int> num_trajectories;
    std::optional<int> steps;
    std::optional<std::string> asset_dir;
    bool help = false;
};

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
};

struct State {
    std::vector<double> phi;
    std::vector<double> psi;
    std::vector<double> omega;
    std::vector<double> omega_target;
    std::vector<double> omega_bound;
    std::vector<double> thioether_chi;
};

struct CoordinateGeometry {
    double cyc = 0.0;
    Vec3 virtual_S;
    Vec3 virtual_N;
    Vec3 virtual_CA;
    Vec3 virtual_CP2;
    Vec3 virtual_CO;
};

struct Candidate {
    bool has_candidate = false;
    Scores scores;
    State state;
    std::vector<Vec3> coordinates;
};

struct TrajectoryResult {
    int trajectory_id = 0;
    int rank = 0;
    bool has_candidate = false;
    std::string filename;
    Scores scores;
    int accept_count = 0;
    double accept_rate = 0.0;
    double native_rmsd = 0.0;
    double sa_seconds = 0.0;
    double pdb_seconds = 0.0;
};

struct Atom {
    std::string name;
    std::string res_name;
    int res_num = 0;
    std::string element;
    std::string lj_kind;
    int res_index = -1;
};

struct Idx {
    int N = -1;
    int H = -1;
    int CA = -1;
    int HA = -1;
    int HA1 = -1;
    int HA2 = -1;
    int C = -1;
    int O = -1;
    int OXT = -1;
    int CB = -1;
    int CN = -1;
    int SG = -1;
    int CG = -1;
    int CD = -1;
};

struct Residue {
    std::string name;
    std::string input_name;
    std::string backbone_name;
    std::string rama_template;
    bool rama_mirror = false;
    std::string omega_table = "all";
    bool omega_mirror = false;
    bool is_prepro_trigger = false;
    std::string family;
    std::string alias;
    int index = 0;
    bool is_d = false;
    bool is_nsub = false;
    bool is_pro = false;
    bool is_thioether_cys = false;
    bool has_H = false;
    bool has_OXT = false;
    int chirality = 0;
    std::string n_lj_kind = "Nbb";
};

struct Model {
    std::vector<std::string> sequence;
    std::vector<std::string> input_sequence;
    std::vector<std::string> backbone_sequence;
    std::vector<std::string> pdb_sequence;
    std::vector<unsigned char> is_d;
    std::vector<unsigned char> is_nsub;
    int n_res = 0;
    bool is_thioether = false;
    int thioether_res = -1;
    std::vector<std::array<int, 2>> disulfides_1based;
    std::vector<Residue> residues;
    std::vector<Idx> idx;
    std::vector<Atom> atoms;
    int n_atoms = 0;
    std::array<int, 2> cyclization_conect{-1, -1};
    int linker_cp2 = -1;
    int linker_co = -1;
    int linker_op1 = -1;
    std::vector<std::string> atom_name;
    std::vector<std::string> res_name;
    std::vector<int> res_num;
    std::vector<std::string> element;
    std::vector<double> lj_radius;
    std::vector<double> lj_well;
    std::vector<std::vector<int>> distances;
};

struct GeometryArrays {
    std::vector<double> CN, NCa, CaC, CO, NH, CaCb, CbS, CbCg, CgCd, NCm;
    std::vector<double> CNCa, NCaC, CaCN, CaCO, OCaCOXT, CaNH, NCaCO, CCaNH;
    std::vector<double> NCaCb, CNCaCb, CaCbS, CbSCp, CaNCm, CCaNCm;
    std::vector<double> CaCbCg, NCaCbCg, CbCgCd, CaCbCgCd;
    std::vector<double> CaHa, NCaHa, CbNCaHa, CaHa1, NCaHa1, CNCaHa1, CaHa2, NCaHa2, H1NCaHa2;
};

struct RamaPacked {
    int n_bins = 36;
    double step = 0.0;
    double step_deg = 10.0;
    double inv_step_deg = 0.1;
    std::vector<double> allowed_energy_cutoff;
    std::vector<unsigned char> map;
    std::vector<double> coeff;
    std::vector<std::array<double, 2>> offset_deg;
    std::vector<double> phi_grid;
    std::vector<double> psi_grid;
    std::vector<unsigned char> mirror;
    std::vector<std::string> source_file;
    std::vector<std::string> resname;
    std::vector<unsigned char> is_prepro;
    std::vector<std::vector<int>> allowed_i;
    std::vector<std::vector<int>> allowed_j;
};

struct OmegaPacked {
    std::vector<double> mu;
    std::vector<double> sigma;
    std::vector<double> entropy;
    std::vector<double> inv_2sigma2;
    double normalization = 0.0;
    std::vector<int> table_code;
    std::vector<unsigned char> mirror;
};

struct RepulsionPacked {
    double threshold = 0.0;
    std::vector<int> a1, a2, group_id, group_ca1, group_ca2;
    std::vector<double> sigma2, linear_cutoff2, weighted_epsilon, weighted_linear_m, weighted_linear_b;
    int n_pairs = 0;
    int n_groups = 0;
};

struct HbondPacked {
    int ring_size = 0;
    double penalty = 0.0;
    double reward = 0.0;
    double WH = 1.41;
    double WA = 1.08;
    double E_cutoff = -0.25;
    double threshold = 0.0;
    double HA_max = 6.0;
    std::array<double, 10> C_HA{};
    std::array<double, 10> C_AHD{};
    double xmin_HA = 0.0, xroot_HA = 0.0, xmax_HA = 0.0;
    double xmin_AHD = 0.0, xmax_AHD = 0.0;
    double fmin = 1.1, fmax = 1.1;
    std::vector<int> acceptorO, acceptorC, acceptorCA, acceptorRes;
    std::vector<int> donorH, donorN, donorCA, donorRes;
    int n_pairs = 0;
    int max_hits = 0;
};

struct Spline {
    std::vector<double> breaks;
    std::vector<std::array<double, 4>> coeff;
    double eval(double xq) const;
};

struct DisulfidePacked {
    int n_pairs = 0;
    std::vector<std::array<int, 2>> pairs_1based;
    std::vector<int> N1, CA1, C1, CB1, N2, CA2, C2, CB2, BB1, BB2;
    double rad_to_deg = 180.0 / kPi;
    double two_pi = 2.0 * kPi;
    std::array<double, 3> cbcb_means{};
    std::array<double, 3> cbcb_prefactor{};
    std::array<double, 3> cbcb_inv_2var{};
    double cbcb_ramp_center = 13.8364;
    double cbcb_ramp_lower = 6.5;
    double cbcb_ramp_switch = 13.8;
    double cbcb_ramp_normal_upper = 22.0;
    double cbcb_ramp_upper = 100.0;
    Spline CaCbCb;
    Spline CaCbCbCa;
    Spline NCaCaC;
};

struct ThioetherPotential {
    bool enabled = false;
    std::vector<double> beta;
    double y_mean = 0.0;
    int K12 = 0;
    int K23 = 0;
};

struct RuntimeSchedule {
    std::vector<double> phi_psi_radius;
    std::vector<double> omega_threshold;
    std::vector<double> omega_nsub_threshold;
    std::vector<double> thioether_chi_threshold;
    std::vector<double> ramp;
    double t0 = 0.0;
    std::vector<double> temp;
};

struct RuntimeCriteria {
    double cyc = 0.0;
    double rep = 0.0;
    double rama = 0.0;
    int hbond_count = 0;
    double oversat = 0.0;
    double disulfide = 0.0;
};

struct Runtime {
    int n_res = 0;
    int n_atoms = 0;
    std::vector<std::string> sequence;
    bool is_thioether = false;
    int thioether_res = -1;
    std::vector<int> N, H, CA, HA, HA1, HA2, C, O, OXT, CB, CN, SG, CG, CD;
    int linker_CP2 = -1, linker_CO = -1, linker_OP1 = -1;
    double linker_SCp = 0.0, linker_CpCo = 0.0, linker_CoN = 0.0, linker_CoO = 0.0;
    double linker_SCpCo = 0.0, linker_CpCoN = 0.0, linker_CpCoO = 0.0, linker_NCpCoO = 0.0;
    Mat3 linker_T_SCpCo, linker_T_CpCoN;
    std::vector<unsigned char> has_H, is_nsub, is_pro;
    std::vector<int> chirality;
    GeometryArrays geom;
    std::vector<Mat3> T_CNCa, T_NCaC, T_CaCN;
    std::vector<int> attach_type;
    RamaPacked rama;
    OmegaPacked omega;
    RepulsionPacked rep;
    HbondPacked hbond;
    DisulfidePacked disulfide;
    ThioetherPotential thioether_potential;
    std::array<double, 3> thioether_closure{3.0, 1.0, 1.0};
    std::array<double, 7> weights{};
    bool compute_cyc = false;
    bool compute_rep = false;
    bool compute_hbond = false;
    bool compute_rama = false;
    bool compute_omega = false;
    bool compute_thioether = false;
    bool compute_disulfide = false;
    RuntimeCriteria criteria;
    RuntimeSchedule schedule;
};

struct NativeReference {
    bool enabled = false;
    std::filesystem::path path;
    std::vector<int> atom_indices;
    std::vector<Vec3> coordinates;
};

double wrap_angle(double angle);
std::uint64_t derive_trajectory_seed(std::uint64_t global_seed, int trajectory_id);
CliOptions parse_cli(int argc, char** argv);
std::string usage();
Config parse_config_json(const std::string& text);
void apply_cli_overrides(Config& config, const CliOptions& options);
void validate_config(const Config& config);
std::filesystem::path resolve_asset_dir(const std::string& requested);

Model build_model(const Config& config, const std::filesystem::path& asset_dir);
Runtime build_runtime(const Model& model, Config& config, const std::filesystem::path& asset_dir);
NativeReference build_native_reference(const Config& config, const Model& model);
std::pair<std::vector<Vec3>, CoordinateGeometry> build_general_coordinates(const State& state, const Runtime& core);
double amide_closing_omega_from_coordinates(const std::vector<Vec3>& coordinates, const Runtime& core);
double rama_score_state(const State& state, const Runtime& core);
std::vector<double> rama_score_by_residue(const State& state, const Runtime& core);

TrajectoryResult run_trajectory(int trajectory_id,
                                int rank,
                                const Config& config,
                                const Model& model,
                                const Runtime& core,
                                const NativeReference& native_ref);

std::string result_csv_header();
std::string result_to_csv_row(const TrajectoryResult& result);
void write_pdb(const std::vector<Vec3>& coordinates, const Model& model, const std::filesystem::path& filename);
void write_manifest(const Config& config,
                    const Model& model,
                    int mpi_size,
                    std::uint64_t global_seed,
                    const std::filesystem::path& filename);

} // namespace cc
