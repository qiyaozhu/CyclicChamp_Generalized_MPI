#include "cyclicchamp.hpp"
#include "kernel_functions/proposal.hpp"
#include "kernel_functions/rama.hpp"
#include "scoring.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;

namespace {

void check(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

double read_rama_cutoff(const fs::path& path)
{
    std::ifstream in(path);
    if (!in) throw std::runtime_error("could not open Rama table " + path.string());
    std::string token;
    while (in >> token) {
        if (token == "allowed_energy_cutoff") {
            double value = 0.0;
            in >> value;
            return value;
        }
    }
    throw std::runtime_error("missing allowed_energy_cutoff in " + path.string());
}

cc::Vec3 add(const cc::Vec3& a, const cc::Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
cc::Vec3 sub(const cc::Vec3& a, const cc::Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
cc::Vec3 mul(const cc::Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }

double dot_test(const cc::Vec3& a, const cc::Vec3& b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

cc::Vec3 cross_test(const cc::Vec3& a, const cc::Vec3& b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double norm_test(const cc::Vec3& a)
{
    return std::sqrt(dot_test(a, a));
}

cc::Vec3 normalized_test(const cc::Vec3& a)
{
    const double n = norm_test(a);
    if (n == 0.0) return {};
    return mul(a, 1.0 / n);
}

double distance(const cc::Vec3& a, const cc::Vec3& b)
{
    return norm_test(sub(a, b));
}

double angle3(const cc::Vec3& a, const cc::Vec3& b, const cc::Vec3& c)
{
    const cc::Vec3 u = normalized_test(sub(a, b));
    const cc::Vec3 v = normalized_test(sub(c, b));
    const double x = std::max(-1.0, std::min(1.0, dot_test(u, v)));
    return std::acos(x);
}

double torsion4(const cc::Vec3& p1, const cc::Vec3& p2, const cc::Vec3& p3, const cc::Vec3& p4)
{
    const cc::Vec3 b1 = sub(p2, p1);
    const cc::Vec3 b2 = sub(p3, p2);
    const cc::Vec3 b3 = sub(p4, p3);
    const cc::Vec3 n1 = normalized_test(cross_test(b1, b2));
    const cc::Vec3 n2 = normalized_test(cross_test(b2, b3));
    const cc::Vec3 m = cross_test(n1, normalized_test(b2));
    return std::atan2(dot_test(m, n2), dot_test(n1, n2));
}

double deg2rad_test(double degrees)
{
    return degrees * cc::kPi / 180.0;
}

double soft_square_test(double x)
{
    return x <= 1.0 ? x : x * x;
}

double mat_at_test(const cc::Mat3& a, int r, int c)
{
    return a.m[static_cast<std::size_t>(r * 3 + c)];
}

double& mat_at_test(cc::Mat3& a, int r, int c)
{
    return a.m[static_cast<std::size_t>(r * 3 + c)];
}

cc::Mat3 identity_test()
{
    cc::Mat3 m;
    m.m = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    return m;
}

cc::Mat3 mat_mul_test(const cc::Mat3& a, const cc::Mat3& b)
{
    cc::Mat3 out;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            double v = 0.0;
            for (int k = 0; k < 3; ++k) v += mat_at_test(a, r, k) * mat_at_test(b, k, c);
            mat_at_test(out, r, c) = v;
        }
    }
    return out;
}

cc::Mat3 R_test(double angle)
{
    cc::Mat3 r;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    r.m = {1, 0, 0, 0, c, -s, 0, s, c};
    return r;
}

cc::Vec3 mat_col_test(const cc::Mat3& a, int c)
{
    return {mat_at_test(a, 0, c), mat_at_test(a, 1, c), mat_at_test(a, 2, c)};
}

cc::Vec3 mat_transpose_vec_test(const cc::Mat3& a, const cc::Vec3& v)
{
    return {dot_test(mat_col_test(a, 0), v), dot_test(mat_col_test(a, 1), v), dot_test(mat_col_test(a, 2), v)};
}

void check_close(double actual, double expected, double tol, const std::string& message)
{
    if (std::abs(actual - expected) > tol) {
        throw std::runtime_error(message + ": got " + std::to_string(actual) +
                                 ", expected " + std::to_string(expected));
    }
}

void check_angle_close(double actual, double expected, double tol, const std::string& message)
{
    const double delta = std::abs(cc::wrap_angle(actual - expected));
    if (delta > tol) {
        throw std::runtime_error(message + ": got " + std::to_string(actual) +
                                 ", expected " + std::to_string(expected));
    }
}

struct LegacyBackbone {
    std::vector<cc::Vec3> coordinates;
    cc::CoordinateGeometry geom;
    cc::Mat3 root_frame;
    cc::Vec3 root_N;
};

LegacyBackbone build_legacy_amide_backbone(const cc::State& state, const cc::Runtime& core)
{
    LegacyBackbone out;
    out.coordinates.resize(static_cast<std::size_t>(core.n_atoms));
    cc::Vec3 Cprev{0, 0, 0};
    cc::Mat3 rotation = identity_test();
    const int root = core.n_res / 2;

    for (int r = 0; r < core.n_res; ++r) {
        const double cn_len = r == 0 ? core.geom.CN[r] : core.geom.CN[r - 1];
        if (r == root) out.root_frame = rotation;
        const cc::Vec3 N = add(Cprev, mul(mat_col_test(rotation, 0), cn_len));
        if (r == root) out.root_N = N;
        out.coordinates[static_cast<std::size_t>(core.N[r])] = N;

        rotation = mat_mul_test(mat_mul_test(rotation, core.T_CNCa[static_cast<std::size_t>(r)]),
                                R_test(state.phi[static_cast<std::size_t>(r)]));
        const cc::Vec3 CA = add(N, mul(mat_col_test(rotation, 0), core.geom.NCa[r]));
        out.coordinates[static_cast<std::size_t>(core.CA[r])] = CA;

        rotation = mat_mul_test(mat_mul_test(rotation, core.T_NCaC[static_cast<std::size_t>(r)]),
                                R_test(state.psi[static_cast<std::size_t>(r)]));
        const cc::Vec3 C = add(CA, mul(mat_col_test(rotation, 0), core.geom.CaC[r]));
        out.coordinates[static_cast<std::size_t>(core.C[r])] = C;

        Cprev = C;
        if (r < core.n_res - 1) {
            rotation = mat_mul_test(mat_mul_test(rotation, core.T_CaCN[static_cast<std::size_t>(r)]),
                                    R_test(state.omega[static_cast<std::size_t>(r + 1)]));
        }
    }

    const cc::Vec3 Cn = out.coordinates[static_cast<std::size_t>(core.C[core.n_res - 1])];
    cc::Mat3 vrot = mat_mul_test(mat_mul_test(rotation, core.T_CaCN[static_cast<std::size_t>(core.n_res - 1)]),
                                 R_test(state.omega[0]));
    const cc::Vec3 virtual_N = add(Cn, mul(mat_col_test(vrot, 0), core.geom.CN[core.n_res - 1]));
    vrot = mat_mul_test(vrot, core.T_CNCa[0]);
    const cc::Vec3 virtual_CA = add(virtual_N, mul(mat_col_test(vrot, 0), core.geom.NCa[0]));
    out.geom.cyc = soft_square_test(norm_test(Cn)) +
                   soft_square_test(distance(virtual_N, out.coordinates[static_cast<std::size_t>(core.N[0])])) +
                   soft_square_test(distance(virtual_CA, out.coordinates[static_cast<std::size_t>(core.CA[0])]));
    out.geom.virtual_N = virtual_N;
    out.geom.virtual_CA = virtual_CA;
    return out;
}

cc::State fixed_coordinate_test_state(const cc::Runtime& core)
{
    cc::State state;
    state.phi.resize(static_cast<std::size_t>(core.n_res));
    state.psi.resize(static_cast<std::size_t>(core.n_res));
    state.omega.resize(static_cast<std::size_t>(core.n_res));
    for (int r = 0; r < core.n_res; ++r) {
        state.phi[static_cast<std::size_t>(r)] = deg2rad_test(-80.0 + 7.0 * static_cast<double>(r % 5));
        state.psi[static_cast<std::size_t>(r)] = deg2rad_test(110.0 - 11.0 * static_cast<double>(r % 7));
        state.omega[static_cast<std::size_t>(r)] = cc::kPi + deg2rad_test(-4.0 + static_cast<double>(r % 4));
    }
    if (core.is_thioether) {
        state.thioether_chi = {
            deg2rad_test(70.0),
            deg2rad_test(-65.0),
            deg2rad_test(95.0),
            deg2rad_test(-110.0)
        };
    }
    return state;
}

void test_wrap_angle()
{
    check(std::abs(cc::wrap_angle(0.0)) < 1e-14, "wrap_angle(0)");
    check(std::abs(cc::wrap_angle(cc::kPi) + cc::kPi) < 1e-14, "wrap_angle(pi)");
    check(cc::wrap_angle(10.0 * cc::kPi + 0.25) > 0.24, "wrap_angle large positive");
}

void test_seed()
{
    const auto a = cc::derive_trajectory_seed(1234, 1);
    const auto b = cc::derive_trajectory_seed(1234, 2);
    const auto c = cc::derive_trajectory_seed(1234, 1);
    const auto d = cc::derive_stream_trajectory_seed(1234, 1, 1);
    check(a != b, "trajectory seeds must differ");
    check(a == c, "trajectory seeds must be deterministic");
    check(a != d, "stream trajectory seeds must differ from energy seeds");
    check(d == cc::derive_stream_trajectory_seed(1234, 1, 1), "stream trajectory seeds must be deterministic");
}

void test_config_defaults()
{
    cc::Config cfg = cc::parse_config_json("{}");
    check(cfg.sequence.size() == 7, "default sequence length");
    check(cfg.num_trajectories == 10, "default trajectories");
    check(std::abs(cfg.weights.rama - 0.2) < 1e-14, "default Rama weight");
    check(std::abs(cfg.weights.disulfide - 12.0) < 1e-14, "default disulfide weight");
    check(std::abs(cfg.schedule.phi_psi_k0 - deg2rad_test(20.0)) < 1e-14, "default phi/psi proposal radius");
    check(std::abs(cfg.schedule.omega_k0 - deg2rad_test(3.0)) < 1e-14, "default omega proposal radius");
    check(std::abs(cfg.schedule.omega_nsub_k0 - deg2rad_test(5.0)) < 1e-14,
          "default N-sub omega proposal radius");
    check(std::abs(cfg.rama_cutoff - 12.0) < 1e-14, "default Rama cutoff");
    check(std::abs(cfg.rama_cutoff_methyl - 4.0) < 1e-14, "default N-methyl Rama cutoff");
    check(cfg.criteria.disulfide.has_value(), "criteria disulfide default");
    check(!cfg.perturbation.enabled, "perturbation disabled by default");
    check(!cfg.perturbation.num_trajectories, "perturbation trajectory default follows energy trajectory count");
    check(cfg.perturbation.steps == 10000, "default perturbation steps");
    check(std::abs(cfg.perturbation.initial_torsion_perturb - 10.0) < 1e-14,
          "default initial perturbation angle");
    check(std::abs(cfg.perturbation.phi_psi_k0 - deg2rad_test(10.0)) < 1e-14,
          "default perturbation phi/psi move radius");
    check(std::abs(cfg.perturbation.rmsd_weight - 300.0) < 1e-14, "default RMSD perturbation weight");
    check(std::abs(cfg.perturbation.rmsd_criteria - 1.0) < 1e-14, "default RMSD perturbation criterion");

    cc::Config custom = cc::parse_config_json(R"json({
      "rama_cutoff": 8,
      "rama_cutoff_methyl": 4
    })json");
    check(std::abs(custom.rama_cutoff - 8.0) < 1e-14, "explicit Rama cutoff");
    check(std::abs(custom.rama_cutoff_methyl - 4.0) < 1e-14, "explicit N-methyl Rama cutoff");

    cc::Config schedule_degrees = cc::parse_config_json(R"json({
      "schedule": {
        "phi_psi_k0": 10,
        "omega_k0": 2,
        "omega_nsub_k0": 4,
        "thioether_chi_k0": 15
      }
    })json");
    check(std::abs(schedule_degrees.schedule.phi_psi_k0 - deg2rad_test(10.0)) < 1e-14,
          "schedule phi/psi move radius should parse as degrees");
    check(std::abs(schedule_degrees.schedule.omega_k0 - deg2rad_test(2.0)) < 1e-14,
          "schedule omega move radius should parse as degrees");
    check(std::abs(schedule_degrees.schedule.omega_nsub_k0 - deg2rad_test(4.0)) < 1e-14,
          "schedule N-sub omega move radius should parse as degrees");
    check(schedule_degrees.schedule.thioether_chi_k0.has_value(), "schedule thioether chi radius parse");
    check(std::abs(*schedule_degrees.schedule.thioether_chi_k0 - deg2rad_test(15.0)) < 1e-14,
          "schedule thioether chi move radius should parse as degrees");

    auto expect_invalid = [](const char* text) {
        try {
            cc::Config invalid = cc::parse_config_json(text);
            cc::validate_config(invalid);
            check(false, "invalid Rama cutoff should be rejected");
        } catch (const std::exception&) {
        }
    };
    expect_invalid(R"json({"rama_cutoff": 0})json");
    expect_invalid(R"json({"rama_cutoff": 13})json");
    expect_invalid(R"json({"rama_cutoff_methyl": 0})json");
    expect_invalid(R"json({"rama_cutoff_methyl": 13})json");

    try {
        cc::Config invalid = cc::parse_config_json(R"json({"perturbation": {"enabled": true}})json");
        cc::validate_config(invalid);
        check(false, "perturbation should require native_pdb");
    } catch (const std::exception&) {
    }

    cc::Config perturb = cc::parse_config_json(R"json({
      "native_pdb": "native.pdb",
      "perturbation": {
        "enabled": true,
        "num_trajectories": 4,
        "steps": 12,
        "initial_torsion_perturb": 7.5,
        "phi_psi_k0": 15,
        "rmsd_weight": 55,
        "rmsd_criteria": 0.8
      }
    })json");
    cc::validate_config(perturb);
    check(perturb.perturbation.enabled, "perturbation enabled parse");
    check(perturb.perturbation.num_trajectories == 4, "perturbation trajectory parse");
    check(perturb.perturbation.steps == 12, "perturbation steps parse");
    check(std::abs(perturb.perturbation.initial_torsion_perturb - 7.5) < 1e-14,
          "initial perturbation angle parse");
    check(std::abs(perturb.perturbation.phi_psi_k0 - deg2rad_test(15.0)) < 1e-14,
          "perturbation phi/psi move radius parse");
    check(std::abs(perturb.perturbation.rmsd_weight - 55.0) < 1e-14, "perturbation RMSD weight parse");
    check(std::abs(perturb.perturbation.rmsd_criteria - 0.8) < 1e-14, "perturbation RMSD criterion parse");
}

void test_model(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "ALA", "SAR", "PRO", "GLY"],
      "d_positions": [3],
      "cyclization": {"type": "amide", "thioether_res": null},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    check(model.n_res == 6, "model residue count");
    check(model.n_atoms > 0, "model atom count");
    check(model.cyclization_conect[0] >= 0 && model.cyclization_conect[1] >= 0, "cyclization conect");
    check(model.distances[static_cast<std::size_t>(model.idx[0].N)][static_cast<std::size_t>(model.idx[0].CA)] == 1,
          "topology distance");
}

void test_no_cyclization_mode(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "ALA", "GLY", "PRO", "GLY"],
      "cyclization": {"type": "none"},
      "write_pdb": true,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::validate_config(cfg);
    cc::Model model = cc::build_model(cfg, asset_dir);
    check(!model.has_cyclization, "none cyclization should disable model closure");
    check(!model.is_thioether, "none cyclization should not be thioether");
    check(model.cyclization_conect[0] < 0 && model.cyclization_conect[1] < 0, "linear model should not have closure CONECT");
    check(model.distances[static_cast<std::size_t>(model.idx.back().C)]
                         [static_cast<std::size_t>(model.idx.front().N)] != 1,
          "linear topology should not connect C terminus to N terminus");
    check(model.distances[static_cast<std::size_t>(model.idx[0].C)]
                         [static_cast<std::size_t>(model.idx[1].N)] == 1,
          "linear topology should keep internal peptide bonds");

    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(!core.has_cyclization, "none cyclization should disable runtime closure");
    check(!core.compute_cyc, "none cyclization should disable closure scoring");
    check(core.weights[0] == 0.0, "none cyclization should zero effective closure weight");

    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    check(std::abs(geom.cyc) < 1e-14, "linear coordinate builder should not compute closure score");
    check(static_cast<int>(coordinates.size()) == model.n_atoms, "linear coordinate count");
    for (const cc::Vec3& xyz : coordinates) {
        check(std::isfinite(xyz.x) && std::isfinite(xyz.y) && std::isfinite(xyz.z),
              "linear coordinates should be finite");
    }

    const fs::path pdb_path = fs::temp_directory_path() / "cyclicchamp_linear_unit.pdb";
    cc::write_pdb(coordinates, model, pdb_path);
    std::ifstream in(pdb_path);
    check(static_cast<bool>(in), "linear PDB should be readable");
    std::string pdb;
    std::string line;
    while (std::getline(in, line)) pdb += line + '\n';
    fs::remove(pdb_path);
    check(pdb.find("CONECT") == std::string::npos, "linear PDB should not write cyclization CONECT");
}

void test_native_perturbation_initialization(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "PRO", "ALA", "GLY", "ALA"],
      "cyclization": {"type": "none"},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 8,
      "native_pdb": "unused.pdb"
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::Rng rng(99);
    cc::State state = cc::initialize_state(core, rng);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;

    const fs::path pdb_path = fs::temp_directory_path() / "cyclicchamp_native_perturbation_unit.pdb";
    cc::write_pdb(coordinates, model, pdb_path);
    cfg.native_pdb = pdb_path.string();
    cc::NativeReference native_ref = cc::build_native_reference(cfg, model);
    fs::remove(pdb_path);

    cc::State native_state = cc::native_state_from_reference(native_ref, core);
    for (int r = 0; r < core.n_res; ++r) {
        check(cc::rama_allowed(native_state.phi[static_cast<std::size_t>(r)],
                               native_state.psi[static_cast<std::size_t>(r)], core, r),
              "native perturbation state should be Rama-feasible");
        if (r > 0) {
            check_angle_close(native_state.phi[static_cast<std::size_t>(r)],
                              state.phi[static_cast<std::size_t>(r)], 2e-3,
                              "native internal phi extraction");
            check_angle_close(native_state.omega[static_cast<std::size_t>(r)],
                              state.omega[static_cast<std::size_t>(r)], 2e-3,
                              "native internal omega extraction");
        }
        if (r < core.n_res - 1) {
            check_angle_close(native_state.psi[static_cast<std::size_t>(r)],
                              state.psi[static_cast<std::size_t>(r)], 2e-3,
                              "native internal psi extraction");
        }
    }

    cc::Rng perturb_rng(123);
    cc::State perturbed = cc::initialize_perturbed_state(native_state, core, 10.0, perturb_rng);
    for (int r = 0; r < core.n_res; ++r) {
        check(cc::rama_allowed(perturbed.phi[static_cast<std::size_t>(r)],
                               perturbed.psi[static_cast<std::size_t>(r)], core, r),
              "perturbed native state should remain Rama-feasible");
        check_angle_close(perturbed.omega[static_cast<std::size_t>(r)],
                          native_state.omega[static_cast<std::size_t>(r)], 1e-14,
                          "native omega should not be randomly perturbed");
        check(std::abs(cc::wrap_angle(perturbed.phi[static_cast<std::size_t>(r)] -
                                      native_state.phi[static_cast<std::size_t>(r)])) <= deg2rad_test(10.0) + 1e-14,
              "phi perturbation should stay inside configured radius");
        check(std::abs(cc::wrap_angle(perturbed.psi[static_cast<std::size_t>(r)] -
                                      native_state.psi[static_cast<std::size_t>(r)])) <= deg2rad_test(10.0) + 1e-14,
              "psi perturbation should stay inside configured radius");
    }

    const cc::OmegaClamp trans_clamp = cc::clamp_omega_to_allowed(deg2rad_test(160.0), false, false);
    check_angle_close(trans_clamp.omega, cc::kPi - deg2rad_test(5.0), 1e-14, "ordinary omega should clamp to trans bound");
    const cc::OmegaClamp nsub_clamp = cc::clamp_omega_to_allowed(deg2rad_test(30.0), true, false);
    check_angle_close(nsub_clamp.omega, deg2rad_test(20.0), 1e-14, "N-methyl omega should clamp to nearest cis bound");
}

void test_perturbation_scoring_and_criteria(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "PRO", "ALA", "GLY", "ALA"],
      "cyclization": {"type": "none"},
      "criteria": {"hbond_count": 0},
      "weights": {"hbond": 0, "rama": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 4,
      "native_pdb": "native.pdb",
      "perturbation": {"enabled": true, "rmsd_weight": 100}
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Config energy_cfg = cfg;
    cc::Runtime energy_core = cc::build_runtime(model, energy_cfg, asset_dir);
    check_close(energy_core.schedule.t0, cfg.weights.rep * cfg.schedule.t0_coeff_rep * model.n_res, 1e-12,
                "energy runtime t0 should not include RMSD contribution");
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    const double expected_t0 = cfg.weights.rep * cfg.schedule.t0_coeff_rep * model.n_res;
    check_close(core.schedule.t0, expected_t0, 1e-12,
                "perturbation runtime t0 should not include RMSD contribution");
    core.criteria.rep = std::numeric_limits<double>::infinity();
    core.criteria.disulfide = std::numeric_limits<double>::infinity();
    cc::Rng rng(321);
    cc::State state = cc::initialize_state(core, rng);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    const double rmsd = 0.5;
    cc::Scores scores = cc::score_perturbation_backbone(coordinates, state, geom, core, cfg.ramp0, rmsd,
                                                        cfg.perturbation.rmsd_weight);
    const double expected = core.weights[1] * scores.rep + core.weights[4] * scores.omega + 100.0 * rmsd;
    check_close(scores.total, expected, 1e-9, "perturbation total should use rep, omega, and RMSD for linear peptides");
    check(scores.rama == 0.0 && scores.hbond == 0.0, "perturbation scoring should not include Rama or hbond terms");
    check(cc::satisfies_perturbation_criteria(scores, core, 1.0), "RMSD criteria should accept below threshold");
    check(!cc::satisfies_perturbation_criteria(scores, core, 0.1), "RMSD criteria should reject above threshold");
}

void test_public_residue_resolution(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["BMT", "LMA", "VAL", "SAR", "PRO", "CYS"],
      "d_positions": [1, 3],
      "n_methyl_positions": [1, 2],
      "backbone_fallback": {"BMT": "THR", "LMA": "ALA"},
      "cyclization": {"type": "amide", "thioether_res": null},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    check(model.sequence[0] == "DNALA", "D N-methyl fallback internal template");
    check(model.sequence[1] == "NALA", "N-methyl fallback internal template");
    check(model.sequence[2] == "DALA", "D alpha fallback internal template");
    check(model.output_sequence[0] == "BMT", "noncanonical D PDB name is preserved");
    check(model.output_sequence[2] == "DVA", "canonical D PDB name uses Rosetta code");
    check(model.residues[2].rama_template == "VAL", "VAL Rama identity");
    check(model.residues[2].rama_mirror, "D VAL Rama mirroring");
    check(model.residues[2].omega_table == "valile", "VAL omega table");

    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(core.omega.table_code[2] == 3, "VAL/ILE omega table code");
    check(core.rama.mirror[2] != 0, "D VAL runtime Rama mirror");
}

cc::Config cyclosporine_diagnostic_config()
{
    return cc::parse_config_json(R"json({
      "sequence": ["ALA", "LEU", "LEU", "VAL", "BMT", "LMA", "SAR", "LEU", "VAL", "LEU", "ALA"],
      "d_positions": [1],
      "n_methyl_positions": [2, 3, 4, 5, 8, 10],
      "backbone_fallback": {"BMT": "THR", "LMA": "ALA"},
      "cyclization": {"type": "amide", "thioether_res": null},
      "disulfides": [],
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1,
      "seed": 2026,
      "verbose": false
    })json");
}

void test_cyclosporine_rama_metadata(const fs::path& asset_dir)
{
    cc::Config cfg = cyclosporine_diagnostic_config();
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(model.n_res == 11, "cyclosporine residue count");
    check(model.residues[0].rama_mirror, "D ALA should mirror Rama angles");
    check(model.residues[4].backbone_name == "THR", "BMT should use THR backbone fallback");
    check(model.residues[4].rama_template == "NALA", "N-methyl BMT should use NALA Rama template");
    check(model.residues[5].backbone_name == "ALA", "LMA should use ALA backbone fallback");
    check(model.residues[5].rama_template == "ALA", "non-N-methyl LMA should use ALA Rama template");
    const std::vector<std::string> expected_templates{
        "ALA", "NALA", "NALA", "NALA", "NALA", "ALA", "SAR", "NALA", "VAL", "NALA", "ALA"};
    const std::vector<int> expected_prepro{1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0};
    const std::vector<std::string> expected_sources{
        "prepro.ramaProb",
        "NMe_ALA_prepro_MP2_RosettaQM.rama",
        "NMe_ALA_prepro_MP2_RosettaQM.rama",
        "NMe_ALA_prepro_MP2_RosettaQM.rama",
        "NMe_ALA_MP2_RosettaQM.rama",
        "prepro.ramaProb",
        "sarcosine_ramatable_prepro_MM.txt",
        "NMe_ALA_MP2_RosettaQM.rama",
        "prepro.ramaProb",
        "NMe_ALA_MP2_RosettaQM.rama",
        "all.ramaProb"};
    const std::vector<std::string> expected_resnames{
        "ALA", "NMe_ALA", "NMe_ALA", "NMe_ALA", "NMe_ALA", "ALA",
        "GENERIC_NMETHYLGLYCINE_AA", "NMe_ALA", "VAL", "NMe_ALA", "ALA"};
    for (int r = 0; r < model.n_res; ++r) {
        const bool next_is_prepro_trigger = model.residues[static_cast<std::size_t>((r + 1) % model.n_res)].is_prepro_trigger;
        const auto idx = static_cast<std::size_t>(r);
        check(model.residues[idx].rama_template == expected_templates[idx],
              "cyclosporine Rama template should match MATLAB residue model");
        check((core.rama.is_prepro[static_cast<std::size_t>(r)] != 0) == next_is_prepro_trigger,
              "Rama prepro table should be selected from next residue trigger");
        check(static_cast<int>(core.rama.is_prepro[idx]) == expected_prepro[idx],
              "cyclosporine Rama prepro flags should match MATLAB residue model");
        check(core.rama.source_file[idx] == expected_sources[idx],
              "cyclosporine Rama source files should match MATLAB/Rosetta tables");
        check(core.rama.resname[idx] == expected_resnames[idx],
              "cyclosporine Rama source residue names should match MATLAB/Rosetta tables");
        const std::string table = "rama_prepro_" + model.residues[idx].rama_template +
                                  (core.rama.is_prepro[idx] ? "_prepro.table" : "_normal.table");
        const std::string rama_template = model.residues[idx].rama_template;
        const double expected_cutoff = (rama_template == "NALA" || rama_template == "DNALA") ? 6.0 : 12.0;
        check(std::abs(read_rama_cutoff(asset_dir / "RamaMap" / table) - expected_cutoff) < 1e-14,
              "cyclosporine Rama allowed cutoffs should match MATLAB tables");
        const double expected_active_cutoff = (rama_template == "NALA" || rama_template == "DNALA") ? 4.0 : 12.0;
        check(std::abs(core.rama.allowed_energy_cutoff[idx] - expected_active_cutoff) < 1e-14,
              "runtime Rama allowed cutoffs should match config defaults");
    }
}

void test_rama_by_residue_sum(const fs::path& asset_dir)
{
    cc::Config cfg = cyclosporine_diagnostic_config();
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state;
    state.phi.resize(static_cast<std::size_t>(model.n_res));
    state.psi.resize(static_cast<std::size_t>(model.n_res));
    for (int r = 0; r < model.n_res; ++r) {
        const auto idx = static_cast<std::size_t>(r);
        check(!core.rama.allowed_i[idx].empty(), "Rama allowed phi bins should not be empty");
        check(!core.rama.allowed_j[idx].empty(), "Rama allowed psi bins should not be empty");
        const int i = core.rama.allowed_i[idx].front();
        const int j = core.rama.allowed_j[idx].front();
        state.phi[idx] = core.rama.phi_grid[static_cast<std::size_t>(r * 36 + i)];
        state.psi[idx] = core.rama.psi_grid[static_cast<std::size_t>(r * 36 + j)];
    }
    const std::vector<double> by_residue = cc::rama_score_by_residue(state, core);
    const double summed = std::accumulate(by_residue.begin(), by_residue.end(), 0.0);
    const double total = cc::rama_score_state(state, core);
    check(by_residue.size() == static_cast<std::size_t>(model.n_res), "per-residue Rama vector length");
    check(std::abs(summed - total) < 1e-9, "per-residue Rama should sum to total Rama");
}

void test_disulfide_spline_assets(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["CYS", "GLY", "ALA", "CYS", "GLY", "ALA"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "disulfides": [[1, 4]],
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(core.compute_disulfide, "disulfide scoring should be active");
    check(std::isfinite(core.disulfide.CaCbCb.eval(90.0)), "CaCbCb spline eval finite");
    check(std::isfinite(core.disulfide.CaCbCbCa.eval(180.0)), "CaCbCbCa spline eval finite");
    check(std::isfinite(core.disulfide.NCaCaC.eval(180.0)), "NCaCaC spline eval finite");
}

void test_middle_root_coordinate_builder(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["SAR", "ALA", "GLY", "PRO", "CYS", "ALA", "GLY", "ALA", "PRO", "CYS", "ALA"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);

    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    const int root = core.n_res / 2;
    check(root == 5, "11-residue peptide should use residue 6 as middle root");
    check_close(distance(coordinates[static_cast<std::size_t>(core.N[root])], {0, 0, 0}), 0.0, 1e-12,
                "middle-root N should be at origin");

    LegacyBackbone legacy = build_legacy_amide_backbone(state, core);
    check_close(geom.cyc, legacy.geom.cyc, 1e-9, "middle-root closure score should match legacy N-to-C closure");
    for (int r = 0; r < core.n_res; ++r) {
        for (int atom : {core.N[r], core.CA[r], core.C[r]}) {
            const cc::Vec3 expected = mat_transpose_vec_test(legacy.root_frame,
                                                             sub(legacy.coordinates[static_cast<std::size_t>(atom)],
                                                                 legacy.root_N));
            check_close(distance(coordinates[static_cast<std::size_t>(atom)], expected), 0.0, 1e-9,
                        "middle-root backbone coordinates should match legacy builder after frame alignment");
        }
    }
}

void test_middle_root_even_residue_count(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "GLY", "ALA", "GLY", "ALA", "GLY", "ALA", "GLY", "ALA", "GLY"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;
    const int root = core.n_res / 2;
    check(root == 5, "10-residue peptide should use residue 6 as upper-middle root");
    check_close(distance(coordinates[static_cast<std::size_t>(core.N[root])], {0, 0, 0}), 0.0, 1e-12,
                "even middle-root N should be at origin");
}

void test_middle_root_preserves_internal_torsions(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "GLY", "PRO", "ALA", "CYS", "SAR", "ALA", "GLY"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;

    for (int r = 0; r < core.n_res; ++r) {
        const cc::Vec3 N = coordinates[static_cast<std::size_t>(core.N[r])];
        const cc::Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
        const cc::Vec3 C = coordinates[static_cast<std::size_t>(core.C[r])];
        check_close(distance(N, CA), core.geom.NCa[r], 1e-10, "N-CA length");
        check_close(distance(CA, C), core.geom.CaC[r], 1e-10, "CA-C length");
        check_close(angle3(N, CA, C), core.geom.NCaC[r], 1e-10, "N-CA-C angle");
        if (r > 0) {
            const cc::Vec3 Cprev = coordinates[static_cast<std::size_t>(core.C[r - 1])];
            check_close(distance(Cprev, N), core.geom.CN[r - 1], 1e-10, "C-N length");
            check_close(angle3(Cprev, N, CA), core.geom.CNCa[r], 1e-10, "C-N-CA angle");
            check_angle_close(-torsion4(Cprev, N, CA, C), state.phi[static_cast<std::size_t>(r)], 1e-10, "phi torsion");
        }
        if (r < core.n_res - 1) {
            const cc::Vec3 Nnext = coordinates[static_cast<std::size_t>(core.N[r + 1])];
            const cc::Vec3 CAnext = coordinates[static_cast<std::size_t>(core.CA[r + 1])];
            check_close(angle3(CA, C, Nnext), core.geom.CaCN[r], 1e-10, "CA-C-N angle");
            check_angle_close(-torsion4(N, CA, C, Nnext), state.psi[static_cast<std::size_t>(r)], 1e-10, "psi torsion");
            check_angle_close(-torsion4(CA, C, Nnext, CAnext), state.omega[static_cast<std::size_t>(r + 1)], 1e-10,
                              "omega torsion");
        }
    }
}

void test_middle_root_thioether_coordinate_builder(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "PRO", "GLY", "SAR", "GLY", "ALA", "PRO", "GLY", "CYS"],
      "d_positions": [6, 7],
      "n_methyl_positions": [6],
      "cyclization": {"type": "thioether", "thioether_res": 9},
      "disulfides": [],
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);

    const int root = core.n_res / 2;
    check_close(distance(coordinates[static_cast<std::size_t>(core.N[root])], {0, 0, 0}), 0.0, 1e-12,
                "thioether middle-root N should be at origin");
    check_close(distance(coordinates[static_cast<std::size_t>(core.linker_CO)],
                         coordinates[static_cast<std::size_t>(core.N[0])]),
                core.linker_CoN, 1e-10, "thioether CO-N1 length");
    check_close(distance(coordinates[static_cast<std::size_t>(core.linker_CP2)],
                         coordinates[static_cast<std::size_t>(core.linker_CO)]),
                core.linker_CpCo, 1e-10, "thioether CP2-CO length");
    check_close(distance(geom.virtual_S, coordinates[static_cast<std::size_t>(core.linker_CP2)]),
                core.linker_SCp, 1e-10, "thioether virtual S-CP2 length");
    check(std::isfinite(geom.cyc), "thioether middle-root closure should be finite");

    for (int r = 0; r < core.n_res; ++r) {
        const cc::Vec3 N = coordinates[static_cast<std::size_t>(core.N[r])];
        const cc::Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
        const cc::Vec3 C = coordinates[static_cast<std::size_t>(core.C[r])];
        check_close(distance(N, CA), core.geom.NCa[r], 1e-10, "thioether N-CA length");
        check_close(distance(CA, C), core.geom.CaC[r], 1e-10, "thioether CA-C length");
        if (r > 0) {
            const cc::Vec3 Cprev = coordinates[static_cast<std::size_t>(core.C[r - 1])];
            check_close(distance(Cprev, N), core.geom.CN[r - 1], 1e-10, "thioether C-N length");
        }
    }
}

void test_closing_omega_from_coordinates()
{
    cc::Runtime core;
    core.n_res = 2;
    core.CA = {0, 3};
    core.C = {4, 1};
    core.N = {2, 5};

    std::vector<cc::Vec3> coordinates(6);
    coordinates[3] = {0.0, 1.0, 0.0};   // last CA
    coordinates[1] = {0.0, 0.0, 0.0};   // last C
    coordinates[2] = {1.0, 0.0, 0.0};   // first N
    coordinates[0] = {1.0, -1.0, 0.0};  // first CA, trans
    double omega = cc::amide_closing_omega_from_coordinates(coordinates, core);
    check(std::abs(std::abs(omega) - cc::kPi) < 1e-14, "closing omega trans");

    coordinates[0] = {1.0, 1.0, 0.0}; // first CA, cis
    omega = cc::amide_closing_omega_from_coordinates(coordinates, core);
    check(std::abs(omega) < 1e-14, "closing omega cis");

    coordinates[0] = {1.0, 0.0, 1.0}; // non-planar case checks the sign convention
    omega = cc::amide_closing_omega_from_coordinates(coordinates, core);
    check(std::abs(omega - 0.5 * cc::kPi) < 1e-14, "closing omega sign");
}

} // namespace

int main(int argc, char** argv)
{
    try {
        fs::path asset_dir = argc > 1 ? fs::path(argv[1]) : fs::path("assets/v1");
        test_wrap_angle();
        test_seed();
        test_config_defaults();
        test_model(asset_dir);
        test_no_cyclization_mode(asset_dir);
        test_native_perturbation_initialization(asset_dir);
        test_perturbation_scoring_and_criteria(asset_dir);
        test_public_residue_resolution(asset_dir);
        test_cyclosporine_rama_metadata(asset_dir);
        test_rama_by_residue_sum(asset_dir);
        test_disulfide_spline_assets(asset_dir);
        test_middle_root_coordinate_builder(asset_dir);
        test_middle_root_even_residue_count(asset_dir);
        test_middle_root_preserves_internal_torsions(asset_dir);
        test_middle_root_thioether_coordinate_builder(asset_dir);
        test_closing_omega_from_coordinates();
        std::cout << "unit tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << "unit test failure: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
