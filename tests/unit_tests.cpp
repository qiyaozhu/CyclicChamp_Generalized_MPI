#include "cyclicchamp.hpp"
#include "io.hpp"
#include "kernel_functions/coordinates.hpp"
#include "kernel_functions/proposal.hpp"
#include "kernel_functions/rama.hpp"
#include "scoring.hpp"
#include "target_grid.hpp"
#include "target_sampling.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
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

std::string read_rama_text_field(const fs::path& path, const std::string& field)
{
    std::ifstream in(path);
    if (!in) throw std::runtime_error("could not open Rama table " + path.string());
    std::string token;
    while (in >> token) {
        if (token == field) {
            std::string value;
            in >> value;
            return value;
        }
    }
    throw std::runtime_error("missing " + field + " in " + path.string());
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

struct ForwardReferenceBackbone {
    std::vector<cc::Vec3> coordinates;
    cc::CoordinateGeometry geom;
    cc::Mat3 root_frame;
    cc::Vec3 root_N;
};

ForwardReferenceBackbone build_forward_reference_amide_backbone(const cc::State& state,
                                                                 const cc::Runtime& core)
{
    ForwardReferenceBackbone out;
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

#include "configuration_tests.inc"
#include "coordinates_model_tests.inc"
#include "perturbation_tests.inc"
#include "target_grid_tests.inc"
#include "scoring_sampling_tests.inc"

int main(int argc, char** argv)
{
    try {
        fs::path asset_dir = argc > 1 ? fs::path(argv[1]) : fs::path("assets/v1");
        test_wrap_angle();
        test_seed();
        test_config_defaults();
        test_mode_matrix_and_cli_overrides();
        test_model(asset_dir);
        test_no_cyclization_mode(asset_dir);
        test_native_perturbation_initialization(asset_dir);
        test_native_perturbation_score_only_rama(asset_dir);
        test_perturbation_scoring_and_criteria(asset_dir);
        test_target_independent_perturbation_backbone_terms(asset_dir);
        test_amide_source_full_chain_thioether_torsions(asset_dir);
        test_thioether_source_full_chain_amide_torsions(asset_dir);
        test_public_residue_resolution(asset_dir);
        test_cyclosporine_rama_metadata(asset_dir);
        test_rama_by_residue_sum(asset_dir);
        test_disulfide_spline_assets(asset_dir);
        test_middle_root_coordinate_builder(asset_dir);
        test_middle_root_even_residue_count(asset_dir);
        test_middle_root_preserves_internal_torsions(asset_dir);
        test_middle_root_thioether_coordinate_builder(asset_dir);
        test_closing_omega_from_coordinates();
        test_target_pdb_processing(asset_dir);
        test_target_probe_and_atom_mappings(asset_dir);
        test_target_fragment_placement_helpers(asset_dir);
        test_target_score_aggregation_and_criteria();
        test_accepted_trajectory_output(asset_dir);
        test_results_csv_schema();
        test_failed_trajectory_skips_best_output(asset_dir);
        test_failed_half_chain_initialization_skips_best_output(asset_dir);
        test_target_grid_construction_and_interpolation();
        test_target_boundary_wall();
        test_target_reward_and_exclusions(asset_dir);
        test_target_cache_roundtrip_and_rebuild(asset_dir);
        std::cout << "unit tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << "unit test failure: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
