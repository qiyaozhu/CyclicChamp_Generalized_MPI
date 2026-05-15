#include "cyclicchamp.hpp"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace fs = std::filesystem;

namespace {

void check(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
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
    check(a != b, "trajectory seeds must differ");
    check(a == c, "trajectory seeds must be deterministic");
}

void test_config_defaults()
{
    cc::Config cfg = cc::parse_config_json("{}");
    check(cfg.sequence.size() == 7, "default sequence length");
    check(cfg.num_trajectories == 10, "default trajectories");
    check(cfg.criteria.disulfide.has_value(), "criteria disulfide default");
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
    check(model.pdb_sequence[0] == "BMT", "noncanonical D PDB name is preserved");
    check(model.pdb_sequence[2] == "DVA", "canonical D PDB name uses Rosetta code");
    check(model.residues[2].rama_template == "VAL", "VAL Rama identity");
    check(model.residues[2].rama_mirror, "D VAL Rama mirroring");
    check(model.residues[2].omega_table == "valile", "VAL omega table");

    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(core.omega.table_code[2] == 3, "VAL/ILE omega table code");
    check(core.rama.mirror[2] != 0, "D VAL runtime Rama mirror");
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
        test_public_residue_resolution(asset_dir);
        test_disulfide_spline_assets(asset_dir);
        test_closing_omega_from_coordinates();
        std::cout << "unit tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << "unit test failure: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
