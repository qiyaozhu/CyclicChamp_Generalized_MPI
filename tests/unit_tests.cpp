#include "cyclicchamp.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>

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
    check(std::abs(cfg.weights.rama - 0.2) < 1e-14, "default Rama weight");
    check(std::abs(cfg.weights.disulfide - 12.0) < 1e-14, "default disulfide weight");
    check(std::abs(cfg.schedule.k0 - 0.4) < 1e-14, "default phi/psi proposal radius");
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
        const double expected_cutoff = (rama_template == "NALA" || rama_template == "DNALA") ? 4.0 : 8.0;
        check(std::abs(read_rama_cutoff(asset_dir / "RamaMap" / table) - expected_cutoff) < 1e-14,
              "cyclosporine Rama allowed cutoffs should match MATLAB tables");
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
        test_cyclosporine_rama_metadata(asset_dir);
        test_rama_by_residue_sum(asset_dir);
        test_disulfide_spline_assets(asset_dir);
        test_closing_omega_from_coordinates();
        std::cout << "unit tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << "unit test failure: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
