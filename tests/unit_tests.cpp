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
      "sequence": ["GLY", "ALA", "DALA", "SAR", "PRO", "GLY"],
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
        test_closing_omega_from_coordinates();
        std::cout << "unit tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << "unit test failure: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
