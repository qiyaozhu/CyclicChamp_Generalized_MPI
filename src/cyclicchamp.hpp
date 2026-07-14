// Public facade for the CyclicChamp sampler library.
#pragma once

#include "types.hpp"

namespace cc {

double wrap_angle(double angle);
std::uint64_t derive_trajectory_seed(std::uint64_t global_seed, int trajectory_id);
std::uint64_t derive_stream_trajectory_seed(std::uint64_t global_seed, int trajectory_id, std::uint64_t stream_id);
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
TrajectoryResult run_perturbation_trajectory(int trajectory_id,
                                             int rank,
                                             const Config& config,
                                             const Model& model,
                                             const Runtime& core,
                                             const NativeReference& native_ref,
                                             const State& native_state);

std::string result_csv_header();
std::string result_to_csv_row(const TrajectoryResult& result);
void write_pdb(const std::vector<Vec3>& coordinates, const Model& model, const std::filesystem::path& filename);
void write_manifest(const Config& config,
                    const Model& model,
                    int mpi_size,
                    std::uint64_t global_seed,
                    const std::filesystem::path& filename);

} // namespace cc
