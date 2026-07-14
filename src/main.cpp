// MPI executable entry point: distribute trajectories, gather results, write outputs.
#include "cyclicchamp.hpp"
#include "kernel_functions/proposal.hpp"
#include "utility.hpp"

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

std::string read_config_on_rank0(const std::string& path, int rank)
{
    if (rank != 0) return {};
    if (path.empty()) throw std::runtime_error("--config is required");
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Could not open config file: " + path);
    std::ostringstream buffer;
    buffer << in.rdbuf();
    return buffer.str();
}

void broadcast_string(std::string& text, int root)
{
    int length = static_cast<int>(text.size());
    MPI_Bcast(&length, 1, MPI_INT, root, MPI_COMM_WORLD);
    text.resize(static_cast<std::size_t>(length));
    MPI_Bcast(text.data(), length, MPI_CHAR, root, MPI_COMM_WORLD);
}

std::uint64_t default_seed()
{
    return static_cast<std::uint64_t>(
        std::chrono::high_resolution_clock::now().time_since_epoch().count());
}

std::string gather_rows(const std::string& local_rows, int rank, int size)
{
    int local_len = static_cast<int>(local_rows.size());
    std::vector<int> lengths;
    if (rank == 0) lengths.resize(static_cast<std::size_t>(size));
    MPI_Gather(&local_len, 1, MPI_INT, rank == 0 ? lengths.data() : nullptr, 1, MPI_INT, 0, MPI_COMM_WORLD);

    std::vector<int> displs;
    std::string gathered;
    if (rank == 0) {
        displs.resize(static_cast<std::size_t>(size));
        int total = 0;
        for (int i = 0; i < size; ++i) {
            displs[static_cast<std::size_t>(i)] = total;
            total += lengths[static_cast<std::size_t>(i)];
        }
        gathered.resize(static_cast<std::size_t>(total));
    }
    MPI_Gatherv(local_rows.data(), local_len, MPI_CHAR,
                rank == 0 ? gathered.data() : nullptr,
                rank == 0 ? lengths.data() : nullptr,
                rank == 0 ? displs.data() : nullptr,
                MPI_CHAR, 0, MPI_COMM_WORLD);
    return gathered;
}

int parse_trajectory_id(const std::string& row)
{
    const auto pos = row.find(',');
    return std::stoi(row.substr(0, pos));
}

std::string parse_mode(const std::string& row)
{
    const auto first = row.find(',');
    if (first == std::string::npos) return "";
    const auto second = row.find(',', first + 1);
    if (second == std::string::npos) return "";
    return row.substr(first + 1, second - first - 1);
}

int mode_sort_key(const std::string& row)
{
    const std::string mode = parse_mode(row);
    if (mode == "energy") return 0;
    if (mode == "rmsd") return 1;
    return 2;
}

std::vector<std::string> split_lines(const std::string& text)
{
    std::vector<std::string> lines;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty()) lines.push_back(line);
    }
    return lines;
}

cc::Config make_perturbation_runtime_config(const cc::Config& config)
{
    cc::Config out = config;
    out.num_trajectories = config.perturbation.num_trajectories.value_or(config.num_trajectories);
    out.steps = config.perturbation.steps;
    out.schedule.phi_psi_k0 = config.perturbation.phi_psi_k0;
    out.weights.hbond = 0.0;
    out.weights.rama = 0.0;
    out.criteria.hbond_count = 0;
    out.criteria.rama_factor = std::numeric_limits<double>::infinity();
    return out;
}

} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    try {
        cc::CliOptions cli = cc::parse_cli(argc, argv);
        if (cli.help) {
            if (rank == 0) std::cout << cc::usage();
            MPI_Finalize();
            return 0;
        }

        // Rank 0 reads the config file once; all ranks then parse identical
        // canonical text before applying the same CLI overrides.
        std::string config_text = read_config_on_rank0(cli.config_path, rank);
        broadcast_string(config_text, 0);

        cc::Config config = cc::parse_config_json(config_text);
        cc::apply_cli_overrides(config, cli);

        unsigned long long seed_wire = static_cast<unsigned long long>(config.seed.value_or(0));
        if (rank == 0 && !config.seed) seed_wire = static_cast<unsigned long long>(default_seed());
        MPI_Bcast(&seed_wire, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
        std::uint64_t seed = static_cast<std::uint64_t>(seed_wire);
        config.seed = seed;

        fs::path asset_dir = cc::resolve_asset_dir(config.asset_dir);
        config.asset_dir = asset_dir.string();
        cc::validate_config(config);

        cc::Model model = cc::build_model(config, asset_dir);
        cc::Config energy_config = config;
        cc::Runtime core = cc::build_runtime(model, energy_config, asset_dir);
        cc::NativeReference native_ref = cc::build_native_reference(config, model);
        std::optional<cc::Config> perturb_config;
        std::optional<cc::Runtime> perturb_core;
        std::optional<cc::State> native_state;
        if (config.perturbation.enabled) {
            perturb_config = make_perturbation_runtime_config(config);
            perturb_core = cc::build_runtime(model, *perturb_config, asset_dir);
            native_state = cc::native_state_from_reference(native_ref, *perturb_core);
        }

        if (rank == 0) {
            fs::create_directories(config.outdir);
            cc::write_manifest(config, model, size, seed, fs::path(config.outdir) / "run_manifest.json");
            if (config.verbose) {
                std::ostringstream internal_sequence;
                for (std::size_t i = 0; i < model.sequence.size(); ++i) {
                    if (i != 0) internal_sequence << ' ';
                    internal_sequence << model.sequence[i];
                }
                std::cerr << "cyclicchamp_sampler ranks=" << size
                          << " trajectories=" << energy_config.num_trajectories
                          << " steps=" << energy_config.steps
                          << " atoms=" << model.n_atoms
                          << " residues=" << model.n_res
                          << " seed=" << seed
                          << " internal_sequence=" << internal_sequence.str() << "\n";
                if (perturb_config) {
                    std::cerr << "perturbation trajectories=" << perturb_config->num_trajectories
                              << " steps=" << perturb_config->steps
                              << " initial_torsion_perturb="
                              << perturb_config->perturbation.initial_torsion_perturb
                              << " phi_psi_k0=" << cc::rad2deg(perturb_config->perturbation.phi_psi_k0)
                              << " rmsd_weight=" << perturb_config->perturbation.rmsd_weight
                              << " rmsd_criteria=" << perturb_config->perturbation.rmsd_criteria << "\n";
                }
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);
        fs::create_directories(config.outdir);

        std::ostringstream local_rows;
        for (int trajectory_id = rank + 1; trajectory_id <= energy_config.num_trajectories; trajectory_id += size) {
            cc::TrajectoryResult result = cc::run_trajectory(trajectory_id, rank, energy_config, model, core, native_ref);
            // results.csv is intentionally success-only; verbose mode still
            // reports failed trajectories on stderr for diagnostics.
            if (result.has_candidate) local_rows << cc::result_to_csv_row(result);
            if (config.verbose) {
                std::cerr << "rank=" << rank << " mode=energy trajectory=" << trajectory_id
                          << " accept=" << result.accept_count
                          << " candidate=" << (result.has_candidate ? 1 : 0)
                          << " total=" << result.scores.total << "\n";
            }
        }
        if (perturb_config && perturb_core && native_state) {
            for (int trajectory_id = rank + 1; trajectory_id <= perturb_config->num_trajectories; trajectory_id += size) {
                cc::TrajectoryResult result = cc::run_perturbation_trajectory(trajectory_id, rank, *perturb_config,
                                                                              model, *perturb_core, native_ref,
                                                                              *native_state);
                if (result.has_candidate) local_rows << cc::result_to_csv_row(result);
                if (config.verbose) {
                    std::cerr << "rank=" << rank << " mode=rmsd trajectory=" << trajectory_id
                              << " accept=" << result.accept_count
                              << " candidate=" << (result.has_candidate ? 1 : 0)
                              << " total=" << result.scores.total
                              << " rmsd=" << result.scores.rmsd << "\n";
                }
            }
        }

        std::string gathered = gather_rows(local_rows.str(), rank, size);
        if (rank == 0) {
            std::vector<std::string> rows = split_lines(gathered);
            std::sort(rows.begin(), rows.end(), [](const std::string& a, const std::string& b) {
                const int mode_a = mode_sort_key(a);
                const int mode_b = mode_sort_key(b);
                if (mode_a != mode_b) return mode_a < mode_b;
                return parse_trajectory_id(a) < parse_trajectory_id(b);
            });
            std::ofstream out(fs::path(config.outdir) / "results.csv");
            if (!out) throw std::runtime_error("Could not open results.csv for writing");
            out << cc::result_csv_header();
            for (const std::string& row : rows) out << row << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << " error: " << e.what() << "\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }

    MPI_Finalize();
    return 0;
}
