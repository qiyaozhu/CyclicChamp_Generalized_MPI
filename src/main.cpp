// Runs one resolved CyclicChamp workflow across MPI ranks and gathers its trajectory results. Rank zero owns
// user-facing setup and output, while independent trajectories are distributed deterministically to workers.
#include "cyclicchamp.hpp"
#include "kernel_functions/proposal.hpp"
#include "mpi_utils.hpp"
#include "target_grid.hpp"
#include "target_grid_mpi.hpp"
#include "target_sampling.hpp"

#include <mpi.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {
// Result-gathering helpers collect variable-length CSV rows from each rank, then restore trajectory order on rank 0.
std::string gather_rows(const std::string& local_rows, int rank, int size)
{
    const int local_length = static_cast<int>(local_rows.size());
    std::vector<int> lengths;
    if (rank == 0) lengths.resize(static_cast<std::size_t>(size));
    MPI_Gather(&local_length, 1, MPI_INT,
               rank == 0 ? lengths.data() : nullptr, 1, MPI_INT, 0, MPI_COMM_WORLD);

    std::vector<int> displacements;
    std::string gathered;
    if (rank == 0) {
        displacements.resize(static_cast<std::size_t>(size));
        int total = 0;
        for (int i = 0; i < size; ++i) {
            displacements[static_cast<std::size_t>(i)] = total;
            total += lengths[static_cast<std::size_t>(i)];
        }
        gathered.resize(static_cast<std::size_t>(total));
    }
    MPI_Gatherv(local_rows.data(), local_length, MPI_CHAR,
                rank == 0 ? gathered.data() : nullptr,
                rank == 0 ? lengths.data() : nullptr,
                rank == 0 ? displacements.data() : nullptr,
                MPI_CHAR, 0, MPI_COMM_WORLD);
    return gathered;
}

std::vector<std::string> split_lines(const std::string& text)
{
    std::vector<std::string> lines;
    std::istringstream input(text);
    std::string line;
    while (std::getline(input, line)) if (!line.empty()) lines.push_back(line);
    return lines;
}

int trajectory_id_from_row(const std::string& row)
{
    return std::stoi(row.substr(0, row.find(',')));
}

void print_run_summary(const cc::Config& config,
                       const cc::Model& model,
                       int mpi_size,
                       std::uint64_t seed)
{
    std::ostringstream sequence;
    for (std::size_t i = 0; i < model.output_sequence.size(); ++i) {
        if (i) sequence << '-';
        sequence << model.output_sequence[i];
    }
    std::cerr << "cyclicchamp_sampler mode=" << cc::run_mode_name(config.mode)
              << " target=" << (config.target_binding_configured ? "enabled" : "disabled")
              << " trajectories=" << config.num_trajectories
              << " steps=" << config.steps
              << " ranks=" << mpi_size
              << " seed=" << seed
              << " sequence=" << sequence.str();
    if (cc::is_perturbation_mode(config.mode)) {
        std::cerr << " native=" << config.perturbation.native_pdb
                  << " design_chain=B";
        if (config.target_binding_configured) {
            std::cerr << " target_chain=A";
        }
        std::cerr
                  << " initial_torsion_perturb="
                  << config.perturbation.initial_torsion_perturb
                  << " rmsd=" << (config.perturbation.rmsd ? "enabled" : "disabled");
        if (config.perturbation.rmsd) {
            std::cerr << " rmsd_weight=" << config.perturbation.rmsd->weight
                      << " rmsd_maximum=" << config.perturbation.rmsd->maximum;
        }
    }
    std::cerr << '\n';
}
} // namespace

int main(int argc, char** argv)
{
    const cc::MpiWorld world = cc::initialize_mpi(argc, argv);
    const int rank = world.rank;
    const int size = world.size;

    try {
        const cc::CliOptions cli = cc::parse_cli(argc, argv);
        if (cli.help) {
            if (rank == 0) std::cout << cc::usage();
            cc::finalize_mpi();
            return 0;
        }

        // Every rank receives the same resolved configuration and seed before immutable model/runtime construction.
        cc::Config resolved = cc::load_resolved_config_mpi(cli.config_path, cli, rank);
        const std::uint64_t seed = cc::resolve_mpi_seed(resolved.seed, rank);
        resolved.seed = seed;
        const cc::Config config = std::move(resolved);
        const cc::RunSpecification spec = cc::derive_run_spec(config);
        const fs::path asset_dir = config.asset_dir;
        const cc::Model model = cc::build_model(config, asset_dir);
        const cc::Runtime core = cc::build_runtime(model, config, asset_dir);

        // Perturbation setup extracts one native torsion state shared by all independently randomized trajectories.
        std::optional<cc::NativeReference> native_reference;
        std::optional<cc::State> native_state;
        if (spec.perturbation) {
            native_reference = cc::build_native_reference(config, model, core);
            native_state = cc::native_state_from_reference(*native_reference, core);
        }

        if (cli.print_resolved_config) {
            if (rank == 0) std::cout << cc::resolved_config_json(config);
            cc::finalize_mpi();
            return 0;
        }
        if (cli.validate_config_only) {
            if (config.target_binding_configured) {
                const cc::TargetPdbData target = cc::read_target_pdb(
                    cc::target_structure_pdb(config), config.target_binding, asset_dir,
                    cc::target_structure_chain(config));
                (void)target;
                cc::reward_eligible_ca_atoms(model);
            }
            if (rank == 0) std::cout << "configuration valid\n";
            cc::finalize_mpi();
            return 0;
        }

        // Rank zero loads or builds the target grid; node-shared MPI storage exposes it to all sampling ranks.
        std::optional<cc::TargetGridCacheResult> owned_target_grid;
        std::optional<cc::SharedTargetGrid> shared_target_grid;
        std::optional<cc::TargetSamplingContext> target_context;
        if (spec.target_scoring) {
            if (rank == 0) {
                owned_target_grid = cc::load_or_build_target_grid(
                    cc::target_structure_pdb(config), config.target_binding,
                    model, asset_dir, nullptr, false,
                    cc::target_structure_chain(config));
                for (const std::string& warning : owned_target_grid->grid.warnings) {
                    std::cerr << "target PDB warning: " << warning << '\n';
                }
            }
            shared_target_grid.emplace(cc::share_target_grid(
                rank == 0 ? &owned_target_grid->grid : nullptr, MPI_COMM_WORLD));
            target_context.emplace(cc::build_target_sampling_context(
                shared_target_grid->view(), config, model));
        }

        // Target-bound perturbation recovers the source complex pose once and never invokes de novo placement.
        std::optional<cc::RigidPose> native_target_pose;
        if (spec.preserve_target_pose) {
            cc::require(target_context && native_state,
                        "Preserved target pose requires target and native initialization");
            const auto [native_local, geometry] = cc::build_general_coordinates(*native_state, core);
            (void)geometry;
            native_target_pose = cc::native_target_pose(
                native_local, *native_reference, *target_context, core);
        }

        if (rank == 0) {
            fs::create_directories(config.outdir);
            cc::write_manifest(config, model, core, size, seed,
                               fs::path(config.outdir) / "run_manifest.json");
            if (config.verbose) print_run_summary(config, model, size, seed);
        }
        MPI_Barrier(MPI_COMM_WORLD);
        fs::create_directories(config.outdir);

        // Static round-robin assignment makes trajectory IDs and seeds independent of MPI rank count.
        std::ostringstream local_rows;
        for (int trajectory_id = rank + 1;
             trajectory_id <= config.num_trajectories;
             trajectory_id += size) {
            cc::TrajectoryResult result;
            if (!spec.perturbation) {
                result = cc::run_trajectory(
                    trajectory_id, config, model, core,
                    target_context ? &*target_context : nullptr);
            } else {
                result = cc::run_perturbation_trajectory(
                    trajectory_id, config, model, core,
                    *native_reference, *native_state,
                    target_context ? &*target_context : nullptr,
                    native_target_pose ? &*native_target_pose : nullptr);
            }
            local_rows << cc::result_to_csv_row(result);
            if (config.verbose) {
                std::cerr << "rank=" << rank
                          << " mode=" << cc::run_mode_name(config.mode)
                          << " trajectory=" << trajectory_id
                          << " accept=" << result.accept_count
                          << " candidate=" << (result.has_candidate ? 1 : 0)
                          << " total=" << result.scores.total
                          << " rmsd=" << result.scores.rmsd << '\n';
            }
        }

        // Rank zero writes one deterministic, trajectory-sorted results table after all workers finish.
        std::string gathered = gather_rows(local_rows.str(), rank, size);
        if (rank == 0) {
            std::vector<std::string> rows = split_lines(gathered);
            std::sort(rows.begin(), rows.end(), [](const std::string& a, const std::string& b) {
                return trajectory_id_from_row(a) < trajectory_id_from_row(b);
            });
            std::ofstream output(fs::path(config.outdir) / "results.csv");
            if (!output) throw std::runtime_error("Could not open results.csv for writing");
            output << cc::result_csv_header();
            for (const std::string& row : rows) output << row << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << "rank " << rank << " error: " << error.what() << '\n';
        cc::abort_mpi(1);
        return 1;
    }

    cc::finalize_mpi();
    return 0;
}
