// Provides the standalone MPI utility for building and validating a reusable target-grid cache. It exercises
// the same cache, broadcast, and node-shared-memory paths used by the sampler before reporting grid metadata.
#include "cyclicchamp.hpp"
#include "mpi_utils.hpp"
#include "target_grid.hpp"
#include "target_grid_mpi.hpp"
#include "utility.hpp"

#include <mpi.h>

#include <filesystem>
#include <iomanip>
#include <iostream>
#include <optional>

namespace fs = std::filesystem;

namespace {

// This utility has a deliberately small CLI layered on the sampler's canonical configuration and path handling.
struct Options {
    std::string config;
    std::optional<std::string> assets;
    std::optional<fs::path> cache;
    bool force = false;
    bool help = false;
};

Options parse_options(int argc, char** argv)
{
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        auto value = [&]() {
            if (i + 1 >= argc) throw cc::Error("Missing value for " + arg);
            return std::string(argv[++i]);
        };
        if (arg == "--config") options.config = value();
        else if (arg == "--assets") options.assets = value();
        else if (arg == "--cache") options.cache = value();
        else if (arg == "--force") options.force = true;
        else if (arg == "--help" || arg == "-h") options.help = true;
        else throw cc::Error("Unknown argument: " + arg);
    }
    return options;
}

std::string usage()
{
    return "Usage: cyclicchamp_target_grid --config config.json [--assets assets/v1] "
           "[--cache path.ccgrid] [--force]\n";
}

} // namespace

int main(int argc, char** argv)
{
    const cc::MpiWorld world = cc::initialize_mpi(argc, argv);
    const int rank = world.rank;
    try {
        const Options options = parse_options(argc, argv);
        if (options.help) {
            if (rank == 0) std::cout << usage();
            cc::finalize_mpi();
            return 0;
        }
        if (options.config.empty()) throw cc::Error("--config is required");

        cc::CliOptions path_options;
        if (options.assets) {
            path_options.asset_dir = *options.assets;
        }
        const cc::Config config = cc::load_resolved_config_mpi(
            options.config, path_options, rank);
        if (!config.target_binding_configured) {
            throw cc::Error("cyclicchamp_target_grid requires a target_binding section");
        }
        const fs::path asset_dir = config.asset_dir;
        const cc::Model model = cc::build_model(config, asset_dir);
        cc::reward_eligible_ca_atoms(model);

        fs::path pdb_path = cc::target_structure_pdb(config);
        std::string pdb_path_text = rank == 0 ? pdb_path.string() : std::string{};
        cc::broadcast_string(pdb_path_text, 0);
        pdb_path = pdb_path_text;

        // Rank zero owns cache lifecycle; all ranks participate in the same shared-memory distribution used in runs.
        std::optional<cc::TargetGridCacheResult> owned;
        if (rank == 0) {
            const fs::path* cache_pointer = options.cache ? &*options.cache : nullptr;
            owned = cc::load_or_build_target_grid(pdb_path, config.target_binding, model, asset_dir,
                                                  cache_pointer, options.force,
                                                  cc::target_structure_chain(config));
            for (const std::string& warning : owned->grid.warnings) {
                std::cerr << "target PDB warning: " << warning << '\n';
            }
        }
        {
            cc::SharedTargetGrid shared = cc::share_target_grid(rank == 0 ? &owned->grid : nullptr, MPI_COMM_WORLD);
            const cc::TargetGridData& grid = shared.metadata();
            if (rank == 0) {
                std::cout << "target grid " << (owned->rebuilt ? "built" : "loaded")
                          << " cache=" << owned->path << '\n';
                if (owned->rebuilt) std::cout << "reason=" << owned->rebuild_reason << '\n';
                std::cout << "atoms=" << grid.target_atoms.size()
                          << " targets=" << grid.target_ca.size()
                          << " channels=" << grid.probes.size()
                          << " dimensions=" << grid.nx << 'x' << grid.ny << 'x' << grid.nz
                          << " spacing=" << grid.spacing << '\n';
                std::cout << std::setprecision(8)
                          << "center_translation=" << grid.center_translation.x << ','
                          << grid.center_translation.y << ',' << grid.center_translation.z << '\n';
                std::cout << "shared_payload_bytes=" << grid.value_count() * sizeof(float) << '\n';
            }
        }
    } catch (const std::exception& error) {
        std::cerr << "rank " << rank << " error: " << error.what() << '\n';
        cc::abort_mpi(1);
        return 1;
    }
    cc::finalize_mpi();
    return 0;
}
