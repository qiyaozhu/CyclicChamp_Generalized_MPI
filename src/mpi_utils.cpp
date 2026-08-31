// Implements MPI startup, synchronized configuration loading, and reproducible seed selection. Both executables
// use these helpers so failures, broadcasts, and rank-zero responsibilities follow the same conventions.
#include "mpi_utils.hpp"

#include "config.hpp"
#include "utility.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <fstream>
#include <limits>
#include <sstream>

namespace cc {

// MPI lifecycle wrappers provide one initialization level and one error path for both executables.
MpiWorld initialize_mpi(int& argc, char**& argv)
{
    MPI_Init(&argc, &argv);
    MpiWorld world;
    MPI_Comm_rank(MPI_COMM_WORLD, &world.rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world.size);
    return world;
}

void finalize_mpi()
{
    MPI_Finalize();
}

void abort_mpi(int error_code)
{
    MPI_Abort(MPI_COMM_WORLD, error_code);
}

// Strings are length-prefixed and broadcast in chunks so configuration text is not limited by MPI's int count.
void broadcast_string(std::string& text, int root, MPI_Comm communicator)
{
    std::uint64_t size = text.size();
    MPI_Bcast(&size, 1, MPI_UINT64_T, root, communicator);
    require(size <= std::numeric_limits<std::size_t>::max(), "MPI string is too large");
    text.resize(static_cast<std::size_t>(size));
    std::size_t offset = 0;
    while (offset < text.size()) {
        const int count = static_cast<int>(std::min<std::size_t>(text.size() - offset, INT_MAX));
        MPI_Bcast(text.data() + offset, count, MPI_CHAR, root, communicator);
        offset += static_cast<std::size_t>(count);
    }
}

// Rank zero reads bytes from disk; every rank then performs the same parse, override, path resolution, and validation.
Config load_resolved_config_mpi(const std::string& config_path,
                                const CliOptions& options,
                                int rank,
                                MPI_Comm communicator)
{
    std::string text;
    if (rank == 0) {
        require(!config_path.empty(), "--config is required");
        std::ifstream input(config_path);
        if (!input) throw Error("Could not open config file: " + config_path);
        std::ostringstream buffer;
        buffer << input.rdbuf();
        text = buffer.str();
    }
    broadcast_string(text, 0, communicator);
    Config config = parse_config_json(text);
    apply_cli_overrides(config, options);
    resolve_config_paths(config, config_path, options);
    config.asset_dir = resolve_asset_dir(config.asset_dir).string();
    validate_config(config);
    return config;
}

// Generate an unspecified seed once on rank zero and broadcast it so derived trajectory streams are reproducible.
std::uint64_t resolve_mpi_seed(std::optional<std::uint64_t> configured_seed,
                               int rank,
                               MPI_Comm communicator)
{
    unsigned long long wire = static_cast<unsigned long long>(configured_seed.value_or(0));
    if (rank == 0 && !configured_seed) {
        wire = static_cast<unsigned long long>(
            std::chrono::high_resolution_clock::now().time_since_epoch().count());
    }
    MPI_Bcast(&wire, 1, MPI_UNSIGNED_LONG_LONG, 0, communicator);
    return static_cast<std::uint64_t>(wire);
}

} // namespace cc
