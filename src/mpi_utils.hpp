// Shared MPI startup, configuration distribution, and seed resolution.
#pragma once

#include "config_types.hpp"

#include <mpi.h>

#include <cstdint>
#include <optional>
#include <string>

namespace cc {

struct MpiWorld {
    int rank = 0;
    int size = 1;
};

MpiWorld initialize_mpi(int& argc, char**& argv);
void finalize_mpi();
void abort_mpi(int error_code);
void broadcast_string(std::string& text, int root, MPI_Comm communicator = MPI_COMM_WORLD);
Config load_resolved_config_mpi(const std::string& config_path,
                                const CliOptions& options,
                                int rank,
                                MPI_Comm communicator = MPI_COMM_WORLD);
std::uint64_t resolve_mpi_seed(std::optional<std::uint64_t> configured_seed,
                               int rank,
                               MPI_Comm communicator = MPI_COMM_WORLD);

} // namespace cc
