// Declares node-shared MPI storage for an immutable target-grid payload. One rank per node receives voxel
// data, then exposes it through a shared-memory window to avoid a full grid copy on every worker.
#pragma once

#include "target_grid.hpp"

#include <mpi.h>

namespace cc {

class SharedTargetGrid {
public:
    SharedTargetGrid() = default;
    SharedTargetGrid(const SharedTargetGrid&) = delete;
    SharedTargetGrid& operator=(const SharedTargetGrid&) = delete;
    SharedTargetGrid(SharedTargetGrid&& other) noexcept;
    SharedTargetGrid& operator=(SharedTargetGrid&& other) noexcept;
    ~SharedTargetGrid();

    TargetGridView view() const;
    const TargetGridData& metadata() const { return metadata_; }

private:
    friend SharedTargetGrid share_target_grid(TargetGridData*, MPI_Comm);
    void reset() noexcept;

    TargetGridData metadata_;
    MPI_Comm node_comm_ = MPI_COMM_NULL;
    MPI_Comm leader_comm_ = MPI_COMM_NULL;
    MPI_Win window_ = MPI_WIN_NULL;
    const float* shared_values_ = nullptr;
};

// Global rank 0 supplies owned_grid; every other rank supplies nullptr. The
// root-owned float payload is released after it has entered shared storage.
SharedTargetGrid share_target_grid(TargetGridData* owned_grid, MPI_Comm world);

} // namespace cc
