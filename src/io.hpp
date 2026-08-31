// Declares structure readers and result writers shared by the sampler and public facade. The interfaces
// keep native-reference loading, PDB output, trajectory traces, CSV rows, and manifests consistent.
#pragma once

#include "target_grid.hpp"
#include "types.hpp"

#include <filesystem>
#include <fstream>
#include <string>

namespace cc {

// Native input and final run-level outputs.
NativeReference build_native_reference(const Config& config, const Model& model, const Runtime& core);
std::string result_csv_header();
std::string result_to_csv_row(const TrajectoryResult& result);
void write_pdb(const std::vector<Vec3>& coordinates,
               const Model& model,
               const std::filesystem::path& filename);
void write_complex_pdb(const std::vector<Vec3>& peptide_coordinates,
                       const Model& model,
                       const TargetGridData& target,
                       const std::filesystem::path& filename);
void write_manifest(const Config& config,
                    const Model& model,
                    const Runtime& runtime,
                    int mpi_size,
                    std::uint64_t global_seed,
                    const std::filesystem::path& filename);

// Optional multi-model trace of initialized and accepted sampling states.
class AcceptedTrajectoryWriter {
public:
    AcceptedTrajectoryWriter(const std::filesystem::path& filename,
                             const Model& model,
                             const TargetGridData* target = nullptr);
    ~AcceptedTrajectoryWriter();
    AcceptedTrajectoryWriter(const AcceptedTrajectoryWriter&) = delete;
    AcceptedTrajectoryWriter& operator=(const AcceptedTrajectoryWriter&) = delete;

    void write_frame(const std::vector<Vec3>& coordinates,
                     const Scores& scores,
                     const std::string& stage,
                     int step,
                     int attempt = 0);
    void write_frame_subset(const std::vector<Vec3>& coordinates,
                            const std::vector<int>& atom_indices,
                            const Scores& scores,
                            const std::string& stage,
                            int step,
                            int attempt = 0);
    void finish();
    int frame_count() const { return frame_count_; }

private:
    std::ofstream out_;
    const Model* model_ = nullptr;
    const TargetGridData* target_ = nullptr;
    int frame_count_ = 0;
    bool finished_ = false;

    void write_selected_frame(const std::vector<Vec3>& coordinates,
                              const std::vector<int>* atom_indices,
                              const Scores& scores,
                              const std::string& stage,
                              int step,
                              int attempt);
};

} // namespace cc
