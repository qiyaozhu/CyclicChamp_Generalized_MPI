// Defines target-protein input, sequence-specific repulsion grids, and contact-reward evaluation. The grid
// replaces repeated peptide-target atom loops with interpolation during placement and full-chain sampling.
#pragma once

#include "types.hpp"

#include <cstdint>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace cc {

// Target atom types, parsed source data, cached voxel storage, and lightweight read-only views.
struct TargetProbe {
    double radius = 0.0;
    double well_depth = 0.0;
};

struct TargetAtom {
    int serial = 0;
    std::string record_name = "ATOM";
    std::string atom_name;
    std::string altloc;
    std::string residue_name;
    std::string chain;
    int residue_number = 0;
    std::string insertion_code;
    std::string original_element;
    double occupancy = 1.0;
    double b_factor = 0.0;
    std::string lj_kind;
    Vec3 coordinate;
    double radius = 0.0;
    double well_depth = 0.0;
    double scale = 0.5;
};

struct TargetPdbData {
    std::uint64_t source_hash = 0;
    std::vector<TargetAtom> atoms;
    std::vector<Vec3> target_ca;
    Vec3 center_translation;
    std::vector<std::string> warnings;
};

struct TargetGridData {
    static constexpr std::uint32_t schema_version = 2;

    std::uint64_t cache_key = 0;
    std::uint64_t source_hash = 0;
    Vec3 edge_min;
    Vec3 edge_max;
    Vec3 center_translation;
    double spacing = 1.0;
    double boundary_margin = 2.0;
    double boundary_edge_penalty = 50.0;
    std::uint32_t nx = 0;
    std::uint32_t ny = 0;
    std::uint32_t nz = 0;
    std::vector<TargetProbe> probes;
    std::vector<TargetAtom> target_atoms;
    std::vector<TargetResidueSelector> target_residues;
    std::vector<Vec3> target_ca;
    std::vector<std::string> warnings;
    std::vector<float> values;

    std::size_t cell_count() const;
    std::size_t value_count() const;
};

struct TargetGridView {
    const TargetGridData* metadata = nullptr;
    std::span<const float> values;
};

// Raw target objective terms and optional per-residue contact diagnostics.
struct TargetScoreResult {
    double target_rep = 0.0;
    double target_reward = 0.0;
    int contacts_above_threshold = 0;
    int contact_count = 0;
    std::vector<double> contacts;
};

struct TargetGridCacheResult {
    TargetGridData grid;
    std::filesystem::path path;
    bool rebuilt = false;
    std::string rebuild_reason;
};

// PDB preparation and peptide-specific probe selection.
TargetPdbData read_target_pdb(const std::filesystem::path& pdb_path,
                              const TargetBindingConfig& config,
                              const std::filesystem::path& asset_dir,
                              std::string_view source_chain = {});
std::vector<TargetProbe> peptide_target_probes(const Model& model);
std::vector<std::size_t> peptide_probe_channels(const Model& model,
                                                std::span<const TargetProbe> probes);
std::vector<int> reward_eligible_ca_atoms(const Model& model);

// Deterministic grid identity, construction, and read-only view creation.
std::uint64_t target_grid_cache_key(const TargetPdbData& target,
                                    const TargetBindingConfig& config,
                                    std::span<const TargetProbe> probes);
std::filesystem::path default_target_grid_cache_path(const std::filesystem::path& pdb_path,
                                                     std::uint64_t cache_key);

TargetGridData build_target_grid(const TargetPdbData& target,
                                 const TargetBindingConfig& config,
                                 std::span<const TargetProbe> probes,
                                 std::uint64_t cache_key);
TargetGridView view_target_grid(const TargetGridData& grid);

// Interpolated steric and smooth contact-reward evaluation.
double sample_target_repulsion(const TargetGridView& grid,
                               const Vec3& coordinate,
                               std::size_t probe_channel);
double target_boundary_wall(const TargetGridData& grid, const Vec3& coordinate);
TargetScoreResult score_target_binding(const TargetGridView& grid,
                                       const TargetBindingConfig& config,
                                       const Model& model,
                                       std::span<const Vec3> peptide_coordinates);
TargetScoreResult score_target_binding_subset(const TargetGridView& grid,
                                              const TargetBindingConfig& config,
                                              std::span<const Vec3> peptide_coordinates,
                                              std::span<const std::size_t> probe_channels,
                                              std::span<const int> atom_indices,
                                              std::span<const int> eligible_ca_atoms,
                                              bool include_contacts = false,
                                              double contact_threshold = 1.0);

// Centered target-frame transforms used by sampling and PDB output.
Vec3 target_to_original_frame(const TargetGridData& grid, const Vec3& centered);
Vec3 original_to_target_frame(const TargetGridData& grid, const Vec3& original);

// Validated cache lifecycle.
void write_target_grid_cache(const TargetGridData& grid, const std::filesystem::path& path);
TargetGridData read_target_grid_cache(const std::filesystem::path& path,
                                      std::uint64_t expected_cache_key);
TargetGridCacheResult load_or_build_target_grid(const std::filesystem::path& pdb_path,
                                                const TargetBindingConfig& config,
                                                const Model& model,
                                                const std::filesystem::path& asset_dir,
                                                const std::filesystem::path* explicit_cache,
                                                bool force,
                                                std::string_view source_chain = {});

} // namespace cc
