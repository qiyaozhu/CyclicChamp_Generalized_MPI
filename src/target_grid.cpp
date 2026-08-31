// Builds and evaluates sequence-specific target grids used during docking and full-chain sampling. Grid channels
// approximate peptide-target steric repulsion, while smooth selected-residue CA contacts provide favorable reward.
#include "target_grid.hpp"

#include "utility.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <string_view>
#include <tuple>
#include <unordered_map>

namespace cc {
namespace {

// Cache hashing includes every target, probe, and grid choice that changes voxel meaning. Spatial-bin and
// interpolation helpers support efficient grid construction and smooth evaluation near cell boundaries.
struct HashBuilder {
    std::uint64_t value = 1469598103934665603ULL;

    void byte(std::uint8_t b)
    {
        value ^= b;
        value *= 1099511628211ULL;
    }

    void u64(std::uint64_t number)
    {
        for (int i = 0; i < 8; ++i) byte(static_cast<std::uint8_t>((number >> (8 * i)) & 0xffU));
    }

    void number(double number) { u64(std::bit_cast<std::uint64_t>(number)); }

    void text(std::string_view string)
    {
        u64(string.size());
        for (unsigned char character : string) byte(character);
    }
};

struct BinKey {
    int x = 0;
    int y = 0;
    int z = 0;

    bool operator==(const BinKey&) const = default;
};

struct BinHash {
    std::size_t operator()(const BinKey& key) const noexcept
    {
        std::uint64_t hash = static_cast<std::uint32_t>(key.x);
        hash = hash * 0x9e3779b185ebca87ULL + static_cast<std::uint32_t>(key.y);
        hash = hash * 0x9e3779b185ebca87ULL + static_cast<std::uint32_t>(key.z);
        return static_cast<std::size_t>(hash ^ (hash >> 32));
    }
};

std::size_t grid_index(const TargetGridData& grid, std::uint32_t x, std::uint32_t y, std::uint32_t z)
{
    return (static_cast<std::size_t>(z) * grid.ny + y) * grid.nx + x;
}

double target_pair_repulsion(double distance, const TargetProbe& probe, const TargetAtom& atom)
{
    const double sigma = probe.radius + atom.radius;
    if (distance > sigma) return 0.0;
    const double epsilon = std::sqrt(probe.well_depth * atom.well_depth);
    const double ratio = 5.0 / 3.0;
    if (distance <= 0.6 * sigma) {
        const double linear_m = 20.0 * epsilon / sigma * (-std::pow(ratio, 12) + std::pow(ratio, 6));
        const double linear_b = epsilon * (13.0 * std::pow(ratio, 12) - 14.0 * std::pow(ratio, 6) + 1.0);
        return atom.scale * (linear_m * distance + linear_b);
    }
    const double ratio2 = (sigma * sigma) / (distance * distance);
    const double ratio6 = ratio2 * ratio2 * ratio2;
    return atom.scale * epsilon * (ratio6 * ratio6 - 2.0 * ratio6 + 1.0);
}

std::uint32_t axis_cells(double lo, double hi, double spacing, const std::string& axis)
{
    const double cells = (hi - lo) / spacing;
    require(cells >= 2.0 - 1e-9, "Target grid requires at least two cells on the " + axis + " axis");
    require(cells <= static_cast<double>(std::numeric_limits<std::uint32_t>::max()),
            "Target grid is too large on the " + axis + " axis");
    const auto rounded = static_cast<std::uint64_t>(std::llround(cells));
    require(std::abs(cells - static_cast<double>(rounded)) <= 1e-7 * std::max(1.0, cells),
            "Target grid bounds are not aligned to grid spacing on the " + axis + " axis");
    return static_cast<std::uint32_t>(rounded);
}

double axis_wall(double coordinate, double first_center, double last_center, double margin, double penalty)
{
    double wall = 0.0;
    for (double outside : {first_center - coordinate, coordinate - last_center}) {
        const double scaled = std::max(0.0, 1.0 + outside / margin);
        wall += penalty * scaled * scaled;
    }
    return wall;
}

struct AxisInterpolation {
    std::uint32_t lower = 0;
    double fraction = 0.0;
};

AxisInterpolation interpolation_axis(double coordinate, double first_center, double spacing, std::uint32_t count)
{
    const double last_center = first_center + spacing * static_cast<double>(count - 1);
    const double clamped = std::clamp(coordinate, first_center, last_center);
    const double position = (clamped - first_center) / spacing;
    if (position >= static_cast<double>(count - 1)) return {count - 2, 1.0};
    const auto lower = static_cast<std::uint32_t>(std::floor(position));
    return {lower, position - static_cast<double>(lower)};
}

} // namespace

// Grid dimensions and probe channels are checked with overflow-safe size calculations before allocation.
std::size_t TargetGridData::cell_count() const
{
    const std::size_t xy = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    require(nx == 0 || xy / nx == ny, "Target grid cell count overflow");
    const std::size_t xyz = xy * static_cast<std::size_t>(nz);
    require(xy == 0 || xyz / xy == nz, "Target grid cell count overflow");
    return xyz;
}

std::size_t TargetGridData::value_count() const
{
    const std::size_t cells = cell_count();
    require(probes.empty() || cells <= std::numeric_limits<std::size_t>::max() / probes.size(),
            "Target grid value count overflow");
    return cells * probes.size();
}

// Collapse the peptide's atom types into unique Lennard-Jones probe channels and retain a channel lookup per atom.
std::vector<TargetProbe> peptide_target_probes(const Model& model)
{
    require(model.lj_radius.size() == model.lj_well.size(), "Model LJ arrays have inconsistent sizes");
    std::vector<TargetProbe> probes;
    for (std::size_t i = 0; i < model.lj_radius.size(); ++i) {
        const TargetProbe candidate{model.lj_radius[i], model.lj_well[i]};
        const auto match = std::find_if(probes.begin(), probes.end(), [&](const TargetProbe& probe) {
            return probe.radius == candidate.radius && probe.well_depth == candidate.well_depth;
        });
        if (match == probes.end()) probes.push_back(candidate);
    }
    std::sort(probes.begin(), probes.end(), [](const TargetProbe& a, const TargetProbe& b) {
        return std::tie(a.radius, a.well_depth) < std::tie(b.radius, b.well_depth);
    });
    require(!probes.empty(), "Peptide model has no target-grid LJ probes");
    return probes;
}

std::vector<std::size_t> peptide_probe_channels(const Model& model, std::span<const TargetProbe> probes)
{
    std::vector<std::size_t> channels;
    channels.reserve(model.lj_radius.size());
    for (std::size_t atom = 0; atom < model.lj_radius.size(); ++atom) {
        std::size_t channel = probes.size();
        for (std::size_t i = 0; i < probes.size(); ++i) {
            if (probes[i].radius == model.lj_radius[atom] && probes[i].well_depth == model.lj_well[atom]) {
                channel = i;
                break;
            }
        }
        require(channel < probes.size(), "Target grid is missing a peptide LJ probe channel");
        channels.push_back(channel);
    }
    return channels;
}

// Covalent-linkage residues are omitted from CA contact reward because their geometry is already constrained by the
// thioether or disulfide model and should not independently drive target placement.
std::vector<int> reward_eligible_ca_atoms(const Model& model)
{
    std::vector<unsigned char> excluded(static_cast<std::size_t>(model.n_res), 0);
    if (model.is_thioether && model.thioether_res >= 0) {
        excluded[static_cast<std::size_t>(model.thioether_res)] = 1;
    }
    for (const auto& pair : model.disulfides_1based) {
        excluded[static_cast<std::size_t>(pair[0] - 1)] = 1;
        excluded[static_cast<std::size_t>(pair[1] - 1)] = 1;
    }
    std::vector<int> eligible;
    for (int residue = 0; residue < model.n_res; ++residue) {
        if (!excluded[static_cast<std::size_t>(residue)]) eligible.push_back(model.idx[static_cast<std::size_t>(residue)].CA);
    }
    require(!eligible.empty(), "Target reward has no eligible peptide CA atoms after bond exclusions");
    return eligible;
}

// The cache key and filename make a grid specific to the source structure, selected site, grid settings, and peptide
// atom-type palette, while remaining deterministic across runs.
std::uint64_t target_grid_cache_key(const TargetPdbData& target,
                                    const TargetBindingConfig& config,
                                    std::span<const TargetProbe> probes)
{
    HashBuilder hash;
    hash.text("CYCLICCHAMP_TARGET_GRID_V1_NAME_AWARE_LJ");
    hash.u64(target.source_hash);
    for (const TargetResidueSelector& selector : config.target_residues) {
        hash.text(selector.chain);
        hash.u64(static_cast<std::uint64_t>(static_cast<std::int64_t>(selector.residue)));
        hash.text(selector.insertion_code);
    }
    hash.number(config.grid.spacing);
    hash.number(config.grid.padding);
    hash.number(config.grid.sidechain_scale);
    hash.number(config.grid.boundary_margin);
    hash.number(config.grid.boundary_edge_penalty);
    hash.u64(config.grid.bounds.has_value());
    if (config.grid.bounds) {
        for (const Vec3& point : *config.grid.bounds) {
            hash.number(point.x);
            hash.number(point.y);
            hash.number(point.z);
        }
    }
    for (const TargetProbe& probe : probes) {
        hash.number(probe.radius);
        hash.number(probe.well_depth);
    }
    for (const TargetAtom& atom : target.atoms) {
        hash.text(atom.atom_name);
        hash.text(atom.original_element);
        hash.text(atom.lj_kind);
        hash.number(atom.radius);
        hash.number(atom.well_depth);
        hash.number(atom.scale);
    }
    return hash.value;
}

std::filesystem::path default_target_grid_cache_path(const std::filesystem::path& pdb_path,
                                                     std::uint64_t cache_key)
{
    static constexpr char digits[] = "0123456789abcdef";
    std::string hex(16, '0');
    for (int i = 15; i >= 0; --i) {
        hex[static_cast<std::size_t>(i)] = digits[cache_key & 0xfU];
        cache_key >>= 4U;
    }
    return std::filesystem::path(pdb_path.string() + "." + hex + ".ccgrid");
}

// Construct one steric field per peptide probe type. Target atoms are spatially binned so each voxel visits only
// atoms within the finite repulsive cutoff rather than rescanning the complete protein.
TargetGridData build_target_grid(const TargetPdbData& target,
                                 const TargetBindingConfig& config,
                                 std::span<const TargetProbe> probes,
                                 std::uint64_t cache_key)
{
    require(!target.atoms.empty(), "Cannot build a target grid without target atoms");
    require(!target.target_ca.empty(), "Cannot build a target grid without target CAs");
    require(!probes.empty(), "Cannot build a target grid without peptide probes");

    TargetGridData grid;
    grid.cache_key = cache_key;
    grid.source_hash = target.source_hash;
    grid.center_translation = target.center_translation;
    grid.spacing = config.grid.spacing;
    grid.boundary_margin = config.grid.boundary_margin;
    grid.boundary_edge_penalty = config.grid.boundary_edge_penalty;
    grid.probes.assign(probes.begin(), probes.end());
    grid.target_atoms = target.atoms;
    grid.target_residues = config.target_residues;
    grid.target_ca = target.target_ca;
    grid.warnings = target.warnings;

    Vec3 raw_min;
    Vec3 raw_max;
    if (config.grid.bounds) {
        raw_min = (*config.grid.bounds)[0] - target.center_translation;
        raw_max = (*config.grid.bounds)[1] - target.center_translation;
    } else {
        raw_min = target.target_ca.front();
        raw_max = target.target_ca.front();
        for (const Vec3& ca : target.target_ca) {
            raw_min.x = std::min(raw_min.x, ca.x);
            raw_min.y = std::min(raw_min.y, ca.y);
            raw_min.z = std::min(raw_min.z, ca.z);
            raw_max.x = std::max(raw_max.x, ca.x);
            raw_max.y = std::max(raw_max.y, ca.y);
            raw_max.z = std::max(raw_max.z, ca.z);
        }
        raw_min = raw_min - Vec3{config.grid.padding, config.grid.padding, config.grid.padding};
        raw_max = raw_max + Vec3{config.grid.padding, config.grid.padding, config.grid.padding};
    }
    auto snap_min = [&](double value) { return std::floor(value / grid.spacing) * grid.spacing; };
    auto snap_max = [&](double value) { return std::ceil(value / grid.spacing) * grid.spacing; };
    grid.edge_min = {snap_min(raw_min.x), snap_min(raw_min.y), snap_min(raw_min.z)};
    grid.edge_max = {snap_max(raw_max.x), snap_max(raw_max.y), snap_max(raw_max.z)};
    auto ensure_two = [&](double& lo, double& hi) {
        if (hi - lo < 2.0 * grid.spacing - 1e-9) {
            const double center = 0.5 * (lo + hi);
            lo = center - grid.spacing;
            hi = center + grid.spacing;
        }
    };
    ensure_two(grid.edge_min.x, grid.edge_max.x);
    ensure_two(grid.edge_min.y, grid.edge_max.y);
    ensure_two(grid.edge_min.z, grid.edge_max.z);
    grid.nx = axis_cells(grid.edge_min.x, grid.edge_max.x, grid.spacing, "x");
    grid.ny = axis_cells(grid.edge_min.y, grid.edge_max.y, grid.spacing, "y");
    grid.nz = axis_cells(grid.edge_min.z, grid.edge_max.z, grid.spacing, "z");
    grid.values.assign(grid.value_count(), 0.0F);

    std::unordered_map<BinKey, std::vector<std::size_t>, BinHash> bins;
    for (std::size_t atom = 0; atom < target.atoms.size(); ++atom) {
        const Vec3& point = target.atoms[atom].coordinate;
        const BinKey key{static_cast<int>(std::floor((point.x - grid.edge_min.x) / grid.spacing)),
                         static_cast<int>(std::floor((point.y - grid.edge_min.y) / grid.spacing)),
                         static_cast<int>(std::floor((point.z - grid.edge_min.z) / grid.spacing))};
        bins[key].push_back(atom);
    }
    double max_target_radius = 0.0;
    for (const TargetAtom& atom : target.atoms) max_target_radius = std::max(max_target_radius, atom.radius);

    const std::size_t cells = grid.cell_count();
    for (std::size_t channel = 0; channel < probes.size(); ++channel) {
        const TargetProbe& probe = probes[channel];
        const double maximum_cutoff = probe.radius + max_target_radius;
        const int range = static_cast<int>(std::ceil(maximum_cutoff / grid.spacing + 0.5));
        std::vector<BinKey> offsets;
        for (int z = -range; z <= range; ++z) {
            for (int y = -range; y <= range; ++y) {
                for (int x = -range; x <= range; ++x) {
                    const double dx = std::max(std::abs(x) - 0.5, 0.0);
                    const double dy = std::max(std::abs(y) - 0.5, 0.0);
                    const double dz = std::max(std::abs(z) - 0.5, 0.0);
                    const double dmin = grid.spacing * std::sqrt(dx * dx + dy * dy + dz * dz);
                    if (dmin <= maximum_cutoff) offsets.push_back({x, y, z});
                }
            }
        }
        for (std::uint32_t z = 0; z < grid.nz; ++z) {
            for (std::uint32_t y = 0; y < grid.ny; ++y) {
                for (std::uint32_t x = 0; x < grid.nx; ++x) {
                    const Vec3 point{grid.edge_min.x + (static_cast<double>(x) + 0.5) * grid.spacing,
                                     grid.edge_min.y + (static_cast<double>(y) + 0.5) * grid.spacing,
                                     grid.edge_min.z + (static_cast<double>(z) + 0.5) * grid.spacing};
                    double score = 0.0;
                    for (const BinKey& offset : offsets) {
                        const BinKey key{static_cast<int>(x) + offset.x,
                                         static_cast<int>(y) + offset.y,
                                         static_cast<int>(z) + offset.z};
                        const auto found = bins.find(key);
                        if (found == bins.end()) continue;
                        for (std::size_t atom_index : found->second) {
                            const TargetAtom& atom = target.atoms[atom_index];
                            const double distance = norm(point - atom.coordinate);
                            score += target_pair_repulsion(distance, probe, atom);
                        }
                    }
                    grid.values[channel * cells + grid_index(grid, x, y, z)] = static_cast<float>(score);
                }
            }
        }
    }
    return grid;
}

// Sampling uses trilinear interpolation inside the grid plus a smooth boundary wall outside the useful domain.
TargetGridView view_target_grid(const TargetGridData& grid)
{
    return {&grid, std::span<const float>(grid.values)};
}

double target_boundary_wall(const TargetGridData& grid, const Vec3& coordinate)
{
    return axis_wall(coordinate.x, grid.edge_min.x, grid.edge_max.x,
                     grid.boundary_margin, grid.boundary_edge_penalty) +
           axis_wall(coordinate.y, grid.edge_min.y, grid.edge_max.y,
                     grid.boundary_margin, grid.boundary_edge_penalty) +
           axis_wall(coordinate.z, grid.edge_min.z, grid.edge_max.z,
                     grid.boundary_margin, grid.boundary_edge_penalty);
}

double sample_target_repulsion(const TargetGridView& view,
                               const Vec3& coordinate,
                               std::size_t probe_channel)
{
    require(view.metadata != nullptr, "Target grid view has no metadata");
    const TargetGridData& grid = *view.metadata;
    require(probe_channel < grid.probes.size(), "Target grid probe channel is out of range");
    require(view.values.size() == grid.value_count(), "Target grid view payload has the wrong size");
    const Vec3 first{grid.edge_min.x + 0.5 * grid.spacing,
                     grid.edge_min.y + 0.5 * grid.spacing,
                     grid.edge_min.z + 0.5 * grid.spacing};
    const AxisInterpolation ix = interpolation_axis(coordinate.x, first.x, grid.spacing, grid.nx);
    const AxisInterpolation iy = interpolation_axis(coordinate.y, first.y, grid.spacing, grid.ny);
    const AxisInterpolation iz = interpolation_axis(coordinate.z, first.z, grid.spacing, grid.nz);
    const std::size_t offset = probe_channel * grid.cell_count();
    double interpolated = 0.0;
    for (std::uint32_t dz = 0; dz <= 1; ++dz) {
        const double wz = dz ? iz.fraction : 1.0 - iz.fraction;
        for (std::uint32_t dy = 0; dy <= 1; ++dy) {
            const double wy = dy ? iy.fraction : 1.0 - iy.fraction;
            for (std::uint32_t dx = 0; dx <= 1; ++dx) {
                const double wx = dx ? ix.fraction : 1.0 - ix.fraction;
                interpolated += wx * wy * wz * static_cast<double>(
                    view.values[offset + grid_index(grid, ix.lower + dx, iy.lower + dy, iz.lower + dz)]);
            }
        }
    }
    return interpolated + target_boundary_wall(grid, coordinate);
}

// Target scoring sums probe-specific steric repulsion over represented atoms. For each selected target CA, a smooth
// saturating contact reward accumulates contributions from eligible peptide CAs and is gated by local clashes.
TargetScoreResult score_target_binding_subset(const TargetGridView& grid,
                                              const TargetBindingConfig& config,
                                              std::span<const Vec3> peptide_coordinates,
                                              std::span<const std::size_t> probe_channels,
                                              std::span<const int> atom_indices,
                                              std::span<const int> eligible_ca_atoms,
                                              bool include_contacts,
                                              double contact_threshold)
{
    require(grid.metadata != nullptr, "Target grid view has no metadata");
    require(probe_channels.size() == peptide_coordinates.size(),
            "Target-grid probe channel count does not match peptide coordinates");
    TargetScoreResult result;
    for (int atom : atom_indices) {
        require(atom >= 0 && static_cast<std::size_t>(atom) < peptide_coordinates.size(),
                "Target-scoring atom index is out of range");
        result.target_rep += sample_target_repulsion(
            grid, peptide_coordinates[static_cast<std::size_t>(atom)], probe_channels[static_cast<std::size_t>(atom)]);
    }

    std::vector<double> gates;
    gates.reserve(eligible_ca_atoms.size());
    for (int ca_atom : eligible_ca_atoms) {
        require(ca_atom >= 0 && static_cast<std::size_t>(ca_atom) < peptide_coordinates.size(),
                "Target-reward CA index is out of range");
        const double ca_rep = sample_target_repulsion(
            grid, peptide_coordinates[static_cast<std::size_t>(ca_atom)],
            probe_channels[static_cast<std::size_t>(ca_atom)]);
        gates.push_back(ca_rep <= config.reward.gate_center
                            ? 1.0
                            : std::exp(-(ca_rep - config.reward.gate_center) / config.reward.gate_width));
    }
    result.contact_count = static_cast<int>(grid.metadata->target_ca.size());
    if (include_contacts) result.contacts.reserve(grid.metadata->target_ca.size());
    for (const Vec3& target_ca : grid.metadata->target_ca) {
        double accumulation = 0.0;
        for (std::size_t i = 0; i < eligible_ca_atoms.size(); ++i) {
            const int ca_atom = eligible_ca_atoms[i];
            const Vec3& peptide_ca = peptide_coordinates[static_cast<std::size_t>(ca_atom)];
            const double radial = (norm(target_ca - peptide_ca) - config.reward.radius) / config.reward.sigma;
            accumulation += std::exp(-0.5 * radial * radial) * gates[i];
        }
        const double contact = 1.0 - std::exp(-accumulation / config.reward.saturation_scale);
        if (contact > contact_threshold) ++result.contacts_above_threshold;
        if (include_contacts) result.contacts.push_back(contact);
        result.target_reward -= contact;
    }
    return result;
}

TargetScoreResult score_target_binding(const TargetGridView& grid,
                                       const TargetBindingConfig& config,
                                       const Model& model,
                                       std::span<const Vec3> peptide_coordinates)
{
    require(grid.metadata != nullptr, "Target grid view has no metadata");
    require(peptide_coordinates.size() == static_cast<std::size_t>(model.n_atoms),
            "Peptide coordinate count does not match the model");
    const std::vector<std::size_t> channels = peptide_probe_channels(model, grid.metadata->probes);
    std::vector<int> atoms(static_cast<std::size_t>(model.n_atoms));
    for (int atom = 0; atom < model.n_atoms; ++atom) atoms[static_cast<std::size_t>(atom)] = atom;
    const std::vector<int> eligible = reward_eligible_ca_atoms(model);
    return score_target_binding_subset(grid, config, peptide_coordinates, channels, atoms, eligible, true);
}

// Coordinate transforms keep target computations centered for numerical stability while restoring the original PDB
// frame for output and native-pose preservation.
Vec3 target_to_original_frame(const TargetGridData& grid, const Vec3& centered)
{
    return centered + grid.center_translation;
}

Vec3 original_to_target_frame(const TargetGridData& grid, const Vec3& original)
{
    return original - grid.center_translation;
}

} // namespace cc
