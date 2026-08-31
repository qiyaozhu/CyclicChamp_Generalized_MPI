// Distributes immutable target grids efficiently across MPI ranks and nodes. Metadata uses one portable codec,
// while large voxel arrays are broadcast once per node and exposed to local ranks through shared memory.
#include "target_grid_mpi.hpp"

#include "target_grid_codec.hpp"
#include "utility.hpp"

#include <algorithm>
#include <bit>
#include <climits>
#include <cstring>
#include <limits>
#include <string_view>
#include <utility>

namespace cc {
namespace {

// The little-endian metadata codec contains all non-voxel grid state and is shared with disk caches. Explicit
// bounds checks make corrupted or version-mismatched messages fail before shared memory is allocated.
class ByteWriter {
public:
    void u32(std::uint32_t value)
    {
        for (int i = 0; i < 4; ++i) data.push_back(static_cast<char>((value >> (8 * i)) & 0xffU));
    }
    void i32(std::int32_t value) { u32(std::bit_cast<std::uint32_t>(value)); }
    void u64(std::uint64_t value)
    {
        for (int i = 0; i < 8; ++i) data.push_back(static_cast<char>((value >> (8 * i)) & 0xffU));
    }
    void f64(double value) { u64(std::bit_cast<std::uint64_t>(value)); }
    void string(const std::string& value)
    {
        require(value.size() <= std::numeric_limits<std::uint32_t>::max(), "MPI target-grid metadata string is too long");
        u32(static_cast<std::uint32_t>(value.size()));
        data.insert(data.end(), value.begin(), value.end());
    }
    void vec3(const Vec3& value)
    {
        f64(value.x);
        f64(value.y);
        f64(value.z);
    }

    std::vector<char> data;
};

class ByteReader {
public:
    explicit ByteReader(std::span<const char> bytes) : bytes_(bytes) {}

    std::uint32_t u32()
    {
        need(4);
        std::uint32_t value = 0;
        for (int i = 0; i < 4; ++i) value |= static_cast<std::uint32_t>(static_cast<unsigned char>(bytes_[position_++])) << (8 * i);
        return value;
    }
    std::int32_t i32() { return std::bit_cast<std::int32_t>(u32()); }
    std::uint64_t u64()
    {
        need(8);
        std::uint64_t value = 0;
        for (int i = 0; i < 8; ++i) value |= static_cast<std::uint64_t>(static_cast<unsigned char>(bytes_[position_++])) << (8 * i);
        return value;
    }
    double f64() { return std::bit_cast<double>(u64()); }
    std::string string()
    {
        const std::uint32_t size = u32();
        need(size);
        std::string value(bytes_.data() + position_, size);
        position_ += size;
        return value;
    }
    Vec3 vec3() { return {f64(), f64(), f64()}; }
    void finish() const { require(position_ == bytes_.size(), "MPI target-grid metadata contains trailing bytes"); }

private:
    void need(std::size_t count) const
    {
        require(count <= bytes_.size() - position_, "MPI target-grid metadata is truncated");
    }

    std::span<const char> bytes_;
    mutable std::size_t position_ = 0;
};

std::vector<char> encode_metadata_impl(const TargetGridData& grid)
{
    ByteWriter writer;
    writer.u32(TargetGridData::schema_version);
    writer.u64(grid.cache_key);
    writer.u64(grid.source_hash);
    writer.vec3(grid.edge_min);
    writer.vec3(grid.edge_max);
    writer.vec3(grid.center_translation);
    writer.f64(grid.spacing);
    writer.f64(grid.boundary_margin);
    writer.f64(grid.boundary_edge_penalty);
    writer.u32(grid.nx);
    writer.u32(grid.ny);
    writer.u32(grid.nz);
    writer.u32(static_cast<std::uint32_t>(grid.probes.size()));
    writer.u32(static_cast<std::uint32_t>(grid.target_atoms.size()));
    writer.u32(static_cast<std::uint32_t>(grid.target_residues.size()));
    writer.u32(static_cast<std::uint32_t>(grid.target_ca.size()));
    writer.u32(static_cast<std::uint32_t>(grid.warnings.size()));
    for (const TargetProbe& probe : grid.probes) {
        writer.f64(probe.radius);
        writer.f64(probe.well_depth);
    }
    for (const TargetAtom& atom : grid.target_atoms) {
        writer.i32(atom.serial);
        writer.string(atom.record_name);
        writer.string(atom.atom_name);
        writer.string(atom.altloc);
        writer.string(atom.residue_name);
        writer.string(atom.chain);
        writer.i32(atom.residue_number);
        writer.string(atom.insertion_code);
        writer.string(atom.original_element);
        writer.f64(atom.occupancy);
        writer.f64(atom.b_factor);
        writer.string(atom.lj_kind);
        writer.vec3(atom.coordinate);
        writer.f64(atom.radius);
        writer.f64(atom.well_depth);
        writer.f64(atom.scale);
    }
    for (const TargetResidueSelector& selector : grid.target_residues) {
        writer.string(selector.chain);
        writer.i32(selector.residue);
        writer.string(selector.insertion_code);
    }
    for (const Vec3& ca : grid.target_ca) writer.vec3(ca);
    for (const std::string& warning : grid.warnings) writer.string(warning);
    return std::move(writer.data);
}

TargetGridData decode_metadata_impl(std::span<const char> bytes)
{
    ByteReader reader(bytes);
    require(reader.u32() == TargetGridData::schema_version, "MPI target-grid schema mismatch");
    TargetGridData grid;
    grid.cache_key = reader.u64();
    grid.source_hash = reader.u64();
    grid.edge_min = reader.vec3();
    grid.edge_max = reader.vec3();
    grid.center_translation = reader.vec3();
    grid.spacing = reader.f64();
    grid.boundary_margin = reader.f64();
    grid.boundary_edge_penalty = reader.f64();
    grid.nx = reader.u32();
    grid.ny = reader.u32();
    grid.nz = reader.u32();
    const std::uint32_t probe_count = reader.u32();
    const std::uint32_t atom_count = reader.u32();
    const std::uint32_t target_residue_count = reader.u32();
    const std::uint32_t ca_count = reader.u32();
    const std::uint32_t warning_count = reader.u32();
    grid.probes.resize(probe_count);
    for (TargetProbe& probe : grid.probes) {
        probe.radius = reader.f64();
        probe.well_depth = reader.f64();
    }
    grid.target_atoms.resize(atom_count);
    for (TargetAtom& atom : grid.target_atoms) {
        atom.serial = reader.i32();
        atom.record_name = reader.string();
        atom.atom_name = reader.string();
        atom.altloc = reader.string();
        atom.residue_name = reader.string();
        atom.chain = reader.string();
        atom.residue_number = reader.i32();
        atom.insertion_code = reader.string();
        atom.original_element = reader.string();
        atom.occupancy = reader.f64();
        atom.b_factor = reader.f64();
        atom.lj_kind = reader.string();
        atom.coordinate = reader.vec3();
        atom.radius = reader.f64();
        atom.well_depth = reader.f64();
        atom.scale = reader.f64();
    }
    grid.target_residues.resize(target_residue_count);
    for (TargetResidueSelector& selector : grid.target_residues) {
        selector.chain = reader.string();
        selector.residue = reader.i32();
        selector.insertion_code = reader.string();
    }
    grid.target_ca.resize(ca_count);
    for (Vec3& ca : grid.target_ca) ca = reader.vec3();
    grid.warnings.resize(warning_count);
    for (std::string& warning : grid.warnings) warning = reader.string();
    reader.finish();
    return grid;
}

// Chunked broadcast helpers handle payloads larger than MPI's signed-int count limit.
void broadcast_bytes(std::vector<char>& bytes, int root, MPI_Comm communicator)
{
    std::uint64_t size = bytes.size();
    MPI_Bcast(&size, 1, MPI_UINT64_T, root, communicator);
    require(size <= std::numeric_limits<std::size_t>::max(), "MPI metadata buffer is too large");
    bytes.resize(static_cast<std::size_t>(size));
    std::size_t offset = 0;
    while (offset < bytes.size()) {
        const int count = static_cast<int>(std::min<std::size_t>(bytes.size() - offset, INT_MAX));
        MPI_Bcast(bytes.data() + offset, count, MPI_BYTE, root, communicator);
        offset += static_cast<std::size_t>(count);
    }
}

void broadcast_floats(float* values, std::size_t count, int root, MPI_Comm communicator)
{
    std::size_t offset = 0;
    while (offset < count) {
        const int chunk = static_cast<int>(std::min<std::size_t>(count - offset, INT_MAX));
        MPI_Bcast(values + offset, chunk, MPI_FLOAT, root, communicator);
        offset += static_cast<std::size_t>(chunk);
    }
}

} // namespace

// Public codec wrappers are used identically by cache serialization and MPI transport.
std::vector<char> encode_target_grid_metadata(const TargetGridData& grid)
{
    return encode_metadata_impl(grid);
}

TargetGridData decode_target_grid_metadata(std::span<const char> bytes)
{
    return decode_metadata_impl(bytes);
}

// SharedTargetGrid owns MPI communicators and the shared window, so move operations transfer those resources safely.
SharedTargetGrid::SharedTargetGrid(SharedTargetGrid&& other) noexcept
{
    *this = std::move(other);
}

SharedTargetGrid& SharedTargetGrid::operator=(SharedTargetGrid&& other) noexcept
{
    if (this == &other) return *this;
    reset();
    metadata_ = std::move(other.metadata_);
    node_comm_ = std::exchange(other.node_comm_, MPI_COMM_NULL);
    leader_comm_ = std::exchange(other.leader_comm_, MPI_COMM_NULL);
    window_ = std::exchange(other.window_, MPI_WIN_NULL);
    shared_values_ = std::exchange(other.shared_values_, nullptr);
    return *this;
}

SharedTargetGrid::~SharedTargetGrid()
{
    reset();
}

void SharedTargetGrid::reset() noexcept
{
    if (window_ != MPI_WIN_NULL) MPI_Win_free(&window_);
    if (leader_comm_ != MPI_COMM_NULL) MPI_Comm_free(&leader_comm_);
    if (node_comm_ != MPI_COMM_NULL) MPI_Comm_free(&node_comm_);
    shared_values_ = nullptr;
}

TargetGridView SharedTargetGrid::view() const
{
    return {&metadata_, std::span<const float>(shared_values_, metadata_.value_count())};
}

// Broadcast compact metadata globally, allocate one voxel array per shared-memory node, and broadcast the large
// payload only among node leaders. Local ranks then read the same immutable window.
SharedTargetGrid share_target_grid(TargetGridData* owned_grid, MPI_Comm world)
{
    int world_rank = 0;
    MPI_Comm_rank(world, &world_rank);
    require((world_rank == 0) == (owned_grid != nullptr),
            "Only global rank 0 may supply the owned target grid");
    if (owned_grid) require(owned_grid->values.size() == owned_grid->value_count(), "Owned target grid payload is incomplete");

    std::vector<char> metadata_bytes = owned_grid
        ? encode_target_grid_metadata(*owned_grid) : std::vector<char>{};
    broadcast_bytes(metadata_bytes, 0, world);

    SharedTargetGrid shared;
    shared.metadata_ = decode_target_grid_metadata(metadata_bytes);
    MPI_Comm_split_type(world, MPI_COMM_TYPE_SHARED, world_rank, MPI_INFO_NULL, &shared.node_comm_);
    int node_rank = 0;
    MPI_Comm_rank(shared.node_comm_, &node_rank);
    MPI_Comm_split(world, node_rank == 0 ? 0 : MPI_UNDEFINED, world_rank, &shared.leader_comm_);

    const std::size_t value_count = shared.metadata_.value_count();
    require(value_count <= static_cast<std::size_t>(std::numeric_limits<MPI_Aint>::max() / sizeof(float)),
            "Target grid is too large for an MPI shared-memory window");
    const MPI_Aint local_bytes = node_rank == 0 ? static_cast<MPI_Aint>(value_count * sizeof(float)) : 0;
    float* local_pointer = nullptr;
    MPI_Win_allocate_shared(local_bytes, sizeof(float), MPI_INFO_NULL, shared.node_comm_, &local_pointer, &shared.window_);
    MPI_Aint queried_bytes = 0;
    int displacement = 0;
    float* queried_pointer = nullptr;
    MPI_Win_shared_query(shared.window_, 0, &queried_bytes, &displacement, &queried_pointer);
    require(queried_bytes == static_cast<MPI_Aint>(value_count * sizeof(float)),
            "MPI shared target-grid window has the wrong size");
    shared.shared_values_ = queried_pointer;

    if (node_rank == 0) {
        if (world_rank == 0) std::copy(owned_grid->values.begin(), owned_grid->values.end(), local_pointer);
        broadcast_floats(local_pointer, value_count, 0, shared.leader_comm_);
        MPI_Win_sync(shared.window_);
    }
    MPI_Barrier(shared.node_comm_);
    if (world_rank == 0) std::vector<float>().swap(owned_grid->values);
    return shared;
}

} // namespace cc
