// Serializes target grids to a portable cache and validates them when reloaded. Atomic writes and source/config
// fingerprints prevent workers from consuming partial or scientifically incompatible voxel data.
#include "target_grid.hpp"

#include "target_grid_codec.hpp"
#include "utility.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstring>
#include <fstream>
#include <limits>
#include <system_error>

namespace cc {
namespace {

constexpr std::array<char, 8> kMagic{'C', 'C', 'G', 'R', 'I', 'D', '2', '\0'};

// Streaming little-endian readers and writers update the same FNV-1a checksum as bytes pass through, avoiding a
// second in-memory copy of potentially large voxel payloads.
class CacheWriter {
public:
    explicit CacheWriter(const std::filesystem::path& path) : out_(path, std::ios::binary | std::ios::trunc)
    {
        if (!out_) throw Error("Could not open target-grid cache for writing: " + path.string());
    }

    void bytes(const char* data, std::size_t count)
    {
        out_.write(data, static_cast<std::streamsize>(count));
        if (!out_) throw Error("Failed while writing target-grid cache");
        for (std::size_t i = 0; i < count; ++i) update(static_cast<std::uint8_t>(data[i]));
    }

    void u32(std::uint32_t value)
    {
        std::array<char, 4> data{};
        for (int i = 0; i < 4; ++i) data[static_cast<std::size_t>(i)] = static_cast<char>((value >> (8 * i)) & 0xffU);
        bytes(data.data(), data.size());
    }

    void u64(std::uint64_t value)
    {
        std::array<char, 8> data{};
        for (int i = 0; i < 8; ++i) data[static_cast<std::size_t>(i)] = static_cast<char>((value >> (8 * i)) & 0xffU);
        bytes(data.data(), data.size());
    }

    void floats(std::span<const float> values)
    {
        constexpr std::size_t chunk_values = 16384;
        std::vector<char> bytes_buffer(chunk_values * 4);
        for (std::size_t start = 0; start < values.size(); start += chunk_values) {
            const std::size_t count = std::min(chunk_values, values.size() - start);
            for (std::size_t i = 0; i < count; ++i) {
                const std::uint32_t bits = std::bit_cast<std::uint32_t>(values[start + i]);
                for (int b = 0; b < 4; ++b) {
                    bytes_buffer[4 * i + static_cast<std::size_t>(b)] = static_cast<char>((bits >> (8 * b)) & 0xffU);
                }
            }
            bytes(bytes_buffer.data(), count * 4);
        }
    }

    void finish()
    {
        const std::uint64_t checksum = checksum_;
        std::array<char, 8> data{};
        for (int i = 0; i < 8; ++i) data[static_cast<std::size_t>(i)] = static_cast<char>((checksum >> (8 * i)) & 0xffU);
        out_.write(data.data(), static_cast<std::streamsize>(data.size()));
        out_.flush();
        if (!out_) throw Error("Failed while finalizing target-grid cache");
    }

private:
    void update(std::uint8_t byte)
    {
        checksum_ ^= byte;
        checksum_ *= 1099511628211ULL;
    }

    std::ofstream out_;
    std::uint64_t checksum_ = 1469598103934665603ULL;
};

class CacheReader {
public:
    explicit CacheReader(const std::filesystem::path& path) : in_(path, std::ios::binary)
    {
        if (!in_) throw Error("Could not open target-grid cache: " + path.string());
    }

    void bytes(char* data, std::size_t count)
    {
        in_.read(data, static_cast<std::streamsize>(count));
        if (in_.gcount() != static_cast<std::streamsize>(count)) throw Error("Truncated target-grid cache");
        for (std::size_t i = 0; i < count; ++i) update(static_cast<std::uint8_t>(data[i]));
    }

    std::uint32_t u32()
    {
        std::array<char, 4> data{};
        bytes(data.data(), data.size());
        std::uint32_t value = 0;
        for (int i = 0; i < 4; ++i) value |= static_cast<std::uint32_t>(static_cast<unsigned char>(data[i])) << (8 * i);
        return value;
    }

    std::uint64_t u64()
    {
        std::array<char, 8> data{};
        bytes(data.data(), data.size());
        std::uint64_t value = 0;
        for (int i = 0; i < 8; ++i) value |= static_cast<std::uint64_t>(static_cast<unsigned char>(data[i])) << (8 * i);
        return value;
    }

    std::vector<float> floats(std::size_t count)
    {
        std::vector<float> values(count);
        constexpr std::size_t chunk_values = 16384;
        std::vector<char> bytes_buffer(chunk_values * 4);
        for (std::size_t start = 0; start < count; start += chunk_values) {
            const std::size_t n = std::min(chunk_values, count - start);
            bytes(bytes_buffer.data(), n * 4);
            for (std::size_t i = 0; i < n; ++i) {
                std::uint32_t bits = 0;
                for (int b = 0; b < 4; ++b) {
                    bits |= static_cast<std::uint32_t>(static_cast<unsigned char>(bytes_buffer[4 * i + static_cast<std::size_t>(b)]))
                            << (8 * b);
                }
                values[start + i] = std::bit_cast<float>(bits);
            }
        }
        return values;
    }

    void validate_footer()
    {
        std::array<char, 8> data{};
        in_.read(data.data(), static_cast<std::streamsize>(data.size()));
        if (in_.gcount() != static_cast<std::streamsize>(data.size())) throw Error("Missing target-grid cache checksum");
        std::uint64_t stored = 0;
        for (int i = 0; i < 8; ++i) stored |= static_cast<std::uint64_t>(static_cast<unsigned char>(data[i])) << (8 * i);
        require(stored == checksum_, "Target-grid cache checksum mismatch");
        char trailing = '\0';
        require(!in_.get(trailing), "Target-grid cache contains trailing bytes");
    }

private:
    void update(std::uint8_t byte)
    {
        checksum_ ^= byte;
        checksum_ *= 1099511628211ULL;
    }

    std::ifstream in_;
    std::uint64_t checksum_ = 1469598103934665603ULL;
};


} // namespace

// Write to a unique temporary path and rename only after the checksum footer is durable, so interrupted builds never
// leave a cache that appears complete.
void write_target_grid_cache(const TargetGridData& grid, const std::filesystem::path& path)
{
    require(grid.values.size() == grid.value_count(), "Target grid payload size does not match metadata");
    const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    const std::filesystem::path temporary(path.string() + ".tmp." + std::to_string(stamp));
    try {
        CacheWriter writer(temporary);
        writer.bytes(kMagic.data(), kMagic.size());
        writer.u32(TargetGridData::schema_version);
        const std::vector<char> metadata = encode_target_grid_metadata(grid);
        writer.u64(metadata.size());
        writer.u64(grid.values.size());
        writer.bytes(metadata.data(), metadata.size());
        writer.floats(grid.values);
        writer.finish();
        std::error_code error;
        std::filesystem::rename(temporary, path, error);
        if (error) throw Error("Could not atomically replace target-grid cache: " + error.message());
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
        throw;
    }
}

// Validate framing, schema, semantic metadata, payload size, checksum, and requested cache key before accepting data.
TargetGridData read_target_grid_cache(const std::filesystem::path& path,
                                      std::uint64_t expected_cache_key)
{
    const std::uintmax_t file_size = std::filesystem::file_size(path);
    require(file_size >= 64, "Target-grid cache is too small");
    CacheReader reader(path);
    std::array<char, 8> magic{};
    reader.bytes(magic.data(), magic.size());
    require(magic == kMagic, "Target-grid cache has the wrong magic header");
    require(reader.u32() == TargetGridData::schema_version, "Unsupported target-grid cache schema version");

    const std::uint64_t metadata_size = reader.u64();
    const std::uint64_t value_count = reader.u64();
    require(metadata_size <= file_size, "Target-grid cache metadata exceeds file size");
    require(metadata_size <= std::numeric_limits<std::size_t>::max(),
            "Target-grid cache metadata is too large");
    std::vector<char> metadata(static_cast<std::size_t>(metadata_size));
    reader.bytes(metadata.data(), metadata.size());
    TargetGridData grid = decode_target_grid_metadata(metadata);
    require(grid.cache_key == expected_cache_key, "Target-grid cache key does not match current inputs");
    require(grid.spacing > 0.0 && grid.boundary_margin > 0.0 && grid.boundary_edge_penalty >= 0.0,
            "Target-grid cache contains invalid scalar metadata");
    require(grid.nx >= 2 && grid.ny >= 2 && grid.nz >= 2, "Target-grid cache dimensions are invalid");
    require(!grid.probes.empty(), "Target-grid cache has no probe channels");
    require(!grid.target_ca.empty(), "Target-grid cache has no target CAs");
    require(grid.target_residues.size() == grid.target_ca.size(),
            "Target-grid cache target selector and CA counts do not match");
    require(value_count <= file_size / sizeof(float), "Target-grid cache payload exceeds file size");
    for (const TargetProbe& probe : grid.probes) {
        require(probe.radius > 0.0 && probe.well_depth >= 0.0, "Target-grid cache probe metadata is invalid");
    }
    require(value_count == grid.value_count(), "Target-grid cache payload size does not match dimensions");
    require(value_count <= std::numeric_limits<std::size_t>::max(), "Target-grid cache payload is too large");
    grid.values = reader.floats(static_cast<std::size_t>(value_count));
    reader.validate_footer();
    return grid;
}

// Reuse a compatible cache when possible; otherwise record why it was rejected and rebuild it from the source PDB.
TargetGridCacheResult load_or_build_target_grid(const std::filesystem::path& pdb_path,
                                                const TargetBindingConfig& config,
                                                const Model& model,
                                                const std::filesystem::path& asset_dir,
                                                const std::filesystem::path* explicit_cache,
                                                bool force,
                                                std::string_view source_chain)
{
    const TargetPdbData target = read_target_pdb(
        pdb_path, config, asset_dir, source_chain);
    const std::vector<TargetProbe> probes = peptide_target_probes(model);
    const std::uint64_t key = target_grid_cache_key(target, config, probes);
    const std::filesystem::path cache_path = explicit_cache ? *explicit_cache : default_target_grid_cache_path(pdb_path, key);

    TargetGridCacheResult result;
    result.path = cache_path;
    if (!force && std::filesystem::exists(cache_path)) {
        try {
            result.grid = read_target_grid_cache(cache_path, key);
            return result;
        } catch (const std::exception& error) {
            result.rebuild_reason = error.what();
        }
    } else if (force) {
        result.rebuild_reason = "forced rebuild";
    } else {
        result.rebuild_reason = "cache does not exist";
    }
    result.grid = build_target_grid(target, config, probes, key);
    write_target_grid_cache(result.grid, cache_path);
    result.rebuilt = true;
    return result;
}

} // namespace cc
