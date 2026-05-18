#include "cyclicchamp.hpp"

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

std::string read_config_on_rank0(const std::string& path, int rank)
{
    if (rank != 0) return {};
    if (path.empty()) throw std::runtime_error("--config is required");
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Could not open config file: " + path);
    std::ostringstream buffer;
    buffer << in.rdbuf();
    return buffer.str();
}

void broadcast_string(std::string& text, int root)
{
    int length = static_cast<int>(text.size());
    MPI_Bcast(&length, 1, MPI_INT, root, MPI_COMM_WORLD);
    text.resize(static_cast<std::size_t>(length));
    MPI_Bcast(text.data(), length, MPI_CHAR, root, MPI_COMM_WORLD);
}

std::uint64_t default_seed()
{
    return static_cast<std::uint64_t>(
        std::chrono::high_resolution_clock::now().time_since_epoch().count());
}

std::string gather_rows(const std::string& local_rows, int rank, int size)
{
    int local_len = static_cast<int>(local_rows.size());
    std::vector<int> lengths;
    if (rank == 0) lengths.resize(static_cast<std::size_t>(size));
    MPI_Gather(&local_len, 1, MPI_INT, rank == 0 ? lengths.data() : nullptr, 1, MPI_INT, 0, MPI_COMM_WORLD);

    std::vector<int> displs;
    std::string gathered;
    if (rank == 0) {
        displs.resize(static_cast<std::size_t>(size));
        int total = 0;
        for (int i = 0; i < size; ++i) {
            displs[static_cast<std::size_t>(i)] = total;
            total += lengths[static_cast<std::size_t>(i)];
        }
        gathered.resize(static_cast<std::size_t>(total));
    }
    MPI_Gatherv(local_rows.data(), local_len, MPI_CHAR,
                rank == 0 ? gathered.data() : nullptr,
                rank == 0 ? lengths.data() : nullptr,
                rank == 0 ? displs.data() : nullptr,
                MPI_CHAR, 0, MPI_COMM_WORLD);
    return gathered;
}

int parse_trajectory_id(const std::string& row)
{
    const auto pos = row.find(',');
    return std::stoi(row.substr(0, pos));
}

std::string csv_field(const std::string& row, int target_index)
{
    std::string field;
    bool in_quotes = false;
    int index = 0;
    for (std::size_t i = 0; i < row.size(); ++i) {
        const char c = row[i];
        if (in_quotes) {
            if (c == '"' && i + 1 < row.size() && row[i + 1] == '"') {
                field += '"';
                ++i;
            } else if (c == '"') {
                in_quotes = false;
            } else {
                field += c;
            }
        } else if (c == '"') {
            in_quotes = true;
        } else if (c == ',') {
            if (index == target_index) return field;
            field.clear();
            ++index;
        } else {
            field += c;
        }
    }
    if (index == target_index) return field;
    throw std::runtime_error("CSV row has too few fields: " + row);
}

std::pair<int, int> parse_rama_row_key(const std::string& row)
{
    return {std::stoi(csv_field(row, 0)), std::stoi(csv_field(row, 3))};
}

std::vector<std::string> split_lines(const std::string& text)
{
    std::vector<std::string> lines;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty()) lines.push_back(line);
    }
    return lines;
}

} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0;
    int size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    try {
        cc::CliOptions cli = cc::parse_cli(argc, argv);
        if (cli.help) {
            if (rank == 0) std::cout << cc::usage();
            MPI_Finalize();
            return 0;
        }

        std::string config_text = read_config_on_rank0(cli.config_path, rank);
        broadcast_string(config_text, 0);

        cc::Config config = cc::parse_config_json(config_text);
        cc::apply_cli_overrides(config, cli);

        unsigned long long seed_wire = static_cast<unsigned long long>(config.seed.value_or(0));
        if (rank == 0 && !config.seed) seed_wire = static_cast<unsigned long long>(default_seed());
        MPI_Bcast(&seed_wire, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
        std::uint64_t seed = static_cast<std::uint64_t>(seed_wire);
        config.seed = seed;

        fs::path asset_dir = cc::resolve_asset_dir(config.asset_dir);
        config.asset_dir = asset_dir.string();
        cc::validate_config(config);

        cc::Model model = cc::build_model(config, asset_dir);
        cc::Runtime core = cc::build_runtime(model, config, asset_dir);
        cc::NativeReference native_ref = cc::build_native_reference(config, model);

        if (rank == 0) {
            fs::create_directories(config.outdir);
            cc::write_manifest(config, model, size, seed, fs::path(config.outdir) / "run_manifest.json");
            if (config.verbose) {
                std::ostringstream internal_sequence;
                for (std::size_t i = 0; i < model.sequence.size(); ++i) {
                    if (i != 0) internal_sequence << ' ';
                    internal_sequence << model.sequence[i];
                }
                std::cerr << "cyclicchamp_sampler ranks=" << size
                          << " trajectories=" << config.num_trajectories
                          << " steps=" << config.steps
                          << " atoms=" << model.n_atoms
                          << " residues=" << model.n_res
                          << " seed=" << seed
                          << " internal_sequence=" << internal_sequence.str() << "\n";
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);
        fs::create_directories(config.outdir);

        std::ostringstream local_rows;
        std::ostringstream local_rama_rows;
        for (int trajectory_id = rank + 1; trajectory_id <= config.num_trajectories; trajectory_id += size) {
            cc::TrajectoryResult result = cc::run_trajectory(trajectory_id, rank, config, model, core, native_ref);
            local_rows << cc::result_to_csv_row(result);
            local_rama_rows << cc::rama_by_residue_to_csv_rows(result, model, core);
            if (config.verbose) {
                std::cerr << "rank=" << rank << " trajectory=" << trajectory_id
                          << " accept=" << result.accept_count
                          << " candidate=" << (result.has_candidate ? 1 : 0)
                          << " total=" << result.scores.total << "\n";
            }
        }

        std::string gathered = gather_rows(local_rows.str(), rank, size);
        std::string gathered_rama = gather_rows(local_rama_rows.str(), rank, size);
        if (rank == 0) {
            std::vector<std::string> rows = split_lines(gathered);
            std::sort(rows.begin(), rows.end(), [](const std::string& a, const std::string& b) {
                return parse_trajectory_id(a) < parse_trajectory_id(b);
            });
            std::ofstream out(fs::path(config.outdir) / "results.csv");
            if (!out) throw std::runtime_error("Could not open results.csv for writing");
            out << cc::result_csv_header();
            for (const std::string& row : rows) out << row << '\n';

            std::vector<std::string> rama_rows = split_lines(gathered_rama);
            std::sort(rama_rows.begin(), rama_rows.end(), [](const std::string& a, const std::string& b) {
                return parse_rama_row_key(a) < parse_rama_row_key(b);
            });
            std::ofstream rama_out(fs::path(config.outdir) / "rama_by_residue.csv");
            if (!rama_out) throw std::runtime_error("Could not open rama_by_residue.csv for writing");
            rama_out << cc::rama_by_residue_csv_header();
            for (const std::string& row : rama_rows) rama_out << row << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << "rank " << rank << " error: " << e.what() << "\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }

    MPI_Finalize();
    return 0;
}
