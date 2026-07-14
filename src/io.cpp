// PDB, CSV, manifest, and optional native-reference I/O helpers.
#include "io.hpp"

#include "utility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>

namespace cc {
namespace fs = std::filesystem;

namespace {
std::string strip_pdb_atom_name(const std::string& raw)
{
    return trim(raw);
}

struct NativeResidue {
    bool has_N = false, has_CA = false, has_C = false, has_O = false;
    Vec3 N, CA, C, O;
    std::map<std::string, Vec3> atoms;
};

double largest_eigenvalue_4x4(std::array<std::array<double, 4>, 4> m)
{
    std::array<double, 4> v{1.0, 0.0, 0.0, 0.0};
    for (int iter = 0; iter < 80; ++iter) {
        std::array<double, 4> w{};
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) w[i] += m[i][j] * v[j];
        const double n = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2] + w[3] * w[3]);
        if (n == 0.0) break;
        for (int i = 0; i < 4; ++i) v[i] = w[i] / n;
    }
    std::array<double, 4> mv{};
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) mv[i] += m[i][j] * v[j];
    return v[0] * mv[0] + v[1] * mv[1] + v[2] * mv[2] + v[3] * mv[3];
}

double kabsch_rmsd(const std::vector<Vec3>& mobile, const std::vector<Vec3>& reference)
{
    const int n = static_cast<int>(mobile.size());
    if (n == 0 || reference.size() != mobile.size()) return std::numeric_limits<double>::quiet_NaN();
    Vec3 cm{}, cr{};
    for (int i = 0; i < n; ++i) { cm = cm + mobile[i]; cr = cr + reference[i]; }
    cm = cm / n; cr = cr / n;
    double e0 = 0.0;
    double Sxx = 0, Sxy = 0, Sxz = 0, Syx = 0, Syy = 0, Syz = 0, Szx = 0, Szy = 0, Szz = 0;
    for (int i = 0; i < n; ++i) {
        const Vec3 p = mobile[i] - cm;
        const Vec3 q = reference[i] - cr;
        e0 += norm2(p) + norm2(q);
        Sxx += p.x * q.x; Sxy += p.x * q.y; Sxz += p.x * q.z;
        Syx += p.y * q.x; Syy += p.y * q.y; Syz += p.y * q.z;
        Szx += p.z * q.x; Szy += p.z * q.y; Szz += p.z * q.z;
    }
    std::array<std::array<double, 4>, 4> K{};
    K[0] = {Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx};
    K[1] = {Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz};
    K[2] = {Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy};
    K[3] = {Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz};
    const double lambda = largest_eigenvalue_4x4(K);
    return std::sqrt(std::max(0.0, (e0 - 2.0 * lambda) / n));
}
} // namespace

double candidate_native_rmsd(const std::vector<Vec3>& coordinates, const NativeReference& native_ref)
{
    if (!native_ref.enabled) return std::numeric_limits<double>::quiet_NaN();
    std::vector<Vec3> mobile;
    mobile.reserve(native_ref.atom_indices.size());
    for (int idx : native_ref.atom_indices) mobile.push_back(coordinates[static_cast<std::size_t>(idx)]);
    return kabsch_rmsd(mobile, native_ref.coordinates);
}

NativeReference build_native_reference(const Config& config, const Model& model)
{
    NativeReference native;
    if (config.native_pdb.empty()) return native;
    native.enabled = true;
    native.path = config.native_pdb;
    native.model_coordinates.assign(static_cast<std::size_t>(model.n_atoms), {});
    native.has_model_coordinate.assign(static_cast<std::size_t>(model.n_atoms), 0);
    for (int r = 0; r < model.n_res; ++r) {
        native.atom_indices.push_back(model.idx[r].N);
        native.atom_indices.push_back(model.idx[r].CA);
        native.atom_indices.push_back(model.idx[r].C);
        native.atom_indices.push_back(model.idx[r].O);
    }
    std::ifstream in(native.path);
    if (!in) throw Error("Could not open native PDB: " + native.path.string());
    std::vector<NativeResidue> residues;
    NativeResidue current;
    std::string current_key;
    std::string line;
    auto flush_current = [&]() {
        if (!current.atoms.empty()) residues.push_back(current);
        current = NativeResidue{};
    };
    while (std::getline(in, line)) {
        if (line.rfind("ATOM", 0) != 0 && line.rfind("HETATM", 0) != 0) continue;
        if (line.size() < 54) continue;
        const std::string key = line.substr(21, 6);
        if (!current_key.empty() && key != current_key) flush_current();
        current_key = key;
        const std::string atom = strip_pdb_atom_name(line.substr(12, 4));
        Vec3 xyz{std::stod(line.substr(30, 8)), std::stod(line.substr(38, 8)), std::stod(line.substr(46, 8))};
        current.atoms[atom] = xyz;
        if (atom == "N") { current.N = xyz; current.has_N = true; }
        else if (atom == "CA") { current.CA = xyz; current.has_CA = true; }
        else if (atom == "C") { current.C = xyz; current.has_C = true; }
        else if (atom == "O") { current.O = xyz; current.has_O = true; }
    }
    flush_current();
    require(static_cast<int>(residues.size()) >= model.n_res, "Native PDB does not contain enough residues");
    for (int r = 0; r < model.n_res; ++r) {
        const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
        require(residue.has_N && residue.has_CA && residue.has_C && residue.has_O,
                "Native PDB does not contain enough complete backbone residues");
        native.coordinates.push_back(residue.N);
        native.coordinates.push_back(residue.CA);
        native.coordinates.push_back(residue.C);
        native.coordinates.push_back(residue.O);
    }
    for (int a = 0; a < model.n_atoms; ++a) {
        const int r0 = model.res_num[static_cast<std::size_t>(a)] - 1;
        if (r0 < 0 || r0 >= static_cast<int>(residues.size())) continue;
        const auto& atoms = residues[static_cast<std::size_t>(r0)].atoms;
        const auto it = atoms.find(model.atom_name[static_cast<std::size_t>(a)]);
        if (it == atoms.end()) continue;
        native.model_coordinates[static_cast<std::size_t>(a)] = it->second;
        native.has_model_coordinate[static_cast<std::size_t>(a)] = 1;
    }
    for (int r = 0; r < model.n_res; ++r) {
        const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
        const std::array<std::pair<int, Vec3>, 4> backbone{{
            {model.idx[static_cast<std::size_t>(r)].N, residue.N},
            {model.idx[static_cast<std::size_t>(r)].CA, residue.CA},
            {model.idx[static_cast<std::size_t>(r)].C, residue.C},
            {model.idx[static_cast<std::size_t>(r)].O, residue.O},
        }};
        for (const auto& item : backbone) {
            if (item.first < 0) continue;
            native.model_coordinates[static_cast<std::size_t>(item.first)] = item.second;
            native.has_model_coordinate[static_cast<std::size_t>(item.first)] = 1;
        }
    }
    return native;
}

void write_pdb(const std::vector<Vec3>& coordinates, const Model& model, const fs::path& filename)
{
    require(static_cast<int>(coordinates.size()) == model.n_atoms, "coordinate count does not match model");
    std::ofstream out(filename);
    if (!out) throw Error("Could not open PDB for writing: " + filename.string());
    for (int a = 0; a < model.n_atoms; ++a) {
        const Vec3 xyz = coordinates[static_cast<std::size_t>(a)];
        char line[256];
        char atom_name[8];
        std::snprintf(atom_name, sizeof(atom_name), "%-3s", model.atom_name[static_cast<std::size_t>(a)].c_str());
        std::snprintf(line, sizeof(line), "%-6s%5d%5s%1s%3s %1s%4d%12.3f%8.3f%8.3f%6.2f%6.2f%12s%2s",
                      "ATOM", a + 1, atom_name, " ", model.res_name[static_cast<std::size_t>(a)].c_str(), "A",
                      model.res_num[static_cast<std::size_t>(a)], xyz.x, xyz.y, xyz.z, 1.0, 0.0,
                      model.element[static_cast<std::size_t>(a)].c_str(), " ");
        out << line << '\n';
    }
    if (model.has_cyclization && model.cyclization_conect[0] >= 0 && model.cyclization_conect[1] >= 0) {
        out << "CONECT" << std::setw(5) << model.cyclization_conect[0] + 1
            << std::setw(5) << model.cyclization_conect[1] + 1 << '\n';
    }
    out << "ENDMDL\n";
}

std::string result_csv_header()
{
    return "trajectory_id,mode,rank,has_candidate,filename,total,cyc,rep,hbond_count,hbond,oversat,rama,omega,"
           "thioether,disulfide_ramp,disulfide,rmsd,accept_count,accept_rate,native_rmsd,sa_seconds,pdb_seconds\n";
}

std::string result_to_csv_row(const TrajectoryResult& r)
{
    std::ostringstream out;
    out << r.trajectory_id << ',' << csv_escape(r.mode) << ',' << r.rank << ',' << (r.has_candidate ? 1 : 0) << ','
        << csv_escape(r.filename) << ',' << std::setprecision(17)
        << r.scores.total << ',' << r.scores.cyc << ',' << r.scores.rep << ',' << r.scores.hbond_count << ','
        << r.scores.hbond << ',' << r.scores.oversat << ',' << r.scores.rama << ',' << r.scores.omega << ','
        << r.scores.thioether << ',' << r.scores.disulfide_ramp << ',' << r.scores.disulfide << ','
        << r.scores.rmsd << ',' << r.accept_count << ',' << r.accept_rate << ',' << r.native_rmsd << ','
        << r.sa_seconds << ',' << r.pdb_seconds << '\n';
    return out.str();
}

void write_manifest(const Config& config,
                    const Model& model,
                    int mpi_size,
                    std::uint64_t global_seed,
                    const fs::path& filename)
{
    std::ofstream out(filename);
    if (!out) throw Error("Could not open manifest: " + filename.string());
    out << "{\n";
    out << "  \"schema\": \"cyclicchamp_run_manifest_v1\",\n";
    out << "  \"num_trajectories\": " << config.num_trajectories << ",\n";
    out << "  \"steps\": " << config.steps << ",\n";
    out << "  \"perturbation\": {\n";
    out << "    \"enabled\": " << (config.perturbation.enabled ? "true" : "false") << ",\n";
    out << "    \"num_trajectories\": "
        << config.perturbation.num_trajectories.value_or(config.num_trajectories) << ",\n";
    out << "    \"steps\": " << config.perturbation.steps << ",\n";
    out << "    \"initial_torsion_perturb\": " << config.perturbation.initial_torsion_perturb << ",\n";
    out << "    \"phi_psi_k0\": " << rad2deg(config.perturbation.phi_psi_k0) << ",\n";
    out << "    \"rmsd_weight\": " << config.perturbation.rmsd_weight << ",\n";
    out << "    \"rmsd_criteria\": " << config.perturbation.rmsd_criteria << "\n";
    out << "  },\n";
    out << "  \"mpi_size\": " << mpi_size << ",\n";
    out << "  \"seed\": " << global_seed << ",\n";
    out << "  \"asset_dir\": " << std::quoted(config.asset_dir) << ",\n";
    out << "  \"cyclization_type\": " << std::quoted(config.cyclization_type) << ",\n";
    out << "  \"n_res\": " << model.n_res << ",\n";
    out << "  \"n_atoms\": " << model.n_atoms << ",\n";
    out << "  \"sequence\": [";
    for (std::size_t i = 0; i < model.sequence.size(); ++i) {
        if (i) out << ", ";
        out << std::quoted(model.sequence[i]);
    }
    out << "]\n";
    out << "}\n";
}
} // namespace cc
