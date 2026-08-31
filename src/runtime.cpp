// Converts a descriptive molecular model into immutable arrays optimized for repeated coordinate and score calls.
// It loads every statistical energy table, selects active objectives and criteria, and precomputes the SA schedule.
#include "runtime.hpp"

#include "utility.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <queue>
#include <sstream>

namespace cc {
namespace fs = std::filesystem;

namespace {
// Ideal local geometry is selected by the internal residue family. These values define every Cartesian build,
// keeping bond lengths and angles fixed while phi, psi, omega, and linker torsions remain the sampled variables.
struct ResidueGeometry {
    std::map<std::string, double> v;
};

double geom_value(const ResidueGeometry& geom, const std::string& name)
{
    auto it = geom.v.find(name);
    return it == geom.v.end() ? 0.0 : it->second;
}

ResidueGeometry geometry_for_residue(const Residue& res)
{
    ResidueGeometry g;
    auto set = [&](const std::string& name, double value) { g.v[name] = value; };
    if (res.family == "gly") {
        set("CN", 1.329); set("NCa", 1.458); set("CaC", 1.523); set("CO", 1.231); set("NH", 1.010);
        set("CNCa", deg2rad(121.7)); set("NCaC", deg2rad(111.2)); set("CaCN", deg2rad(116.2));
        set("CaCO", deg2rad(120.8)); set("CaNH", deg2rad(119.2));
        set("CaHa1", 1.090168); set("NCaHa1", deg2rad(180.0 - 70.5)); set("CNCaHa1", deg2rad(121.4));
        set("CaHa2", 1.089353); set("NCaHa2", deg2rad(180.0 - 70.5)); set("H1NCaHa2", deg2rad(117.2));
        set("NCaCO", kPi); set("CCaNH", kPi);
    } else if (res.family == "ala") {
        set("CN", 1.329); set("NCa", 1.458); set("CaC", 1.523); set("CO", 1.231); set("NH", 1.010);
        set("CaCb", 1.522); set("CNCa", deg2rad(121.7)); set("NCaC", deg2rad(111.2)); set("CaCN", deg2rad(116.2));
        set("CaCO", deg2rad(120.8)); set("CaNH", deg2rad(119.2)); set("NCaCb", deg2rad(110.4));
        set("CNCaCb", deg2rad(-122.8)); set("CaHa", 1.090078); set("NCaHa", deg2rad(180.0 - 71.9));
        set("CbNCaHa", deg2rad(-119.0)); set("NCaCO", kPi); set("CCaNH", kPi);
    } else if (res.family == "nala") {
        set("CN", 1.329); set("NCa", 1.458); set("CaC", 1.523); set("CO", 1.231); set("CaCb", 1.522);
        set("NCm", 1.449); set("CNCa", deg2rad(121.7)); set("NCaC", deg2rad(111.2)); set("CaCN", deg2rad(116.2));
        set("CaCO", deg2rad(120.8)); set("NCaCb", deg2rad(110.4)); set("CNCaCb", deg2rad(-122.8));
        set("CaNCm", deg2rad(119.2)); set("CCaNCm", deg2rad(-180.0));
        set("CaHa", 1.090078); set("NCaHa", deg2rad(180.0 - 71.9)); set("CbNCaHa", deg2rad(-119.0));
        set("NCaCO", kPi);
    } else if (res.family == "cys") {
        set("CN", 1.329); set("NCa", 1.458); set("CaC", 1.523); set("CO", 1.231); set("NH", 1.010);
        set("CaCb", 1.529); set("CbS", 1.809); set("CNCa", deg2rad(121.7)); set("NCaC", deg2rad(111.2));
        set("CaCN", deg2rad(116.2)); set("CaCO", deg2rad(120.8)); set("CaNH", deg2rad(119.2));
        set("NCaCb", deg2rad(110.6)); set("CNCaCb", deg2rad(-121.6)); set("CaCbS", deg2rad(114.1));
        set("CaHa", 1.090059); set("NCaHa", deg2rad(180.0 - 71.5)); set("CbNCaHa", deg2rad(-119.0));
        set("OCaCOXT", kPi); set("NCaCO", kPi); set("CCaNH", kPi); set("CbSCp", deg2rad(101.5));
    } else if (res.family == "pro") {
        set("CN", 1.329); set("NCa", 1.458); set("CaC", 1.523); set("CO", 1.231); set("CaCb", 1.532);
        set("CbCg", 1.491); set("CgCd", 1.506); set("CNCa", deg2rad(121.7)); set("NCaC", deg2rad(111.2));
        set("CaCN", deg2rad(116.2)); set("CaCO", deg2rad(120.8)); set("NCaCb", deg2rad(103.0));
        set("CNCaCb", deg2rad(-119.7)); set("CaCbCg", deg2rad(104.2)); set("NCaCbCg", deg2rad(30.0));
        set("CbCgCd", deg2rad(104.4)); set("CaCbCgCd", deg2rad(-33.9));
        set("CaHa", 1.100000); set("NCaHa", deg2rad(180.0 - 70.8)); set("CbNCaHa", deg2rad(-118.0));
        set("NCaCO", kPi);
    } else if (res.family == "sar") {
        set("CN", 1.350); set("NCa", 1.441); set("CaC", 1.532); set("CO", 1.231); set("NCm", 1.469);
        set("CNCa", deg2rad(115.1)); set("NCaC", deg2rad(112.5)); set("CaCN", deg2rad(117.3));
        set("CaCO", deg2rad(120.8)); set("CaNCm", deg2rad(118.3)); set("CCaNCm", deg2rad(-180.0));
        set("CaHa1", 1.085064); set("NCaHa1", deg2rad(180.0 - 71.074925)); set("CNCaHa1", deg2rad(119.349069));
        set("CaHa2", 1.077288); set("NCaHa2", deg2rad(180.0 - 71.017432)); set("H1NCaHa2", deg2rad(117.587394));
        set("NCaCO", kPi);
    } else {
        throw Error("Unsupported residue family: " + res.family);
    }
    return g;
}

// Enumerate backbone hydrogen-bond donors and acceptors once, including the extra thioether carbonyl and terminus.
struct HbondModelIndices {
    std::vector<int> acceptorO, acceptorC, acceptorCA, acceptorRes;
    std::vector<int> donorH, donorN, donorCA, donorRes;
    int ring_size = 0;
    bool cyclic = true;
};

int hbond_slot(const Model& model, int r0)
{
    return model.is_thioether ? r0 + 2 : r0 + 1;
}

HbondModelIndices build_hbond_indices(const Model& model)
{
    HbondModelIndices hb;
    hb.ring_size = model.is_thioether ? model.n_res + 2 : model.n_res;
    hb.cyclic = model.has_cyclization;
    if (model.is_thioether) {
        hb.acceptorO.push_back(model.linker_op1);
        hb.acceptorC.push_back(model.linker_co);
        hb.acceptorCA.push_back(model.linker_cp2);
        hb.acceptorRes.push_back(1);
    }
    for (int r = 0; r < model.n_res; ++r) {
        hb.acceptorO.push_back(model.idx[r].O);
        hb.acceptorC.push_back(model.idx[r].C);
        hb.acceptorCA.push_back(model.idx[r].CA);
        hb.acceptorRes.push_back(hbond_slot(model, r));
    }
    if (model.is_thioether && model.idx[model.thioether_res].OXT >= 0) {
        const Idx& id = model.idx[model.thioether_res];
        hb.acceptorO.push_back(id.OXT);
        hb.acceptorC.push_back(id.C);
        hb.acceptorCA.push_back(id.CA);
        hb.acceptorRes.push_back(model.n_res + 2);
    }
    for (int r = 0; r < model.n_res; ++r) {
        if (model.idx[r].H >= 0) {
            hb.donorH.push_back(model.idx[r].H);
            hb.donorN.push_back(model.idx[r].N);
            hb.donorCA.push_back(model.idx[r].CA);
            hb.donorRes.push_back(hbond_slot(model, r));
        }
    }
    return hb;
}

// Rama assets contain both a discrete allowed map and bicubic coefficients for continuous scoring.
struct RamaEntry {
    std::string template_name;
    std::string situation;
    std::string resname;
    std::string source_file;
    bool is_prepro = false;
    bool mirror = false;
    double allowed_energy_cutoff = 12.0;
    int n_bins = 36;
    double step = deg2rad(10.0);
    std::array<double, 2> offset_deg{0.0, 0.0};
    std::vector<double> phi_grid;
    std::vector<double> psi_grid;
    std::vector<double> raw_score;
    std::vector<unsigned char> map;
    std::vector<double> coeff;
};

std::string rama_cache_name(const std::string& residue_name, bool use_prepro)
{
    return "rama_prepro_" + upper(residue_name) + "_" + (use_prepro ? "prepro" : "normal") + ".table";
}


RamaEntry load_rama_entry(const fs::path& path)
{
    std::ifstream in(path);
    if (!in) throw Error("Missing Rama asset: " + path.string());
    std::string token;
    in >> token;
    if (token != "CYCLICCHAMP_RAMA_V1") throw Error("Invalid Rama asset header: " + path.string());
    RamaEntry e;
    bool seen_template = false;
    bool seen_situation = false;
    bool seen_resname = false;
    bool seen_source_file = false;
    bool seen_is_prepro = false;
    bool seen_mirror = false;
    bool seen_allowed_energy_cutoff = false;
    bool seen_n_bins = false;
    bool seen_step = false;
    bool seen_offset_deg = false;
    bool seen_phi_grid = false;
    bool seen_psi_grid = false;
    bool seen_raw_score = false;
    bool seen_map = false;
    bool seen_coeff = false;
    while (in >> token) {
        if (token == "END") break;
        if (token == "template") { in >> e.template_name; seen_template = true; }
        else if (token == "situation") { in >> e.situation; seen_situation = true; }
        else if (token == "resname") { in >> e.resname; seen_resname = true; }
        else if (token == "source_file") { in >> e.source_file; seen_source_file = true; }
        else if (token == "is_prepro") { int v; in >> v; e.is_prepro = v != 0; seen_is_prepro = true; }
        else if (token == "mirror") { int v; in >> v; e.mirror = v != 0; seen_mirror = true; }
        else if (token == "allowed_energy_cutoff") { in >> e.allowed_energy_cutoff; seen_allowed_energy_cutoff = true; }
        else if (token == "n_bins") { in >> e.n_bins; seen_n_bins = true; }
        else if (token == "step") { in >> e.step; seen_step = true; }
        else if (token == "offset_deg") { in >> e.offset_deg[0] >> e.offset_deg[1]; seen_offset_deg = true; }
        else if (token == "phi_grid") {
            e.phi_grid.resize(static_cast<std::size_t>(e.n_bins));
            for (double& x : e.phi_grid) in >> x;
            seen_phi_grid = true;
        } else if (token == "psi_grid") {
            e.psi_grid.resize(static_cast<std::size_t>(e.n_bins));
            for (double& x : e.psi_grid) in >> x;
            seen_psi_grid = true;
        } else if (token == "raw_score") {
            e.raw_score.resize(static_cast<std::size_t>(e.n_bins * e.n_bins));
            for (double& x : e.raw_score) in >> x;
            seen_raw_score = true;
        } else if (token == "Map") {
            e.map.resize(static_cast<std::size_t>(e.n_bins * e.n_bins));
            int v = 0;
            for (auto& x : e.map) {
                in >> v;
                x = static_cast<unsigned char>(v != 0);
            }
            seen_map = true;
        } else if (token == "A") {
            e.coeff.resize(static_cast<std::size_t>(e.n_bins * e.n_bins * 16));
            for (double& x : e.coeff) in >> x;
            seen_coeff = true;
        } else {
            throw Error("Unexpected token in Rama asset " + path.string() + ": " + token);
        }
    }
    require(seen_template && seen_situation && seen_resname && seen_source_file &&
                seen_is_prepro && seen_mirror && seen_allowed_energy_cutoff &&
                seen_n_bins && seen_step && seen_offset_deg && seen_phi_grid &&
                seen_psi_grid && seen_raw_score && seen_map && seen_coeff,
            "Incomplete Rama asset metadata: " + path.string());
    require(static_cast<bool>(in), "Could not read complete Rama asset: " + path.string());
    require(e.n_bins == 36, "Unsupported Rama bin count in " + path.string());
    require(std::abs(e.step - deg2rad(10.0)) < 1e-12, "Unsupported Rama step in " + path.string());
    require(e.phi_grid.size() == 36U && e.psi_grid.size() == 36U &&
                e.raw_score.size() == 36U * 36U && e.map.size() == 36U * 36U &&
                e.coeff.size() == 36U * 36U * 16U,
            "Incomplete Rama asset arrays: " + path.string());
    return e;
}

std::string expected_rama_source_file(const std::string& template_name, bool use_prepro)
{
    const std::string t = upper(template_name);
    if (t == "NALA" || t == "DNALA") {
        return use_prepro ? "NMe_ALA_prepro_MP2_RosettaQM.rama" : "NMe_ALA_MP2_RosettaQM.rama";
    }
    if (t == "SAR") return use_prepro ? "sarcosine_ramatable_prepro_MM.txt" : "sarcosine_ramatable_MM.txt";
    return use_prepro ? "prepro.ramaProb" : "all.ramaProb";
}

std::string expected_rama_resname(const std::string& template_name)
{
    const std::string t = upper(template_name);
    if (t == "NALA" || t == "DNALA") return "NMe_ALA";
    if (t == "SAR") return "GENERIC_NMETHYLGLYCINE_AA";
    if (t == "DALA") return "ALA";
    if (t == "DCYS") return "CYS";
    if (t == "DPRO") return "PRO";
    return t;
}

double expected_rama_allowed_energy_cutoff(const std::string& template_name)
{
    const std::string t = upper(template_name);
    return (t == "NALA" || t == "DNALA") ? 6.0 : 12.0;
}

double active_rama_allowed_energy_cutoff(const std::string& template_name, const Config& config)
{
    const std::string t = upper(template_name);
    return (t == "NALA" || t == "DNALA") ? config.rama_cutoff_methyl : config.rama_cutoff;
}

// Rebuild the active allowed map from the user cutoff, removing tiny disconnected islands that would produce
// isolated and difficult-to-sample de novo states.
std::vector<unsigned char> allowed_map_from_raw_score(const std::vector<double>& raw_score,
                                                      double allowed_energy_cutoff,
                                                      int n_bins)
{
    constexpr std::size_t min_component_size = 10;
    const int n_total = n_bins * n_bins;
    require(raw_score.size() == static_cast<std::size_t>(n_total), "Rama raw score size mismatch");

    std::vector<unsigned char> map(static_cast<std::size_t>(n_total), 0);
    for (int idx = 0; idx < n_total; ++idx) {
        map[static_cast<std::size_t>(idx)] =
            static_cast<unsigned char>(raw_score[static_cast<std::size_t>(idx)] <= allowed_energy_cutoff);
    }

    std::vector<unsigned char> visited(static_cast<std::size_t>(n_total), 0);
    std::vector<unsigned char> cleaned(static_cast<std::size_t>(n_total), 0);
    auto index = [n_bins](int i, int j) { return i * n_bins + j; };

    for (int i0 = 0; i0 < n_bins; ++i0) {
        for (int j0 = 0; j0 < n_bins; ++j0) {
            const int start = index(i0, j0);
            if (!map[static_cast<std::size_t>(start)] || visited[static_cast<std::size_t>(start)]) continue;

            std::vector<int> component;
            std::queue<int> q;
            q.push(start);
            visited[static_cast<std::size_t>(start)] = 1;

            while (!q.empty()) {
                const int current = q.front();
                q.pop();
                component.push_back(current);
                const int i = current / n_bins;
                const int j = current % n_bins;

                for (int di = -1; di <= 1; ++di) {
                    for (int dj = -1; dj <= 1; ++dj) {
                        if (di == 0 && dj == 0) continue;
                        const int ni = (i + di + n_bins) % n_bins;
                        const int nj = (j + dj + n_bins) % n_bins;
                        const int next = index(ni, nj);
                        const auto next_idx = static_cast<std::size_t>(next);
                        if (map[next_idx] && !visited[next_idx]) {
                            visited[next_idx] = 1;
                            q.push(next);
                        }
                    }
                }
            }

            if (component.size() >= min_component_size) {
                for (int idx : component) cleaned[static_cast<std::size_t>(idx)] = 1;
            }
        }
    }

    return cleaned;
}

void validate_rama_entry_for_residue(const RamaEntry& e,
                                     const std::string& asset_name,
                                     const Residue& residue,
                                     bool use_prepro)
{
    const std::string expected_template = upper(residue.rama_template);
    const std::string expected_situation = use_prepro ? "prepro" : "normal";
    require(upper(e.template_name) == expected_template,
            "Rama asset template mismatch for " + asset_name + ": expected " +
                expected_template + ", got " + e.template_name);
    require(e.situation == expected_situation,
            "Rama asset situation mismatch for " + asset_name + ": expected " +
                expected_situation + ", got " + e.situation);
    require(e.is_prepro == use_prepro,
            "Rama asset prepro flag mismatch for " + asset_name);
    require(std::abs(e.allowed_energy_cutoff - expected_rama_allowed_energy_cutoff(expected_template)) < 1e-12,
            "Unsupported Rama allowed-energy cutoff in " + asset_name + ": expected " +
                std::to_string(expected_rama_allowed_energy_cutoff(expected_template)) + ", got " +
                std::to_string(e.allowed_energy_cutoff));
    require(e.source_file == expected_rama_source_file(expected_template, use_prepro),
            "Rama asset source file mismatch for " + asset_name + ": expected " +
                expected_rama_source_file(expected_template, use_prepro) + ", got " + e.source_file);
    require(e.resname == expected_rama_resname(expected_template),
            "Rama asset residue name mismatch for " + asset_name + ": expected " +
                expected_rama_resname(expected_template) + ", got " + e.resname);
}

// Statistical-potential loaders validate versioned assets before their coefficients enter the immutable runtime.
std::vector<double> read_numeric_payload(const fs::path& path, const std::string& expected_header,
                                         std::map<std::string, double>& scalars)
{
    std::ifstream in(path);
    if (!in) throw Error("Could not open asset: " + path.string());
    std::string token;
    in >> token;
    if (token != expected_header) throw Error("Invalid asset header: " + path.string());
    std::vector<double> payload;
    while (in >> token) {
        if (token == "END") break;
        if (token == "beta") {
            int n = 0;
            in >> n;
            payload.resize(static_cast<std::size_t>(n));
            for (double& x : payload) in >> x;
        } else {
            double value = 0.0;
            in >> value;
            scalars[token] = value;
        }
    }
    return payload;
}

ThioetherPotential load_thioether_potential(const fs::path& asset_dir)
{
    const fs::path path = asset_dir / "disulfide_thioether" / "thioether_dihedral_potential.table";
    if (!fs::exists(path)) return {};
    std::map<std::string, double> scalars;
    std::vector<double> beta = read_numeric_payload(path, "CYCLICCHAMP_THIOETHER_V1", scalars);
    ThioetherPotential p;
    p.enabled = true;
    p.beta = std::move(beta);
    p.y_mean = scalars["y_mean"];
    p.K12 = static_cast<int>(scalars["K12"]);
    p.K23 = static_cast<int>(scalars["K23"]);
    return p;
}

std::array<std::vector<double>, 2> read_omega_table(const fs::path& path)
{
    std::ifstream in(path);
    if (!in) throw Error("Missing omega table: " + path.string());
    std::vector<double> mu(36U * 36U, std::numeric_limits<double>::quiet_NaN());
    std::vector<double> sigma(36U * 36U, std::numeric_limits<double>::quiet_NaN());
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        std::vector<double> v;
        double x = 0.0;
        while (row >> x) v.push_back(x);
        if (v.size() != 6) throw Error("Invalid omega row in " + path.string());
        const int i = static_cast<int>(v[0]);
        const int j = static_cast<int>(v[1]);
        require(i >= 0 && i < 36 && j >= 0 && j < 36, "Omega table index out of range");
        mu[static_cast<std::size_t>(i * 36 + j)] = v[4];
        sigma[static_cast<std::size_t>(i * 36 + j)] = v[5];
    }
    for (std::size_t i = 0; i < mu.size(); ++i) {
        require(std::isfinite(mu[i]) && std::isfinite(sigma[i]) && sigma[i] > 0.0, "Incomplete omega table: " + path.string());
    }
    return {mu, sigma};
}

Spline read_disulfide_spline(std::istream& in, const std::string& label, int n_breaks, const fs::path& path)
{
    require(n_breaks >= 2, "Invalid disulfide spline break count for " + label + ": " + path.string());
    Spline spline;
    std::string token;
    in >> token;
    require(token == "breaks", "Expected breaks block for disulfide spline " + label + ": " + path.string());
    spline.breaks.resize(static_cast<std::size_t>(n_breaks));
    for (double& x : spline.breaks) in >> x;
    in >> token;
    require(token == "coefficients", "Expected coefficients block for disulfide spline " + label + ": " + path.string());
    spline.coeff.resize(static_cast<std::size_t>(n_breaks - 1));
    for (auto& row : spline.coeff) {
        for (double& value : row) in >> value;
    }
    require(static_cast<bool>(in), "Could not read disulfide spline " + label + ": " + path.string());
    return spline;
}

std::map<std::string, Spline> load_disulfide_splines(const fs::path& path)
{
    std::ifstream in(path);
    if (!in) throw Error("Missing disulfide spline asset: " + path.string());
    std::string token;
    in >> token;
    if (token != "CYCLICCHAMP_DISULFIDE_SPLINES_V1") throw Error("Invalid disulfide spline header: " + path.string());
    std::map<std::string, Spline> splines;
    while (in >> token) {
        if (token == "END") break;
        require(token == "spline", "Invalid disulfide spline token in " + path.string());
        std::string label;
        int n_breaks = 0;
        in >> label >> n_breaks;
        splines[label] = read_disulfide_spline(in, label, n_breaks, path);
    }
    for (const std::string label : {"CaCbCb", "CaCbCbCa", "NCaCaC"}) {
        require(splines.find(label) != splines.end(), "Missing disulfide spline " + label + ": " + path.string());
    }
    return splines;
}
} // namespace

// Copy one named ideal-geometry value from temporary residue records into a compact residue-indexed array.
static void push_geom_field(std::vector<double>& values, const std::vector<ResidueGeometry>& geoms, const std::string& name)
{
    values.resize(geoms.size());
    for (std::size_t i = 0; i < geoms.size(); ++i) values[i] = geom_value(geoms[i], name);
}

// Runtime construction proceeds once per invocation; trajectories then share the same read-only packed model.
Runtime build_runtime(const Model& model, const Config& config, const fs::path& asset_dir)
{
    Runtime core;
    core.n_res = model.n_res;
    core.n_atoms = model.n_atoms;
    core.has_cyclization = model.has_cyclization;
    core.is_thioether = model.is_thioether;
    core.thioether_res = model.thioether_res;
    const int n = model.n_res;
    auto pack_idx = [&](auto member) {
        std::vector<int> out(static_cast<std::size_t>(n));
        for (int r = 0; r < n; ++r) out[static_cast<std::size_t>(r)] = model.idx[static_cast<std::size_t>(r)].*member;
        return out;
    };
    core.N = pack_idx(&Idx::N); core.H = pack_idx(&Idx::H); core.CA = pack_idx(&Idx::CA);
    core.HA = pack_idx(&Idx::HA); core.HA1 = pack_idx(&Idx::HA1); core.HA2 = pack_idx(&Idx::HA2);
    core.C = pack_idx(&Idx::C);
    core.O = pack_idx(&Idx::O); core.OXT = pack_idx(&Idx::OXT); core.CB = pack_idx(&Idx::CB); core.CN = pack_idx(&Idx::CN);
    core.SG = pack_idx(&Idx::SG); core.CG = pack_idx(&Idx::CG); core.CD = pack_idx(&Idx::CD);
    core.linker_CP2 = model.linker_cp2; core.linker_CO = model.linker_co; core.linker_OP1 = model.linker_op1;
    // Pack atom indices, ideal local geometry, chirality, and fixed bond-angle transforms for coordinate building.
    if (model.is_thioether) {
        core.linker_SCp = 1.817; core.linker_CpCo = 1.512; core.linker_CoN = 1.361; core.linker_CoO = 1.201;
        core.linker_SCpCo = deg2rad(116.5); core.linker_CpCoN = deg2rad(115.2);
        core.linker_CpCoO = deg2rad(122.2); core.linker_NCpCoO = kPi;
        core.linker_T_SCpCo = T(core.linker_SCpCo);
        core.linker_T_CpCoN = T(core.linker_CpCoN);
    }
    core.has_H.resize(n); core.is_nsub.resize(n); core.is_pro.resize(n); core.chirality.resize(n);
    std::vector<ResidueGeometry> geoms(static_cast<std::size_t>(n));
    for (int r = 0; r < n; ++r) {
        const Residue& res = model.residues[static_cast<std::size_t>(r)];
        core.has_H[static_cast<std::size_t>(r)] = static_cast<unsigned char>(res.has_H);
        core.is_nsub[static_cast<std::size_t>(r)] = static_cast<unsigned char>(res.is_nsub);
        core.is_pro[static_cast<std::size_t>(r)] = static_cast<unsigned char>(res.is_pro);
        core.chirality[static_cast<std::size_t>(r)] = res.chirality;
        geoms[static_cast<std::size_t>(r)] = geometry_for_residue(res);
        if (res.family == "ala") core.attach_type.push_back(1);
        else if (res.family == "nala") core.attach_type.push_back(2);
        else if (res.family == "cys") core.attach_type.push_back(model.is_thioether && r == model.thioether_res ? 4 : 3);
        else if (res.family == "sar") core.attach_type.push_back(5);
        else if (res.family == "pro") core.attach_type.push_back(6);
        else core.attach_type.push_back(0);
    }
    push_geom_field(core.geom.CN, geoms, "CN"); push_geom_field(core.geom.NCa, geoms, "NCa");
    push_geom_field(core.geom.CaC, geoms, "CaC"); push_geom_field(core.geom.CO, geoms, "CO");
    push_geom_field(core.geom.NH, geoms, "NH"); push_geom_field(core.geom.CaCb, geoms, "CaCb");
    push_geom_field(core.geom.CbS, geoms, "CbS"); push_geom_field(core.geom.CbCg, geoms, "CbCg");
    push_geom_field(core.geom.CgCd, geoms, "CgCd"); push_geom_field(core.geom.NCm, geoms, "NCm");
    push_geom_field(core.geom.CNCa, geoms, "CNCa"); push_geom_field(core.geom.NCaC, geoms, "NCaC");
    push_geom_field(core.geom.CaCN, geoms, "CaCN"); push_geom_field(core.geom.CaCO, geoms, "CaCO");
    push_geom_field(core.geom.OCaCOXT, geoms, "OCaCOXT"); push_geom_field(core.geom.CaNH, geoms, "CaNH");
    push_geom_field(core.geom.NCaCO, geoms, "NCaCO"); push_geom_field(core.geom.CCaNH, geoms, "CCaNH");
    push_geom_field(core.geom.NCaCb, geoms, "NCaCb"); push_geom_field(core.geom.CNCaCb, geoms, "CNCaCb");
    push_geom_field(core.geom.CaCbS, geoms, "CaCbS"); push_geom_field(core.geom.CbSCp, geoms, "CbSCp");
    push_geom_field(core.geom.CaNCm, geoms, "CaNCm"); push_geom_field(core.geom.CCaNCm, geoms, "CCaNCm");
    push_geom_field(core.geom.CaCbCg, geoms, "CaCbCg"); push_geom_field(core.geom.NCaCbCg, geoms, "NCaCbCg");
    push_geom_field(core.geom.CbCgCd, geoms, "CbCgCd"); push_geom_field(core.geom.CaCbCgCd, geoms, "CaCbCgCd");
    push_geom_field(core.geom.CaHa, geoms, "CaHa"); push_geom_field(core.geom.NCaHa, geoms, "NCaHa");
    push_geom_field(core.geom.CbNCaHa, geoms, "CbNCaHa");
    push_geom_field(core.geom.CaHa1, geoms, "CaHa1"); push_geom_field(core.geom.NCaHa1, geoms, "NCaHa1");
    push_geom_field(core.geom.CNCaHa1, geoms, "CNCaHa1");
    push_geom_field(core.geom.CaHa2, geoms, "CaHa2"); push_geom_field(core.geom.NCaHa2, geoms, "NCaHa2");
    push_geom_field(core.geom.H1NCaHa2, geoms, "H1NCaHa2");
    for (int r = 0; r < n; ++r) {
        core.T_CNCa.push_back(T(core.geom.CNCa[r]));
        core.T_NCaC.push_back(T(core.geom.NCaC[r]));
        core.T_CaCN.push_back(T(core.geom.CaCN[r]));
    }

    // Load each distinct Rama table once, then expand it into residue-specific
    // packed arrays with active cutoffs and D-residue mirroring applied.
    core.rama.n_bins = 36;
    core.rama.inv_step_deg = 0.1;
    core.rama.map.assign(static_cast<std::size_t>(n * 36 * 36), 0);
    core.rama.coeff.assign(static_cast<std::size_t>(n * 36 * 36 * 16), 0.0);
    core.rama.offset_deg.resize(n); core.rama.phi_grid.resize(static_cast<std::size_t>(n * 36));
    core.rama.psi_grid.resize(static_cast<std::size_t>(n * 36)); core.rama.mirror.resize(n);
    core.rama.allowed_i.resize(n); core.rama.allowed_j.resize(n);
    std::map<std::string, RamaEntry> loaded_rama;
    for (int r = 0; r < n; ++r) {
        const bool prepro = model.residues[static_cast<std::size_t>((r + 1) % n)].is_prepro_trigger;
        const std::string file = rama_cache_name(model.residues[static_cast<std::size_t>(r)].rama_template, prepro);
        auto it = loaded_rama.find(file);
        if (it == loaded_rama.end()) it = loaded_rama.emplace(file, load_rama_entry(asset_dir / "RamaMap" / file)).first;
        const RamaEntry& e = it->second;
        validate_rama_entry_for_residue(e, file, model.residues[static_cast<std::size_t>(r)], prepro);
        const double active_cutoff = active_rama_allowed_energy_cutoff(
            model.residues[static_cast<std::size_t>(r)].rama_template, config);
        const std::vector<unsigned char> active_map =
            allowed_map_from_raw_score(e.raw_score, active_cutoff, e.n_bins);
        const bool rama_mirror = model.residues[static_cast<std::size_t>(r)].rama_mirror;
        core.rama.offset_deg[static_cast<std::size_t>(r)] = e.offset_deg;
        core.rama.mirror[static_cast<std::size_t>(r)] = static_cast<unsigned char>(rama_mirror);
        for (int i = 0; i < 36; ++i) {
            core.rama.phi_grid[static_cast<std::size_t>(r * 36 + i)] = rama_mirror ? wrap_angle(-e.phi_grid[static_cast<std::size_t>(i)]) : e.phi_grid[static_cast<std::size_t>(i)];
            core.rama.psi_grid[static_cast<std::size_t>(r * 36 + i)] = rama_mirror ? wrap_angle(-e.psi_grid[static_cast<std::size_t>(i)]) : e.psi_grid[static_cast<std::size_t>(i)];
        }
        for (int i = 0; i < 36; ++i) {
            for (int j = 0; j < 36; ++j) {
                const auto src = static_cast<std::size_t>(i * 36 + j);
                const auto dst = static_cast<std::size_t>((r * 36 + i) * 36 + j);
                core.rama.map[dst] = active_map[src];
                if (active_map[src]) {
                    core.rama.allowed_i[static_cast<std::size_t>(r)].push_back(i);
                    core.rama.allowed_j[static_cast<std::size_t>(r)].push_back(j);
                }
                for (int k = 0; k < 16; ++k) {
                    core.rama.coeff[static_cast<std::size_t>(((r * 36 + i) * 36 + j) * 16 + k)] =
                        e.coeff[static_cast<std::size_t>((i * 36 + j) * 16 + k)];
                }
            }
        }
    }

    // Omega tables provide trans means and widths conditioned on residue class and the 36x36 phi/psi grid.
    core.omega.normalization = std::log(1.0 / (6.0 * std::sqrt(2.0 * kPi)));
    core.omega.mu.assign(4U * 36U * 36U, 0.0);
    core.omega.sigma.assign(4U * 36U * 36U, 0.0);
    core.omega.entropy.assign(4U * 36U * 36U, 0.0);
    core.omega.inv_2sigma2.assign(4U * 36U * 36U, 0.0);
    const std::array<std::string, 4> omega_files{"omega_ppdep.all.txt", "omega_ppdep.gly.txt", "omega_ppdep.pro.txt", "omega_ppdep.valile.txt"};
    for (int t = 0; t < 4; ++t) {
        auto tables = read_omega_table(asset_dir / "OmegaMap" / omega_files[static_cast<std::size_t>(t)]);
        for (int idx = 0; idx < 36 * 36; ++idx) {
            const std::size_t off = static_cast<std::size_t>(t * 36 * 36 + idx);
            core.omega.mu[off] = tables[0][static_cast<std::size_t>(idx)];
            core.omega.sigma[off] = tables[1][static_cast<std::size_t>(idx)];
            core.omega.entropy[off] = std::log(core.omega.sigma[off] * std::sqrt(2.0 * kPi));
            core.omega.inv_2sigma2[off] = 1.0 / (2.0 * core.omega.sigma[off] * core.omega.sigma[off]);
        }
    }
    core.omega.table_code.resize(n); core.omega.mirror.resize(n);
    for (int r = 0; r < n; ++r) {
        const std::string table = upper(model.residues[static_cast<std::size_t>(r)].omega_table);
        if (table == "ALL") core.omega.table_code[r] = 0;
        else if (table == "GLY") core.omega.table_code[r] = 1;
        else if (table == "PRO") core.omega.table_code[r] = 2;
        else if (table == "VALILE") core.omega.table_code[r] = 3;
        else throw Error("Unsupported omega table identity: " + table);
        core.omega.mirror[r] = static_cast<unsigned char>(model.residues[static_cast<std::size_t>(r)].omega_mirror);
    }

    // Nonbonded pairs exclude atoms separated by fewer than four covalent bonds and soften exactly four-bond pairs.
    // Residue-pair grouping enables inexpensive CA-distance pruning in the repulsion kernel.
    core.rep.threshold = 5.0 * 2.0 * std::sqrt(3.0);
    std::vector<std::array<int, 2>> group_keys;
    std::vector<std::vector<std::array<double, 7>>> group_pairs;
    auto find_group = [&](std::array<int, 2> key, int ca1, int ca2) {
        for (std::size_t i = 0; i < group_keys.size(); ++i) if (group_keys[i] == key) return static_cast<int>(i);
        group_keys.push_back(key);
        core.rep.group_ca1.push_back(ca1);
        core.rep.group_ca2.push_back(ca2);
        group_pairs.emplace_back();
        return static_cast<int>(group_keys.size()) - 1;
    };
    for (int a1 = 0; a1 < model.n_atoms - 1; ++a1) {
        const int r1 = model.atoms[a1].res_index;
        for (int a2 = a1 + 1; a2 < model.n_atoms; ++a2) {
            const int k = model.distances[a1][a2];
            if (k < 4) continue;
            const int r2 = model.atoms[a2].res_index;
            std::array<int, 2> key{0, 0};
            int ca1 = -1, ca2 = -1;
            if (r1 >= 0 && r2 >= 0) {
                key = {std::min(r1, r2) + 1, std::max(r1, r2) + 1};
                ca1 = model.idx[r1].CA;
                ca2 = model.idx[r2].CA;
            }
            const double weight = k == 4 ? 0.2 : 1.0;
            const double sigma = model.lj_radius[a1] + model.lj_radius[a2];
            const double epsilon = std::sqrt(model.lj_well[a1] * model.lj_well[a2]);
            const double ratio = 5.0 / 3.0;
            const double linear_m = 20.0 * epsilon / sigma * (-std::pow(ratio, 12) + std::pow(ratio, 6));
            const double linear_b = epsilon * (13.0 * std::pow(ratio, 12) - 14.0 * std::pow(ratio, 6) + 1.0);
            const int g = find_group(key, ca1, ca2);
            group_pairs[static_cast<std::size_t>(g)].push_back({static_cast<double>(a1), static_cast<double>(a2), sigma * sigma,
                                                                 (0.6 * sigma) * (0.6 * sigma), weight * epsilon,
                                                                 weight * linear_m, weight * linear_b});
        }
    }
    for (std::size_t g = 0; g < group_pairs.size(); ++g) {
        for (auto p : group_pairs[g]) {
            core.rep.group_id.push_back(static_cast<int>(g));
            core.rep.a1.push_back(static_cast<int>(p[0])); core.rep.a2.push_back(static_cast<int>(p[1]));
            core.rep.sigma2.push_back(p[2]); core.rep.linear_cutoff2.push_back(p[3]);
            core.rep.weighted_epsilon.push_back(p[4]); core.rep.weighted_linear_m.push_back(p[5]); core.rep.weighted_linear_b.push_back(p[6]);
        }
    }
    core.rep.n_pairs = static_cast<int>(core.rep.a1.size());
    core.rep.n_groups = static_cast<int>(core.rep.group_ca1.size());

    // Expand every compatible donor/acceptor combination and attach the smooth hydrogen-bond model constants.
    HbondModelIndices hbidx = build_hbond_indices(model);
    core.hbond.ring_size = hbidx.ring_size;
    core.hbond.cyclic = hbidx.cyclic;
    core.hbond.penalty = config.hbond_penalty;
    core.hbond.reward = config.hbond_reward;
    core.hbond.threshold = 3.4473 * 2.0 * std::sqrt(3.0);
    core.hbond.C_HA = {-0.5307601, 6.47949946, -22.39522814, -55.14303544, 708.3094524,
                       -2619.493182, 5227.88058, -6043.312116, 3806.046762, -1007.660241};
    core.hbond.C_AHD = {0.47683259, -9.54524724, 83.62557693, -420.5586777, 1337.193549,
                        -2786.262657, 3803.178227, -3278.628799, 1619.041162, -347.5015791};
    core.hbond.xmin_HA = 1.384038127; core.hbond.xroot_HA = 2.0; core.hbond.xmax_HA = 2.998103943;
    core.hbond.xmin_AHD = 1.143564639; core.hbond.xmax_AHD = 3.1416;
    for (std::size_t ai = 0; ai < hbidx.acceptorO.size(); ++ai) {
        const int acc_res = hbidx.acceptorRes[ai];
        for (std::size_t dj = 0; dj < hbidx.donorH.size(); ++dj) {
            const int don_res = hbidx.donorRes[dj];
            if (don_res == acc_res) continue;
            core.hbond.acceptorO.push_back(hbidx.acceptorO[ai]); core.hbond.acceptorC.push_back(hbidx.acceptorC[ai]);
            core.hbond.acceptorCA.push_back(hbidx.acceptorCA[ai]); core.hbond.acceptorRes.push_back(acc_res);
            core.hbond.donorH.push_back(hbidx.donorH[dj]); core.hbond.donorN.push_back(hbidx.donorN[dj]);
            core.hbond.donorCA.push_back(hbidx.donorCA[dj]); core.hbond.donorRes.push_back(don_res);
        }
    }
    core.hbond.n_pairs = static_cast<int>(core.hbond.acceptorO.size());

    // Centroid disulfides use a C-beta squared-distance mixture plus empirical angle and orientation splines.
    core.disulfide.n_pairs = static_cast<int>(model.disulfides_1based.size());
    core.disulfide.cbcb_means = {12.445, 15.327, 14.0};
    const std::array<double, 3> sds{1.1737973, 2.1955666, 0.3535534};
    const std::array<double, 3> weights{10.8864116, 33.5711622, 0.2658681};
    for (int i = 0; i < 3; ++i) {
        core.disulfide.cbcb_prefactor[i] = weights[i] / sds[i] / std::sqrt(2.0 * kPi);
        core.disulfide.cbcb_inv_2var[i] = 1.0 / (2.0 * sds[i] * sds[i]);
    }
    if (core.disulfide.n_pairs > 0) {
        auto splines = load_disulfide_splines(asset_dir / "disulfide_thioether" / "disulfide_splines.table");
        core.disulfide.CaCbCb = std::move(splines.at("CaCbCb"));
        core.disulfide.CaCbCbCa = std::move(splines.at("CaCbCbCa"));
        core.disulfide.NCaCaC = std::move(splines.at("NCaCaC"));
    }
    for (auto pair : model.disulfides_1based) {
        const int r1 = pair[0] - 1, r2 = pair[1] - 1;
        core.disulfide.N1.push_back(model.idx[r1].N); core.disulfide.CA1.push_back(model.idx[r1].CA);
        core.disulfide.C1.push_back(model.idx[r1].C); core.disulfide.CB1.push_back(model.idx[r1].CB);
        core.disulfide.N2.push_back(model.idx[r2].N); core.disulfide.CA2.push_back(model.idx[r2].CA);
        core.disulfide.C2.push_back(model.idx[r2].C); core.disulfide.CB2.push_back(model.idx[r2].CB);
        core.disulfide.BB1.push_back(model.residues[r1].is_d ? model.idx[r1].C : model.idx[r1].N);
        core.disulfide.BB2.push_back(model.residues[r2].is_d ? model.idx[r2].N : model.idx[r2].C);
    }

    // The thioether term is a coupled periodic potential; closure itself is evaluated by virtual-atom mismatch.
    core.thioether_potential = load_thioether_potential(asset_dir);
    if (model.is_thioether) require(core.thioether_potential.enabled, "Thioether potential asset is required for thioether cyclization");
    core.thioether_closure = {config.thioether_closure_w_s, config.thioether_closure_w_cp2, config.thioether_closure_w_co};

    // Resolve automatic weights and criteria once. A zero weight disables both calculation and its final criterion.
    double hbond_weight = 10.0;
    if (config.weights.hbond) hbond_weight = *config.weights.hbond;
    else if (!model.disulfides_1based.empty()) hbond_weight = 5.0;
    else if (model.is_thioether) hbond_weight = 15.0;

    int hbond_count = config.criteria.hbond_count.value_or(-1);
    if (hbond_count < 0) {
        const int donor_h = static_cast<int>(hbidx.donorH.size());
        hbond_count = std::max(
            static_cast<int>(std::llround(static_cast<double>(donor_h) / 3.0)) -
                static_cast<int>(model.disulfides_1based.size()),
            0);
    }
    if (hbond_weight == 0.0 || hbond_count <= 0) hbond_count = 0;

    const double cyc_criterion = (!model.has_cyclization || config.weights.cyc == 0.0)
        ? std::numeric_limits<double>::infinity() : config.criteria.cyc;
    const double rep_factor = config.weights.rep == 0.0
        ? std::numeric_limits<double>::infinity() : config.criteria.rep_factor;
    const double rama_factor = config.weights.rama == 0.0
        ? std::numeric_limits<double>::infinity() : config.criteria.rama_factor;
    const double disulfide_criterion = config.weights.disulfide == 0.0
        ? std::numeric_limits<double>::infinity()
        : config.criteria.disulfide.value_or(
              model.disulfides_1based.empty() ? std::numeric_limits<double>::infinity() : -6.0);

    const double cyc_weight = model.has_cyclization ? config.weights.cyc : 0.0;
    core.weights = {cyc_weight, config.weights.rep, hbond_weight, config.weights.rama,
                    config.weights.omega, config.weights.thioether_dihedral,
                    config.weights.disulfide};
    core.compute_cyc = model.has_cyclization && config.weights.cyc != 0.0;
    core.compute_rep = config.weights.rep != 0.0;
    core.compute_hbond = hbond_weight != 0.0 && hbond_count > 0;
    core.compute_rama = config.weights.rama != 0.0;
    core.compute_omega = config.weights.omega != 0.0;
    core.compute_thioether = model.is_thioether && config.weights.thioether_dihedral != 0.0;
    core.compute_disulfide = config.weights.disulfide != 0.0 && !model.disulfides_1based.empty();
    core.criteria = {cyc_criterion, rep_factor * model.n_res, rama_factor * model.n_res,
                     hbond_count, config.criteria.oversat, disulfide_criterion};

    // Precompute the annealing schedule so the inner proposal loop only indexes
    // flat vectors for move radii, ramp values, and temperatures.
    const double phi_psi_k0 = config.schedule.phi_psi_k0;
    const double thioether_chi_k0 = optional_or(config.schedule.thioether_chi_k0, phi_psi_k0);
    core.schedule.phi_psi_radius.resize(static_cast<std::size_t>(config.steps));
    core.schedule.omega_threshold.resize(static_cast<std::size_t>(config.steps));
    core.schedule.omega_nsub_threshold.resize(static_cast<std::size_t>(config.steps));
    core.schedule.thioether_chi_threshold.resize(static_cast<std::size_t>(config.steps));
    core.schedule.ramp.resize(static_cast<std::size_t>(config.steps));
    core.schedule.temp.resize(static_cast<std::size_t>(config.steps));
    const double target_reward_t0 = config.target_binding_configured
        ? config.weights.target_reward * config.schedule.t0_coeff_target_reward
        : 0.0;
    double t0 = optional_or(config.schedule.t0, cyc_weight * config.schedule.t0_coeff_cyc +
                                                    config.weights.rep * config.schedule.t0_coeff_rep * model.n_res +
                                                    hbond_weight * config.schedule.t0_coeff_hbond +
                                                    config.weights.rama * config.schedule.t0_coeff_rama * model.n_res +
                                                    target_reward_t0);
    core.schedule.t0 = t0;
    for (int s = 1; s <= config.steps; ++s) {
        const double scale = 1.0 / (1.0 + config.schedule.b * static_cast<double>(s) / config.steps);
        const std::size_t i = static_cast<std::size_t>(s - 1);
        core.schedule.phi_psi_radius[i] = phi_psi_k0 * scale;
        core.schedule.omega_threshold[i] = config.schedule.omega_k0 * scale;
        core.schedule.omega_nsub_threshold[i] = config.schedule.omega_nsub_k0 * scale;
        core.schedule.thioether_chi_threshold[i] = thioether_chi_k0 * scale;
        core.schedule.ramp[i] = config.ramp0 * static_cast<double>(config.steps - s) / config.steps;
        core.schedule.temp[i] = t0 / (1.0 + config.schedule.c * static_cast<double>(s) / config.steps);
    }
    return core;
}
} // namespace cc
