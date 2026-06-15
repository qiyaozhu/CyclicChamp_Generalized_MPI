#include "cyclicchamp.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace cc {
namespace fs = std::filesystem;

namespace {

constexpr double kTwoPi = 2.0 * kPi;

struct Error : public std::runtime_error {
    explicit Error(const std::string& message) : std::runtime_error(message) {}
};

struct Rng {
    std::uint64_t state;

    explicit Rng(std::uint64_t seed) : state(seed ? seed : 0x9e3779b97f4a7c15ULL) {}

    std::uint64_t next_u64()
    {
        std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    double uniform()
    {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }

    int uniform_int(int n)
    {
        if (n <= 0) throw Error("uniform_int requires positive upper bound");
        return static_cast<int>(uniform() * static_cast<double>(n));
    }
};

std::string upper(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

std::string trim(const std::string& s)
{
    const auto begin = s.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return "";
    const auto end = s.find_last_not_of(" \t\r\n");
    return s.substr(begin, end - begin + 1);
}

std::vector<std::string> split_words(const std::string& s)
{
    std::istringstream in(s);
    std::vector<std::string> words;
    std::string word;
    while (in >> word) words.push_back(word);
    return words;
}

double deg2rad(double degrees) { return degrees * kPi / 180.0; }
double rad2deg(double radians) { return radians * 180.0 / kPi; }

double positive_mod(double x, double m)
{
    double r = std::fmod(x, m);
    if (r < 0) r += m;
    return r;
}

int mod_int(long long x, int n)
{
    long long r = x % n;
    if (r < 0) r += n;
    return static_cast<int>(r);
}

Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
Vec3 operator/(const Vec3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }

double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

Vec3 cross(const Vec3& a, const Vec3& b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double norm2(const Vec3& a) { return dot(a, a); }
double norm(const Vec3& a) { return std::sqrt(norm2(a)); }

Vec3 normalized(const Vec3& a)
{
    const double n = norm(a);
    if (n == 0.0) return {};
    return a / n;
}

Mat3 identity()
{
    Mat3 m;
    m.m = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    return m;
}

double mat_at(const Mat3& a, int r, int c) { return a.m[static_cast<std::size_t>(r * 3 + c)]; }
double& mat_at(Mat3& a, int r, int c) { return a.m[static_cast<std::size_t>(r * 3 + c)]; }

Mat3 mat_mul(const Mat3& a, const Mat3& b)
{
    Mat3 out;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            double v = 0.0;
            for (int k = 0; k < 3; ++k) v += mat_at(a, r, k) * mat_at(b, k, c);
            mat_at(out, r, c) = v;
        }
    }
    return out;
}

Mat3 mat_transpose(const Mat3& a)
{
    Mat3 out;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            mat_at(out, r, c) = mat_at(a, c, r);
        }
    }
    return out;
}

Vec3 mat_col(const Mat3& a, int c)
{
    return {mat_at(a, 0, c), mat_at(a, 1, c), mat_at(a, 2, c)};
}

Mat3 T(double angle)
{
    Mat3 t{};
    const double c = std::cos(kPi - angle);
    const double s = std::sin(kPi - angle);
    t.m = {c, -s, 0, s, c, 0, 0, 0, 1};
    return t;
}

Mat3 R(double angle)
{
    Mat3 r{};
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    r.m = {1, 0, 0, 0, c, -s, 0, s, c};
    return r;
}

double safe_acos(double x)
{
    return std::acos(std::min(1.0, std::max(-1.0, x)));
}

double torsion(const Vec3& p1, const Vec3& p2, const Vec3& p3, const Vec3& p4, bool negate = false)
{
    const Vec3 b1 = p2 - p1;
    const Vec3 b2 = p3 - p2;
    const Vec3 b3 = p4 - p3;
    const Vec3 n1 = normalized(cross(b1, b2));
    const Vec3 n2 = normalized(cross(b2, b3));
    const Vec3 m = cross(n1, normalized(b2));
    const double x = dot(n1, n2);
    const double y = dot(m, n2);
    const double value = std::atan2(y, x);
    return negate ? -value : value;
}

Vec3 kinematic_chain(const Vec3& p1, const Vec3& p2, const Vec3& p3, double l, double ba, double da)
{
    Vec3 x = normalized(p2 - p1);
    const Vec3 v = p3 - p2;
    const double v_norm = norm(v);
    const double vx = dot(v, x);
    Vec3 y = v - x * vx;
    const double y_norm = norm(y);
    if (v_norm == 0.0 || y_norm == 0.0) return p3;
    y = y / y_norm;
    const Vec3 z = cross(x, y);

    const double cos_theta = -vx / v_norm;
    const double sin_theta = y_norm / v_norm;
    const double cos_ba = std::cos(ba);
    const double sin_ba = std::sin(ba);
    const double cos_da = std::cos(da);
    const double sin_da = std::sin(da);

    const double tx = l * (cos_theta * cos_ba - sin_theta * sin_ba * cos_da);
    const double ty = -l * (sin_theta * cos_ba + cos_theta * sin_ba * cos_da);
    const double tz = l * sin_ba * sin_da;
    return p3 + x * tx + y * ty + z * tz;
}

double soft_square(double x)
{
    return x <= 1.0 ? x : x * x;
}

void require(bool condition, const std::string& message)
{
    if (!condition) throw Error(message);
}

double optional_or(const std::optional<double>& value, double fallback)
{
    return value ? *value : fallback;
}

int optional_or(const std::optional<int>& value, int fallback)
{
    return value ? *value : fallback;
}

std::string pdb_resname(const std::string& name)
{
    const std::string n = upper(name);
    if (n == "GLY") return "GLY";
    if (n == "ALA") return "ALA";
    if (n == "DALA") return "DAL";
    if (n == "SAR") return "SAR";
    if (n == "NALA") return "ALA";
    if (n == "DNALA") return "DAL";
    if (n == "CYS") return "CYS";
    if (n == "DCYS") return "DCS";
    if (n == "PRO") return "PRO";
    if (n == "DPRO") return "DPR";
    throw Error("No PDB residue code for template: " + name);
}

const std::vector<std::string>& supported_backbone_identities()
{
    static const std::vector<std::string> names{"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
        "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SAR"};
    return names;
}

const std::vector<std::string>& d_residue_codes()
{
    static const std::vector<std::string> codes{"DAL", "DCS", "DAS", "DGU", "DPH", "DHI", "DIL", "DLY",
        "DLE", "DME", "DAN", "DPR", "DGN", "DAR", "DSE", "DTH", "DVA", "DTR", "DTY"};
    return codes;
}

bool contains_name(const std::vector<std::string>& values, const std::string& name)
{
    return std::find(values.begin(), values.end(), name) != values.end();
}

bool is_supported_backbone_identity(const std::string& name)
{
    return contains_name(supported_backbone_identities(), upper(name));
}

bool is_canonical_backbone_identity(const std::string& name)
{
    const std::string n = upper(name);
    return n != "SAR" && is_supported_backbone_identity(n);
}

bool is_d_residue_code(const std::string& name)
{
    return contains_name(d_residue_codes(), upper(name));
}

std::string d_pdb_resname(const std::string& backbone_name)
{
    const std::string n = upper(backbone_name);
    if (n == "ALA") return "DAL";
    if (n == "CYS") return "DCS";
    if (n == "ASP") return "DAS";
    if (n == "GLU") return "DGU";
    if (n == "PHE") return "DPH";
    if (n == "HIS") return "DHI";
    if (n == "ILE") return "DIL";
    if (n == "LYS") return "DLY";
    if (n == "LEU") return "DLE";
    if (n == "MET") return "DME";
    if (n == "ASN") return "DAN";
    if (n == "PRO") return "DPR";
    if (n == "GLN") return "DGN";
    if (n == "ARG") return "DAR";
    if (n == "SER") return "DSE";
    if (n == "THR") return "DTH";
    if (n == "VAL") return "DVA";
    if (n == "TRP") return "DTR";
    if (n == "TYR") return "DTY";
    throw Error("No Rosetta D residue code for " + backbone_name);
}

std::string output_residue_name(const std::string& base_name, const std::string& backbone_name, bool is_d)
{
    if (!is_supported_backbone_identity(base_name) || !is_d || !is_canonical_backbone_identity(backbone_name)) return base_name;
    return d_pdb_resname(backbone_name);
}

std::string infer_internal_template(const std::string& backbone_name, bool is_d, bool is_nme)
{
    const std::string n = upper(backbone_name);
    if (n == "SAR") return "SAR";
    if (n == "GLY") return "GLY";
    if (n == "PRO") return is_d ? "DPRO" : "PRO";
    if (n == "CYS") return is_d ? "DCYS" : "CYS";
    if (is_nme) return is_d ? "DNALA" : "NALA";
    return is_d ? "DALA" : "ALA";
}

std::array<std::string, 2> scoring_identities(const std::string& backbone_name, const std::string& internal_template, bool is_nme)
{
    const std::string backbone = upper(backbone_name);
    const std::string internal = upper(internal_template);
    std::string rama_template;
    if (internal == "SAR") rama_template = "SAR";
    else if (is_nme && internal != "PRO" && internal != "DPRO") rama_template = internal[0] == 'D' ? "DNALA" : "NALA";
    else rama_template = backbone;

    std::string omega_table;
    if (backbone == "SAR" || backbone == "GLY") omega_table = "gly";
    else if (backbone == "PRO") omega_table = "pro";
    else if (backbone == "VAL" || backbone == "ILE") omega_table = "valile";
    else omega_table = "all";
    return {rama_template, omega_table};
}

struct ResolvedResidues {
    std::vector<std::string> input_sequence;
    std::vector<std::string> backbone_sequence;
    std::vector<std::string> internal_sequence;
    std::vector<std::string> pdb_sequence;
    std::vector<unsigned char> is_d;
    std::vector<unsigned char> is_nsub;
    std::vector<unsigned char> is_pro;
    std::vector<unsigned char> is_prepro_trigger;
    std::vector<std::string> rama_template;
    std::vector<unsigned char> rama_mirror;
    std::vector<std::string> omega_table;
    std::vector<unsigned char> omega_mirror;
};

std::vector<std::string> normalize_public_sequence(const std::vector<std::string>& sequence)
{
    std::vector<std::string> out;
    for (std::string name : sequence) {
        name = upper(trim(name));
        if (name.empty()) continue;
        if (name.size() != 3) throw Error("config.sequence entries must be 3-letter PDB/Rosetta residue names");
        out.push_back(name);
    }
    if (out.empty()) throw Error("config.sequence must contain at least one residue name");
    return out;
}

std::vector<unsigned char> normalize_position_mask(const std::vector<int>& positions, int n, const std::string& label)
{
    std::vector<unsigned char> mask(static_cast<std::size_t>(n), 0);
    std::vector<int> seen;
    for (int pos : positions) {
        if (pos < 1 || pos > n) throw Error(label + " must contain residue indices between 1 and " + std::to_string(n));
        if (std::find(seen.begin(), seen.end(), pos) != seen.end()) throw Error(label + " contains duplicate residue indices");
        seen.push_back(pos);
        mask[static_cast<std::size_t>(pos - 1)] = 1;
    }
    return mask;
}

std::vector<std::array<std::string, 2>> normalize_backbone_fallback(const std::vector<std::array<std::string, 2>>& raw)
{
    std::vector<std::array<std::string, 2>> out;
    std::vector<std::string> keys;
    for (auto pair : raw) {
        pair[0] = upper(trim(pair[0]));
        pair[1] = upper(trim(pair[1]));
        if (pair[0].empty() || pair[1].empty()) throw Error("config.backbone_fallback entries must not be empty");
        if (pair[0].size() != 3 || pair[1].size() != 3) throw Error("config.backbone_fallback keys and values must be 3-letter residue names");
        if (std::find(keys.begin(), keys.end(), pair[0]) != keys.end()) throw Error("config.backbone_fallback contains duplicate residue keys");
        if (is_supported_backbone_identity(pair[0])) throw Error("config.backbone_fallback should only contain noncanonical keys; remove " + pair[0]);
        if (is_d_residue_code(pair[1])) throw Error("config.backbone_fallback values must be L/base residue names, not D residue codes");
        if (!is_supported_backbone_identity(pair[1])) throw Error("config.backbone_fallback has unsupported fallback value: " + pair[1]);
        keys.push_back(pair[0]);
        out.push_back(pair);
    }
    return out;
}

ResolvedResidues resolve_residue_inputs(const Config& config)
{
    ResolvedResidues resolved;
    resolved.input_sequence = normalize_public_sequence(config.sequence);
    const int n = static_cast<int>(resolved.input_sequence.size());
    const auto d_mask = normalize_position_mask(config.d_positions, n, "config.d_positions");
    const auto nme_mask = normalize_position_mask(config.n_methyl_positions, n, "config.n_methyl_positions");
    const auto fallback = normalize_backbone_fallback(config.backbone_fallback);
    std::vector<unsigned char> used(fallback.size(), 0);

    resolved.backbone_sequence.resize(n);
    resolved.internal_sequence.resize(n);
    resolved.pdb_sequence.resize(n);
    resolved.is_d = d_mask;
    resolved.is_nsub.resize(n);
    resolved.is_pro.resize(n);
    resolved.is_prepro_trigger.resize(n);
    resolved.rama_template.resize(n);
    resolved.rama_mirror = d_mask;
    resolved.omega_table.resize(n);
    resolved.omega_mirror = d_mask;

    for (int r = 0; r < n; ++r) {
        const std::string base_name = resolved.input_sequence[static_cast<std::size_t>(r)];
        if (is_d_residue_code(base_name)) {
            throw Error("config.sequence uses D residue code " + base_name + ". Use the L/base code plus config.d_positions");
        }

        std::string backbone_name;
        if (is_supported_backbone_identity(base_name)) {
            backbone_name = base_name;
        } else {
            int idx = -1;
            for (std::size_t i = 0; i < fallback.size(); ++i) {
                if (fallback[i][0] == base_name) { idx = static_cast<int>(i); break; }
            }
            if (idx < 0) throw Error("config.backbone_fallback must provide a canonical/SAR fallback for noncanonical residue " + base_name);
            backbone_name = fallback[static_cast<std::size_t>(idx)][1];
            used[static_cast<std::size_t>(idx)] = 1;
        }

        if (d_mask[static_cast<std::size_t>(r)] && (backbone_name == "GLY" || backbone_name == "SAR")) {
            throw Error("config.d_positions includes achiral residue " + backbone_name);
        }
        if (nme_mask[static_cast<std::size_t>(r)] && backbone_name == "GLY") {
            throw Error("Use SAR, not GLY plus config.n_methyl_positions, for N-methyl glycine");
        }
        if (nme_mask[static_cast<std::size_t>(r)] && backbone_name == "SAR") {
            throw Error("SAR already encodes N-methyl glycine; remove it from config.n_methyl_positions");
        }
        if (nme_mask[static_cast<std::size_t>(r)] && backbone_name == "CYS") {
            throw Error("N-methyl CYS topology is not supported by the current internal residue palette");
        }

        const bool is_d = d_mask[static_cast<std::size_t>(r)] != 0;
        const bool is_nme = nme_mask[static_cast<std::size_t>(r)] != 0;
        const std::string internal = infer_internal_template(backbone_name, is_d, is_nme);
        const auto scoring = scoring_identities(backbone_name, internal, is_nme);

        resolved.backbone_sequence[static_cast<std::size_t>(r)] = backbone_name;
        resolved.internal_sequence[static_cast<std::size_t>(r)] = internal;
        resolved.pdb_sequence[static_cast<std::size_t>(r)] = output_residue_name(base_name, backbone_name, is_d);
        resolved.is_nsub[static_cast<std::size_t>(r)] = static_cast<unsigned char>(internal == "SAR" || internal == "NALA" || internal == "DNALA");
        resolved.is_pro[static_cast<std::size_t>(r)] = static_cast<unsigned char>(backbone_name == "PRO");
        resolved.is_prepro_trigger[static_cast<std::size_t>(r)] = static_cast<unsigned char>(internal == "SAR" || internal == "NALA" || internal == "DNALA" || internal == "PRO" || internal == "DPRO");
        resolved.rama_template[static_cast<std::size_t>(r)] = scoring[0];
        resolved.omega_table[static_cast<std::size_t>(r)] = scoring[1];
    }

    for (std::size_t i = 0; i < used.size(); ++i) {
        if (!used[i]) throw Error("config.backbone_fallback contains unused key: " + fallback[i][0]);
    }
    return resolved;
}

void apply_resolved_metadata(Residue& res, const ResolvedResidues& resolved, int r0)
{
    const auto r = static_cast<std::size_t>(r0);
    res.input_name = resolved.input_sequence[r];
    res.backbone_name = resolved.backbone_sequence[r];
    res.alias = resolved.pdb_sequence[r];
    res.is_d = resolved.is_d[r] != 0;
    res.is_nsub = resolved.is_nsub[r] != 0;
    res.is_pro = resolved.is_pro[r] != 0;
    res.is_prepro_trigger = resolved.is_prepro_trigger[r] != 0;
    res.rama_template = resolved.rama_template[r];
    res.rama_mirror = resolved.rama_mirror[r] != 0;
    res.omega_table = resolved.omega_table[r];
    res.omega_mirror = resolved.omega_mirror[r] != 0;
}

std::vector<std::string> json_string_array(const json::Value& value, const std::string& label)
{
    if (value.is_string()) return split_words(value.string);
    if (!value.is_array()) throw json::Error(label + " must be a string or string array");
    std::vector<std::string> out;
    for (std::size_t i = 0; i < value.array.size(); ++i) {
        out.push_back(json::as_string(value.array[i], label + "[" + std::to_string(i) + "]"));
    }
    return out;
}

std::vector<int> json_int_array(const json::Value& value, const std::string& label)
{
    if (value.is_null()) return {};
    if (value.is_number()) return {json::as_int(value, label)};
    if (!value.is_array()) throw json::Error(label + " must be an integer or integer array");
    std::vector<int> out;
    for (std::size_t i = 0; i < value.array.size(); ++i) {
        out.push_back(json::as_int(value.array[i], label + "[" + std::to_string(i) + "]"));
    }
    return out;
}

std::vector<std::array<std::string, 2>> parse_backbone_fallback_json(const json::Value& value)
{
    if (value.is_null()) return {};
    std::vector<std::array<std::string, 2>> out;
    if (value.is_object()) {
        for (const auto& item : value.object) {
            out.push_back({item.first, json::as_string(item.second, "backbone_fallback." + item.first)});
        }
        return out;
    }
    if (!value.is_array()) throw json::Error("backbone_fallback must be an object or array of pairs");
    for (std::size_t i = 0; i < value.array.size(); ++i) {
        const auto& row = value.array[i];
        if (!row.is_array() || row.array.size() != 2) throw json::Error("backbone_fallback entries must be two-element arrays");
        out.push_back({json::as_string(row.array[0], "backbone_fallback[][0]"),
                       json::as_string(row.array[1], "backbone_fallback[][1]")});
    }
    return out;
}

void parse_weights(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("weights must be an object");
    if (auto v = object.find("cyc")) config.weights.cyc = json::as_number(*v, "weights.cyc");
    if (auto v = object.find("rep")) config.weights.rep = json::as_number(*v, "weights.rep");
    if (auto v = object.find("hbond")) {
        if (v->is_null()) config.weights.hbond.reset();
        else config.weights.hbond = json::as_number(*v, "weights.hbond");
    }
    if (auto v = object.find("rama")) config.weights.rama = json::as_number(*v, "weights.rama");
    if (auto v = object.find("omega")) config.weights.omega = json::as_number(*v, "weights.omega");
    if (auto v = object.find("thioether_dihedral")) {
        config.weights.thioether_dihedral = json::as_number(*v, "weights.thioether_dihedral");
    }
    if (auto v = object.find("disulfide")) config.weights.disulfide = json::as_number(*v, "weights.disulfide");
}

void parse_schedule(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("schedule must be an object");
    if (auto v = object.find("t0")) {
        if (v->is_null()) config.schedule.t0.reset();
        else config.schedule.t0 = json::as_number(*v, "schedule.t0");
    }
    if (auto v = object.find("c")) config.schedule.c = json::as_number(*v, "schedule.c");
    if (auto v = object.find("k0")) config.schedule.k0 = json::as_number(*v, "schedule.k0");
    if (auto v = object.find("b")) config.schedule.b = json::as_number(*v, "schedule.b");
    if (auto v = object.find("phi_psi_k0")) config.schedule.phi_psi_k0 = json::as_number(*v, "schedule.phi_psi_k0");
    if (auto v = object.find("omega_k0")) config.schedule.omega_k0 = json::as_number(*v, "schedule.omega_k0");
    if (auto v = object.find("omega_nsub_k0")) config.schedule.omega_nsub_k0 = json::as_number(*v, "schedule.omega_nsub_k0");
    if (auto v = object.find("thioether_chi_k0")) {
        config.schedule.thioether_chi_k0 = json::as_number(*v, "schedule.thioether_chi_k0");
    }
    if (auto v = object.find("t0_coeff")) {
        if (!v->is_object()) throw json::Error("schedule.t0_coeff must be an object");
        if (auto x = v->find("cyc")) config.schedule.t0_coeff_cyc = json::as_number(*x, "schedule.t0_coeff.cyc");
        if (auto x = v->find("rep")) config.schedule.t0_coeff_rep = json::as_number(*x, "schedule.t0_coeff.rep");
        if (auto x = v->find("hbond")) config.schedule.t0_coeff_hbond = json::as_number(*x, "schedule.t0_coeff.hbond");
        if (auto x = v->find("rama")) config.schedule.t0_coeff_rama = json::as_number(*x, "schedule.t0_coeff.rama");
    }
}

void parse_criteria(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("criteria must be an object");
    if (auto v = object.find("cyc")) config.criteria.cyc = json::as_number(*v, "criteria.cyc");
    if (auto v = object.find("rep_factor")) config.criteria.rep_factor = json::as_number(*v, "criteria.rep_factor");
    if (auto v = object.find("rama_factor")) config.criteria.rama_factor = json::as_number(*v, "criteria.rama_factor");
    if (auto v = object.find("hbond_count")) {
        if (v->is_null()) config.criteria.hbond_count.reset();
        else config.criteria.hbond_count = json::as_int(*v, "criteria.hbond_count");
    }
    if (auto v = object.find("oversat")) config.criteria.oversat = json::as_number(*v, "criteria.oversat");
    if (auto v = object.find("disulfide")) {
        if (v->is_null()) config.criteria.disulfide.reset();
        else config.criteria.disulfide = json::as_number(*v, "criteria.disulfide");
    }
}

std::vector<std::array<int, 2>> parse_disulfides(const json::Value& value)
{
    if (!value.is_array()) throw json::Error("disulfides must be an array");
    std::vector<std::array<int, 2>> out;
    for (std::size_t i = 0; i < value.array.size(); ++i) {
        const auto& row = value.array[i];
        if (!row.is_array() || row.array.size() != 2) {
            throw json::Error("disulfides entries must be two-element arrays");
        }
        out.push_back({json::as_int(row.array[0], "disulfides[][0]"),
                       json::as_int(row.array[1], "disulfides[][1]")});
    }
    return out;
}

void fill_default_criteria(Config& config)
{
    if (!config.criteria.disulfide) {
        config.criteria.disulfide = config.disulfides.empty() ? std::numeric_limits<double>::infinity() : -6.0;
    }
}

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

Residue residue_definition(const std::string& name, int r_1based, bool is_thioether_cys)
{
    const std::string n = upper(name);
    Residue res;
    res.name = n;
    res.input_name = n;
    res.backbone_name = n;
    res.rama_template = n;
    res.rama_mirror = !n.empty() && n[0] == 'D';
    res.omega_mirror = res.rama_mirror;
    res.index = r_1based;
    res.is_d = n.rfind("D", 0) == 0;
    res.is_nsub = (n == "SAR" || n == "NALA" || n == "DNALA");
    res.is_pro = (n == "PRO" || n == "DPRO");
    res.is_thioether_cys = is_thioether_cys;
    res.has_OXT = is_thioether_cys;
    res.n_lj_kind = "Nbb";
    if (n == "GLY") {
        res.family = "gly"; res.alias = pdb_resname(n); res.has_H = true; res.chirality = 0;
    } else if (n == "ALA" || n == "DALA") {
        res.family = "ala"; res.alias = pdb_resname(n); res.has_H = true; res.chirality = res.is_d ? -1 : 1;
    } else if (n == "CYS" || n == "DCYS") {
        res.family = "cys"; res.alias = pdb_resname(n); res.has_H = true; res.chirality = res.is_d ? -1 : 1;
    } else if (n == "SAR") {
        res.family = "sar"; res.alias = pdb_resname(n); res.has_H = false; res.chirality = 0;
    } else if (n == "NALA" || n == "DNALA") {
        res.family = "nala"; res.alias = pdb_resname(n); res.has_H = false; res.chirality = res.is_d ? -1 : 1; res.n_lj_kind = "Npro";
    } else if (n == "PRO" || n == "DPRO") {
        res.family = "pro"; res.alias = pdb_resname(n); res.has_H = false; res.chirality = res.is_d ? -1 : 1; res.n_lj_kind = "Npro";
    } else {
        throw Error("Unsupported residue: " + n);
    }
    return res;
}

void add_atom(Model& model, Idx* idx, const std::string& field, const std::string& name,
              const std::string& res_name, int res_num, const std::string& element,
              const std::string& lj_kind, int res_index)
{
    const int atom_index = static_cast<int>(model.atoms.size());
    model.atoms.push_back({name, res_name, res_num, element, lj_kind, res_index});
    if (!idx) return;
    if (field == "N") idx->N = atom_index;
    else if (field == "H") idx->H = atom_index;
    else if (field == "CA") idx->CA = atom_index;
    else if (field == "HA") idx->HA = atom_index;
    else if (field == "HA1") idx->HA1 = atom_index;
    else if (field == "HA2") idx->HA2 = atom_index;
    else if (field == "C") idx->C = atom_index;
    else if (field == "O") idx->O = atom_index;
    else if (field == "OXT") idx->OXT = atom_index;
    else if (field == "CB") idx->CB = atom_index;
    else if (field == "CN") idx->CN = atom_index;
    else if (field == "SG") idx->SG = atom_index;
    else if (field == "CG") idx->CG = atom_index;
    else if (field == "CD") idx->CD = atom_index;
}

std::map<std::string, std::array<double, 2>> load_atom_properties(const fs::path& asset_dir)
{
    const fs::path path = asset_dir / "Residue_types" / "atom_properties.txt";
    std::ifstream in(path);
    if (!in) throw Error("Missing atom properties file: " + path.string());
    std::map<std::string, std::array<double, 2>> props;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#' || line.rfind("NAME ", 0) == 0) continue;
        const auto words = split_words(line);
        if (words.size() < 4) continue;
        try {
            props[words[0]] = {std::stod(words[2]), std::stod(words[3])};
        } catch (const std::exception&) {
        }
    }
    return props;
}

void add_bond(std::vector<std::vector<int>>& adj, int i, int j)
{
    if (i < 0 || j < 0) return;
    adj[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = 1;
    adj[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = 1;
}

std::vector<std::vector<int>> all_pairs_distances(const std::vector<std::vector<int>>& adj)
{
    const int n = static_cast<int>(adj.size());
    constexpr int inf = 1000000;
    std::vector<std::vector<int>> d(static_cast<std::size_t>(n), std::vector<int>(static_cast<std::size_t>(n), inf));
    for (int i = 0; i < n; ++i) {
        d[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] = 0;
        for (int j = 0; j < n; ++j) {
            if (adj[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]) {
                d[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = 1;
            }
        }
    }
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (d[i][k] + d[k][j] < d[i][j]) d[i][j] = d[i][k] + d[k][j];
    return d;
}

struct HbondModelIndices {
    std::vector<int> acceptorO, acceptorC, acceptorCA, acceptorRes;
    std::vector<int> donorH, donorN, donorCA, donorRes;
    int ring_size = 0;
};

int hbond_slot(const Model& model, int r0)
{
    return model.is_thioether ? r0 + 2 : r0 + 1;
}

HbondModelIndices build_hbond_indices(const Model& model)
{
    HbondModelIndices hb;
    hb.ring_size = model.is_thioether ? model.n_res + 2 : model.n_res;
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
    const fs::path path = asset_dir / "my_functions" / "thioether_dihedral_potential.table";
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

double polyval(const std::array<double, 10>& c, double x)
{
    double y = 0.0;
    for (double a : c) y = y * x + a;
    return y;
}

double fade(double x, const std::array<double, 4>& I)
{
    const double a = I[0], b = I[1], c = I[2], d = I[3];
    if (x <= a) return 0.0;
    if (x <= b) {
        const double z = (x - a) / (b - a);
        return -2.0 * z * z * z + 3.0 * z * z;
    }
    if (x <= c) return 1.0;
    if (x <= d) {
        const double z = (x - c) / (d - c);
        return 2.0 * z * z * z - 3.0 * z * z + 1.0;
    }
    return 0.0;
}

double angular_difference(double a, double b)
{
    return positive_mod(a - b + 180.0, 360.0) - 180.0;
}

std::string csv_escape(const std::string& text)
{
    if (text.find_first_of(",\"\n\r") == std::string::npos) return text;
    std::string out = "\"";
    for (char c : text) {
        if (c == '"') out += "\"\"";
        else out += c;
    }
    out += '"';
    return out;
}

} // namespace

double Spline::eval(double xq) const
{
    if (breaks.empty() || coeff.empty()) return 0.0;
    auto it = std::upper_bound(breaks.begin(), breaks.end(), xq);
    int hi = static_cast<int>(it - breaks.begin());
    if (hi <= 0) hi = 1;
    if (hi >= static_cast<int>(breaks.size())) hi = static_cast<int>(breaks.size()) - 1;
    const int lo = hi - 1;
    const double dx = xq - breaks[static_cast<std::size_t>(lo)];
    const auto& c = coeff[static_cast<std::size_t>(lo)];
    return ((c[0] * dx + c[1]) * dx + c[2]) * dx + c[3];
}

double wrap_angle(double angle)
{
    return positive_mod(angle + kPi, kTwoPi) - kPi;
}

std::uint64_t derive_trajectory_seed(std::uint64_t global_seed, int trajectory_id)
{
    std::uint64_t x = global_seed ^ (0x9e3779b97f4a7c15ULL * static_cast<std::uint64_t>(trajectory_id));
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

std::string usage()
{
    return "Usage: cyclicchamp_sampler --config config.json [--outdir dir] [--seed n] "
           "[--num-trajectories n] [--steps n] [--assets assets/v1]\n";
}

CliOptions parse_cli(int argc, char** argv)
{
    CliOptions options;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        auto need_value = [&](const std::string& name) -> std::string {
            if (i + 1 >= argc) throw Error("Missing value for " + name);
            return argv[++i];
        };
        if (arg == "--help" || arg == "-h") options.help = true;
        else if (arg == "--config") options.config_path = need_value(arg);
        else if (arg == "--outdir") options.outdir = need_value(arg);
        else if (arg == "--seed") options.seed = static_cast<std::uint64_t>(std::stoull(need_value(arg)));
        else if (arg == "--num-trajectories") options.num_trajectories = std::stoi(need_value(arg));
        else if (arg == "--steps") options.steps = std::stoi(need_value(arg));
        else if (arg == "--assets") options.asset_dir = need_value(arg);
        else throw Error("Unknown argument: " + arg);
    }
    return options;
}

Config parse_config_json(const std::string& text)
{
    Config config;
    if (trim(text).empty()) {
        fill_default_criteria(config);
        return config;
    }
    const json::Value root = json::parse(text);
    if (!root.is_object()) throw json::Error("config root must be an object");
    if (auto v = root.find("sequence")) config.sequence = json_string_array(*v, "sequence");
    if (auto v = root.find("d_positions")) config.d_positions = json_int_array(*v, "d_positions");
    if (auto v = root.find("n_methyl_positions")) config.n_methyl_positions = json_int_array(*v, "n_methyl_positions");
    if (auto v = root.find("backbone_fallback")) config.backbone_fallback = parse_backbone_fallback_json(*v);
    if (auto v = root.find("pdb_sequence")) {
        if (v->is_null()) config.pdb_sequence.clear();
        else config.pdb_sequence = json_string_array(*v, "pdb_sequence");
    }
    if (auto v = root.find("cyclization")) {
        if (!v->is_object()) throw json::Error("cyclization must be an object");
        if (auto t = v->find("type")) config.cyclization_type = json::as_string(*t, "cyclization.type");
        if (auto r = v->find("thioether_res")) {
            if (r->is_null()) config.thioether_res.reset();
            else config.thioether_res = json::as_int(*r, "cyclization.thioether_res");
        }
    }
    if (auto v = root.find("disulfides")) config.disulfides = parse_disulfides(*v);
    if (auto v = root.find("num_trajectories")) config.num_trajectories = json::as_int(*v, "num_trajectories");
    if (auto v = root.find("steps")) config.steps = json::as_int(*v, "steps");
    if (auto v = root.find("outdir")) config.outdir = json::as_string(*v, "outdir");
    if (auto v = root.find("seed")) {
        if (v->is_null()) config.seed.reset();
        else config.seed = static_cast<std::uint64_t>(json::as_number(*v, "seed"));
    }
    if (auto v = root.find("write_pdb")) config.write_pdb = json::as_bool(*v, "write_pdb");
    if (auto v = root.find("verbose")) config.verbose = json::as_bool(*v, "verbose");
    if (auto v = root.find("native_pdb")) config.native_pdb = json::as_string(*v, "native_pdb");
    if (auto v = root.find("rama_cutoff")) config.rama_cutoff = json::as_number(*v, "rama_cutoff");
    if (auto v = root.find("rama_cutoff_methyl")) config.rama_cutoff_methyl = json::as_number(*v, "rama_cutoff_methyl");
    if (auto v = root.find("ramp0")) config.ramp0 = json::as_number(*v, "ramp0");
    if (auto v = root.find("weights")) parse_weights(*v, config);
    if (auto v = root.find("schedule")) parse_schedule(*v, config);
    if (auto v = root.find("hbond")) {
        if (!v->is_object()) throw json::Error("hbond must be an object");
        if (auto x = v->find("penalty")) config.hbond_penalty = json::as_number(*x, "hbond.penalty");
        if (auto x = v->find("reward")) config.hbond_reward = json::as_number(*x, "hbond.reward");
    }
    if (auto v = root.find("thioether_closure")) {
        if (!v->is_object()) throw json::Error("thioether_closure must be an object");
        if (auto x = v->find("w_S")) config.thioether_closure_w_s = json::as_number(*x, "thioether_closure.w_S");
        if (auto x = v->find("w_CP2")) config.thioether_closure_w_cp2 = json::as_number(*x, "thioether_closure.w_CP2");
        if (auto x = v->find("w_CO")) config.thioether_closure_w_co = json::as_number(*x, "thioether_closure.w_CO");
    }
    if (auto v = root.find("criteria")) parse_criteria(*v, config);
    if (auto v = root.find("asset_dir")) config.asset_dir = json::as_string(*v, "asset_dir");
    fill_default_criteria(config);
    return config;
}

void apply_cli_overrides(Config& config, const CliOptions& options)
{
    if (options.outdir) config.outdir = *options.outdir;
    if (options.seed) config.seed = *options.seed;
    if (options.num_trajectories) config.num_trajectories = *options.num_trajectories;
    if (options.steps) config.steps = *options.steps;
    if (options.asset_dir) config.asset_dir = *options.asset_dir;
}

void validate_config(const Config& config)
{
    require(!config.outdir.empty(), "config.outdir must not be empty");
    require(config.num_trajectories >= 1, "config.num_trajectories must be positive");
    require(config.steps >= 1, "config.steps must be positive");
    require(config.pdb_sequence.empty(), "config.pdb_sequence has been replaced by sequence plus d_positions");
    const std::string cyclization = upper(config.cyclization_type);
    require(cyclization == "AMIDE" || cyclization == "THIOETHER", "cyclization.type must be amide or thioether");
    require(config.schedule.k0 >= 0.0 && config.schedule.omega_k0 >= 0.0 &&
                config.schedule.omega_nsub_k0 >= 0.0,
            "schedule move radii must be nonnegative");
    require(config.rama_cutoff > 0.0 && config.rama_cutoff <= 12.0, "rama_cutoff must be > 0 and <= 12");
    require(config.rama_cutoff_methyl > 0.0 && config.rama_cutoff_methyl <= 12.0,
            "rama_cutoff_methyl must be > 0 and <= 12");
    require(config.ramp0 >= 0.0, "ramp0 must be nonnegative");
    if (config.criteria.hbond_count) require(*config.criteria.hbond_count >= 0, "criteria.hbond_count must be nonnegative");
}

fs::path resolve_asset_dir(const std::string& requested)
{
    std::vector<fs::path> candidates{requested, fs::path("..") / requested};
    for (const fs::path& path : candidates) {
        if (fs::exists(path / "RamaMap") && fs::exists(path / "OmegaMap")) return fs::canonical(path);
    }
    return fs::path(requested);
}

Model build_model(const Config& config, const fs::path& asset_dir)
{
    Model model;
    const ResolvedResidues resolved = resolve_residue_inputs(config);
    model.sequence = resolved.internal_sequence;
    model.input_sequence = resolved.input_sequence;
    model.backbone_sequence = resolved.backbone_sequence;
    model.pdb_sequence = resolved.pdb_sequence;
    model.is_d = resolved.is_d;
    model.is_nsub = resolved.is_nsub;
    model.n_res = static_cast<int>(model.sequence.size());
    require(model.n_res >= 4, "At least four residues are required");
    model.is_thioether = upper(config.cyclization_type) == "THIOETHER";
    model.disulfides_1based = config.disulfides;

    if (model.is_thioether) {
        model.thioether_res = optional_or(config.thioether_res, model.n_res) - 1;
        require(model.thioether_res == model.n_res - 1, "v1 thioether cyclization requires C-terminal CYS/DCYS");
        require(model.sequence.back() == "CYS" || model.sequence.back() == "DCYS",
                "C-terminal thioether cyclization requires final CYS/DCYS");
        Residue nterm = residue_definition(model.sequence.front(), 1, false);
        apply_resolved_metadata(nterm, resolved, 0);
        model.linker_cp2 = static_cast<int>(model.atoms.size());
        model.atoms.push_back({"CP2", nterm.alias, 1, "C", "CH3", -1});
        model.linker_co = static_cast<int>(model.atoms.size());
        model.atoms.push_back({"CO", nterm.alias, 1, "C", "CObb", -1});
        model.linker_op1 = static_cast<int>(model.atoms.size());
        model.atoms.push_back({"OP1", nterm.alias, 1, "O", "OCbb", -1});
    }

    model.idx.resize(static_cast<std::size_t>(model.n_res));
    model.residues.resize(static_cast<std::size_t>(model.n_res));
    for (int r = 0; r < model.n_res; ++r) {
        Residue res = residue_definition(model.sequence[r], r + 1, model.is_thioether && r == model.n_res - 1);
        apply_resolved_metadata(res, resolved, r);
        model.residues[static_cast<std::size_t>(r)] = res;
        Idx idx;
        add_atom(model, &idx, "N", "N", res.alias, r + 1, "N", res.n_lj_kind, r);
        if (res.has_H) add_atom(model, &idx, "H", "H", res.alias, r + 1, "H", "HNbb", r);
        add_atom(model, &idx, "CA", "CA", res.alias, r + 1, "C", "CAbb", r);
        if (res.family == "gly") {
            add_atom(model, &idx, "HA1", "1HA", res.alias, r + 1, "H", "Hapo", r);
            add_atom(model, &idx, "HA2", "2HA", res.alias, r + 1, "H", "Hapo", r);
        } else if (res.family == "ala" || res.family == "nala") {
            add_atom(model, &idx, "HA", "HA", res.alias, r + 1, "H", "Hapo", r);
            add_atom(model, &idx, "CB", "CB", res.alias, r + 1, "C", "CH3", r);
            if (res.is_nsub) add_atom(model, &idx, "CN", "CN", res.alias, r + 1, "C", "CH3", r);
        } else if (res.family == "cys") {
            add_atom(model, &idx, "HA", "HA", res.alias, r + 1, "H", "Hapo", r);
            add_atom(model, &idx, "CB", "CB", res.alias, r + 1, "C", "CH2", r);
            if (res.is_thioether_cys) add_atom(model, &idx, "SG", "SG", res.alias, r + 1, "S", "SH1", r);
        } else if (res.family == "sar") {
            add_atom(model, &idx, "CN", "CA1", res.alias, r + 1, "C", "CH2", r);
            add_atom(model, &idx, "HA1", "1HA2", res.alias, r + 1, "H", "Hapo", r);
            add_atom(model, &idx, "HA2", "2HA2", res.alias, r + 1, "H", "Hapo", r);
        } else if (res.family == "pro") {
            add_atom(model, &idx, "HA", "HA", res.alias, r + 1, "H", "Hapo", r);
            add_atom(model, &idx, "CB", "CB", res.alias, r + 1, "C", "CH2", r);
            add_atom(model, &idx, "CG", "CG", res.alias, r + 1, "C", "CH2", r);
            add_atom(model, &idx, "CD", "CD", res.alias, r + 1, "C", "CH2", r);
        }
        add_atom(model, &idx, "C", "C", res.alias, r + 1, "C", "CObb", r);
        add_atom(model, &idx, "O", "O", res.alias, r + 1, "O", "OCbb", r);
        if (res.has_OXT) add_atom(model, &idx, "OXT", "OXT", res.alias, r + 1, "O", "OOC", r);
        model.idx[static_cast<std::size_t>(r)] = idx;
    }

    for (auto pair : model.disulfides_1based) {
        const int r1 = pair[0], r2 = pair[1];
        require(r1 >= 1 && r1 <= model.n_res && r2 >= 1 && r2 <= model.n_res, "Disulfide pair is out of range");
        require(r1 != r2, "Disulfide pair must reference two residues");
        const std::string a = model.sequence[static_cast<std::size_t>(r1 - 1)];
        const std::string b = model.sequence[static_cast<std::size_t>(r2 - 1)];
        require((a == "CYS" || a == "DCYS") && (b == "CYS" || b == "DCYS"),
                "Disulfide pair must reference CYS/DCYS residues");
    }

    model.n_atoms = static_cast<int>(model.atoms.size());
    if (model.is_thioether) model.cyclization_conect = {model.linker_cp2, model.idx[model.thioether_res].SG};
    else model.cyclization_conect = {model.idx.back().C, model.idx.front().N};

    const auto props = load_atom_properties(asset_dir);
    for (int a = 0; a < model.n_atoms; ++a) {
        const Atom& atom = model.atoms[static_cast<std::size_t>(a)];
        model.atom_name.push_back(atom.name);
        model.res_name.push_back(model.pdb_sequence[static_cast<std::size_t>(atom.res_num - 1)]);
        model.res_num.push_back(atom.res_num);
        model.element.push_back(atom.element);
        auto it = props.find(atom.lj_kind);
        require(it != props.end(), "Missing LJ parameters for atom type " + atom.lj_kind);
        model.lj_radius.push_back(it->second[0]);
        model.lj_well.push_back(it->second[1]);
    }

    std::vector<std::vector<int>> adj(static_cast<std::size_t>(model.n_atoms), std::vector<int>(static_cast<std::size_t>(model.n_atoms), 0));
    for (int r = 0; r < model.n_res; ++r) {
        const Idx& id = model.idx[r];
        add_bond(adj, id.N, id.CA); add_bond(adj, id.CA, id.C); add_bond(adj, id.C, id.O);
        add_bond(adj, id.N, id.H); add_bond(adj, id.C, id.OXT);
        add_bond(adj, id.CA, id.HA); add_bond(adj, id.CA, id.HA1); add_bond(adj, id.CA, id.HA2);
        const Residue& res = model.residues[r];
        if (res.family == "ala" || res.family == "nala") {
            add_bond(adj, id.CA, id.CB);
            if (res.is_nsub) add_bond(adj, id.N, id.CN);
        } else if (res.family == "cys") {
            add_bond(adj, id.CA, id.CB); add_bond(adj, id.CB, id.SG);
        } else if (res.family == "sar") {
            add_bond(adj, id.N, id.CN);
        } else if (res.family == "pro") {
            add_bond(adj, id.CA, id.CB); add_bond(adj, id.CB, id.CG); add_bond(adj, id.CG, id.CD); add_bond(adj, id.CD, id.N);
        }
    }
    if (model.is_thioether) {
        add_bond(adj, model.linker_cp2, model.linker_co);
        add_bond(adj, model.linker_co, model.linker_op1);
        add_bond(adj, model.linker_co, model.idx.front().N);
        add_bond(adj, model.linker_cp2, model.idx[model.thioether_res].SG);
        for (int r = 0; r < model.n_res - 1; ++r) add_bond(adj, model.idx[r].C, model.idx[r + 1].N);
    } else {
        for (int r = 0; r < model.n_res; ++r) add_bond(adj, model.idx[r].C, model.idx[(r + 1) % model.n_res].N);
    }
    model.distances = all_pairs_distances(adj);
    return model;
}

static void push_geom_field(std::vector<double>& values, const std::vector<ResidueGeometry>& geoms, const std::string& name)
{
    values.resize(geoms.size());
    for (std::size_t i = 0; i < geoms.size(); ++i) values[i] = geom_value(geoms[i], name);
}

Runtime build_runtime(const Model& model, Config& config, const fs::path& asset_dir)
{
    Runtime core;
    core.n_res = model.n_res;
    core.n_atoms = model.n_atoms;
    core.sequence = model.sequence;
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

    core.rama.n_bins = 36;
    core.rama.step = deg2rad(10.0);
    core.rama.step_deg = 10.0;
    core.rama.inv_step_deg = 0.1;
    core.rama.allowed_energy_cutoff.assign(static_cast<std::size_t>(n), 0.0);
    core.rama.map.assign(static_cast<std::size_t>(n * 36 * 36), 0);
    core.rama.coeff.assign(static_cast<std::size_t>(n * 36 * 36 * 16), 0.0);
    core.rama.offset_deg.resize(n); core.rama.phi_grid.resize(static_cast<std::size_t>(n * 36));
    core.rama.psi_grid.resize(static_cast<std::size_t>(n * 36)); core.rama.mirror.resize(n);
    core.rama.source_file.resize(n); core.rama.resname.resize(n); core.rama.is_prepro.resize(n);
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
        core.rama.allowed_energy_cutoff[static_cast<std::size_t>(r)] = active_cutoff;
        core.rama.offset_deg[static_cast<std::size_t>(r)] = e.offset_deg;
        core.rama.mirror[static_cast<std::size_t>(r)] = static_cast<unsigned char>(rama_mirror);
        core.rama.source_file[static_cast<std::size_t>(r)] = e.source_file;
        core.rama.resname[static_cast<std::size_t>(r)] = e.resname;
        core.rama.is_prepro[static_cast<std::size_t>(r)] = static_cast<unsigned char>(e.is_prepro);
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

    HbondModelIndices hbidx = build_hbond_indices(model);
    core.hbond.ring_size = hbidx.ring_size;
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
    core.hbond.max_hits = core.hbond.n_pairs;

    core.disulfide.n_pairs = static_cast<int>(model.disulfides_1based.size());
    core.disulfide.pairs_1based = model.disulfides_1based;
    core.disulfide.cbcb_means = {12.445, 15.327, 14.0};
    const std::array<double, 3> sds{1.1737973, 2.1955666, 0.3535534};
    const std::array<double, 3> weights{10.8864116, 33.5711622, 0.2658681};
    for (int i = 0; i < 3; ++i) {
        core.disulfide.cbcb_prefactor[i] = weights[i] / sds[i] / std::sqrt(2.0 * kPi);
        core.disulfide.cbcb_inv_2var[i] = 1.0 / (2.0 * sds[i] * sds[i]);
    }
    if (core.disulfide.n_pairs > 0) {
        auto splines = load_disulfide_splines(asset_dir / "my_functions" / "disulfide_splines.table");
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

    core.thioether_potential = load_thioether_potential(asset_dir);
    if (model.is_thioether) require(core.thioether_potential.enabled, "Thioether potential asset is required for thioether cyclization");
    core.thioether_closure = {config.thioether_closure_w_s, config.thioether_closure_w_cp2, config.thioether_closure_w_co};

    if (!config.weights.hbond) {
        if (!model.disulfides_1based.empty()) config.weights.hbond = 5.0;
        else if (model.is_thioether) config.weights.hbond = 15.0;
        else config.weights.hbond = 10.0;
    }
    if (!config.criteria.hbond_count) {
        const int donor_h = static_cast<int>(hbidx.donorH.size());
        config.criteria.hbond_count = std::max(static_cast<int>(std::llround(static_cast<double>(donor_h) / 3.0)) -
                                                   static_cast<int>(model.disulfides_1based.size()),
                                               0);
    }
    if (*config.weights.hbond == 0.0 || *config.criteria.hbond_count <= 0) config.criteria.hbond_count = 0;
    if (config.weights.cyc == 0.0) config.criteria.cyc = std::numeric_limits<double>::infinity();
    if (config.weights.rep == 0.0) config.criteria.rep_factor = std::numeric_limits<double>::infinity();
    if (config.weights.rama == 0.0) config.criteria.rama_factor = std::numeric_limits<double>::infinity();
    if (config.weights.disulfide == 0.0) config.criteria.disulfide = std::numeric_limits<double>::infinity();

    core.weights = {config.weights.cyc, config.weights.rep, *config.weights.hbond, config.weights.rama,
                    config.weights.omega, config.weights.thioether_dihedral, config.weights.disulfide};
    core.compute_cyc = config.weights.cyc != 0.0;
    core.compute_rep = config.weights.rep != 0.0;
    core.compute_hbond = *config.weights.hbond != 0.0 && *config.criteria.hbond_count > 0;
    core.compute_rama = config.weights.rama != 0.0;
    core.compute_omega = config.weights.omega != 0.0;
    core.compute_thioether = model.is_thioether && config.weights.thioether_dihedral != 0.0;
    core.compute_disulfide = config.weights.disulfide != 0.0 && !model.disulfides_1based.empty();
    core.criteria = {config.criteria.cyc, config.criteria.rep_factor * model.n_res, config.criteria.rama_factor * model.n_res,
                     *config.criteria.hbond_count, config.criteria.oversat, *config.criteria.disulfide};

    const double phi_psi_k0 = optional_or(config.schedule.phi_psi_k0, config.schedule.k0);
    const double thioether_chi_k0 = optional_or(config.schedule.thioether_chi_k0, phi_psi_k0);
    core.schedule.phi_psi_radius.resize(static_cast<std::size_t>(config.steps));
    core.schedule.omega_threshold.resize(static_cast<std::size_t>(config.steps));
    core.schedule.omega_nsub_threshold.resize(static_cast<std::size_t>(config.steps));
    core.schedule.thioether_chi_threshold.resize(static_cast<std::size_t>(config.steps));
    core.schedule.ramp.resize(static_cast<std::size_t>(config.steps));
    core.schedule.temp.resize(static_cast<std::size_t>(config.steps));
    double t0 = optional_or(config.schedule.t0, config.weights.cyc * config.schedule.t0_coeff_cyc +
                                                    config.weights.rep * config.schedule.t0_coeff_rep * model.n_res +
                                                    *config.weights.hbond * config.schedule.t0_coeff_hbond +
                                                    config.weights.rama * config.schedule.t0_coeff_rama * model.n_res);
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

namespace {

State wrap_state(State state)
{
    for (double& x : state.phi) x = wrap_angle(x);
    for (double& x : state.psi) x = wrap_angle(x);
    for (double& x : state.omega) x = wrap_angle(x);
    for (double& x : state.thioether_chi) x = wrap_angle(x);
    return state;
}

bool rama_allowed(double phi, double psi, const Runtime& core, int r)
{
    if (core.rama.mirror[static_cast<std::size_t>(r)]) {
        phi = -phi;
        psi = -psi;
    }
    const double phi_deg = positive_mod(rad2deg(phi), 360.0);
    const double psi_deg = positive_mod(rad2deg(psi), 360.0);
    const auto offset = core.rama.offset_deg[static_cast<std::size_t>(r)];
    const int i = mod_int(std::llround((phi_deg - offset[0]) * core.rama.inv_step_deg), core.rama.n_bins);
    const int j = mod_int(std::llround((psi_deg - offset[1]) * core.rama.inv_step_deg), core.rama.n_bins);
    return core.rama.map[static_cast<std::size_t>((r * 36 + i) * 36 + j)] != 0;
}

State initialize_state(const Runtime& core, Rng& rng)
{
    State state;
    state.phi.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.psi.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.omega.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.omega_target.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.omega_bound.assign(static_cast<std::size_t>(core.n_res), 0.0);
    for (int r = 0; r < core.n_res; ++r) {
        const auto& ii = core.rama.allowed_i[static_cast<std::size_t>(r)];
        const auto& jj = core.rama.allowed_j[static_cast<std::size_t>(r)];
        require(!ii.empty(), "Rama map has no allowed bins for residue " + std::to_string(r + 1));
        const int pick = rng.uniform_int(static_cast<int>(ii.size()));
        const int i = ii[static_cast<std::size_t>(pick)];
        const int j = jj[static_cast<std::size_t>(pick)];
        state.phi[static_cast<std::size_t>(r)] = core.rama.phi_grid[static_cast<std::size_t>(r * 36 + i)];
        state.psi[static_cast<std::size_t>(r)] = core.rama.psi_grid[static_cast<std::size_t>(r * 36 + j)];

        const bool is_nsub = core.is_nsub[static_cast<std::size_t>(r)] != 0;
        const bool is_pro = core.is_pro[static_cast<std::size_t>(r)] != 0;
        const double cis_probability = 0.3;
        if (is_nsub) {
            state.omega_target[static_cast<std::size_t>(r)] = rng.uniform() < cis_probability ? 0.0 : kPi;
            state.omega_bound[static_cast<std::size_t>(r)] = deg2rad(20.0);
        } else if (is_pro) {
            state.omega_target[static_cast<std::size_t>(r)] = rng.uniform() < cis_probability ? 0.0 : kPi;
            state.omega_bound[static_cast<std::size_t>(r)] = deg2rad(5.0);
        } else {
            state.omega_target[static_cast<std::size_t>(r)] = kPi;
            state.omega_bound[static_cast<std::size_t>(r)] = deg2rad(5.0);
        }
        state.omega[static_cast<std::size_t>(r)] = state.omega_target[static_cast<std::size_t>(r)];
    }
    if (core.is_thioether) {
        state.thioether_chi.resize(4);
        for (double& x : state.thioether_chi) x = rng.uniform() * kTwoPi - kPi;
    }
    return wrap_state(std::move(state));
}

State propose_state_move(const State& state, const Runtime& core, int step_index, Rng& rng)
{
    State out = state;
    const double phi_psi_radius = core.schedule.phi_psi_radius[static_cast<std::size_t>(step_index)];
    const double omega_threshold = core.schedule.omega_threshold[static_cast<std::size_t>(step_index)];
    const double omega_nsub_threshold = core.schedule.omega_nsub_threshold[static_cast<std::size_t>(step_index)];
    const double thioether_chi_threshold = core.schedule.thioether_chi_threshold[static_cast<std::size_t>(step_index)];
    for (int r = 0; r < core.n_res; ++r) {
        const double theta = kTwoPi * rng.uniform();
        const double rho = phi_psi_radius * std::sqrt(rng.uniform());
        double dphi = rho * std::cos(theta);
        double dpsi = rho * std::sin(theta);
        double cand_phi = wrap_angle(state.phi[static_cast<std::size_t>(r)] + dphi);
        double cand_psi = wrap_angle(state.psi[static_cast<std::size_t>(r)] + dpsi);
        int tries = 0;
        while (!rama_allowed(cand_phi, cand_psi, core, r) && tries < 20) {
            dphi *= -0.8;
            dpsi *= -0.8;
            cand_phi = wrap_angle(state.phi[static_cast<std::size_t>(r)] + dphi);
            cand_psi = wrap_angle(state.psi[static_cast<std::size_t>(r)] + dpsi);
            ++tries;
        }
        if (rama_allowed(cand_phi, cand_psi, core, r)) {
            out.phi[static_cast<std::size_t>(r)] = cand_phi;
            out.psi[static_cast<std::size_t>(r)] = cand_psi;
        }

        double threshold = core.is_nsub[static_cast<std::size_t>(r)] ? omega_nsub_threshold : omega_threshold;
        double delta = (2.0 * rng.uniform() - 1.0) * threshold;
        double cand = wrap_angle(state.omega[static_cast<std::size_t>(r)] + delta);
        tries = 0;
        while (std::abs(wrap_angle(cand - state.omega_target[static_cast<std::size_t>(r)])) >
                   state.omega_bound[static_cast<std::size_t>(r)] &&
               tries < 10) {
            delta *= -0.8;
            cand = wrap_angle(state.omega[static_cast<std::size_t>(r)] + delta);
            ++tries;
        }
        if (std::abs(wrap_angle(cand - state.omega_target[static_cast<std::size_t>(r)])) <=
            state.omega_bound[static_cast<std::size_t>(r)]) {
            out.omega[static_cast<std::size_t>(r)] = cand;
        }
    }
    if (core.is_thioether) {
        for (double& chi : out.thioether_chi) {
            chi = wrap_angle(chi + (2.0 * rng.uniform() - 1.0) * thioether_chi_threshold);
        }
    }
    return out;
}

void attach_alpha_h(std::vector<Vec3>& coordinates, const Runtime& core, int r, const Vec3& N, const Vec3& CA,
                    const Vec3& CB, double sgn)
{
    if (core.HA[r] < 0) return;
    coordinates[static_cast<std::size_t>(core.HA[r])] =
        kinematic_chain(CB, N, CA, core.geom.CaHa[r], core.geom.NCaHa[r], core.geom.CbNCaHa[r] * sgn);
}

void attach_two_alpha_h(std::vector<Vec3>& coordinates, const Runtime& core, int r, const Vec3& C,
                        const Vec3& N, const Vec3& CA)
{
    if (core.HA1[r] < 0) return;
    coordinates[static_cast<std::size_t>(core.HA1[r])] =
        kinematic_chain(C, N, CA, core.geom.CaHa1[r], core.geom.NCaHa1[r], core.geom.CNCaHa1[r]);
    if (core.HA2[r] >= 0) {
        coordinates[static_cast<std::size_t>(core.HA2[r])] =
            kinematic_chain(coordinates[static_cast<std::size_t>(core.HA1[r])], N, CA,
                            core.geom.CaHa2[r], core.geom.NCaHa2[r], core.geom.H1NCaHa2[r]);
    }
}

void attach_nonmainchain_atoms(std::vector<Vec3>& coordinates, const State& state, const Runtime& core)
{
    for (int r = 0; r < core.n_res; ++r) {
        const Vec3 N = coordinates[static_cast<std::size_t>(core.N[r])];
        const Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
        const Vec3 C = coordinates[static_cast<std::size_t>(core.C[r])];
        Vec3 Cprev;
        if (r == 0) Cprev = core.is_thioether ? coordinates[static_cast<std::size_t>(core.linker_CO)] : coordinates[static_cast<std::size_t>(core.C[core.n_res - 1])];
        else Cprev = coordinates[static_cast<std::size_t>(core.C[r - 1])];

        if (r < core.n_res - 1) {
            const Vec3 Nnext = coordinates[static_cast<std::size_t>(core.N[r + 1])];
            coordinates[static_cast<std::size_t>(core.O[r])] =
                kinematic_chain(Nnext, CA, C, core.geom.CO[r], core.geom.CaCO[r], core.geom.NCaCO[r]);
        } else if (core.is_thioether) {
            coordinates[static_cast<std::size_t>(core.O[r])] =
                kinematic_chain(N, CA, C, core.geom.CO[r], core.geom.CaCO[r], core.geom.NCaCO[r]);
            coordinates[static_cast<std::size_t>(core.OXT[r])] =
                kinematic_chain(coordinates[static_cast<std::size_t>(core.O[r])], CA, C,
                                core.geom.CO[r], core.geom.CaCO[r], core.geom.OCaCOXT[r]);
        } else {
            const Vec3 Nnext = coordinates[static_cast<std::size_t>(core.N[0])];
            coordinates[static_cast<std::size_t>(core.O[r])] =
                kinematic_chain(Nnext, CA, C, core.geom.CO[r], core.geom.CaCO[r], core.geom.NCaCO[r]);
        }

        if (core.has_H[static_cast<std::size_t>(r)] && core.H[r] >= 0) {
            coordinates[static_cast<std::size_t>(core.H[r])] =
                kinematic_chain(Cprev, CA, N, core.geom.NH[r], core.geom.CaNH[r], core.geom.CCaNH[r]);
        }
        attach_two_alpha_h(coordinates, core, r, C, N, CA);

        switch (core.attach_type[static_cast<std::size_t>(r)]) {
            case 1: {
                const double sgn = core.chirality[r];
                coordinates[static_cast<std::size_t>(core.CB[r])] =
                    kinematic_chain(C, N, CA, core.geom.CaCb[r], core.geom.NCaCb[r], core.geom.CNCaCb[r] * sgn);
                attach_alpha_h(coordinates, core, r, N, CA, coordinates[static_cast<std::size_t>(core.CB[r])], sgn);
                break;
            }
            case 2: {
                const double sgn = core.chirality[r];
                coordinates[static_cast<std::size_t>(core.CB[r])] =
                    kinematic_chain(C, N, CA, core.geom.CaCb[r], core.geom.NCaCb[r], core.geom.CNCaCb[r] * sgn);
                coordinates[static_cast<std::size_t>(core.CN[r])] =
                    kinematic_chain(Cprev, CA, N, core.geom.NCm[r], core.geom.CaNCm[r], core.geom.CCaNCm[r]);
                attach_alpha_h(coordinates, core, r, N, CA, coordinates[static_cast<std::size_t>(core.CB[r])], sgn);
                break;
            }
            case 3: {
                const double sgn = core.chirality[r];
                coordinates[static_cast<std::size_t>(core.CB[r])] =
                    kinematic_chain(C, N, CA, core.geom.CaCb[r], core.geom.NCaCb[r], core.geom.CNCaCb[r] * sgn);
                attach_alpha_h(coordinates, core, r, N, CA, coordinates[static_cast<std::size_t>(core.CB[r])], sgn);
                break;
            }
            case 4: {
                const double sgn = core.chirality[r];
                coordinates[static_cast<std::size_t>(core.CB[r])] =
                    kinematic_chain(C, N, CA, core.geom.CaCb[r], core.geom.NCaCb[r], core.geom.CNCaCb[r] * sgn);
                const Vec3 CB = coordinates[static_cast<std::size_t>(core.CB[r])];
                coordinates[static_cast<std::size_t>(core.SG[r])] =
                    kinematic_chain(N, CA, CB, core.geom.CbS[r], core.geom.CaCbS[r], state.thioether_chi[1]);
                attach_alpha_h(coordinates, core, r, N, CA, CB, sgn);
                break;
            }
            case 5:
                coordinates[static_cast<std::size_t>(core.CN[r])] =
                    kinematic_chain(Cprev, CA, N, core.geom.NCm[r], core.geom.CaNCm[r], core.geom.CCaNCm[r]);
                break;
            case 6: {
                const double sgn = core.chirality[r];
                coordinates[static_cast<std::size_t>(core.CB[r])] =
                    kinematic_chain(C, N, CA, core.geom.CaCb[r], core.geom.NCaCb[r], core.geom.CNCaCb[r] * sgn);
                attach_alpha_h(coordinates, core, r, N, CA, coordinates[static_cast<std::size_t>(core.CB[r])], sgn);
                coordinates[static_cast<std::size_t>(core.CG[r])] =
                    kinematic_chain(N, CA, coordinates[static_cast<std::size_t>(core.CB[r])],
                                    core.geom.CbCg[r], core.geom.CaCbCg[r], core.geom.NCaCbCg[r] * sgn);
                coordinates[static_cast<std::size_t>(core.CD[r])] =
                    kinematic_chain(CA, coordinates[static_cast<std::size_t>(core.CB[r])],
                                    coordinates[static_cast<std::size_t>(core.CG[r])],
                                    core.geom.CgCd[r], core.geom.CbCgCd[r], core.geom.CaCbCgCd[r] * sgn);
                break;
            }
            default:
                break;
        }
    }
}

void attach_thioether_linker(std::vector<Vec3>& coordinates, const State& state, const Runtime& core,
                             CoordinateGeometry& geom)
{
    const int r = core.thioether_res;
    const Vec3 CO = coordinates[static_cast<std::size_t>(core.linker_CO)];
    const Vec3 N1 = coordinates[static_cast<std::size_t>(core.N[0])];
    const Vec3 SG = coordinates[static_cast<std::size_t>(core.SG[r])];
    const Vec3 CB = coordinates[static_cast<std::size_t>(core.CB[r])];
    const Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
    const Vec3 CP2 = coordinates[static_cast<std::size_t>(core.linker_CP2)];
    coordinates[static_cast<std::size_t>(core.linker_OP1)] =
        kinematic_chain(N1, CP2, CO, core.linker_CoO, core.linker_CpCoO, core.linker_NCpCoO);
    const Vec3 virtual_CP2 = kinematic_chain(CA, CB, SG, core.linker_SCp, core.geom.CbSCp[r], state.thioether_chi[2]);
    const Vec3 virtual_CO = kinematic_chain(CB, SG, virtual_CP2, core.linker_CpCo, core.linker_SCpCo, state.thioether_chi[3]);
    geom.cyc = core.thioether_closure[0] * soft_square(norm(geom.virtual_S - SG)) +
               core.thioether_closure[1] * soft_square(norm(virtual_CP2 - CP2)) +
               core.thioether_closure[2] * soft_square(norm(virtual_CO - CO));
    geom.virtual_CP2 = virtual_CP2;
    geom.virtual_CO = virtual_CO;
}

std::pair<std::vector<Vec3>, CoordinateGeometry> build_middle_root_coordinates(const State& state, const Runtime& core)
{
    require(core.n_res >= 2, "Middle-root coordinate builder requires at least two residues");

    std::vector<Vec3> coordinates(static_cast<std::size_t>(core.n_atoms));
    CoordinateGeometry geom;
    const int n = core.n_res;
    const int root = n / 2;

    const Vec3 root_N{0, 0, 0};
    Mat3 incoming = identity();
    coordinates[static_cast<std::size_t>(core.N[root])] = root_N;

    Vec3 Cprev = root_N - mat_col(incoming, 0) * core.geom.CN[root - 1];
    Mat3 rotation = incoming;
    for (int r = root; r < n; ++r) {
        Vec3 N = root_N;
        if (r != root) N = Cprev + mat_col(rotation, 0) * core.geom.CN[r - 1];
        coordinates[static_cast<std::size_t>(core.N[r])] = N;

        rotation = mat_mul(mat_mul(rotation, core.T_CNCa[static_cast<std::size_t>(r)]), R(state.phi[static_cast<std::size_t>(r)]));
        const Vec3 CA = N + mat_col(rotation, 0) * core.geom.NCa[r];
        coordinates[static_cast<std::size_t>(core.CA[r])] = CA;

        rotation = mat_mul(mat_mul(rotation, core.T_NCaC[static_cast<std::size_t>(r)]), R(state.psi[static_cast<std::size_t>(r)]));
        const Vec3 C = CA + mat_col(rotation, 0) * core.geom.CaC[r];
        coordinates[static_cast<std::size_t>(core.C[r])] = C;

        Cprev = C;
        if (r < n - 1) {
            rotation = mat_mul(mat_mul(rotation, core.T_CaCN[static_cast<std::size_t>(r)]), R(state.omega[static_cast<std::size_t>(r + 1)]));
        }
    }
    const Mat3 final_ca_c_frame = rotation;

    Vec3 next_N = root_N;
    Mat3 next_frame = incoming;
    for (int r = root - 1; r >= 0; --r) {
        const Vec3 C = next_N - mat_col(next_frame, 0) * core.geom.CN[r];
        coordinates[static_cast<std::size_t>(core.C[r])] = C;

        const Mat3 ca_c_step = mat_mul(core.T_CaCN[static_cast<std::size_t>(r)], R(state.omega[static_cast<std::size_t>(r + 1)]));
        const Mat3 ca_c_frame = mat_mul(next_frame, mat_transpose(ca_c_step));
        const Vec3 CA = C - mat_col(ca_c_frame, 0) * core.geom.CaC[r];
        coordinates[static_cast<std::size_t>(core.CA[r])] = CA;

        const Mat3 n_ca_step = mat_mul(core.T_NCaC[static_cast<std::size_t>(r)], R(state.psi[static_cast<std::size_t>(r)]));
        const Mat3 n_ca_frame = mat_mul(ca_c_frame, mat_transpose(n_ca_step));
        const Vec3 N = CA - mat_col(n_ca_frame, 0) * core.geom.NCa[r];
        coordinates[static_cast<std::size_t>(core.N[r])] = N;

        const Mat3 c_n_step = mat_mul(core.T_CNCa[static_cast<std::size_t>(r)], R(state.phi[static_cast<std::size_t>(r)]));
        next_frame = mat_mul(n_ca_frame, mat_transpose(c_n_step));
        next_N = N;
    }

    if (core.is_thioether) {
        const Vec3 N1 = coordinates[static_cast<std::size_t>(core.N[0])];
        const Mat3 co_n_step = mat_mul(core.linker_T_CpCoN, R(state.omega[0]));
        const Vec3 CO = N1 - mat_col(next_frame, 0) * core.linker_CoN;
        const Mat3 cp_co_frame = mat_mul(next_frame, mat_transpose(co_n_step));
        const Vec3 CP2 = CO - mat_col(cp_co_frame, 0) * core.linker_CpCo;
        const Mat3 s_cp_step = mat_mul(core.linker_T_SCpCo, R(state.thioether_chi[0]));
        const Mat3 s_cp_frame = mat_mul(cp_co_frame, mat_transpose(s_cp_step));
        const Vec3 virtual_S = CP2 - mat_col(s_cp_frame, 0) * core.linker_SCp;
        coordinates[static_cast<std::size_t>(core.linker_CO)] = CO;
        coordinates[static_cast<std::size_t>(core.linker_CP2)] = CP2;
        geom.virtual_S = virtual_S;
    } else {
        const Vec3 virtual_Cprev = coordinates[static_cast<std::size_t>(core.N[0])] - mat_col(next_frame, 0) * core.geom.CN[0];
        const Vec3 Cn = coordinates[static_cast<std::size_t>(core.C[n - 1])];
        Mat3 vrot = mat_mul(mat_mul(final_ca_c_frame, core.T_CaCN[static_cast<std::size_t>(n - 1)]), R(state.omega[0]));
        const Vec3 virtual_N = Cn + mat_col(vrot, 0) * core.geom.CN[n - 1];
        vrot = mat_mul(vrot, core.T_CNCa[0]);
        const Vec3 virtual_CA = virtual_N + mat_col(vrot, 0) * core.geom.NCa[0];
        geom.cyc = soft_square(norm(Cn - virtual_Cprev)) +
                   soft_square(norm(virtual_N - coordinates[static_cast<std::size_t>(core.N[0])])) +
                   soft_square(norm(virtual_CA - coordinates[static_cast<std::size_t>(core.CA[0])]));
        geom.virtual_N = virtual_N;
        geom.virtual_CA = virtual_CA;
    }

    attach_nonmainchain_atoms(coordinates, state, core);
    if (core.is_thioether) attach_thioether_linker(coordinates, state, core, geom);
    return {std::move(coordinates), geom};
}

double fa_rep(const std::vector<Vec3>& coordinates, const Runtime& core)
{
    const RepulsionPacked& rep = core.rep;
    if (rep.n_pairs == 0) return 0.0;
    std::vector<unsigned char> group_active(static_cast<std::size_t>(rep.n_groups), 1);
    for (int g = 0; g < rep.n_groups; ++g) {
        if (rep.group_ca1[g] >= 0) {
            const Vec3 d = coordinates[static_cast<std::size_t>(rep.group_ca1[g])] -
                           coordinates[static_cast<std::size_t>(rep.group_ca2[g])];
            group_active[static_cast<std::size_t>(g)] =
                static_cast<unsigned char>((std::abs(d.x) + std::abs(d.y) + std::abs(d.z)) <= rep.threshold);
        }
    }
    double score = 0.0;
    for (int p = 0; p < rep.n_pairs; ++p) {
        if (!group_active[static_cast<std::size_t>(rep.group_id[p])]) continue;
        const Vec3 d = coordinates[static_cast<std::size_t>(rep.a1[p])] - coordinates[static_cast<std::size_t>(rep.a2[p])];
        const double d2 = norm2(d);
        if (d2 <= rep.linear_cutoff2[static_cast<std::size_t>(p)]) {
            score += rep.weighted_linear_m[static_cast<std::size_t>(p)] * std::sqrt(d2) +
                     rep.weighted_linear_b[static_cast<std::size_t>(p)];
        } else if (d2 <= rep.sigma2[static_cast<std::size_t>(p)]) {
            const double ratio2 = rep.sigma2[static_cast<std::size_t>(p)] / d2;
            const double ratio6 = ratio2 * ratio2 * ratio2;
            score += rep.weighted_epsilon[static_cast<std::size_t>(p)] * (ratio6 * ratio6 - 2.0 * ratio6 + 1.0);
        }
    }
    return score;
}

double smooth_min(double x)
{
    if (x < -0.1) return x;
    if (x < 0.1) return -0.025 + x / 2.0 - 2.5 * x * x;
    return 0.0;
}

double E_B2BAH_calc(double chi, double BAH, double ramp)
{
    const double d = 0.75, m = 1.6, l = 0.357;
    const double H = (std::cos(2.0 * chi) + 1.0) / 2.0;
    const double xmin = kPi * (2.0 / 3.0 - l);
    const double xmax = kPi * 2.0 / 3.0;
    const double xl = xmin * (1.0 - ramp);
    double F = 0.0, G = 0.0;
    if (BAH > xmax) F = d / 2.0 * std::cos(3.0 * (kPi - BAH)) + (d - 1.0) / 2.0;
    else if (BAH >= xl) {
        const double z = xmin + (BAH - xl) / (xmax - xl) * (xmax - xmin);
        F = m / 2.0 * std::cos(kPi - (2.0 / 3.0 * kPi - z) / l) + (m - 1.0) / 2.0;
    } else F = m - 0.5;
    if (BAH > xmax) G = d - 0.5;
    else if (BAH >= xl) {
        const double z = xmin + (BAH - xl) / (xmax - xl) * (xmax - xmin);
        G = (m - d) / 2.0 * std::cos(kPi - (2.0 / 3.0 * kPi - z) / l) + (m + d - 1.0) / 2.0;
    } else G = m - 0.5;
    return H * F + (1.0 - H) * G;
}

double polynomial_HA(double x, const HbondPacked& hb, double ramp)
{
    const double xl = hb.xmin_HA * (1.0 - ramp);
    const double xr = hb.xmax_HA + (hb.HA_max - hb.xmax_HA) * ramp;
    if (x <= xl) return hb.fmin;
    if (x <= hb.xroot_HA) {
        const double z = hb.xmin_HA + (x - xl) / (hb.xroot_HA - xl) * (hb.xroot_HA - hb.xmin_HA);
        return polyval(hb.C_HA, z);
    }
    if (x <= xr) {
        const double z = hb.xroot_HA + (x - hb.xroot_HA) / (xr - hb.xroot_HA) * (hb.xmax_HA - hb.xroot_HA);
        return polyval(hb.C_HA, z);
    }
    return hb.fmax;
}

double polynomial_AHD(double x, const HbondPacked& hb, double ramp)
{
    const double xl = hb.xmin_AHD * (1.0 - ramp);
    if (x <= xl) return hb.fmin;
    if (x <= hb.xmax_AHD) {
        const double z = hb.xmin_AHD + (x - xl) / (hb.xmax_AHD - xl) * (hb.xmax_AHD - hb.xmin_AHD);
        return polyval(hb.C_AHD, z);
    }
    return hb.fmax;
}

std::pair<double, int> hbond_bonus(const std::vector<std::array<int, 2>>& hbonds, int n, double penalty, double reward)
{
    if (hbonds.empty()) return {0.0, 0};
    double score = 0.0;
    for (auto hb : hbonds) {
        int hd = std::abs(hb[0] - hb[1]);
        hd = std::min(hd, n - hd);
        score -= reward * std::log(static_cast<double>(std::max(hd - 2, 1)));
    }
    std::vector<int> flat;
    for (auto hb : hbonds) {
        flat.push_back(hb[0]);
        flat.push_back(hb[1]);
    }
    std::sort(flat.begin(), flat.end());
    int max_sep = 0;
    for (std::size_t i = 0; i < flat.size(); ++i) {
        const int next = (i + 1 < flat.size()) ? flat[i + 1] : flat[0] + n;
        max_sep = std::max(max_sep, next - flat[i]);
    }
    const double sigmoid = 1.0 / (1.0 + std::exp(max_sep * 1.5 - 6.0));
    score -= reward * sigmoid;
    int oversat = 0;
    std::map<int, int> acceptors;
    for (auto hb : hbonds) ++acceptors[hb[1]];
    for (auto [_, count] : acceptors) oversat += std::max(count - 2, 0);
    score += oversat * penalty;
    return {score, oversat};
}

std::array<double, 3> E_hbond(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp)
{
    const HbondPacked& hb = core.hbond;
    double energy = 0.0;
    int count = 0;
    int oversat = 0;
    if (hb.n_pairs == 0) return {0.0, 0.0, 0.0};
    const std::array<double, 4> Fs_AH{0.0, 0.1, 3.2 + (hb.HA_max - 3.3) * ramp, 3.3 + (hb.HA_max - 3.3) * ramp};
    const std::array<double, 4> F_AHD{-0.95 * ramp - 0.05, -0.95 * ramp, 1.0, 1.05};
    const std::array<double, 4> F_BAH{-0.4371 * ramp - 0.562949, -0.4371 * ramp, 1.0, 1.05};
    std::vector<std::array<int, 2>> hbonds;
    hbonds.reserve(static_cast<std::size_t>(hb.max_hits));
    for (int p = 0; p < hb.n_pairs; ++p) {
        const Vec3 B2 = coordinates[static_cast<std::size_t>(hb.acceptorCA[p])];
        const Vec3 donorCA = coordinates[static_cast<std::size_t>(hb.donorCA[p])];
        const Vec3 ca_delta = B2 - donorCA;
        if (std::abs(ca_delta.x) + std::abs(ca_delta.y) + std::abs(ca_delta.z) > hb.threshold) continue;
        const Vec3 B = coordinates[static_cast<std::size_t>(hb.acceptorC[p])];
        const Vec3 A = coordinates[static_cast<std::size_t>(hb.acceptorO[p])];
        const Vec3 H = coordinates[static_cast<std::size_t>(hb.donorH[p])];
        const Vec3 D = coordinates[static_cast<std::size_t>(hb.donorN[p])];
        const Vec3 AH = A - H, DH = D - H, BA = B - A, HA = H - A;
        const double d2_HA = norm2(AH);
        if (d2_HA > Fs_AH[3] * Fs_AH[3]) continue;
        const double d_HA = std::sqrt(d2_HA);
        const double AHD = safe_acos(dot(AH / d_HA, DH / norm(DH)));
        const double BAH = safe_acos(dot(BA / norm(BA), HA / d_HA));
        const double chi = torsion(H, A, B, B2);
        const double fs_AH = fade(d_HA, Fs_AH);
        const double f_AHD = fade(-std::cos(AHD), F_AHD);
        const double f_BAH = fade(-std::cos(BAH), F_BAH);
        if (fs_AH != 0.0 && f_AHD != 0.0 && f_BAH != 0.0) {
            const double E_HA = f_AHD * f_BAH * polynomial_HA(d_HA, hb, ramp);
            const double E_AHD = fs_AH * f_BAH * polynomial_AHD(AHD, hb, ramp);
            const double E = smooth_min(E_HA + E_AHD + E_B2BAH_calc(chi, BAH, ramp));
            energy += hb.WH * hb.WA * E;
            if (E < hb.E_cutoff) {
                const double fs0 = fade(d_HA, {0.0, 0.1, 3.2, 3.3});
                const double fa0 = fade(-std::cos(AHD), {-0.05, 0.0, 1.0, 1.05});
                const double fb0 = fade(-std::cos(BAH), {-0.562949, 0.0, 1.0, 1.05});
                if (fs0 != 0.0 && fa0 != 0.0 && fb0 != 0.0) {
                    const double E0 = smooth_min(fa0 * fb0 * polynomial_HA(d_HA, hb, 0.0) +
                                                 fs0 * fb0 * polynomial_AHD(AHD, hb, 0.0) +
                                                 E_B2BAH_calc(chi, BAH, 0.0));
                    if (E0 < hb.E_cutoff) {
                        ++count;
                        hbonds.push_back({hb.donorRes[p], hb.acceptorRes[p]});
                    }
                }
            }
        }
    }
    auto [bonus, os] = hbond_bonus(hbonds, hb.ring_size, hb.penalty, hb.reward);
    oversat = os;
    energy += bonus;
    return {energy, static_cast<double>(count), static_cast<double>(oversat)};
}

double rama_residue_score(const State& state, const Runtime& core, int r)
{
    double phi = state.phi[static_cast<std::size_t>(r)];
    double psi = state.psi[static_cast<std::size_t>(r)];
    if (core.rama.mirror[static_cast<std::size_t>(r)]) { phi = -phi; psi = -psi; }
    const double phi_deg = positive_mod(rad2deg(wrap_angle(phi)), 360.0);
    const double psi_deg = positive_mod(rad2deg(wrap_angle(psi)), 360.0);
    const auto offset = core.rama.offset_deg[static_cast<std::size_t>(r)];
    const int i_map = mod_int(std::llround((phi_deg - offset[0]) * core.rama.inv_step_deg), 36);
    const int j_map = mod_int(std::llround((psi_deg - offset[1]) * core.rama.inv_step_deg), 36);
    if (!core.rama.map[static_cast<std::size_t>((r * 36 + i_map) * 36 + j_map)]) {
        throw Error("Proposed state outside Rama space at residue " + std::to_string(r + 1));
    }
    const double u = positive_mod((phi_deg - offset[0]) * core.rama.inv_step_deg, 36.0);
    const double v = positive_mod((psi_deg - offset[1]) * core.rama.inv_step_deg, 36.0);
    const int i = mod_int(static_cast<long long>(std::floor(u)), 36);
    const int j = mod_int(static_cast<long long>(std::floor(v)), 36);
    const double x = u - std::floor(u);
    const double y = v - std::floor(v);
    const double x2 = x * x, x3 = x2 * x, y2 = y * y, y3 = y2 * y;
    const std::array<double, 16> basis{1.0, x, x2, x3, y, x * y, x2 * y, x3 * y,
                                       y2, x * y2, x2 * y2, x3 * y2, y3, x * y3, x2 * y3, x3 * y3};
    double score = 0.0;
    for (int k = 0; k < 16; ++k) {
        score += core.rama.coeff[static_cast<std::size_t>(((r * 36 + i) * 36 + j) * 16 + k)] * basis[static_cast<std::size_t>(k)];
    }
    return score;
}

std::vector<double> rama_score_by_residue_impl(const State& state, const Runtime& core)
{
    std::vector<double> scores(static_cast<std::size_t>(core.n_res), 0.0);
    for (int r = 0; r < core.n_res; ++r) scores[static_cast<std::size_t>(r)] = rama_residue_score(state, core, r);
    return scores;
}

double rama_score_state_impl(const State& state, const Runtime& core)
{
    double score = 0.0;
    for (int r = 0; r < core.n_res; ++r) score += rama_residue_score(state, core, r);
    return score;
}

double omega_for_scoring(const State& state, const Runtime& core, const std::vector<Vec3>& coordinates, int r)
{
    if (!core.is_thioether && r == 0 && core.n_res > 1) {
        return amide_closing_omega_from_coordinates(coordinates, core);
    }
    return state.omega[static_cast<std::size_t>(r)];
}

double omega_score_state(const State& state, const Runtime& core, const std::vector<Vec3>& coordinates)
{
    double score = 0.0;
    for (int r = 0; r < core.n_res; ++r) {
        double phi = state.phi[static_cast<std::size_t>(r)];
        double psi = state.psi[static_cast<std::size_t>(r)];
        double omega = omega_for_scoring(state, core, coordinates, r);
        if (core.omega.mirror[static_cast<std::size_t>(r)]) { phi = -phi; psi = -psi; omega = -omega; }
        double omega_deg = rad2deg(wrap_angle(omega));
        if (omega_deg < -90.0) omega_deg += 360.0;
        if (omega_deg < 90.0) {
            const double d = angular_difference(omega_deg, 0.0);
            score += 0.01 * d * d;
        } else {
            const double phi_deg = positive_mod(rad2deg(wrap_angle(phi)), 360.0);
            const double psi_deg = positive_mod(rad2deg(wrap_angle(psi)), 360.0);
            const int i = mod_int(std::llround((phi_deg - 5.0) / 10.0), 36);
            const int j = mod_int(std::llround((psi_deg - 5.0) / 10.0), 36);
            const int table = core.omega.table_code[static_cast<std::size_t>(r)];
            const std::size_t idx = static_cast<std::size_t>(table * 36 * 36 + i * 36 + j);
            const double offset = angular_difference(omega_deg, core.omega.mu[idx]);
            score += core.omega.normalization + core.omega.entropy[idx] + offset * offset * core.omega.inv_2sigma2[idx];
        }
    }
    return score;
}

double thioether_dihedral_score(const std::vector<Vec3>& coordinates, const Runtime& core)
{
    const int r = core.thioether_res;
    const Vec3 N = coordinates[static_cast<std::size_t>(core.N[0])];
    const Vec3 CO = coordinates[static_cast<std::size_t>(core.linker_CO)];
    const Vec3 CP2 = coordinates[static_cast<std::size_t>(core.linker_CP2)];
    const Vec3 S = coordinates[static_cast<std::size_t>(core.SG[r])];
    const Vec3 CB = coordinates[static_cast<std::size_t>(core.CB[r])];
    const Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
    const double X1 = torsion(S, CP2, CO, N, true);
    const double X2 = torsion(CO, CP2, S, CB, true);
    const double X3 = torsion(CP2, S, CB, CA, true);
    const auto& pot = core.thioether_potential;
    double value = pot.beta.at(0) + pot.y_mean;
    std::size_t i = 1;
    for (int k1 = 0; k1 <= pot.K12; ++k1) {
        for (int k2 = 0; k2 <= pot.K12; ++k2) {
            if (k1 == 0 && k2 == 0) continue;
            const double phase = k1 * X1 + k2 * X2;
            value += std::cos(phase) * pot.beta.at(i) + std::sin(phase) * pot.beta.at(i + 1);
            i += 2;
        }
    }
    for (int k2 = 0; k2 <= pot.K23; ++k2) {
        for (int k3 = 0; k3 <= pot.K23; ++k3) {
            if (k2 == 0 && k3 == 0) continue;
            const double phase = k2 * X2 + k3 * X3;
            value += std::cos(phase) * pot.beta.at(i) + std::sin(phase) * pot.beta.at(i + 1);
            i += 2;
        }
    }
    return value;
}

double cbcb_dist_score(double d, const DisulfidePacked& disulfide)
{
    double score = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double diff = d - disulfide.cbcb_means[static_cast<std::size_t>(i)];
        score -= disulfide.cbcb_prefactor[static_cast<std::size_t>(i)] *
                 std::exp(-(diff * diff) * disulfide.cbcb_inv_2var[static_cast<std::size_t>(i)]);
    }
    return score;
}

double cbcb_dist_score_ramping(double d, double ramp, const DisulfidePacked& disulfide)
{
    const double center = disulfide.cbcb_ramp_center;
    double x = 0.0;
    if (d <= center) {
        x = center - (center - d) /
                         (disulfide.cbcb_ramp_switch - disulfide.cbcb_ramp_lower * (1.0 - ramp)) *
                         (center - disulfide.cbcb_ramp_lower);
    } else {
        const double upper = disulfide.cbcb_ramp_normal_upper +
                             (disulfide.cbcb_ramp_upper - disulfide.cbcb_ramp_normal_upper) * ramp;
        x = center + (d - center) / (upper - center) * (disulfide.cbcb_ramp_normal_upper - center);
    }
    return cbcb_dist_score(x, disulfide);
}

std::array<double, 2> disulfide_score(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp)
{
    const DisulfidePacked& d = core.disulfide;
    double score_ramp = 0.0;
    double score = 0.0;
    for (int p = 0; p < d.n_pairs; ++p) {
        const Vec3 CA1 = coordinates[static_cast<std::size_t>(d.CA1[p])];
        const Vec3 CB1 = coordinates[static_cast<std::size_t>(d.CB1[p])];
        const Vec3 CA2 = coordinates[static_cast<std::size_t>(d.CA2[p])];
        const Vec3 CB2 = coordinates[static_cast<std::size_t>(d.CB2[p])];
        const Vec3 BB1 = coordinates[static_cast<std::size_t>(d.BB1[p])];
        const Vec3 BB2 = coordinates[static_cast<std::size_t>(d.BB2[p])];
        const Vec3 cb12 = CB2 - CB1;
        const double cb_cb_dist2 = norm2(cb12);
        double score_factor = 0.0;
        if (cb_cb_dist2 > 10.0 && cb_cb_dist2 < 22.0) score_factor = 1.0;
        else if (cb_cb_dist2 >= 22.0 && cb_cb_dist2 < 400.0) score_factor = (cb_cb_dist2 - 400.0) / (22.0 - 400.0);
        double pair_score = cbcb_dist_score(cb_cb_dist2, d);
        double pair_score_ramp = ramp == 0.0 ? pair_score : cbcb_dist_score_ramping(cb_cb_dist2, ramp, d);
        if (cb_cb_dist2 > 10.0 && cb_cb_dist2 < 400.0) {
            const double cb_cb_dist = std::sqrt(cb_cb_dist2);
            const Vec3 ca1cb1 = CA1 - CB1;
            const Vec3 ca2cb2 = CA2 - CB2;
            const double angle1 = safe_acos(dot(ca1cb1, cb12) / norm(ca1cb1) / cb_cb_dist);
            const double angle2 = safe_acos(dot(ca2cb2, cb12 * -1.0) / norm(ca2cb2) / cb_cb_dist);
            double angle_score = score_factor * (d.CaCbCb.eval(angle1 * d.rad_to_deg) + d.CaCbCb.eval(angle2 * d.rad_to_deg)) / 2.0;
            double dih1 = -torsion(CA1, CB1, CB2, CA2);
            if (dih1 < 0.0) dih1 += d.two_pi;
            double dih2 = -torsion(BB1, CA1, CA2, BB2);
            if (dih2 < 0.0) dih2 += d.two_pi;
            angle_score += score_factor * d.CaCbCbCa.eval(dih1 * d.rad_to_deg) +
                           score_factor * d.NCaCaC.eval(dih2 * d.rad_to_deg);
            pair_score_ramp += angle_score;
            pair_score += angle_score;
        }
        score_ramp += pair_score_ramp;
        score += pair_score;
    }
    return {score_ramp, score};
}

Scores score_backbone(const std::vector<Vec3>& coordinates, const State& state, const CoordinateGeometry& geom,
                      const Runtime& core, double ramp)
{
    Scores scores;
    if (core.compute_cyc) scores.cyc = geom.cyc;
    if (core.compute_rep) scores.rep = fa_rep(coordinates, core);
    if (core.compute_hbond) {
        auto hb = E_hbond(coordinates, core, ramp);
        scores.hbond = hb[0];
        scores.hbond_count = hb[1];
        scores.oversat = hb[2];
    }
    if (core.compute_rama) scores.rama = rama_score_state_impl(state, core);
    if (core.compute_omega) scores.omega = omega_score_state(state, core, coordinates);
    if (core.compute_thioether) scores.thioether = thioether_dihedral_score(coordinates, core);
    if (core.compute_disulfide) {
        auto ds = disulfide_score(coordinates, core, ramp);
        scores.disulfide_ramp = ds[0];
        scores.disulfide = ds[1];
    }
    scores.total = core.weights[0] * scores.cyc + core.weights[1] * scores.rep + core.weights[2] * scores.hbond +
                   core.weights[3] * scores.rama + core.weights[4] * scores.omega +
                   core.weights[5] * scores.thioether + core.weights[6] * scores.disulfide_ramp;
    return scores;
}

bool satisfies_criteria(const Scores& scores, const Runtime& core)
{
    return scores.cyc <= core.criteria.cyc && scores.rep <= core.criteria.rep &&
           scores.rama <= core.criteria.rama && scores.hbond_count >= core.criteria.hbond_count &&
           scores.oversat <= core.criteria.oversat && scores.disulfide <= core.criteria.disulfide;
}

std::string strip_pdb_atom_name(const std::string& raw)
{
    return trim(raw);
}

struct NativeResidue {
    bool has_N = false, has_CA = false, has_C = false, has_O = false;
    Vec3 N, CA, C, O;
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

double candidate_native_rmsd(const std::vector<Vec3>& coordinates, const NativeReference& native_ref)
{
    if (!native_ref.enabled) return std::numeric_limits<double>::quiet_NaN();
    std::vector<Vec3> mobile;
    mobile.reserve(native_ref.atom_indices.size());
    for (int idx : native_ref.atom_indices) mobile.push_back(coordinates[static_cast<std::size_t>(idx)]);
    return kabsch_rmsd(mobile, native_ref.coordinates);
}

} // namespace

std::pair<std::vector<Vec3>, CoordinateGeometry> build_general_coordinates(const State& state, const Runtime& core)
{
    return build_middle_root_coordinates(state, core);
}

double amide_closing_omega_from_coordinates(const std::vector<Vec3>& coordinates, const Runtime& core)
{
    if (core.n_res <= 0) throw std::runtime_error("Cannot compute closing omega without residues");
    const int last = core.n_res - 1;
    auto atom_index = [&](const std::vector<int>& indices, int residue, const char* label) {
        if (static_cast<std::size_t>(residue) >= indices.size()) {
            throw std::runtime_error(std::string("Cannot compute closing omega: missing index ") + label);
        }
        return indices[static_cast<std::size_t>(residue)];
    };
    auto coord = [&](int atom_index, const char* label) -> const Vec3& {
        if (atom_index < 0 || static_cast<std::size_t>(atom_index) >= coordinates.size()) {
            throw std::runtime_error(std::string("Cannot compute closing omega: missing atom ") + label);
        }
        return coordinates[static_cast<std::size_t>(atom_index)];
    };
    return -torsion(coord(atom_index(core.CA, last, "last CA"), "last CA"),
                    coord(atom_index(core.C, last, "last C"), "last C"),
                    coord(atom_index(core.N, 0, "first N"), "first N"),
                    coord(atom_index(core.CA, 0, "first CA"), "first CA"));
}

std::vector<double> rama_score_by_residue(const State& state, const Runtime& core)
{
    return rama_score_by_residue_impl(state, core);
}

double rama_score_state(const State& state, const Runtime& core)
{
    return rama_score_state_impl(state, core);
}

NativeReference build_native_reference(const Config& config, const Model& model)
{
    NativeReference native;
    if (config.native_pdb.empty()) return native;
    native.enabled = true;
    native.path = config.native_pdb;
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
        if (current.has_N && current.has_CA && current.has_C && current.has_O) residues.push_back(current);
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
        if (atom == "N") { current.N = xyz; current.has_N = true; }
        else if (atom == "CA") { current.CA = xyz; current.has_CA = true; }
        else if (atom == "C") { current.C = xyz; current.has_C = true; }
        else if (atom == "O") { current.O = xyz; current.has_O = true; }
    }
    flush_current();
    require(static_cast<int>(residues.size()) >= model.n_res, "Native PDB does not contain enough complete backbone residues");
    for (int r = 0; r < model.n_res; ++r) {
        native.coordinates.push_back(residues[static_cast<std::size_t>(r)].N);
        native.coordinates.push_back(residues[static_cast<std::size_t>(r)].CA);
        native.coordinates.push_back(residues[static_cast<std::size_t>(r)].C);
        native.coordinates.push_back(residues[static_cast<std::size_t>(r)].O);
    }
    return native;
}

TrajectoryResult run_trajectory(int trajectory_id,
                                int rank,
                                const Config& config,
                                const Model& model,
                                const Runtime& core,
                                const NativeReference& native_ref)
{
    const auto t0 = std::chrono::steady_clock::now();
    Rng rng(derive_trajectory_seed(*config.seed, trajectory_id));
    State state = initialize_state(core, rng);
    auto [coordinates, geom] = build_general_coordinates(state, core);
    Scores scores = score_backbone(coordinates, state, geom, core, config.ramp0);
    double current_total = scores.total;
    Candidate best;
    int accept_count = 0;

    for (int step = 0; step < config.steps; ++step) {
        State state_new = propose_state_move(state, core, step, rng);
        auto [coordinates_new, geom_new] = build_general_coordinates(state_new, core);
        Scores scores_new = score_backbone(coordinates_new, state_new, geom_new, core, core.schedule.ramp[static_cast<std::size_t>(step)]);
        bool accept = false;
        if (scores_new.total <= current_total) accept = true;
        else {
            const double prob = std::exp((current_total - scores_new.total) / core.schedule.temp[static_cast<std::size_t>(step)]);
            accept = rng.uniform() <= prob;
        }
        if (accept) {
            state = std::move(state_new);
            coordinates = std::move(coordinates_new);
            scores = scores_new;
            current_total = scores_new.total;
            ++accept_count;
            if (satisfies_criteria(scores, core)) {
                if (!best.has_candidate || scores.total < best.scores.total) {
                    best.has_candidate = true;
                    best.scores = scores;
                    best.state = state;
                    best.coordinates = coordinates;
                }
            }
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    TrajectoryResult result;
    result.trajectory_id = trajectory_id;
    result.rank = rank;
    result.accept_count = accept_count;
    result.accept_rate = static_cast<double>(accept_count) / config.steps;
    result.sa_seconds = std::chrono::duration<double>(t1 - t0).count();
    result.native_rmsd = std::numeric_limits<double>::quiet_NaN();

    if (best.has_candidate) {
        result.has_candidate = true;
        result.scores = best.scores;
        result.native_rmsd = candidate_native_rmsd(best.coordinates, native_ref);
        if (config.write_pdb) {
            char name[64];
            std::snprintf(name, sizeof(name), "SA%06d_best.pdb", trajectory_id);
            fs::path path = fs::path(config.outdir) / name;
            const auto p0 = std::chrono::steady_clock::now();
            write_pdb(best.coordinates, model, path);
            const auto p1 = std::chrono::steady_clock::now();
            result.pdb_seconds = std::chrono::duration<double>(p1 - p0).count();
            result.filename = path.string();
        }
    }
    return result;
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
    out << "CONECT" << std::setw(5) << model.cyclization_conect[0] + 1
        << std::setw(5) << model.cyclization_conect[1] + 1 << '\n';
    out << "ENDMDL\n";
}

std::string result_csv_header()
{
    return "trajectory_id,rank,has_candidate,filename,total,cyc,rep,hbond_count,hbond,oversat,rama,omega,"
           "thioether,disulfide_ramp,disulfide,accept_count,accept_rate,native_rmsd,sa_seconds,pdb_seconds\n";
}

std::string result_to_csv_row(const TrajectoryResult& r)
{
    std::ostringstream out;
    out << r.trajectory_id << ',' << r.rank << ',' << (r.has_candidate ? 1 : 0) << ','
        << csv_escape(r.filename) << ',' << std::setprecision(17)
        << r.scores.total << ',' << r.scores.cyc << ',' << r.scores.rep << ',' << r.scores.hbond_count << ','
        << r.scores.hbond << ',' << r.scores.oversat << ',' << r.scores.rama << ',' << r.scores.omega << ','
        << r.scores.thioether << ',' << r.scores.disulfide_ramp << ',' << r.scores.disulfide << ','
        << r.accept_count << ',' << r.accept_rate << ',' << r.native_rmsd << ',' << r.sa_seconds << ',' << r.pdb_seconds << '\n';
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
