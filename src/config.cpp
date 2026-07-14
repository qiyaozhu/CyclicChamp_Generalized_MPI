// JSON/CLI configuration parsing, defaults, and validation.
#include "config.hpp"

#include "json.hpp"
#include "utility.hpp"

#include <filesystem>
#include <limits>
#include <sstream>

namespace cc {
namespace fs = std::filesystem;

namespace {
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
    if (auto v = object.find("b")) config.schedule.b = json::as_number(*v, "schedule.b");
    if (auto v = object.find("phi_psi_k0")) config.schedule.phi_psi_k0 = deg2rad(json::as_number(*v, "schedule.phi_psi_k0"));
    if (auto v = object.find("omega_k0")) config.schedule.omega_k0 = deg2rad(json::as_number(*v, "schedule.omega_k0"));
    if (auto v = object.find("omega_nsub_k0")) {
        config.schedule.omega_nsub_k0 = deg2rad(json::as_number(*v, "schedule.omega_nsub_k0"));
    }
    if (auto v = object.find("thioether_chi_k0")) {
        config.schedule.thioether_chi_k0 = deg2rad(json::as_number(*v, "schedule.thioether_chi_k0"));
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

void parse_perturbation(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("perturbation must be an object");
    if (auto v = object.find("enabled")) config.perturbation.enabled = json::as_bool(*v, "perturbation.enabled");
    if (auto v = object.find("num_trajectories")) {
        if (v->is_null()) config.perturbation.num_trajectories.reset();
        else config.perturbation.num_trajectories = json::as_int(*v, "perturbation.num_trajectories");
    }
    if (auto v = object.find("steps")) config.perturbation.steps = json::as_int(*v, "perturbation.steps");
    if (auto v = object.find("initial_torsion_perturb")) {
        config.perturbation.initial_torsion_perturb =
            json::as_number(*v, "perturbation.initial_torsion_perturb");
    }
    if (auto v = object.find("phi_psi_k0")) {
        config.perturbation.phi_psi_k0 = deg2rad(json::as_number(*v, "perturbation.phi_psi_k0"));
    }
    if (auto v = object.find("rmsd_weight")) {
        config.perturbation.rmsd_weight = json::as_number(*v, "perturbation.rmsd_weight");
    }
    if (auto v = object.find("rmsd_criteria")) {
        config.perturbation.rmsd_criteria = json::as_number(*v, "perturbation.rmsd_criteria");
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
} // namespace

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
    if (auto v = root.find("perturbation")) parse_perturbation(*v, config);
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
    const std::string cyclization = upper(config.cyclization_type);
    require(cyclization == "AMIDE" || cyclization == "THIOETHER" || cyclization == "NONE" || cyclization == "LINEAR",
            "cyclization.type must be amide, thioether, none, or linear");
    require(config.schedule.phi_psi_k0 >= 0.0 && config.schedule.omega_k0 >= 0.0 &&
                config.schedule.omega_nsub_k0 >= 0.0,
            "schedule move radii must be nonnegative");
    require(config.rama_cutoff > 0.0 && config.rama_cutoff <= 12.0, "rama_cutoff must be > 0 and <= 12");
    require(config.rama_cutoff_methyl > 0.0 && config.rama_cutoff_methyl <= 12.0,
            "rama_cutoff_methyl must be > 0 and <= 12");
    require(config.ramp0 >= 0.0, "ramp0 must be nonnegative");
    if (config.criteria.hbond_count) require(*config.criteria.hbond_count >= 0, "criteria.hbond_count must be nonnegative");
    if (config.perturbation.enabled) {
        require(!config.native_pdb.empty(), "perturbation.enabled requires native_pdb");
        require(config.perturbation.steps >= 1, "perturbation.steps must be positive");
        if (config.perturbation.num_trajectories) {
            require(*config.perturbation.num_trajectories >= 1, "perturbation.num_trajectories must be positive");
        }
        require(config.perturbation.initial_torsion_perturb >= 0.0,
                "perturbation.initial_torsion_perturb must be nonnegative");
        require(config.perturbation.phi_psi_k0 >= 0.0, "perturbation.phi_psi_k0 must be nonnegative");
        require(config.perturbation.rmsd_weight >= 0.0, "perturbation.rmsd_weight must be nonnegative");
        require(config.perturbation.rmsd_criteria >= 0.0, "perturbation.rmsd_criteria must be nonnegative");
    }
}

fs::path resolve_asset_dir(const std::string& requested)
{
    std::vector<fs::path> candidates{requested, fs::path("..") / requested};
    for (const fs::path& path : candidates) {
        if (fs::exists(path / "RamaMap") && fs::exists(path / "OmegaMap")) return fs::canonical(path);
    }
    return fs::path(requested);
}
} // namespace cc
