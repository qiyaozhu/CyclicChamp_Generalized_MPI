// Converts JSON and command-line input into one canonical, validated workflow configuration. It also resolves
// mode-specific defaults and paths so downstream code never has to interpret competing configuration forms.
#include "config.hpp"

#include "json.hpp"
#include "utility.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <initializer_list>
#include <limits>
#include <sstream>
#include <string_view>

namespace cc {
namespace fs = std::filesystem;

namespace {
// Strict JSON helpers convert individual schema sections and reject misspelled or obsolete keys immediately.
// Angles are converted to radians here so every downstream component uses one internal unit convention.
RunMode parse_run_mode(const json::Value& value)
{
    const std::string mode = upper(trim(json::as_string(value, "mode")));
    if (mode == "DE_NOVO") return RunMode::DeNovo;
    if (mode == "NATIVE_PERTURBATION") return RunMode::NativePerturbation;
    if (mode == "AMIDE_TO_THIOETHER_PERTURBATION") {
        return RunMode::AmideToThioetherPerturbation;
    }
    if (mode == "THIOETHER_TO_AMIDE_PERTURBATION") {
        return RunMode::ThioetherToAmidePerturbation;
    }
    throw json::Error(
        "mode must be de_novo, native_perturbation, amide_to_thioether_perturbation, "
        "or thioether_to_amide_perturbation");
}

void reject_unknown_keys(const json::Value& object,
                         const std::string& path,
                         std::initializer_list<std::string_view> allowed)
{
    for (const auto& [key, value] : object.object) {
        (void)value;
        const bool known = std::find(allowed.begin(), allowed.end(), key) != allowed.end();
        if (!known) {
            throw json::Error("Unsupported JSON key: " + (path.empty() ? key : path + "." + key));
        }
    }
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
    reject_unknown_keys(object, "weights",
                        {"cyc", "rep", "hbond", "rama", "omega", "thioether_dihedral",
                         "disulfide", "target_reward"});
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
    if (auto v = object.find("target_reward")) {
        config.weights.target_reward = json::as_number(*v, "weights.target_reward");
    }
}

void parse_schedule(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("schedule must be an object");
    reject_unknown_keys(object, "schedule",
                        {"t0", "c", "b", "phi_psi_k0", "omega_k0", "omega_nsub_k0",
                         "thioether_chi_k0", "t0_coeff"});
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
        if (v->is_null()) config.schedule.thioether_chi_k0.reset();
        else config.schedule.thioether_chi_k0 = deg2rad(json::as_number(*v, "schedule.thioether_chi_k0"));
    }
    if (auto v = object.find("t0_coeff")) {
        if (!v->is_object()) throw json::Error("schedule.t0_coeff must be an object");
        reject_unknown_keys(*v, "schedule.t0_coeff", {"cyc", "rep", "hbond", "rama", "target_reward"});
        if (auto x = v->find("cyc")) config.schedule.t0_coeff_cyc = json::as_number(*x, "schedule.t0_coeff.cyc");
        if (auto x = v->find("rep")) config.schedule.t0_coeff_rep = json::as_number(*x, "schedule.t0_coeff.rep");
        if (auto x = v->find("hbond")) config.schedule.t0_coeff_hbond = json::as_number(*x, "schedule.t0_coeff.hbond");
        if (auto x = v->find("rama")) config.schedule.t0_coeff_rama = json::as_number(*x, "schedule.t0_coeff.rama");
        if (auto x = v->find("target_reward")) {
            config.schedule.t0_coeff_target_reward =
                json::as_number(*x, "schedule.t0_coeff.target_reward");
        }
    }
}

void parse_criteria(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("criteria must be an object");
    reject_unknown_keys(object, "criteria",
                        {"cyc", "rep_factor", "rama_factor", "hbond_count", "oversat", "disulfide"});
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

Vec3 parse_vec3(const json::Value& value, const std::string& label)
{
    if (!value.is_array() || value.array.size() != 3) {
        throw json::Error(label + " must be a three-element array");
    }
    return {json::as_number(value.array[0], label + "[0]"),
            json::as_number(value.array[1], label + "[1]"),
            json::as_number(value.array[2], label + "[2]")};
}

// Target binding is nested because its grid, reward, final criteria, and de novo-only placement controls form one
// optional capability. Perturbation parsing is kept separate so irrelevant settings remain invalid by construction.
void parse_target_binding(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("target_binding must be an object");
    reject_unknown_keys(object, "target_binding",
                        {"target_pdb", "target_residues", "grid", "reward", "criteria", "placement"});
    config.target_binding_configured = true;
    if (auto v = object.find("target_pdb")) {
        config.target_binding.target_pdb = json::as_string(*v, "target_binding.target_pdb");
    }
    if (auto v = object.find("target_residues")) {
        if (!v->is_array()) throw json::Error("target_binding.target_residues must be an array");
        config.target_binding.target_residues.clear();
        for (std::size_t i = 0; i < v->array.size(); ++i) {
            const auto& row = v->array[i];
            const std::string label = "target_binding.target_residues[" + std::to_string(i) + "]";
            if (!row.is_object()) throw json::Error(label + " must be an object");
            reject_unknown_keys(row, label, {"chain", "residue", "insertion_code"});
            TargetResidueSelector selector;
            if (auto x = row.find("chain")) selector.chain = json::as_string(*x, label + ".chain");
            else throw json::Error(label + ".chain is required");
            if (auto x = row.find("residue")) selector.residue = json::as_int(*x, label + ".residue");
            else throw json::Error(label + ".residue is required");
            if (auto x = row.find("insertion_code")) {
                selector.insertion_code = json::as_string(*x, label + ".insertion_code");
            }
            config.target_binding.target_residues.push_back(std::move(selector));
        }
    }
    if (auto v = object.find("grid")) {
        if (!v->is_object()) throw json::Error("target_binding.grid must be an object");
        reject_unknown_keys(*v, "target_binding.grid",
                            {"spacing", "padding", "bounds", "sidechain_scale", "boundary_margin",
                             "boundary_edge_penalty"});
        if (auto x = v->find("spacing")) config.target_binding.grid.spacing = json::as_number(*x, "target_binding.grid.spacing");
        if (auto x = v->find("padding")) config.target_binding.grid.padding = json::as_number(*x, "target_binding.grid.padding");
        if (auto x = v->find("sidechain_scale")) {
            config.target_binding.grid.sidechain_scale = json::as_number(*x, "target_binding.grid.sidechain_scale");
        }
        if (auto x = v->find("boundary_margin")) {
            config.target_binding.grid.boundary_margin = json::as_number(*x, "target_binding.grid.boundary_margin");
        }
        if (auto x = v->find("boundary_edge_penalty")) {
            config.target_binding.grid.boundary_edge_penalty =
                json::as_number(*x, "target_binding.grid.boundary_edge_penalty");
        }
        if (auto x = v->find("bounds")) {
            if (x->is_null()) {
                config.target_binding.grid.bounds.reset();
            } else {
                if (!x->is_object()) throw json::Error("target_binding.grid.bounds must be null or an object");
                reject_unknown_keys(*x, "target_binding.grid.bounds", {"min", "max"});
                const auto* min_value = x->find("min");
                const auto* max_value = x->find("max");
                if (!min_value || !max_value) {
                    throw json::Error("target_binding.grid.bounds requires min and max");
                }
                config.target_binding.grid.bounds = std::array<Vec3, 2>{
                    parse_vec3(*min_value, "target_binding.grid.bounds.min"),
                    parse_vec3(*max_value, "target_binding.grid.bounds.max")};
            }
        }
    }
    if (auto v = object.find("reward")) {
        if (!v->is_object()) throw json::Error("target_binding.reward must be an object");
        reject_unknown_keys(*v, "target_binding.reward",
                            {"radius", "sigma", "saturation_scale", "gate_center", "gate_width"});
        if (auto x = v->find("radius")) config.target_binding.reward.radius = json::as_number(*x, "target_binding.reward.radius");
        if (auto x = v->find("sigma")) config.target_binding.reward.sigma = json::as_number(*x, "target_binding.reward.sigma");
        if (auto x = v->find("saturation_scale")) {
            config.target_binding.reward.saturation_scale =
                json::as_number(*x, "target_binding.reward.saturation_scale");
        }
        if (auto x = v->find("gate_center")) {
            config.target_binding.reward.gate_center = json::as_number(*x, "target_binding.reward.gate_center");
        }
        if (auto x = v->find("gate_width")) {
            config.target_binding.reward.gate_width = json::as_number(*x, "target_binding.reward.gate_width");
        }
    }
    if (auto v = object.find("criteria")) {
        if (!v->is_object()) throw json::Error("target_binding.criteria must be an object");
        reject_unknown_keys(*v, "target_binding.criteria",
                            {"required_contact_fraction", "contact_strength_threshold"});
        if (auto x = v->find("required_contact_fraction")) {
            config.target_binding.required_contact_fraction =
                json::as_number(*x, "target_binding.criteria.required_contact_fraction");
        }
        if (auto x = v->find("contact_strength_threshold")) {
            config.target_binding.contact_strength_threshold =
                json::as_number(*x, "target_binding.criteria.contact_strength_threshold");
        }
    }
    if (auto v = object.find("placement")) {
        if (!v->is_object()) throw json::Error("target_binding.placement must be an object");
        reject_unknown_keys(*v, "target_binding.placement",
                            {"steps", "temperature", "max_attempts", "translation_k0", "rotation_k0",
                             "criteria", "move_probabilities"});
        auto& placement = config.target_binding.placement;
        config.target_binding.placement_configured = true;
        if (auto x = v->find("steps")) {
            placement.steps = json::as_int(*x, "target_binding.placement.steps");
        }
        if (auto x = v->find("temperature")) {
            placement.temperature = json::as_number(*x, "target_binding.placement.temperature");
        }
        if (auto x = v->find("max_attempts")) {
            placement.max_attempts = json::as_int(*x, "target_binding.placement.max_attempts");
        }
        if (auto x = v->find("translation_k0")) {
            placement.translation_k0 = json::as_number(*x, "target_binding.placement.translation_k0");
        }
        if (auto x = v->find("rotation_k0")) {
            placement.rotation_k0 = deg2rad(json::as_number(*x, "target_binding.placement.rotation_k0"));
        }
        if (auto x = v->find("criteria")) {
            if (!x->is_object()) throw json::Error("target_binding.placement.criteria must be an object");
            reject_unknown_keys(*x, "target_binding.placement.criteria",
                                {"required_contact_fraction", "contact_strength_threshold"});
            if (auto criterion = x->find("required_contact_fraction")) {
                placement.required_contact_fraction = json::as_number(
                    *criterion, "target_binding.placement.criteria.required_contact_fraction");
            }
            if (auto criterion = x->find("contact_strength_threshold")) {
                placement.contact_strength_threshold = json::as_number(
                    *criterion, "target_binding.placement.criteria.contact_strength_threshold");
            }
        }
        if (auto x = v->find("move_probabilities")) {
            if (!x->is_object()) {
                throw json::Error("target_binding.placement.move_probabilities must be an object");
            }
            reject_unknown_keys(*x, "target_binding.placement.move_probabilities",
                                {"torsion", "translation", "rotation"});
            auto& probabilities = placement.move_probabilities;
            if (auto p = x->find("torsion")) {
                probabilities.torsion = json::as_number(*p, "target_binding.placement.move_probabilities.torsion");
            }
            if (auto p = x->find("translation")) {
                probabilities.translation =
                    json::as_number(*p, "target_binding.placement.move_probabilities.translation");
            }
            if (auto p = x->find("rotation")) {
                probabilities.rotation = json::as_number(*p, "target_binding.placement.move_probabilities.rotation");
            }
        }
    }
}

void parse_perturbation(const json::Value& object, Config& config)
{
    if (!object.is_object()) throw json::Error("perturbation must be an object");
    reject_unknown_keys(object, "perturbation",
                        {"native_pdb", "initial_torsion_perturb", "rmsd"});
    config.perturbation_configured = true;
    if (auto v = object.find("native_pdb")) {
        config.perturbation.native_pdb = json::as_string(*v, "perturbation.native_pdb");
    }
    if (auto v = object.find("initial_torsion_perturb")) {
        config.perturbation.initial_torsion_perturb =
            json::as_number(*v, "perturbation.initial_torsion_perturb");
    }
    if (auto v = object.find("rmsd")) {
        if (!v->is_object()) throw json::Error("perturbation.rmsd must be an object");
        reject_unknown_keys(*v, "perturbation.rmsd", {"weight", "maximum"});
        RmsdConfig rmsd;
        if (auto x = v->find("weight")) rmsd.weight = json::as_number(*x, "perturbation.rmsd.weight");
        if (auto x = v->find("maximum")) rmsd.maximum = json::as_number(*x, "perturbation.rmsd.maximum");
        config.perturbation.rmsd = rmsd;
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

// Public mode helpers translate the selected workflow into the capabilities used by setup and sampling.
std::string run_mode_name(RunMode mode)
{
    switch (mode) {
    case RunMode::DeNovo: return "de_novo";
    case RunMode::NativePerturbation: return "native_perturbation";
    case RunMode::AmideToThioetherPerturbation: return "amide_to_thioether_perturbation";
    case RunMode::ThioetherToAmidePerturbation: return "thioether_to_amide_perturbation";
    }
    throw Error("Unknown run mode");
}

bool is_perturbation_mode(RunMode mode)
{
    return mode != RunMode::DeNovo;
}

bool is_amide_to_thioether_mode(RunMode mode)
{
    return mode == RunMode::AmideToThioetherPerturbation;
}

bool is_thioether_to_amide_mode(RunMode mode)
{
    return mode == RunMode::ThioetherToAmidePerturbation;
}

RunSpecification derive_run_spec(const Config& config)
{
    RunSpecification spec;
    spec.mode = config.mode;
    spec.perturbation = is_perturbation_mode(config.mode);
    spec.target_scoring = config.target_binding_configured;
    spec.target_placement = spec.target_scoring && !spec.perturbation &&
                            config.target_binding.placement_configured;
    spec.preserve_target_pose = spec.target_scoring && spec.perturbation;
    spec.rmsd = spec.perturbation && config.perturbation.rmsd.has_value();
    return spec;
}

const std::string& target_structure_pdb(const Config& config)
{
    require(config.target_binding_configured,
            "A target structure was requested without target_binding settings");
    return is_perturbation_mode(config.mode)
        ? config.perturbation.native_pdb
        : config.target_binding.target_pdb;
}

std::string_view target_structure_chain(const Config& config)
{
    return is_perturbation_mode(config.mode) ? std::string_view{"A"} : std::string_view{};
}

// Command-line parsing is deliberately limited to run controls and validation utilities; scientific settings live
// in JSON so a printed resolved configuration fully describes the calculation.
std::string usage()
{
    return "Usage: cyclicchamp_sampler --config config.json [--outdir dir] [--seed n] "
           "[--num-trajectories n] [--steps n] [--assets assets/v1] "
           "[--validate-config] [--print-resolved-config]\n";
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
        else if (arg == "--validate-config") options.validate_config_only = true;
        else if (arg == "--print-resolved-config") options.print_resolved_config = true;
        else throw Error("Unknown argument: " + arg);
    }
    return options;
}

// Parse the canonical JSON schema into typed values, applying only context-independent defaults at this stage.
Config parse_config_json(const std::string& text)
{
    Config config;
    if (trim(text).empty()) {
        fill_default_criteria(config);
        return config;
    }
    const json::Value root = json::parse(text);
    if (!root.is_object()) throw json::Error("config root must be an object");
    reject_unknown_keys(root, "",
                        {"mode", "sequence", "d_positions", "n_methyl_positions", "backbone_fallback",
                         "cyclization", "disulfides", "num_trajectories", "steps", "outdir", "seed",
                         "write_pdb", "write_trajectory", "verbose", "rama_cutoff",
                         "rama_cutoff_methyl", "ramp0", "weights", "schedule", "hbond",
                         "thioether_closure", "criteria", "perturbation", "target_binding", "asset_dir"});
    if (auto v = root.find("mode")) {
        config.mode = parse_run_mode(*v);
        config.mode_explicit = true;
    }
    if (auto v = root.find("sequence")) {
        config.sequence = json_string_array(*v, "sequence");
        config.sequence_explicit = true;
    }
    if (auto v = root.find("d_positions")) config.d_positions = json_int_array(*v, "d_positions");
    if (auto v = root.find("n_methyl_positions")) config.n_methyl_positions = json_int_array(*v, "n_methyl_positions");
    if (auto v = root.find("backbone_fallback")) config.backbone_fallback = parse_backbone_fallback_json(*v);
    if (auto v = root.find("cyclization")) {
        if (!v->is_object()) throw json::Error("cyclization must be an object");
        reject_unknown_keys(*v, "cyclization", {"type", "thioether_res"});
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
    if (auto v = root.find("write_trajectory")) {
        config.write_trajectory = json::as_bool(*v, "write_trajectory");
    }
    if (auto v = root.find("verbose")) config.verbose = json::as_bool(*v, "verbose");
    if (auto v = root.find("rama_cutoff")) config.rama_cutoff = json::as_number(*v, "rama_cutoff");
    if (auto v = root.find("rama_cutoff_methyl")) config.rama_cutoff_methyl = json::as_number(*v, "rama_cutoff_methyl");
    if (auto v = root.find("ramp0")) config.ramp0 = json::as_number(*v, "ramp0");
    if (auto v = root.find("weights")) parse_weights(*v, config);
    if (auto v = root.find("schedule")) parse_schedule(*v, config);
    if (auto v = root.find("hbond")) {
        if (!v->is_object()) throw json::Error("hbond must be an object");
        reject_unknown_keys(*v, "hbond", {"penalty", "reward"});
        if (auto x = v->find("penalty")) config.hbond_penalty = json::as_number(*x, "hbond.penalty");
        if (auto x = v->find("reward")) config.hbond_reward = json::as_number(*x, "hbond.reward");
    }
    if (auto v = root.find("thioether_closure")) {
        if (!v->is_object()) throw json::Error("thioether_closure must be an object");
        reject_unknown_keys(*v, "thioether_closure", {"w_S", "w_CP2", "w_CO"});
        if (auto x = v->find("w_S")) config.thioether_closure_w_s = json::as_number(*x, "thioether_closure.w_S");
        if (auto x = v->find("w_CP2")) config.thioether_closure_w_cp2 = json::as_number(*x, "thioether_closure.w_CP2");
        if (auto x = v->find("w_CO")) config.thioether_closure_w_co = json::as_number(*x, "thioether_closure.w_CO");
    }
    if (auto v = root.find("criteria")) parse_criteria(*v, config);
    if (auto v = root.find("perturbation")) parse_perturbation(*v, config);
    if (auto v = root.find("target_binding")) parse_target_binding(*v, config);
    if (auto v = root.find("asset_dir")) config.asset_dir = json::as_string(*v, "asset_dir");
    fill_default_criteria(config);
    return config;
}

// CLI overrides are applied before path resolution and validation, giving them identical behavior in every mode.
void apply_cli_overrides(Config& config, const CliOptions& options)
{
    if (options.outdir) config.outdir = *options.outdir;
    if (options.seed) config.seed = *options.seed;
    if (options.num_trajectories) config.num_trajectories = *options.num_trajectories;
    if (options.steps) config.steps = *options.steps;
    if (options.asset_dir) config.asset_dir = *options.asset_dir;
}

// Validation enforces both numerical ranges and mode relevance. Rejecting mixed workflows here lets later code
// operate on a single unambiguous run specification instead of repeatedly checking legacy combinations.
void validate_config(const Config& config)
{
    require(config.mode_explicit, "config.mode is required");
    require(!config.outdir.empty(), "config.outdir must not be empty");
    require(config.num_trajectories >= 1, "config.num_trajectories must be positive");
    require(config.steps >= 1, "config.steps must be positive");
    const std::string cyclization = upper(config.cyclization_type);
    require(cyclization == "AMIDE" || cyclization == "THIOETHER" || cyclization == "NONE",
            "cyclization.type must be amide, thioether, or none");
    require(config.schedule.phi_psi_k0 >= 0.0 && config.schedule.omega_k0 >= 0.0 &&
                config.schedule.omega_nsub_k0 >= 0.0,
            "schedule move radii must be nonnegative");
    require(config.rama_cutoff > 0.0 && config.rama_cutoff <= 12.0, "rama_cutoff must be > 0 and <= 12");
    require(config.rama_cutoff_methyl > 0.0 && config.rama_cutoff_methyl <= 12.0,
            "rama_cutoff_methyl must be > 0 and <= 12");
    require(config.ramp0 >= 0.0, "ramp0 must be nonnegative");
    if (config.criteria.hbond_count) require(*config.criteria.hbond_count >= 0, "criteria.hbond_count must be nonnegative");
    const bool perturbation_mode = is_perturbation_mode(config.mode);
    require(config.perturbation_configured == perturbation_mode,
            perturbation_mode
                ? "perturbation settings are required for the selected mode"
                : "perturbation settings are only valid in a perturbation mode");
    if (perturbation_mode) {
        require(!config.perturbation.native_pdb.empty(),
                "perturbation.native_pdb is required for the selected mode");
        require(config.perturbation.initial_torsion_perturb >= 0.0,
                "perturbation.initial_torsion_perturb must be nonnegative");
        if (config.perturbation.rmsd) {
            require(config.perturbation.rmsd->weight >= 0.0,
                    "perturbation.rmsd.weight must be nonnegative");
            require(config.perturbation.rmsd->maximum >= 0.0,
                    "perturbation.rmsd.maximum must be nonnegative");
        }
        if (is_amide_to_thioether_mode(config.mode)) {
            require(cyclization == "THIOETHER",
                    "amide_to_thioether_perturbation requires thioether cyclization");
            require(config.thioether_res &&
                        *config.thioether_res == static_cast<int>(config.sequence.size()),
                    "amide_to_thioether_perturbation requires a C-terminal thioether CYS");
            require(upper(trim(config.sequence.back())) == "CYS",
                    "amide_to_thioether_perturbation requires the final sequence residue to be CYS");
        }
        if (is_thioether_to_amide_mode(config.mode)) {
            require(config.sequence_explicit,
                    "thioether_to_amide_perturbation requires an explicit output sequence");
            require(cyclization == "AMIDE",
                    "thioether_to_amide_perturbation requires amide cyclization");
            require(!config.thioether_res,
                    "cyclization.thioether_res is not valid for thioether_to_amide_perturbation");
        }
    }
    const TargetBindingConfig& target = config.target_binding;
    if (!config.target_binding_configured) return;
    if (perturbation_mode) {
        require(target.target_pdb.empty(),
                "target_binding.target_pdb is not valid in perturbation modes; "
                "chain A of perturbation.native_pdb is always used as the target");
    } else {
        require(!target.target_pdb.empty(),
                "target_binding.target_pdb is required for target-bound de_novo");
    }
    require(!target.target_residues.empty(), "target_binding.target_residues is required");
    require(config.sequence.size() >= 3, "target binding requires at least three peptide residues");
    require(config.mode == RunMode::DeNovo || !target.placement_configured,
            "target_binding.placement is only valid in de_novo mode");
    for (const auto& selector : target.target_residues) {
        require(selector.chain.size() <= 1, "target residue chain must contain at most one character");
        if (perturbation_mode) {
            require(selector.chain == "A",
                    "perturbation target residues must select chain A of perturbation.native_pdb");
        }
        require(selector.insertion_code.size() <= 1,
                "target residue insertion_code must contain at most one character");
    }
    require(target.grid.spacing > 0.0, "target_binding.grid.spacing must be positive");
    require(target.grid.padding >= 0.0, "target_binding.grid.padding must be nonnegative");
    require(target.grid.sidechain_scale >= 0.0, "target_binding.grid.sidechain_scale must be nonnegative");
    require(target.grid.boundary_margin > 0.0, "target_binding.grid.boundary_margin must be positive");
    require(target.grid.boundary_edge_penalty >= 0.0,
            "target_binding.grid.boundary_edge_penalty must be nonnegative");
    if (target.grid.bounds) {
        const Vec3& lo = (*target.grid.bounds)[0];
        const Vec3& hi = (*target.grid.bounds)[1];
        require(lo.x < hi.x && lo.y < hi.y && lo.z < hi.z,
                "target_binding.grid.bounds min must be smaller than max on every axis");
    }
    require(target.reward.sigma > 0.0, "target_binding.reward.sigma must be positive");
    require(target.reward.radius >= 0.0, "target_binding.reward.radius must be nonnegative");
    require(target.reward.saturation_scale > 0.0,
            "target_binding.reward.saturation_scale must be positive");
    require(target.reward.gate_width > 0.0, "target_binding.reward.gate_width must be positive");
    require(target.required_contact_fraction >= 0.0 && target.required_contact_fraction < 1.0,
            "target_binding.criteria.required_contact_fraction must be >= 0 and < 1");
    require(target.contact_strength_threshold >= 0.0 && target.contact_strength_threshold < 1.0,
            "target_binding.criteria.contact_strength_threshold must be >= 0 and < 1");
    if (!target.placement_configured) return;
    require(target.placement.steps >= 1, "target_binding.placement.steps must be positive");
    require(target.placement.temperature > 0.0, "target_binding.placement.temperature must be positive");
    require(target.placement.max_attempts >= 1,
            "target_binding.placement.max_attempts must be positive");
    require(target.placement.translation_k0 >= 0.0,
            "target_binding.placement.translation_k0 must be nonnegative");
    require(target.placement.rotation_k0 >= 0.0,
            "target_binding.placement.rotation_k0 must be nonnegative");
    require(target.placement.required_contact_fraction >= 0.0 &&
                target.placement.required_contact_fraction < 1.0,
            "target_binding.placement.criteria.required_contact_fraction must be >= 0 and < 1");
    require(target.placement.contact_strength_threshold >= 0.0 &&
                target.placement.contact_strength_threshold < 1.0,
            "target_binding.placement.criteria.contact_strength_threshold must be >= 0 and < 1");
    const auto& probabilities = target.placement.move_probabilities;
    require(probabilities.torsion >= 0.0 && probabilities.translation >= 0.0 && probabilities.rotation >= 0.0,
            "target_binding.placement.move_probabilities must be nonnegative");
    require(std::abs(probabilities.torsion + probabilities.translation + probabilities.rotation - 1.0) <= 1e-12,
            "target_binding.placement.move_probabilities must sum to 1");
}

// JSON paths are relative to the configuration file, while explicitly overridden CLI paths are relative to the
// invoking directory. Converting both to normalized absolute paths removes rank-dependent working-directory issues.
void resolve_config_paths(Config& config,
                          const fs::path& config_path,
                          const CliOptions& options)
{
    const fs::path config_directory = fs::absolute(config_path).parent_path();
    const fs::path invocation_directory = fs::current_path();
    auto resolve = [](const std::string& value, const fs::path& base) {
        if (value.empty()) return value;
        const fs::path path(value);
        return (path.is_absolute() ? path : base / path).lexically_normal().string();
    };

    config.outdir = resolve(config.outdir, options.outdir ? invocation_directory : config_directory);
    config.asset_dir = resolve(config.asset_dir, options.asset_dir ? invocation_directory : config_directory);
    if (config.perturbation_configured) {
        config.perturbation.native_pdb = resolve(config.perturbation.native_pdb, config_directory);
    }
    if (config.target_binding_configured) {
        if (!config.target_binding.target_pdb.empty()) {
            config.target_binding.target_pdb =
                resolve(config.target_binding.target_pdb, config_directory);
        }
    }
}

// Serialize all effective settings after defaults, overrides, and path resolution for inspection and manifests.
std::string resolved_config_json(const Config& config)
{
    std::ostringstream out;
    out << std::setprecision(17);
    auto optional_number = [&](const auto& value) {
        if (value && std::isfinite(static_cast<double>(*value))) out << *value;
        else out << "null";
    };
    out << "{\n";
    out << "  \"mode\": " << std::quoted(run_mode_name(config.mode)) << ",\n";
    out << "  \"sequence\": [";
    for (std::size_t i = 0; i < config.sequence.size(); ++i) {
        if (i) out << ", ";
        out << std::quoted(config.sequence[i]);
    }
    out << "],\n";
    out << "  \"d_positions\": [";
    for (std::size_t i = 0; i < config.d_positions.size(); ++i) {
        if (i) out << ", ";
        out << config.d_positions[i];
    }
    out << "],\n";
    out << "  \"n_methyl_positions\": [";
    for (std::size_t i = 0; i < config.n_methyl_positions.size(); ++i) {
        if (i) out << ", ";
        out << config.n_methyl_positions[i];
    }
    out << "],\n";
    out << "  \"backbone_fallback\": {";
    for (std::size_t i = 0; i < config.backbone_fallback.size(); ++i) {
        if (i) out << ", ";
        out << std::quoted(config.backbone_fallback[i][0]) << ": "
            << std::quoted(config.backbone_fallback[i][1]);
    }
    out << "},\n";
    out << "  \"cyclization\": {\"type\": " << std::quoted(config.cyclization_type)
        << ", \"thioether_res\": ";
    if (config.thioether_res) out << *config.thioether_res;
    else out << "null";
    out << "},\n";
    out << "  \"disulfides\": [";
    for (std::size_t i = 0; i < config.disulfides.size(); ++i) {
        if (i) out << ", ";
        out << '[' << config.disulfides[i][0] << ", " << config.disulfides[i][1] << ']';
    }
    out << "],\n";
    out << "  \"num_trajectories\": " << config.num_trajectories << ",\n";
    out << "  \"steps\": " << config.steps << ",\n";
    out << "  \"outdir\": " << std::quoted(config.outdir) << ",\n";
    out << "  \"seed\": "; optional_number(config.seed); out << ",\n";
    out << "  \"write_pdb\": " << (config.write_pdb ? "true" : "false") << ",\n";
    out << "  \"write_trajectory\": " << (config.write_trajectory ? "true" : "false") << ",\n";
    out << "  \"verbose\": " << (config.verbose ? "true" : "false") << ",\n";
    out << "  \"asset_dir\": " << std::quoted(config.asset_dir) << ",\n";
    out << "  \"rama_cutoff\": " << config.rama_cutoff << ",\n";
    out << "  \"rama_cutoff_methyl\": " << config.rama_cutoff_methyl << ",\n";
    out << "  \"ramp0\": " << config.ramp0 << ",\n";
    out << "  \"weights\": {\"cyc\": " << config.weights.cyc
        << ", \"rep\": " << config.weights.rep << ", \"hbond\": ";
    optional_number(config.weights.hbond);
    out << ", \"rama\": " << config.weights.rama
        << ", \"omega\": " << config.weights.omega
        << ", \"thioether_dihedral\": " << config.weights.thioether_dihedral
        << ", \"disulfide\": " << config.weights.disulfide
        << ", \"target_reward\": " << config.weights.target_reward << "},\n";
    out << "  \"schedule\": {\"t0\": "; optional_number(config.schedule.t0);
    out << ", \"c\": " << config.schedule.c << ", \"b\": " << config.schedule.b
        << ", \"phi_psi_k0\": " << rad2deg(config.schedule.phi_psi_k0)
        << ", \"omega_k0\": " << rad2deg(config.schedule.omega_k0)
        << ", \"omega_nsub_k0\": " << rad2deg(config.schedule.omega_nsub_k0)
        << ", \"thioether_chi_k0\": ";
    if (config.schedule.thioether_chi_k0) out << rad2deg(*config.schedule.thioether_chi_k0);
    else out << "null";
    out << ", \"t0_coeff\": {\"cyc\": " << config.schedule.t0_coeff_cyc
        << ", \"rep\": " << config.schedule.t0_coeff_rep
        << ", \"hbond\": " << config.schedule.t0_coeff_hbond
        << ", \"rama\": " << config.schedule.t0_coeff_rama
        << ", \"target_reward\": " << config.schedule.t0_coeff_target_reward << "}},\n";
    out << "  \"criteria\": {\"cyc\": " << config.criteria.cyc
        << ", \"rep_factor\": " << config.criteria.rep_factor
        << ", \"rama_factor\": " << config.criteria.rama_factor
        << ", \"hbond_count\": "; optional_number(config.criteria.hbond_count);
    out << ", \"oversat\": " << config.criteria.oversat << ", \"disulfide\": ";
    optional_number(config.criteria.disulfide); out << "},\n";
    out << "  \"hbond\": {\"penalty\": " << config.hbond_penalty
        << ", \"reward\": " << config.hbond_reward << "},\n";
    out << "  \"thioether_closure\": {\"w_S\": " << config.thioether_closure_w_s
        << ", \"w_CP2\": " << config.thioether_closure_w_cp2
        << ", \"w_CO\": " << config.thioether_closure_w_co << '}';
    if (config.target_binding_configured) {
        const auto& target = config.target_binding;
        out << ",\n  \"target_binding\": {\n";
        if (!target.target_pdb.empty()) {
            out << "    \"target_pdb\": " << std::quoted(target.target_pdb) << ",\n";
        }
        out << "    \"target_residues\": [";
        for (std::size_t i = 0; i < target.target_residues.size(); ++i) {
            if (i) out << ", ";
            const auto& selector = target.target_residues[i];
            out << "{\"chain\": " << std::quoted(selector.chain)
                << ", \"residue\": " << selector.residue;
            if (!selector.insertion_code.empty()) {
                out << ", \"insertion_code\": " << std::quoted(selector.insertion_code);
            }
            out << '}';
        }
        out << "],\n";
        out << "    \"grid\": {\"spacing\": " << target.grid.spacing
            << ", \"padding\": " << target.grid.padding
            << ", \"sidechain_scale\": " << target.grid.sidechain_scale
            << ", \"boundary_margin\": " << target.grid.boundary_margin
            << ", \"boundary_edge_penalty\": " << target.grid.boundary_edge_penalty;
        if (target.grid.bounds) {
            const auto& bounds = *target.grid.bounds;
            out << ", \"bounds\": {\"min\": [" << bounds[0].x << ", " << bounds[0].y
                << ", " << bounds[0].z << "], \"max\": [" << bounds[1].x << ", "
                << bounds[1].y << ", " << bounds[1].z << "]}";
        }
        out << "},\n";
        out << "    \"reward\": {\"radius\": " << target.reward.radius
            << ", \"sigma\": " << target.reward.sigma
            << ", \"saturation_scale\": " << target.reward.saturation_scale
            << ", \"gate_center\": " << target.reward.gate_center
            << ", \"gate_width\": " << target.reward.gate_width << "},\n";
        out << "    \"criteria\": {\"required_contact_fraction\": "
            << target.required_contact_fraction << ", \"contact_strength_threshold\": "
            << target.contact_strength_threshold << '}';
        if (target.placement_configured) {
            const auto& placement = target.placement;
            out << ",\n    \"placement\": {\"steps\": " << placement.steps
                << ", \"temperature\": " << placement.temperature
                << ", \"max_attempts\": " << placement.max_attempts
                << ", \"translation_k0\": " << placement.translation_k0
                << ", \"rotation_k0\": " << rad2deg(placement.rotation_k0)
                << ", \"criteria\": {\"required_contact_fraction\": "
                << placement.required_contact_fraction
                << ", \"contact_strength_threshold\": "
                << placement.contact_strength_threshold
                << "}, \"move_probabilities\": {\"torsion\": "
                << placement.move_probabilities.torsion << ", \"translation\": "
                << placement.move_probabilities.translation << ", \"rotation\": "
                << placement.move_probabilities.rotation << "}}";
        }
        out << "\n  }";
    }
    if (config.perturbation_configured) {
        out << ",\n  \"perturbation\": {\"native_pdb\": "
            << std::quoted(config.perturbation.native_pdb)
            << ", \"initial_torsion_perturb\": "
            << config.perturbation.initial_torsion_perturb;
        if (config.perturbation.rmsd) {
            out << ", \"rmsd\": {\"weight\": " << config.perturbation.rmsd->weight
                << ", \"maximum\": " << config.perturbation.rmsd->maximum << '}';
        }
        out << '}';
    }
    out << "\n}\n";
    return out.str();
}

// Locate a complete versioned asset tree when the executable is launched from either the repository or build tree.
fs::path resolve_asset_dir(const std::string& requested)
{
    std::vector<fs::path> candidates{requested, fs::path("..") / requested};
    for (const fs::path& path : candidates) {
        if (fs::exists(path / "RamaMap") && fs::exists(path / "OmegaMap")) return fs::canonical(path);
    }
    return fs::path(requested);
}
} // namespace cc
