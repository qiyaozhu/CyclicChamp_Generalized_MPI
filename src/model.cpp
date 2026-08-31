// Builds a chemically annotated peptide topology from the resolved sequence and cyclization settings. It maps
// public residue names onto supported backbone templates, creates atoms and bonds, and assigns steric types.
#include "model.hpp"

#include "utility.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

namespace cc {
namespace fs = std::filesystem;

namespace {
// Residue-name helpers separate three identities: the user's requested output name, a supported backbone template,
// and the statistical-potential templates used for Rama and omega scoring.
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
    std::vector<std::string> output_sequence;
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

// Sequence normalization applies D stereochemistry, N-methylation, and explicit noncanonical fallbacks once. The
// resulting parallel arrays prevent later model code from reinterpreting residue naming rules inconsistently.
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
    resolved.output_sequence.resize(n);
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
        resolved.output_sequence[static_cast<std::size_t>(r)] = output_residue_name(base_name, backbone_name, is_d);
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
    res.alias = resolved.output_sequence[r];
    res.is_d = resolved.is_d[r] != 0;
    res.is_nsub = resolved.is_nsub[r] != 0;
    res.is_pro = resolved.is_pro[r] != 0;
    res.is_prepro_trigger = resolved.is_prepro_trigger[r] != 0;
    res.rama_template = resolved.rama_template[r];
    res.rama_mirror = resolved.rama_mirror[r] != 0;
    res.omega_table = resolved.omega_table[r];
    res.omega_mirror = resolved.omega_mirror[r] != 0;
}

// Translate each resolved backbone family into its represented atoms and local attachment behavior.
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

// Model-assembly helpers assign stable atom indices, load steric types, and derive topological bond distances used
// to exclude bonded neighbors from nonbonded repulsion.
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

AtomProperties load_atom_properties_impl(const fs::path& asset_dir)
{
    const fs::path path = asset_dir / "Residue_types" / "atom_properties.txt";
    std::ifstream in(path);
    if (!in) throw Error("Missing atom properties file: " + path.string());
    AtomProperties props;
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
} // namespace

// Public construction first creates the topology, then attaches per-atom steric parameters and graph distances.
AtomProperties load_atom_properties(const fs::path& asset_dir)
{
    return load_atom_properties_impl(asset_dir);
}

Model build_model(const Config& config, const fs::path& asset_dir)
{
    Model model;
    const ResolvedResidues resolved = resolve_residue_inputs(config);
    model.sequence = resolved.internal_sequence;
    model.output_sequence = resolved.output_sequence;
    model.n_res = static_cast<int>(model.sequence.size());
    require(model.n_res >= (config.target_binding_configured ? 3 : 4),
            config.target_binding_configured ? "Target binding requires at least three residues"
                                             : "At least four residues are required");
    const std::string cyclization = upper(config.cyclization_type);
    model.has_cyclization = cyclization != "NONE";
    model.is_thioether = cyclization == "THIOETHER";
    model.disulfides_1based = config.disulfides;

    // Thioether linker atoms precede residue atoms but are written as part of the N-terminal residue.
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
    // Instantiate only the atoms represented by each backbone family; most side chains stop at CB.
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

    // Disulfide scoring is centroid-based, but configured pairs must still refer to cysteine templates.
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
    else if (model.has_cyclization) model.cyclization_conect = {model.idx.back().C, model.idx.front().N};

    // Expand atom records into flat output and Lennard-Jones arrays used by runtime packing.
    const auto props = load_atom_properties(asset_dir);
    for (int a = 0; a < model.n_atoms; ++a) {
        const Atom& atom = model.atoms[static_cast<std::size_t>(a)];
        model.atom_name.push_back(atom.name);
        model.res_name.push_back(model.output_sequence[static_cast<std::size_t>(atom.res_num - 1)]);
        model.res_num.push_back(atom.res_num);
        model.element.push_back(atom.element);
        auto it = props.find(atom.lj_kind);
        require(it != props.end(), "Missing LJ parameters for atom type " + atom.lj_kind);
        model.lj_radius.push_back(it->second[0]);
        model.lj_well.push_back(it->second[1]);
    }

    // Build covalent adjacency for bonded-neighbor exclusions, including the selected macrocycle closure topology.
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
        for (int r = 0; r < model.n_res - 1; ++r) add_bond(adj, model.idx[r].C, model.idx[r + 1].N);
        if (model.has_cyclization) add_bond(adj, model.idx.back().C, model.idx.front().N);
    }
    model.distances = all_pairs_distances(adj);
    return model;
}
} // namespace cc
