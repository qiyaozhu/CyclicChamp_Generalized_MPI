// Reads the first PDB model of a target complex and classifies atoms for grid construction. It preserves original
// records for output while selecting supported protein atoms, binding-site residues, and centered coordinates.
#include "target_grid.hpp"

#include "model.hpp"
#include "utility.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string_view>
#include <tuple>

namespace cc {
namespace {

// Fixed-column parsing, atom classification, and warning aggregation are isolated here so the public reader can
// focus on first-model selection, alternate conformers, target-site validation, and centering.
struct RawAtom {
    TargetAtom atom;
    char altloc = ' ';
    std::string record;
};

using ResidueKey = std::tuple<std::string, int, std::string>;

std::string field(const std::string& line, std::size_t offset, std::size_t count)
{
    if (offset >= line.size()) return {};
    return line.substr(offset, std::min(count, line.size() - offset));
}

int parse_integer_field(const std::string& text, const std::string& label)
{
    try {
        std::size_t used = 0;
        const int value = std::stoi(trim(text), &used);
        require(used == trim(text).size(), "Malformed integer in " + label);
        return value;
    } catch (const std::exception&) {
        throw Error("Malformed integer in " + label + ": '" + text + "'");
    }
}

double parse_number_field(const std::string& text, const std::string& label, double fallback, bool optional)
{
    const std::string cleaned = trim(text);
    if (cleaned.empty() && optional) return fallback;
    try {
        std::size_t used = 0;
        const double value = std::stod(cleaned, &used);
        require(used == cleaned.size(), "Malformed number in " + label);
        return value;
    } catch (const std::exception&) {
        throw Error("Malformed number in " + label + ": '" + text + "'");
    }
}

std::uint64_t fnv1a(std::string_view text)
{
    std::uint64_t hash = 1469598103934665603ULL;
    for (unsigned char byte : text) {
        hash ^= byte;
        hash *= 1099511628211ULL;
    }
    return hash;
}

bool selector_matches(const TargetResidueSelector& selector, const TargetAtom& atom)
{
    return selector.chain == atom.chain && selector.residue == atom.residue_number &&
           selector.insertion_code == atom.insertion_code;
}

std::string atom_description(const TargetAtom& atom)
{
    std::ostringstream out;
    out << "serial=" << atom.serial << " atom=" << atom.atom_name << " residue=" << atom.residue_name
        << " chain=" << (atom.chain.empty() ? "<blank>" : atom.chain)
        << " number=" << atom.residue_number
        << " insertion_code=" << (atom.insertion_code.empty() ? "<blank>" : atom.insertion_code)
        << " element=" << (atom.original_element.empty() ? "<blank>" : atom.original_element);
    return out.str();
}

bool is_supported_element(const std::string& element)
{
    return element == "H" || element == "C" || element == "N" || element == "O" || element == "S";
}

bool is_backbone_named(const std::string& name)
{
    static const std::set<std::string> names{"N", "CA", "C", "O", "OXT", "CB"};
    return names.contains(name);
}

std::string target_lj_kind(const std::string& element, const std::string& atom_name)
{
    if (element == "C") return atom_name == "C" ? "CObb" : "CAbb";
    if (element == "O") return atom_name == "OXT" ? "OOC" : "OCbb";
    if (element == "N") return "Nbb";
    if (element == "S") return "SH1";
    return "Hapo";
}

bool is_solvent(const std::string& residue)
{
    static const std::set<std::string> names{"HOH", "WAT", "H2O", "DOD", "SOL", "TIP", "TIP3", "TIP4"};
    return names.contains(residue);
}

bool is_ion(const std::string& residue)
{
    static const std::set<std::string> names{"NA", "K", "CL", "CA", "MG", "ZN", "FE", "MN", "CU", "CO",
                                             "NI", "CD", "HG", "CS", "LI", "RB", "SR", "BA"};
    return names.contains(residue);
}

bool is_canonical_residue(const std::string& residue)
{
    static const std::set<std::string> names{"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
                                             "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
                                             "TYR", "VAL"};
    return names.contains(residue);
}

void append_aggregated_warning(std::vector<std::string>& warnings,
                               const std::string& category,
                               const std::vector<std::string>& details)
{
    if (details.empty()) return;
    std::ostringstream out;
    out << category << " (" << details.size() << "): ";
    const std::size_t shown = std::min<std::size_t>(details.size(), 12);
    for (std::size_t i = 0; i < shown; ++i) {
        if (i) out << "; ";
        out << details[i];
    }
    if (shown < details.size()) out << "; ... " << (details.size() - shown) << " more";
    warnings.push_back(out.str());
}

} // namespace

// Read the selected target chain from the first model, choose one alternate conformation per residue, and retain
// supported protein, ligand, ion, and solvent atoms with explicit warnings rather than silently dropping context.
TargetPdbData read_target_pdb(const std::filesystem::path& pdb_path,
                              const TargetBindingConfig& config,
                              const std::filesystem::path& asset_dir,
                              std::string_view source_chain)
{
    std::ifstream input(pdb_path, std::ios::binary);
    if (!input) throw Error("Could not open target PDB: " + pdb_path.string());
    std::ostringstream bytes;
    bytes << input.rdbuf();
    const std::string contents = bytes.str();

    std::vector<std::string> lines;
    std::istringstream line_input(contents);
    std::string line;
    while (std::getline(line_input, line)) lines.push_back(line);

    bool has_models = false;
    int model_count = 0;
    for (const std::string& current : lines) {
        if (trim(field(current, 0, 6)) == "MODEL") {
            has_models = true;
            ++model_count;
        }
    }

    const AtomProperties properties = load_atom_properties(asset_dir);
    std::vector<RawAtom> raw;
    bool in_first_model = !has_models;
    bool first_model_seen = false;
    std::vector<std::string> modres_records;
    for (const std::string& current : lines) {
        const std::string record = upper(trim(field(current, 0, 6)));
        if (record == "MODEL") {
            if (!first_model_seen) {
                first_model_seen = true;
                in_first_model = true;
            } else {
                in_first_model = false;
            }
            continue;
        }
        if (record == "ENDMDL") {
            in_first_model = false;
            continue;
        }
        if (record == "MODRES") {
            modres_records.push_back(trim(current));
            continue;
        }
        if (record != "ATOM" && record != "HETATM") continue;
        if (!in_first_model) continue;

        RawAtom parsed;
        parsed.record = record;
        parsed.atom.record_name = record;
        parsed.atom.serial = parse_integer_field(field(current, 6, 5), "target PDB atom serial");
        parsed.atom.atom_name = upper(trim(field(current, 12, 4)));
        parsed.altloc = current.size() > 16 ? current[16] : ' ';
        if (parsed.altloc != ' ' && parsed.altloc != '\0') parsed.atom.altloc.assign(1, parsed.altloc);
        parsed.atom.residue_name = upper(trim(field(current, 17, 3)));
        parsed.atom.chain = trim(field(current, 21, 1));
        if (!source_chain.empty() && parsed.atom.chain != source_chain) continue;
        parsed.atom.residue_number = parse_integer_field(field(current, 22, 4), "target PDB residue number");
        parsed.atom.insertion_code = trim(field(current, 26, 1));
        parsed.atom.coordinate = {
            parse_number_field(field(current, 30, 8), "target PDB x coordinate", 0.0, false),
            parse_number_field(field(current, 38, 8), "target PDB y coordinate", 0.0, false),
            parse_number_field(field(current, 46, 8), "target PDB z coordinate", 0.0, false)};
        parsed.atom.occupancy = parse_number_field(field(current, 54, 6), "target PDB occupancy", 1.0, true);
        parsed.atom.b_factor = parse_number_field(field(current, 60, 6), "target PDB B-factor", 0.0, true);
        parsed.atom.original_element = upper(trim(field(current, 76, 2)));
        raw.push_back(std::move(parsed));
    }
    require(!raw.empty(),
            source_chain.empty()
                ? "Target PDB contains no ATOM/HETATM records in its first model"
                : "Perturbation input contains no target atoms in chain " +
                      std::string(source_chain));

    // Choose the alternate location with highest summed occupancy, preferring A on an exact tie.
    std::map<std::pair<ResidueKey, char>, double> alt_occupancy;
    for (const RawAtom& atom : raw) {
        if (atom.altloc == ' ' || atom.altloc == '\0') continue;
        const ResidueKey key{atom.atom.chain, atom.atom.residue_number, atom.atom.insertion_code};
        alt_occupancy[{key, atom.altloc}] += atom.atom.occupancy;
    }
    std::map<ResidueKey, char> selected_alt;
    for (const auto& [key_alt, occupancy] : alt_occupancy) {
        const ResidueKey& key = key_alt.first;
        const char alt = key_alt.second;
        auto it = selected_alt.find(key);
        if (it == selected_alt.end()) {
            selected_alt[key] = alt;
            continue;
        }
        const double prior = alt_occupancy.at({key, it->second});
        const bool better = occupancy > prior + 1e-12;
        const bool tie_prefers_a = std::abs(occupancy - prior) <= 1e-12 && alt == 'A' && it->second != 'A';
        if (better || tie_prefers_a) it->second = alt;
    }

    std::set<std::tuple<ResidueKey, std::string>> blank_atom_names;
    for (const RawAtom& atom : raw) {
        if (atom.altloc == ' ' || atom.altloc == '\0') {
            blank_atom_names.insert({ResidueKey{atom.atom.chain, atom.atom.residue_number, atom.atom.insertion_code},
                                     atom.atom.atom_name});
        }
    }

    // Assign target Lennard-Jones types and scale backbone versus side-chain-like atoms for grid construction.
    TargetPdbData result;
    const std::string source_identity =
        contents + "\nCYCLICCHAMP_TARGET_CHAIN=" + std::string(source_chain);
    result.source_hash = fnv1a(source_identity);
    std::vector<std::string> unsupported_elements;
    std::vector<std::string> solvent_records;
    std::vector<std::string> ion_records;
    std::vector<std::string> ligand_records;
    std::vector<std::string> noncanonical_records;
    std::set<std::tuple<ResidueKey, std::string>> retained;
    for (RawAtom& raw_atom : raw) {
        const ResidueKey residue_key{raw_atom.atom.chain, raw_atom.atom.residue_number, raw_atom.atom.insertion_code};
        const bool blank = raw_atom.altloc == ' ' || raw_atom.altloc == '\0';
        if (!blank) {
            auto choice = selected_alt.find(residue_key);
            if (choice == selected_alt.end() || raw_atom.altloc != choice->second) continue;
            if (blank_atom_names.contains({residue_key, raw_atom.atom.atom_name})) continue;
        }
        if (!retained.insert({residue_key, raw_atom.atom.atom_name}).second) continue;

        TargetAtom& atom = raw_atom.atom;
        const std::string original_element = atom.original_element;
        const bool supported = is_supported_element(original_element);
        const std::string effective_element = supported ? original_element : "H";
        atom.lj_kind = target_lj_kind(effective_element, atom.atom_name);
        auto property = properties.find(atom.lj_kind);
        require(property != properties.end(), "Missing target LJ atom type " + atom.lj_kind);
        atom.radius = property->second[0];
        atom.well_depth = property->second[1];
        atom.scale = (supported && effective_element != "H" && is_backbone_named(atom.atom_name))
                         ? 1.0
                         : config.grid.sidechain_scale;
        if (!supported) unsupported_elements.push_back(atom_description(atom));
        if (is_solvent(atom.residue_name)) solvent_records.push_back(atom_description(atom));
        else if (is_ion(atom.residue_name)) ion_records.push_back(atom_description(atom));
        else if (raw_atom.record == "HETATM") ligand_records.push_back(atom_description(atom));
        if (!is_canonical_residue(atom.residue_name)) noncanonical_records.push_back(atom_description(atom));
        result.atoms.push_back(atom);
    }

    // Validate each selected binding-site CA and center all retained coordinates on their centroid.
    Vec3 ca_sum;
    for (const TargetResidueSelector& selector : config.target_residues) {
        const TargetAtom* found = nullptr;
        for (const TargetAtom& atom : result.atoms) {
            if (atom.atom_name != "CA" || !selector_matches(selector, atom)) continue;
            if (found) {
                throw Error("Multiple CA atoms match target residue chain=" + selector.chain +
                            " residue=" + std::to_string(selector.residue) +
                            " insertion_code=" + selector.insertion_code);
            }
            found = &atom;
        }
        if (!found) {
            throw Error("Target residue has no selected CA: chain=" + selector.chain +
                        " residue=" + std::to_string(selector.residue) +
                        " insertion_code=" + (selector.insertion_code.empty() ? "<blank>" : selector.insertion_code));
        }
        result.target_ca.push_back(found->coordinate);
        ca_sum = ca_sum + found->coordinate;
    }
    require(!result.target_ca.empty(), "At least one target residue CA is required");
    result.center_translation = ca_sum / static_cast<double>(result.target_ca.size());
    for (TargetAtom& atom : result.atoms) atom.coordinate = atom.coordinate - result.center_translation;
    for (Vec3& ca : result.target_ca) ca = ca - result.center_translation;

    // Aggregate retained-but-unusual PDB content into readable setup warnings.
    if (model_count > 1) {
        result.warnings.push_back("additional PDB models ignored (models=" + std::to_string(model_count) + ")");
    }
    append_aggregated_warning(result.warnings, "MODRES records retained without residue filtering", modres_records);
    append_aggregated_warning(result.warnings, "solvent atoms retained", solvent_records);
    append_aggregated_warning(result.warnings, "ion atoms retained", ion_records);
    append_aggregated_warning(result.warnings, "likely ligand atoms retained", ligand_records);
    append_aggregated_warning(result.warnings, "noncanonical residue atoms retained", noncanonical_records);
    append_aggregated_warning(result.warnings, "unsupported/blank elements mapped to scale-adjusted Hapo", unsupported_elements);
    return result;
}

} // namespace cc
