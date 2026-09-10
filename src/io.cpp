// Reads native peptide references and writes the structures and diagnostics produced by sampling. Centralizing
// PDB, trajectory, CSV, and manifest formatting keeps all workflow modes consistent and reproducible.
#include "io.hpp"

#include "config.hpp"
#include "utility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

namespace cc {
namespace fs = std::filesystem;

namespace {
// Small PDB helpers normalize source atom and residue identities and choose collision-free peptide numbering when a
// target is written ahead of chain B.
std::string strip_pdb_atom_name(const std::string& raw)
{
    return trim(raw);
}

struct NativeResidue {
    bool has_N = false, has_CA = false, has_C = false, has_O = false;
    Vec3 N, CA, C, O;
    std::map<std::string, Vec3> atoms;
    std::string name;
    std::string chain;
    int number = 0;
    std::string insertion_code;
};

std::string comparable_residue_name(std::string name)
{
    name = upper(trim(name));
    if (name == "CYX") return "CYS";
    return name;
}

constexpr const char* kPeptideChain = "B";

int peptide_residue_offset(const TargetGridData* target)
{
    if (!target || target->target_atoms.empty()) return 0;
    return std::max_element(target->target_atoms.begin(), target->target_atoms.end(),
                            [](const TargetAtom& a, const TargetAtom& b) {
                                return a.residue_number < b.residue_number;
                            })->residue_number;
}

} // namespace

// Read peptide chain B from the single perturbation complex. Direct-native mode copies matching atoms for torsion
// extraction; topology-conversion modes construct only the temporary mapped trace required to extract builder state.
NativeReference build_native_reference(const Config& config, const Model& model, const Runtime& core)
{
    NativeReference native;
    if (config.perturbation.native_pdb.empty()) return native;
    native.enabled = true;
    native.path = config.perturbation.native_pdb;
    native.model_coordinates.assign(static_cast<std::size_t>(model.n_atoms), {});
    native.has_model_coordinate.assign(static_cast<std::size_t>(model.n_atoms), 0);
    const bool amide_to_thioether = is_amide_to_thioether_mode(config.mode);
    const bool thioether_to_amide = is_thioether_to_amide_mode(config.mode);
    const bool topology_conversion = amide_to_thioether || thioether_to_amide;
    const int rmsd_residue_count = amide_to_thioether
        ? model.n_res - 1
        : (thioether_to_amide ? model.n_res - 2 : model.n_res);
    for (int r = 0; r < rmsd_residue_count; ++r) {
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
        if (line.rfind("ENDMDL", 0) == 0) break;
        if (line.rfind("ATOM", 0) != 0 && line.rfind("HETATM", 0) != 0) continue;
        if (line.size() < 54) continue;
        const std::string chain = trim(line.substr(21, 1));
        if (chain != "B") continue;
        const std::string key = line.substr(21, 6);
        if (!current_key.empty() && key != current_key) flush_current();
        current_key = key;
        current.name = trim(line.substr(17, 3));
        current.chain = chain;
        current.number = std::stoi(line.substr(22, 4));
        current.insertion_code = trim(line.substr(26, 1));
        const std::string atom = strip_pdb_atom_name(line.substr(12, 4));
        Vec3 xyz{std::stod(line.substr(30, 8)), std::stod(line.substr(38, 8)), std::stod(line.substr(46, 8))};
        current.atoms[atom] = xyz;
        if (atom == "N") { current.N = xyz; current.has_N = true; }
        else if (atom == "CA") { current.CA = xyz; current.has_CA = true; }
        else if (atom == "C") { current.C = xyz; current.has_C = true; }
        else if (atom == "O") { current.O = xyz; current.has_O = true; }
    }
    flush_current();
    const int expected_residues = model.n_res + (amide_to_thioether ? 1 : 0) -
                                  (thioether_to_amide ? 1 : 0);
    require(static_cast<int>(residues.size()) == expected_residues,
            "Perturbation input peptide chain B contains " +
                std::to_string(residues.size()) + " residues; expected " +
                std::to_string(expected_residues));
    if (amide_to_thioether) {
        require(model.is_thioether && core.is_thioether,
                "amide_to_thioether_perturbation requires a thioether model");
        require(model.thioether_res == model.n_res - 1 && core.thioether_res == core.n_res - 1,
                "amide_to_thioether_perturbation requires the C-terminal model residue to be the thioether CYS");
        for (int r = 0; r < expected_residues; ++r) {
            const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
            require(residue.number == r + 1 && residue.insertion_code.empty(),
                    "Amide source peptide residues must be numbered consecutively 1-" +
                        std::to_string(expected_residues) + " without insertion codes");
            require(residue.has_N && residue.has_CA && residue.has_C && residue.has_O,
                    "Amide source peptide residue " + residue.chain +
                        std::to_string(residue.number) + " is missing N/CA/C/O");
        }
    }
    if (thioether_to_amide) {
        require(model.has_cyclization && !model.is_thioether &&
                    core.has_cyclization && !core.is_thioether,
                "thioether_to_amide_perturbation requires an amide model");
        const NativeResidue& first = residues.front();
        const NativeResidue& terminal = residues.back();
        require(comparable_residue_name(terminal.name) == "CYS",
                "Thioether source peptide must end in CYS/CYX");
        require(terminal.has_N && terminal.has_CA && terminal.atoms.contains("CB") &&
                    terminal.atoms.contains("SG"),
                "Thioether source terminal CYS/CYX is missing N/CA/CB/SG");
        require(first.atoms.contains("CP2") && first.atoms.contains("CO") &&
                    first.atoms.contains("OP1"),
                "Thioether source first peptide residue is missing linker CP2/CO/OP1");
        for (int r = 0; r < rmsd_residue_count; ++r) {
            const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
            require(residue.has_N && residue.has_CA && residue.has_C && residue.has_O,
                    "Thioether source shared residue " + residue.chain +
                        std::to_string(residue.number) + " is missing N/CA/C/O");
        }
    }
    if (!topology_conversion) {
        for (int r = 0; r < model.n_res; ++r) {
            const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
            const std::string expected = comparable_residue_name(model.output_sequence[static_cast<std::size_t>(r)]);
            const std::string observed = comparable_residue_name(residue.name);
            // Native perturbation can intentionally redesign an internal
            // residue to alanine while retaining the source backbone trace.
            // Keep all other identity checks strict, including the terminal
            // thioether residues and any non-alanine redesign request.
            const bool alanine_redesign = is_perturbation_mode(config.mode) && expected == "ALA";
            require(observed == expected || alanine_redesign,
                    "Native PDB residue " + residue.chain + std::to_string(residue.number) +
                        residue.insertion_code + " is " + observed + "; expected " + expected +
                        " at peptide position " + std::to_string(r + 1));
            require(residue.has_N && residue.has_CA && residue.has_C && residue.has_O,
                    "Native PDB does not contain enough complete backbone residues");
        }
    }
    for (int r = 0; r < rmsd_residue_count; ++r) {
        const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
        native.coordinates.push_back(residue.N);
        native.coordinates.push_back(residue.CA);
        native.coordinates.push_back(residue.C);
        native.coordinates.push_back(residue.O);
    }
    if (!topology_conversion) {
        for (int a = 0; a < model.n_atoms; ++a) {
            const int r0 = model.res_num[static_cast<std::size_t>(a)] - 1;
            if (r0 < 0 || r0 >= static_cast<int>(residues.size())) continue;
            const auto& atoms = residues[static_cast<std::size_t>(r0)].atoms;
            const auto it = atoms.find(model.atom_name[static_cast<std::size_t>(a)]);
            if (it == atoms.end()) continue;
            native.model_coordinates[static_cast<std::size_t>(a)] = it->second;
            native.has_model_coordinate[static_cast<std::size_t>(a)] = 1;
        }
    }
    auto set_native_coordinate = [&](int atom, const Vec3& coordinate) {
        require(atom >= 0 && static_cast<std::size_t>(atom) < native.model_coordinates.size(),
                "Mapped topology-conversion atom is outside the model");
        native.model_coordinates[static_cast<std::size_t>(atom)] = coordinate;
        native.has_model_coordinate[static_cast<std::size_t>(atom)] = 1;
    };
    if (amide_to_thioether) {

        // Source residues 1..11 remain an ordinary peptide backbone. They are
        // used for torsion extraction and are the complete 44-atom RMSD set.
        for (int r = 0; r < model.n_res - 1; ++r) {
            const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].N, residue.N);
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].CA, residue.CA);
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].C, residue.C);
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].O, residue.O);
        }

        // The final two amide residues define only a temporary mapped trace
        // for extracting the complete thioether torsion state:
        // N12->N, CA12->CA, C12->CB, N13->SG, CA13->CP2, C13->CO,
        // and O13->OP1. Candidate coordinates are never copied from this map.
        const int cys = model.n_res - 1;
        const NativeResidue& source12 = residues[static_cast<std::size_t>(cys)];
        const NativeResidue& source13 = residues[static_cast<std::size_t>(model.n_res)];
        set_native_coordinate(model.idx[static_cast<std::size_t>(cys)].N, source12.N);
        set_native_coordinate(model.idx[static_cast<std::size_t>(cys)].CA, source12.CA);
        set_native_coordinate(model.idx[static_cast<std::size_t>(cys)].CB, source12.C);

        // Complete a temporary ideal CYS backbone C around the mapped CB. This
        // translates C11-N-CA-C12(source) into the existing builder's phi
        // convention while preserving the model's ideal CYS stereochemistry.
        const Vec3 mapped_cys_C = kinematic_chain(
            source12.C, source12.N, source12.CA,
            core.geom.CaC[static_cast<std::size_t>(cys)],
            core.geom.NCaC[static_cast<std::size_t>(cys)],
            -core.geom.CNCaCb[static_cast<std::size_t>(cys)] *
                core.chirality[static_cast<std::size_t>(cys)]);
        set_native_coordinate(model.idx[static_cast<std::size_t>(cys)].C, mapped_cys_C);
        set_native_coordinate(model.idx[static_cast<std::size_t>(cys)].SG, source13.N);
        set_native_coordinate(model.linker_cp2, source13.CA);
        set_native_coordinate(model.linker_co, source13.C);
        set_native_coordinate(model.linker_op1, source13.O);
    }
    if (thioether_to_amide) {
        // Shared residues retain their ordinary peptide-backbone mapping. This
        // region is also the complete RMSD set for the topology conversion.
        for (int r = 0; r < model.n_res - 2; ++r) {
            const NativeResidue& residue = residues[static_cast<std::size_t>(r)];
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].N, residue.N);
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].CA, residue.CA);
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].C, residue.C);
            set_native_coordinate(model.idx[static_cast<std::size_t>(r)].O, residue.O);
        }

        // Invert the amide-to-thioether map. The terminal thioether CYS
        // becomes the penultimate amide backbone, while the sulfur/linker
        // trace becomes the final amide residue. These coordinates exist only
        // long enough to extract a complete amide torsion state.
        const NativeResidue& first = residues.front();
        const NativeResidue& terminal = residues.back();
        const int penultimate = model.n_res - 2;
        const int last = model.n_res - 1;
        set_native_coordinate(model.idx[static_cast<std::size_t>(penultimate)].N, terminal.N);
        set_native_coordinate(model.idx[static_cast<std::size_t>(penultimate)].CA, terminal.CA);
        set_native_coordinate(model.idx[static_cast<std::size_t>(penultimate)].C,
                              terminal.atoms.at("CB"));
        set_native_coordinate(model.idx[static_cast<std::size_t>(last)].N,
                              terminal.atoms.at("SG"));
        set_native_coordinate(model.idx[static_cast<std::size_t>(last)].CA,
                              first.atoms.at("CP2"));
        set_native_coordinate(model.idx[static_cast<std::size_t>(last)].C,
                              first.atoms.at("CO"));
        set_native_coordinate(model.idx[static_cast<std::size_t>(last)].O,
                              first.atoms.at("OP1"));
    }
    return native;
}

// Final structure writers emit either an isolated peptide or the preserved target plus chain-B peptide. Peptide
// coordinates are transformed back from the centered target-grid frame before complex output.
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
                      "ATOM", a + 1, atom_name, " ", model.res_name[static_cast<std::size_t>(a)].c_str(), kPeptideChain,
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

void write_complex_pdb(const std::vector<Vec3>& peptide_coordinates,
                       const Model& model,
                       const TargetGridData& target,
                       const fs::path& filename)
{
    require(static_cast<int>(peptide_coordinates.size()) == model.n_atoms,
            "coordinate count does not match peptide model");
    std::ofstream out(filename);
    if (!out) throw Error("Could not open complex PDB for writing: " + filename.string());

    auto write_atom = [&](const std::string& record,
                          int serial,
                          const std::string& atom_name,
                          const std::string& altloc,
                          const std::string& residue_name,
                          const std::string& chain,
                          int residue_number,
                          const std::string& insertion_code,
                          const Vec3& coordinate,
                          double occupancy,
                          double b_factor,
                          const std::string& element) {
        char line[128];
        std::snprintf(line, sizeof(line), "%-6.6s%5d %-4.4s%1.1s%3.3s %1.1s%4d%1.1s   "
                                         "%8.3f%8.3f%8.3f%6.2f%6.2f          %2.2s",
                      record.c_str(), serial, atom_name.c_str(), altloc.c_str(), residue_name.c_str(),
                      chain.c_str(), residue_number, insertion_code.c_str(), coordinate.x, coordinate.y,
                      coordinate.z, occupancy, b_factor, element.c_str());
        out << line << '\n';
    };

    int serial = 1;
    for (const TargetAtom& atom : target.target_atoms) {
        write_atom(atom.record_name, serial++, atom.atom_name, atom.altloc, atom.residue_name, atom.chain,
                   atom.residue_number, atom.insertion_code, target_to_original_frame(target, atom.coordinate),
                   atom.occupancy, atom.b_factor, atom.original_element);
    }
    out << "TER\n";

    const int residue_offset = peptide_residue_offset(&target);
    const int peptide_serial_offset = serial - 1;
    for (int atom = 0; atom < model.n_atoms; ++atom) {
        write_atom("ATOM", serial++, model.atom_name[static_cast<std::size_t>(atom)], "",
                   model.res_name[static_cast<std::size_t>(atom)], kPeptideChain,
                   residue_offset + model.res_num[static_cast<std::size_t>(atom)], "",
                   target_to_original_frame(target, peptide_coordinates[static_cast<std::size_t>(atom)]),
                   1.0, 0.0, model.element[static_cast<std::size_t>(atom)]);
    }
    if (model.has_cyclization && model.cyclization_conect[0] >= 0 && model.cyclization_conect[1] >= 0) {
        out << "CONECT" << std::setw(5) << peptide_serial_offset + model.cyclization_conect[0] + 1
            << std::setw(5) << peptide_serial_offset + model.cyclization_conect[1] + 1 << '\n';
    }
    out << "END\n";
}

// Accepted-trajectory output records stage and raw scores in PDB remarks, then writes either the placement fragment
// or full peptide for each accepted state.
AcceptedTrajectoryWriter::AcceptedTrajectoryWriter(const fs::path& filename,
                                                   const Model& model,
                                                   const TargetGridData* target)
    : out_(filename), model_(&model), target_(target)
{
    if (!out_) throw Error("Could not open trajectory PDB for writing: " + filename.string());
}

AcceptedTrajectoryWriter::~AcceptedTrajectoryWriter()
{
    finish();
}

void AcceptedTrajectoryWriter::write_frame(const std::vector<Vec3>& coordinates,
                                            const Scores& scores,
                                            const std::string& stage,
                                            int step,
                                            int attempt)
{
    write_selected_frame(coordinates, nullptr, scores, stage, step, attempt);
}

void AcceptedTrajectoryWriter::write_frame_subset(const std::vector<Vec3>& coordinates,
                                                   const std::vector<int>& atom_indices,
                                                   const Scores& scores,
                                                   const std::string& stage,
                                                   int step,
                                                   int attempt)
{
    write_selected_frame(coordinates, &atom_indices, scores, stage, step, attempt);
}

void AcceptedTrajectoryWriter::write_selected_frame(const std::vector<Vec3>& coordinates,
                                                     const std::vector<int>* atom_indices,
                                                     const Scores& scores,
                                                     const std::string& stage,
                                                     int step,
                                                     int attempt)
{
    require(static_cast<int>(coordinates.size()) == model_->n_atoms,
            "trajectory coordinate count does not match model");
    ++frame_count_;
    out_ << "MODEL     " << std::setw(4) << frame_count_ << '\n';
    out_ << "REMARK 900 STAGE " << stage;
    if (attempt > 0) out_ << " ATTEMPT " << attempt;
    out_ << " STEP " << step << " TOTAL " << std::setprecision(10) << scores.total << '\n';
    out_ << "REMARK 900 CYC " << scores.cyc << " REP " << scores.rep
         << " TARGET_REP " << scores.target_rep << " TARGET_REWARD " << scores.target_reward << '\n';
    out_ << "REMARK 900 HBOND " << scores.hbond << " HBOND_COUNT " << scores.hbond_count
         << " OVERSAT " << scores.oversat << " RAMA " << scores.rama << " OMEGA " << scores.omega << '\n';
    out_ << "REMARK 900 THIOETHER " << scores.thioether
         << " DISULFIDE_RAMP " << scores.disulfide_ramp
         << " DISULFIDE " << scores.disulfide << " RMSD " << scores.rmsd << '\n';

    auto write_atom = [&](const std::string& record,
                          int serial,
                          const std::string& atom_name,
                          const std::string& altloc,
                          const std::string& residue_name,
                          const std::string& chain,
                          int residue_number,
                          const std::string& insertion_code,
                          const Vec3& xyz,
                          double occupancy,
                          double b_factor,
                          const std::string& element) {
        char line[128];
        std::snprintf(line, sizeof(line), "%-6.6s%5d %-4.4s%1.1s%3.3s %1.1s%4d%1.1s   "
                                         "%8.3f%8.3f%8.3f%6.2f%6.2f          %2.2s",
                      record.c_str(), serial, atom_name.c_str(), altloc.c_str(), residue_name.c_str(),
                      chain.c_str(), residue_number, insertion_code.c_str(), xyz.x, xyz.y, xyz.z,
                      occupancy, b_factor, element.c_str());
        out_ << line << '\n';
    };

    int serial = 1;
    const int residue_offset = peptide_residue_offset(target_);
    if (target_) {
        for (const TargetAtom& atom : target_->target_atoms) {
            write_atom(atom.record_name, serial++, atom.atom_name, atom.altloc, atom.residue_name,
                       atom.chain, atom.residue_number, atom.insertion_code,
                       target_to_original_frame(*target_, atom.coordinate), atom.occupancy,
                       atom.b_factor, atom.original_element);
        }
        out_ << "TER\n";
    }

    std::vector<int> selected_serial(static_cast<std::size_t>(model_->n_atoms), -1);
    auto write_peptide_atom = [&](int atom) {
        require(atom >= 0 && atom < model_->n_atoms, "trajectory atom subset index is out of range");
        Vec3 xyz = coordinates[static_cast<std::size_t>(atom)];
        if (target_) xyz = target_to_original_frame(*target_, xyz);
        selected_serial[static_cast<std::size_t>(atom)] = serial;
        write_atom("ATOM", serial++, model_->atom_name[static_cast<std::size_t>(atom)], "",
                   model_->res_name[static_cast<std::size_t>(atom)], kPeptideChain,
                   residue_offset + model_->res_num[static_cast<std::size_t>(atom)], "", xyz, 1.0, 0.0,
                   model_->element[static_cast<std::size_t>(atom)]);
    };
    if (atom_indices) {
        for (int atom : *atom_indices) write_peptide_atom(atom);
    } else {
        for (int atom = 0; atom < model_->n_atoms; ++atom) write_peptide_atom(atom);
    }
    const int connect_a = model_->cyclization_conect[0];
    const int connect_b = model_->cyclization_conect[1];
    if (model_->has_cyclization && connect_a >= 0 && connect_b >= 0 &&
        selected_serial[static_cast<std::size_t>(connect_a)] >= 0 &&
        selected_serial[static_cast<std::size_t>(connect_b)] >= 0) {
        out_ << "CONECT" << std::setw(5) << selected_serial[static_cast<std::size_t>(connect_a)]
             << std::setw(5) << selected_serial[static_cast<std::size_t>(connect_b)] << '\n';
    }
    out_ << "ENDMDL\n";
}

void AcceptedTrajectoryWriter::finish()
{
    if (finished_) return;
    if (out_) out_ << "END\n";
    finished_ = true;
}

// CSV fields are canonical across modes; unavailable floating-point diagnostics remain nan and inapplicable integer
// stage fields remain empty.
std::string result_csv_header()
{
    return "trajectory_id,best_stage,initialization_accepted_steps,initialization_best_step,"
           "sa_accepted_steps,sa_best_step,failed_criteria,total,cyc,internal_rep,hbond_count,"
           "hbond,oversat,rama,omega,thioether,target_rep,target_reward,"
           "rmsd,placement_contact_fraction,target_contact_fraction,sa_seconds,pdb_seconds,mode\n";
}

std::string result_to_csv_row(const TrajectoryResult& r)
{
    std::ostringstream out;
    out << r.trajectory_id << ',' << csv_escape(r.best_stage) << ',';
    if (r.placement_accept_count >= 0) out << r.placement_accept_count;
    out << ',';
    if (r.placement_best_step >= 0) out << r.placement_best_step;
    out << ',' << r.accept_count << ',';
    if (r.best_step >= 0) out << r.best_step;
    out << ',' << csv_escape(r.failed_criteria) << ',' << std::setprecision(17)
        << r.scores.total << ',' << r.scores.cyc << ',' << r.scores.rep << ',' << r.scores.hbond_count << ','
        << r.scores.hbond << ',' << r.scores.oversat << ',' << r.scores.rama << ',' << r.scores.omega << ','
        << r.scores.thioether << ',' << r.scores.target_rep << ',' << r.scores.target_reward << ','
        << r.scores.rmsd << ',' << r.placement_contact_fraction << ',' << r.target_contact_fraction << ','
        << r.sa_seconds << ',' << r.pdb_seconds << ',' << run_mode_name(r.mode) << '\n';
    return out.str();
}

// The manifest combines user-resolved settings with effective runtime weights and criteria so automatic choices are
// visible alongside the exact sequence and reproducibility seed.
void write_manifest(const Config& config,
                    const Model& model,
                    const Runtime& runtime,
                    int mpi_size,
                    std::uint64_t global_seed,
                    const fs::path& filename)
{
    std::ofstream out(filename);
    if (!out) throw Error("Could not open manifest: " + filename.string());
    out << std::setprecision(17);
    auto write_sequence = [&](const std::vector<std::string>& sequence) {
        out << '[';
        for (std::size_t i = 0; i < sequence.size(); ++i) {
            if (i) out << ", ";
            out << std::quoted(sequence[i]);
        }
        out << ']';
    };
    auto write_number = [&](double value) {
        if (std::isfinite(value)) out << value;
        else out << "null";
    };
    out << "{\n";
    out << "  \"schema\": \"cyclicchamp_run_manifest\",\n";
    out << "  \"mode\": " << std::quoted(run_mode_name(config.mode)) << ",\n";
    out << "  \"target_binding\": "
        << (config.target_binding_configured ? "true" : "false") << ",\n";
    out << "  \"num_trajectories\": " << config.num_trajectories << ",\n";
    out << "  \"steps\": " << config.steps << ",\n";
    out << "  \"mpi_size\": " << mpi_size << ",\n";
    out << "  \"seed\": " << global_seed << ",\n";
    out << "  \"n_res\": " << model.n_res << ",\n";
    out << "  \"n_atoms\": " << model.n_atoms << ",\n";
    out << "  \"sequence\": "; write_sequence(model.output_sequence); out << ",\n";
    out << "  \"internal_template_sequence\": "; write_sequence(model.sequence); out << ",\n";
    out << "  \"effective_runtime\": {\n";
    out << "    \"weights\": {\"cyc\": " << runtime.weights.cyc
        << ", \"rep\": " << runtime.weights.rep
        << ", \"hbond\": " << runtime.weights.hbond
        << ", \"rama\": " << runtime.weights.rama
        << ", \"omega\": " << runtime.weights.omega
        << ", \"thioether\": " << runtime.weights.thioether
        << ", \"disulfide\": " << runtime.weights.disulfide << "},\n";
    out << "    \"criteria\": {\"cyc\": "; write_number(runtime.criteria.cyc);
    out << ", \"rep\": "; write_number(runtime.criteria.rep);
    out << ", \"rama\": "; write_number(runtime.criteria.rama);
    out << ", \"hbond_count\": " << runtime.criteria.hbond_count
        << ", \"oversat\": "; write_number(runtime.criteria.oversat);
    out << ", \"disulfide\": "; write_number(runtime.criteria.disulfide); out << "},\n";
    out << "    \"t0\": " << runtime.schedule.t0 << "\n";
    out << "  },\n";
    out << "  \"resolved_config\": " << resolved_config_json(config);
    out << "}\n";
}
} // namespace cc
