// Defines the residue, atom, and molecular-topology records produced during model construction. These
// descriptive types preserve user identities while also recording the internal templates used for scoring.
#pragma once

#include <array>
#include <string>
#include <vector>

namespace cc {

// Per-atom output identity and internal force-field classification.
struct Atom {
    std::string name;
    std::string res_name;
    int res_num = 0;
    std::string element;
    std::string lj_kind;
    int res_index = -1;
};

// Per-residue lookup into the flat atom list; absent optional atoms retain -1.
struct Idx {
    int N = -1;
    int H = -1;
    int CA = -1;
    int HA = -1;
    int HA1 = -1;
    int HA2 = -1;
    int C = -1;
    int O = -1;
    int OXT = -1;
    int CB = -1;
    int CN = -1;
    int SG = -1;
    int CG = -1;
    int CD = -1;
};

// Resolved residue metadata used by coordinate and statistical-potential setup.
struct Residue {
    std::string name;
    std::string input_name;
    std::string backbone_name;
    std::string rama_template;
    bool rama_mirror = false;
    std::string omega_table = "all";
    bool omega_mirror = false;
    bool is_prepro_trigger = false;
    std::string family;
    std::string alias;
    int index = 0;
    bool is_d = false;
    bool is_nsub = false;
    bool is_pro = false;
    bool is_thioether_cys = false;
    bool has_H = false;
    bool has_OXT = false;
    int chirality = 0;
    std::string n_lj_kind = "Nbb";
};

// Complete sequence topology before it is flattened into performance-oriented runtime arrays.
struct Model {
    std::vector<std::string> sequence;
    std::vector<std::string> output_sequence;
    int n_res = 0;
    bool has_cyclization = true;
    bool is_thioether = false;
    int thioether_res = -1;
    std::vector<std::array<int, 2>> disulfides_1based;
    std::vector<Residue> residues;
    std::vector<Idx> idx;
    std::vector<Atom> atoms;
    int n_atoms = 0;
    std::array<int, 2> cyclization_conect{-1, -1};
    int linker_cp2 = -1;
    int linker_co = -1;
    int linker_op1 = -1;
    std::vector<std::string> atom_name;
    std::vector<std::string> res_name;
    std::vector<int> res_num;
    std::vector<std::string> element;
    std::vector<double> lj_radius;
    std::vector<double> lj_well;
    std::vector<std::vector<int>> distances;
};

} // namespace cc
