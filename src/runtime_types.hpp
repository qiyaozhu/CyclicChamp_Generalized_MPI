// Defines immutable, precomputed data used by coordinate, proposal, and scoring kernels. The packed arrays
// trade descriptive structure for predictable access in the inner simulated-annealing loop.
#pragma once

#include "math_types.hpp"

#include <array>
#include <vector>

namespace cc {

// Ideal bond lengths, bond angles, and fixed local transforms by residue.
struct GeometryArrays {
    std::vector<double> CN, NCa, CaC, CO, NH, CaCb, CbS, CbCg, CgCd, NCm;
    std::vector<double> CNCa, NCaC, CaCN, CaCO, OCaCOXT, CaNH, NCaCO, CCaNH;
    std::vector<double> NCaCb, CNCaCb, CaCbS, CbSCp, CaNCm, CCaNCm;
    std::vector<double> CaCbCg, NCaCbCg, CbCgCd, CaCbCgCd;
    std::vector<double> CaHa, NCaHa, CbNCaHa, CaHa1, NCaHa1, CNCaHa1, CaHa2, NCaHa2, H1NCaHa2;
};

// Statistical energy tables and allowed regions for backbone phi/psi torsions.
struct RamaPacked {
    int n_bins = 36;
    double inv_step_deg = 0.1;
    std::vector<unsigned char> map;
    std::vector<double> coeff;
    std::vector<std::array<double, 2>> offset_deg;
    std::vector<double> phi_grid;
    std::vector<double> psi_grid;
    std::vector<unsigned char> mirror;
    std::vector<std::vector<int>> allowed_i;
    std::vector<std::vector<int>> allowed_j;
};

// Phi/psi-dependent peptide-bond omega distributions.
struct OmegaPacked {
    std::vector<double> mu;
    std::vector<double> sigma;
    std::vector<double> entropy;
    std::vector<double> inv_2sigma2;
    double normalization = 0.0;
    std::vector<int> table_code;
    std::vector<unsigned char> mirror;
};

// Nonbonded atom pairs grouped for efficient Lennard-Jones-style repulsion.
struct RepulsionPacked {
    double threshold = 0.0;
    std::vector<int> a1, a2, group_id, group_ca1, group_ca2;
    std::vector<double> sigma2, linear_cutoff2, weighted_epsilon, weighted_linear_m, weighted_linear_b;
    int n_pairs = 0;
    int n_groups = 0;
};

// Backbone donor/acceptor combinations and hydrogen-bond polynomial parameters.
struct HbondPacked {
    int ring_size = 0;
    bool cyclic = true;
    double penalty = 0.0;
    double reward = 0.0;
    double WH = 1.41;
    double WA = 1.08;
    double E_cutoff = -0.25;
    double threshold = 0.0;
    double HA_max = 6.0;
    std::array<double, 10> C_HA{};
    std::array<double, 10> C_AHD{};
    double xmin_HA = 0.0, xroot_HA = 0.0, xmax_HA = 0.0;
    double xmin_AHD = 0.0, xmax_AHD = 0.0;
    double fmin = 1.1, fmax = 1.1;
    std::vector<int> acceptorO, acceptorC, acceptorCA, acceptorRes;
    std::vector<int> donorH, donorN, donorCA, donorRes;
    int n_pairs = 0;
};

// Piecewise cubic representation used by empirical disulfide geometry tables.
struct Spline {
    std::vector<double> breaks;
    std::vector<std::array<double, 4>> coeff;
    double eval(double xq) const;
};

// Centroid disulfide distance, angle, and dihedral potentials for configured CYS pairs.
struct DisulfidePacked {
    int n_pairs = 0;
    std::vector<int> N1, CA1, C1, CB1, N2, CA2, C2, CB2, BB1, BB2;
    double rad_to_deg = 180.0 / kPi;
    double two_pi = 2.0 * kPi;
    std::array<double, 3> cbcb_means{};
    std::array<double, 3> cbcb_prefactor{};
    std::array<double, 3> cbcb_inv_2var{};
    double cbcb_ramp_center = 13.8364;
    double cbcb_ramp_lower = 6.5;
    double cbcb_ramp_switch = 13.8;
    double cbcb_ramp_normal_upper = 22.0;
    double cbcb_ramp_upper = 100.0;
    Spline CaCbCb;
    Spline CaCbCbCa;
    Spline NCaCaC;
};

// Learned thioether dihedral model and topology-specific closure parameters.
struct ThioetherPotential {
    bool enabled = false;
    std::vector<double> beta;
    double y_mean = 0.0;
    int K12 = 0;
    int K23 = 0;
};

// Per-step move radii, softening ramp, and temperature.
struct RuntimeSchedule {
    std::vector<double> phi_psi_radius;
    std::vector<double> omega_threshold;
    std::vector<double> omega_nsub_threshold;
    std::vector<double> thioether_chi_threshold;
    std::vector<double> ramp;
    double t0 = 0.0;
    std::vector<double> temp;
};

// Effective final thresholds after inactive criteria have been disabled.
struct RuntimeCriteria {
    double cyc = 0.0;
    double rep = 0.0;
    double rama = 0.0;
    int hbond_count = 0;
    double oversat = 0.0;
    double disulfide = 0.0;
};

// Named weights for the active energy components.
struct RuntimeWeights {
    double cyc = 0.0;
    double rep = 0.0;
    double hbond = 0.0;
    double rama = 0.0;
    double omega = 0.0;
    double thioether = 0.0;
    double disulfide = 0.0;
};

// Complete read-only model used to construct, score, and propose peptide states.
struct Runtime {
    int n_res = 0;
    int n_atoms = 0;
    bool has_cyclization = true;
    bool is_thioether = false;
    int thioether_res = -1;
    std::vector<int> N, H, CA, HA, HA1, HA2, C, O, OXT, CB, CN, SG, CG, CD;
    int linker_CP2 = -1, linker_CO = -1, linker_OP1 = -1;
    double linker_SCp = 0.0, linker_CpCo = 0.0, linker_CoN = 0.0, linker_CoO = 0.0;
    double linker_SCpCo = 0.0, linker_CpCoN = 0.0, linker_CpCoO = 0.0, linker_NCpCoO = 0.0;
    Mat3 linker_T_SCpCo, linker_T_CpCoN;
    std::vector<unsigned char> has_H, is_nsub, is_pro;
    std::vector<int> chirality;
    GeometryArrays geom;
    std::vector<Mat3> T_CNCa, T_NCaC, T_CaCN;
    std::vector<int> attach_type;
    RamaPacked rama;
    OmegaPacked omega;
    RepulsionPacked rep;
    HbondPacked hbond;
    DisulfidePacked disulfide;
    ThioetherPotential thioether_potential;
    std::array<double, 3> thioether_closure{3.0, 1.0, 1.0};
    RuntimeWeights weights;
    bool compute_cyc = false;
    bool compute_rep = false;
    bool compute_hbond = false;
    bool compute_rama = false;
    bool compute_omega = false;
    bool compute_thioether = false;
    bool compute_disulfide = false;
    RuntimeCriteria criteria;
    RuntimeSchedule schedule;
};

} // namespace cc
