// Rebuilds peptide backbone, idealized side-chain anchor atoms, and topology-specific linkers from a torsion state.
// Closure is not imposed directly: the builder reports virtual/real atom mismatch for the closure energy to score.
#include "coordinates.hpp"

#include "utility.hpp"

#include <cmath>

namespace cc {

namespace {
// Local atom attachment helpers add carbonyl oxygen, hydrogens, and the limited side-chain atoms represented
// by each backbone template after the main-chain N/CA/C trace has been built.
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

void attach_residue_nonmainchain(std::vector<Vec3>& coordinates,
                                 const State& state,
                                 const Runtime& core,
                                 int r,
                                 const Vec3& Cprev,
                                 const Vec3* Nnext)
{
    const Vec3 N = coordinates[static_cast<std::size_t>(core.N[r])];
    const Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
    const Vec3 C = coordinates[static_cast<std::size_t>(core.C[r])];
    if (Nnext) {
        coordinates[static_cast<std::size_t>(core.O[r])] =
            kinematic_chain(*Nnext, CA, C, core.geom.CO[r], core.geom.CaCO[r], core.geom.NCaCO[r]);
    } else if (core.is_thioether && r == core.n_res - 1) {
        coordinates[static_cast<std::size_t>(core.O[r])] =
            kinematic_chain(N, CA, C, core.geom.CO[r], core.geom.CaCO[r], core.geom.NCaCO[r]);
        coordinates[static_cast<std::size_t>(core.OXT[r])] =
            kinematic_chain(coordinates[static_cast<std::size_t>(core.O[r])], CA, C,
                            core.geom.CO[r], core.geom.CaCO[r], core.geom.OCaCOXT[r]);
    } else {
        coordinates[static_cast<std::size_t>(core.O[r])] =
            kinematic_chain(N, CA, C, core.geom.CO[r], core.geom.CaCO[r], core.geom.NCaCO[r]);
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

void attach_nonmainchain_atoms(std::vector<Vec3>& coordinates, const State& state, const Runtime& core,
                               const Vec3* linear_cprev)
{
    for (int r = 0; r < core.n_res; ++r) {
        Vec3 Cprev;
        if (r == 0) {
            if (core.is_thioether) Cprev = coordinates[static_cast<std::size_t>(core.linker_CO)];
            else if (core.has_cyclization) Cprev = coordinates[static_cast<std::size_t>(core.C[core.n_res - 1])];
            else Cprev = linear_cprev ? *linear_cprev : coordinates[static_cast<std::size_t>(core.N[0])] -
                                                        Vec3{core.geom.CN[0], 0.0, 0.0};
        } else {
            Cprev = coordinates[static_cast<std::size_t>(core.C[r - 1])];
        }
        const Vec3* Nnext = nullptr;
        Vec3 next_storage;
        if (r < core.n_res - 1) {
            next_storage = coordinates[static_cast<std::size_t>(core.N[r + 1])];
            Nnext = &next_storage;
        } else if (!core.is_thioether && core.has_cyclization) {
            next_storage = coordinates[static_cast<std::size_t>(core.N[0])];
            Nnext = &next_storage;
        }
        attach_residue_nonmainchain(coordinates, state, core, r, Cprev, Nnext);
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

// Rooting the chain near its center limits coordinate drift and supports the same forward/reverse construction
// used by target placement. The two halves meet only through virtual closure atoms evaluated below.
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

    // Build root..C-terminus using the same forward torsion frames as the
    // original N-to-C builder.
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

    // Build root-1..N-terminus by walking inverse transforms from the known
    // N(root) frame, preserving the existing phi/psi/omega indexing.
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

    Vec3 linear_cprev;
    const Vec3* linear_cprev_ptr = nullptr;
    if (core.is_thioether) {
        // Thioether closure uses the virtual linker atoms needed by the
        // thioether score and coordinate output.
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
    } else if (core.has_cyclization) {
        // Amide closure compares the actual termini to virtual atoms generated
        // from the opposite half of the middle-root chain.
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
    } else {
        linear_cprev = coordinates[static_cast<std::size_t>(core.N[0])] - mat_col(next_frame, 0) * core.geom.CN[0];
        linear_cprev_ptr = &linear_cprev;
    }

    attach_nonmainchain_atoms(coordinates, state, core, linear_cprev_ptr);
    if (core.is_thioether) attach_thioether_linker(coordinates, state, core, geom);
    return {std::move(coordinates), geom};
}
} // namespace

// Public full-chain and placement-fragment builders share the same ideal geometry and torsion conventions.
std::pair<std::vector<Vec3>, CoordinateGeometry> build_general_coordinates(const State& state, const Runtime& core)
{
    return build_middle_root_coordinates(state, core);
}

std::vector<Vec3> build_middle_fragment_coordinates(const State& state,
                                                    const Runtime& core,
                                                    int first,
                                                    int last)
{
    const int root = core.n_res / 2;
    require(first >= 0 && first <= root && root <= last && last < core.n_res,
            "Middle-fragment residue range must contain the middle root and stay inside the peptide");

    std::vector<Vec3> coordinates(static_cast<std::size_t>(core.n_atoms));
    const Vec3 root_N{};
    const Mat3 incoming = identity();
    coordinates[static_cast<std::size_t>(core.N[root])] = root_N;

    Vec3 Cprev = root_N - mat_col(incoming, 0) * core.geom.CN[root - 1];
    Mat3 rotation = incoming;
    for (int r = root; r <= last; ++r) {
        const Vec3 N = r == root ? root_N : Cprev + mat_col(rotation, 0) * core.geom.CN[r - 1];
        coordinates[static_cast<std::size_t>(core.N[r])] = N;
        rotation = mat_mul(mat_mul(rotation, core.T_CNCa[static_cast<std::size_t>(r)]),
                           R(state.phi[static_cast<std::size_t>(r)]));
        const Vec3 CA = N + mat_col(rotation, 0) * core.geom.NCa[r];
        coordinates[static_cast<std::size_t>(core.CA[r])] = CA;
        rotation = mat_mul(mat_mul(rotation, core.T_NCaC[static_cast<std::size_t>(r)]),
                           R(state.psi[static_cast<std::size_t>(r)]));
        Cprev = CA + mat_col(rotation, 0) * core.geom.CaC[r];
        coordinates[static_cast<std::size_t>(core.C[r])] = Cprev;
        if (r < last) {
            rotation = mat_mul(mat_mul(rotation, core.T_CaCN[static_cast<std::size_t>(r)]),
                               R(state.omega[static_cast<std::size_t>(r + 1)]));
        }
    }

    const int following = last + 1 < core.n_res ? last + 1 : 0;
    const Mat3 next_n_frame = mat_mul(mat_mul(rotation, core.T_CaCN[static_cast<std::size_t>(last)]),
                                      R(state.omega[static_cast<std::size_t>(following)]));
    const Vec3 virtual_Nnext = coordinates[static_cast<std::size_t>(core.C[last])] +
                               mat_col(next_n_frame, 0) * core.geom.CN[last];

    Vec3 next_N = root_N;
    Mat3 next_frame = incoming;
    for (int r = root - 1; r >= first; --r) {
        const Vec3 C = next_N - mat_col(next_frame, 0) * core.geom.CN[r];
        coordinates[static_cast<std::size_t>(core.C[r])] = C;
        const Mat3 ca_c_step = mat_mul(core.T_CaCN[static_cast<std::size_t>(r)],
                                       R(state.omega[static_cast<std::size_t>(r + 1)]));
        const Mat3 ca_c_frame = mat_mul(next_frame, mat_transpose(ca_c_step));
        const Vec3 CA = C - mat_col(ca_c_frame, 0) * core.geom.CaC[r];
        coordinates[static_cast<std::size_t>(core.CA[r])] = CA;
        const Mat3 n_ca_step = mat_mul(core.T_NCaC[static_cast<std::size_t>(r)],
                                       R(state.psi[static_cast<std::size_t>(r)]));
        const Mat3 n_ca_frame = mat_mul(ca_c_frame, mat_transpose(n_ca_step));
        const Vec3 N = CA - mat_col(n_ca_frame, 0) * core.geom.NCa[r];
        coordinates[static_cast<std::size_t>(core.N[r])] = N;
        const Mat3 c_n_step = mat_mul(core.T_CNCa[static_cast<std::size_t>(r)],
                                      R(state.phi[static_cast<std::size_t>(r)]));
        next_frame = mat_mul(n_ca_frame, mat_transpose(c_n_step));
        next_N = N;
    }

    const int preceding = first > 0 ? first - 1 : core.n_res - 1;
    const Vec3 virtual_Cprev = coordinates[static_cast<std::size_t>(core.N[first])] -
                               mat_col(next_frame, 0) * core.geom.CN[preceding];
    for (int r = first; r <= last; ++r) {
        const Vec3 residue_Cprev = r == first ? virtual_Cprev :
            coordinates[static_cast<std::size_t>(core.C[r - 1])];
        const Vec3 residue_Nnext = r == last ? virtual_Nnext :
            coordinates[static_cast<std::size_t>(core.N[r + 1])];
        const Vec3* next_pointer = &residue_Nnext;
        if (r == core.n_res - 1 && (core.is_thioether || !core.has_cyclization)) next_pointer = nullptr;
        attach_residue_nonmainchain(coordinates, state, core, r, residue_Cprev, next_pointer);
    }
    return coordinates;
}

// The closing amide omega is not an independent builder state at the middle-root seam, so measure it from the
// four rebuilt atoms when the omega energy is evaluated.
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
} // namespace cc
