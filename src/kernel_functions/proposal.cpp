// Creates initial torsion states and proposes temperature-scheduled moves for simulated annealing. De novo omega
// moves remain in cis/trans windows, whereas native perturbation starts from exact extracted values and is free.
#include "proposal.hpp"

#include "rama.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <string>

namespace cc {

namespace {
// Shared low-level helpers validate native coordinates, wrap complete states, and apply one residue's scheduled
// phi/psi/omega move under the selected de novo or perturbation proposal policy.
const Vec3& native_coord(const NativeReference& native_ref, int atom_index, const std::string& label)
{
    if (!native_ref.enabled) throw Error("Native reference is required for perturbation trajectories");
    if (atom_index < 0 || static_cast<std::size_t>(atom_index) >= native_ref.has_model_coordinate.size() ||
        !native_ref.has_model_coordinate[static_cast<std::size_t>(atom_index)]) {
        throw Error("Native PDB is missing atom needed for torsion extraction: " + label);
    }
    return native_ref.model_coordinates[static_cast<std::size_t>(atom_index)];
}

State wrap_state(State state)
{
    for (double& x : state.phi) x = wrap_angle(x);
    for (double& x : state.psi) x = wrap_angle(x);
    for (double& x : state.omega) x = wrap_angle(x);
    for (double& x : state.thioether_chi) x = wrap_angle(x);
    return state;
}

void propose_omega_torsion(State& out,
                           const State& state,
                           const Runtime& core,
                           int r,
                           double omega_threshold,
                           double omega_nsub_threshold,
                           Rng& rng,
                           OmegaProposalPolicy omega_policy)
{
    const double threshold = core.is_nsub[static_cast<std::size_t>(r)]
                                 ? omega_nsub_threshold
                                 : omega_threshold;
    double delta = (2.0 * rng.uniform() - 1.0) * threshold;
    double cand = wrap_angle(state.omega[static_cast<std::size_t>(r)] + delta);
    if (omega_policy == OmegaProposalPolicy::Unconstrained) {
        out.omega[static_cast<std::size_t>(r)] = cand;
        return;
    }
    int tries = 0;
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

void propose_residue_torsions(State& out,
                              const State& state,
                              const Runtime& core,
                              int r,
                              double phi_psi_radius,
                              double omega_threshold,
                              double omega_nsub_threshold,
                              Rng& rng,
                              RamaProposalPolicy rama_policy,
                              OmegaProposalPolicy omega_policy)
{
    const double theta = kTwoPi * rng.uniform();
    const double rho = phi_psi_radius * std::sqrt(rng.uniform());
    double dphi = rho * std::cos(theta);
    double dpsi = rho * std::sin(theta);
    double cand_phi = wrap_angle(state.phi[static_cast<std::size_t>(r)] + dphi);
    double cand_psi = wrap_angle(state.psi[static_cast<std::size_t>(r)] + dpsi);
    int tries = 0;
    if (rama_policy == RamaProposalPolicy::ScoreOnly) {
        out.phi[static_cast<std::size_t>(r)] = cand_phi;
        out.psi[static_cast<std::size_t>(r)] = cand_psi;
    } else {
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
    }

    propose_omega_torsion(out, state, core, r, omega_threshold,
                          omega_nsub_threshold, rng, omega_policy);
}
} // namespace

// De novo omega initialization assigns each bond to the nearest permitted cis/trans basin. This bounded policy
// is intentionally separate from native perturbation, which never projects extracted or proposed omegas.
OmegaClamp clamp_omega_to_allowed(double omega, bool is_nsub, bool is_pro)
{
    const double bound = deg2rad(is_nsub ? 20.0 : 5.0);
    const std::array<double, 2> targets{0.0, kPi};
    const int n_targets = (is_nsub || is_pro) ? 2 : 1;
    OmegaClamp best;
    best.bound = bound;
    double best_excess = std::numeric_limits<double>::infinity();
    double best_abs_delta = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n_targets; ++i) {
        const double target = targets[static_cast<std::size_t>(i == 0 && n_targets == 1 ? 1 : i)];
        const double delta = wrap_angle(omega - target);
        const double abs_delta = std::abs(delta);
        const double excess = std::max(0.0, abs_delta - bound);
        if (excess < best_excess || (excess == best_excess && abs_delta < best_abs_delta)) {
            best_excess = excess;
            best_abs_delta = abs_delta;
            best.target = target;
            best.omega = wrap_angle(target + std::clamp(delta, -bound, bound));
        }
    }
    return best;
}

// De novo initialization samples residue-specific allowed Rama bins and appropriate cis/trans omega basins.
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

// Native initialization extracts every builder torsion from the supplied Cartesian trace. The coordinates are
// then discarded; all subsequent candidates are rebuilt with CyclicChamp's internal geometry.
State native_state_from_reference(const NativeReference& native_ref, const Runtime& core)
{
    State state;
    state.phi.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.psi.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.omega.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.omega_target.assign(static_cast<std::size_t>(core.n_res), 0.0);
    state.omega_bound.assign(static_cast<std::size_t>(core.n_res), 0.0);

    for (int r = 0; r < core.n_res; ++r) {
        const int prev = r == 0 ? core.n_res - 1 : r - 1;
        const int next = r == core.n_res - 1 ? 0 : r + 1;
        const Vec3& N = native_coord(native_ref, core.N[r], "N" + std::to_string(r + 1));
        const Vec3& CA = native_coord(native_ref, core.CA[r], "CA" + std::to_string(r + 1));
        const Vec3& C = native_coord(native_ref, core.C[r], "C" + std::to_string(r + 1));

        if (r > 0) {
            const Vec3& Cprev = native_coord(native_ref, core.C[prev], "C" + std::to_string(prev + 1));
            state.phi[static_cast<std::size_t>(r)] = wrap_angle(-torsion(Cprev, N, CA, C));
        } else if (core.is_thioether) {
            const Vec3& CO = native_coord(native_ref, core.linker_CO, "linker CO");
            state.phi[0] = wrap_angle(-torsion(CO, N, CA, C));
        } else if (core.has_cyclization) {
            const Vec3& Cprev = native_coord(native_ref, core.C[prev], "C" + std::to_string(prev + 1));
            state.phi[0] = wrap_angle(-torsion(Cprev, N, CA, C));
        }

        if (r < core.n_res - 1) {
            const Vec3& Nnext = native_coord(native_ref, core.N[next], "N" + std::to_string(next + 1));
            state.psi[static_cast<std::size_t>(r)] = wrap_angle(-torsion(N, CA, C, Nnext));
        } else if (!core.is_thioether && core.has_cyclization) {
            const Vec3& Nnext = native_coord(native_ref, core.N[0], "N1");
            state.psi[static_cast<std::size_t>(r)] = wrap_angle(-torsion(N, CA, C, Nnext));
        }
    }

    for (int r = 0; r < core.n_res; ++r) {
        double omega = kPi;
        if (r == 0) {
            if (core.is_thioether) {
                const Vec3& CP2 = native_coord(native_ref, core.linker_CP2, "linker CP2");
                const Vec3& CO = native_coord(native_ref, core.linker_CO, "linker CO");
                const Vec3& N = native_coord(native_ref, core.N[0], "N1");
                const Vec3& CA = native_coord(native_ref, core.CA[0], "CA1");
                omega = wrap_angle(-torsion(CP2, CO, N, CA));
            } else if (core.has_cyclization) {
                const int last = core.n_res - 1;
                omega = wrap_angle(-torsion(native_coord(native_ref, core.CA[last], "CA" + std::to_string(last + 1)),
                                            native_coord(native_ref, core.C[last], "C" + std::to_string(last + 1)),
                                            native_coord(native_ref, core.N[0], "N1"),
                                            native_coord(native_ref, core.CA[0], "CA1")));
            }
        } else {
            omega = wrap_angle(-torsion(native_coord(native_ref, core.CA[r - 1], "CA" + std::to_string(r)),
                                        native_coord(native_ref, core.C[r - 1], "C" + std::to_string(r)),
                                        native_coord(native_ref, core.N[r], "N" + std::to_string(r + 1)),
                                        native_coord(native_ref, core.CA[r], "CA" + std::to_string(r + 1))));
        }
        const bool is_nsub = core.is_nsub[static_cast<std::size_t>(r)] != 0;
        const bool is_pro = core.is_pro[static_cast<std::size_t>(r)] != 0;
        const OmegaClamp basin = clamp_omega_to_allowed(omega, is_nsub, is_pro);
        // Native perturbation preserves the measured omega exactly. The basin
        // metadata remains available for diagnostics, but perturbation SA uses
        // unconstrained omega proposals and the omega energy supplies the only
        // preference for cis/trans geometry.
        state.omega[static_cast<std::size_t>(r)] = omega;
        state.omega_target[static_cast<std::size_t>(r)] = basin.target;
        state.omega_bound[static_cast<std::size_t>(r)] = basin.bound;
    }

    if (core.is_thioether) {
        const int r = core.thioether_res;
        const Vec3& N1 = native_coord(native_ref, core.N[0], "N1");
        const Vec3& CO = native_coord(native_ref, core.linker_CO, "linker CO");
        const Vec3& CP2 = native_coord(native_ref, core.linker_CP2, "linker CP2");
        const Vec3& SG = native_coord(native_ref, core.SG[r], "thioether SG");
        const Vec3& CB = native_coord(native_ref, core.CB[r], "thioether CB");
        const Vec3& CA = native_coord(native_ref, core.CA[r], "thioether CA");
        const Vec3& N = native_coord(native_ref, core.N[r], "thioether N");
        state.thioether_chi = {
            wrap_angle(torsion(SG, CP2, CO, N1, true)),
            wrap_angle(torsion(N, CA, CB, SG, true)),
            wrap_angle(torsion(CA, CB, SG, CP2, true)),
            wrap_angle(torsion(CB, SG, CP2, CO, true))
        };
    }

    return wrap_state(std::move(state));
}

// A trajectory begins near, but not exactly at, the extracted native torsion state.
State initialize_perturbed_state(const State& native_state,
                                 const Runtime& core,
                                 double perturb_deg,
                                 Rng& rng,
                                 bool perturb_thioether)
{
    State state = native_state;
    const double radius = deg2rad(perturb_deg);
    for (int r = 0; r < core.n_res; ++r) {
        state.phi[static_cast<std::size_t>(r)] = wrap_angle(
            state.phi[static_cast<std::size_t>(r)] + (2.0 * rng.uniform() - 1.0) * radius);
        state.psi[static_cast<std::size_t>(r)] = wrap_angle(
            state.psi[static_cast<std::size_t>(r)] + (2.0 * rng.uniform() - 1.0) * radius);
    }
    if (perturb_thioether) {
        for (double& chi : state.thioether_chi) {
            chi = wrap_angle(chi + (2.0 * rng.uniform() - 1.0) * radius);
        }
    }
    return wrap_state(std::move(state));
}

// Full-chain SA moves every residue and, for thioethers, every linker torsion using the per-step schedule.
State propose_state_move(const State& state,
                         const Runtime& core,
                         int step_index,
                         Rng& rng,
                         RamaProposalPolicy rama_policy,
                         OmegaProposalPolicy omega_policy)
{
    const double phi_psi_radius = core.schedule.phi_psi_radius[static_cast<std::size_t>(step_index)];
    const double omega_threshold = core.schedule.omega_threshold[static_cast<std::size_t>(step_index)];
    const double omega_nsub_threshold = core.schedule.omega_nsub_threshold[static_cast<std::size_t>(step_index)];
    const double thioether_chi_threshold = core.schedule.thioether_chi_threshold[static_cast<std::size_t>(step_index)];
    State out = state;
    for (int r = 0; r < core.n_res; ++r) {
        propose_residue_torsions(out, state, core, r, phi_psi_radius,
                                 omega_threshold, omega_nsub_threshold, rng,
                                 rama_policy, omega_policy);
    }
    if (core.is_thioether) {
        for (double& chi : out.thioether_chi) {
            chi = wrap_angle(chi + (2.0 * rng.uniform() - 1.0) * thioether_chi_threshold);
        }
    }
    return out;
}

// Target placement can restrict a proposal to its currently represented middle-fragment residues.
State propose_residue_torsion_move(const State& state,
                                   const Runtime& core,
                                   std::span<const int> residues,
                                   double phi_psi_radius,
                                   double omega_threshold,
                                   double omega_nsub_threshold,
                                   Rng& rng)
{
    State out = state;
    for (const int r : residues) {
        require(r >= 0 && r < core.n_res, "Torsion proposal residue index is out of range");
        propose_residue_torsions(out, state, core, r, phi_psi_radius,
                                 omega_threshold, omega_nsub_threshold, rng,
                                 RamaProposalPolicy::EnforceAllowed,
                                 OmegaProposalPolicy::EnforceBounds);
    }
    return out;
}
} // namespace cc
