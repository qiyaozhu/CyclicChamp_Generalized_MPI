// State initialization and simulated-annealing proposal moves.
#include "proposal.hpp"

#include "rama.hpp"

#include <cmath>

namespace cc {

namespace {
State wrap_state(State state)
{
    for (double& x : state.phi) x = wrap_angle(x);
    for (double& x : state.psi) x = wrap_angle(x);
    for (double& x : state.omega) x = wrap_angle(x);
    for (double& x : state.thioether_chi) x = wrap_angle(x);
    return state;
}
} // namespace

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
} // namespace cc
