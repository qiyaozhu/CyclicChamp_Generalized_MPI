// Omega torsion score kernel, including amide closing omega from coordinates.
#include "omega.hpp"

#include "coordinates.hpp"
#include "utility.hpp"

#include <cmath>

namespace cc {

namespace {
double omega_for_scoring(const State& state, const Runtime& core, const std::vector<Vec3>& coordinates, int r)
{
    if (!core.is_thioether && r == 0 && core.n_res > 1) {
        return amide_closing_omega_from_coordinates(coordinates, core);
    }
    return state.omega[static_cast<std::size_t>(r)];
}
} // namespace

double omega_score_state(const State& state, const Runtime& core, const std::vector<Vec3>& coordinates)
{
    double score = 0.0;
    for (int r = 0; r < core.n_res; ++r) {
        if (!core.has_cyclization && r == 0) continue;
        double phi = state.phi[static_cast<std::size_t>(r)];
        double psi = state.psi[static_cast<std::size_t>(r)];
        double omega = omega_for_scoring(state, core, coordinates, r);
        if (core.omega.mirror[static_cast<std::size_t>(r)]) { phi = -phi; psi = -psi; omega = -omega; }
        double omega_deg = rad2deg(wrap_angle(omega));
        if (omega_deg < -90.0) omega_deg += 360.0;
        if (omega_deg < 90.0) {
            const double d = angular_difference(omega_deg, 0.0);
            score += 0.01 * d * d;
        } else {
            const double phi_deg = positive_mod(rad2deg(wrap_angle(phi)), 360.0);
            const double psi_deg = positive_mod(rad2deg(wrap_angle(psi)), 360.0);
            const int i = mod_int(std::llround((phi_deg - 5.0) / 10.0), 36);
            const int j = mod_int(std::llround((psi_deg - 5.0) / 10.0), 36);
            const int table = core.omega.table_code[static_cast<std::size_t>(r)];
            const std::size_t idx = static_cast<std::size_t>(table * 36 * 36 + i * 36 + j);
            const double offset = angular_difference(omega_deg, core.omega.mu[idx]);
            score += core.omega.normalization + core.omega.entropy[idx] + offset * offset * core.omega.inv_2sigma2[idx];
        }
    }
    return score;
}

} // namespace cc
