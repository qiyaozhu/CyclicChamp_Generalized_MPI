// Evaluates residue-specific Ramachandran preferences from packed RamaPrePro tables. Discrete allowed maps guide
// de novo initialization and proposals, while bicubic interpolation supplies the continuous phi/psi energy.
#include "rama.hpp"

#include "utility.hpp"

#include <array>
#include <cmath>

namespace cc {

// Fast discrete lookup used when de novo proposals must remain in an allowed Rama region.
bool rama_allowed(double phi, double psi, const Runtime& core, int r)
{
    if (core.rama.mirror[static_cast<std::size_t>(r)]) {
        phi = -phi;
        psi = -psi;
    }
    const double phi_deg = positive_mod(rad2deg(phi), 360.0);
    const double psi_deg = positive_mod(rad2deg(psi), 360.0);
    const auto offset = core.rama.offset_deg[static_cast<std::size_t>(r)];
    const int i = mod_int(std::llround((phi_deg - offset[0]) * core.rama.inv_step_deg), core.rama.n_bins);
    const int j = mod_int(std::llround((psi_deg - offset[1]) * core.rama.inv_step_deg), core.rama.n_bins);
    return core.rama.map[static_cast<std::size_t>((r * 36 + i) * 36 + j)] != 0;
}

namespace {
// Continuous bicubic interpolation supplies an energy even outside the de novo allowed mask. D-residue tables
// reuse the corresponding L-residue data by mirroring both torsions before lookup.
double rama_residue_score(const State& state, const Runtime& core, int r)
{
    double phi = state.phi[static_cast<std::size_t>(r)];
    double psi = state.psi[static_cast<std::size_t>(r)];
    if (core.rama.mirror[static_cast<std::size_t>(r)]) { phi = -phi; psi = -psi; }
    const double phi_deg = positive_mod(rad2deg(wrap_angle(phi)), 360.0);
    const double psi_deg = positive_mod(rad2deg(wrap_angle(psi)), 360.0);
    const auto offset = core.rama.offset_deg[static_cast<std::size_t>(r)];
    const double u = positive_mod((phi_deg - offset[0]) * core.rama.inv_step_deg, 36.0);
    const double v = positive_mod((psi_deg - offset[1]) * core.rama.inv_step_deg, 36.0);
    const int i = mod_int(static_cast<long long>(std::floor(u)), 36);
    const int j = mod_int(static_cast<long long>(std::floor(v)), 36);
    const double x = u - std::floor(u);
    const double y = v - std::floor(v);
    const double x2 = x * x, x3 = x2 * x, y2 = y * y, y3 = y2 * y;
    const std::array<double, 16> basis{1.0, x, x2, x3, y, x * y, x2 * y, x3 * y,
                                       y2, x * y2, x2 * y2, x3 * y2, y3, x * y3, x2 * y3, x3 * y3};
    double score = 0.0;
    for (int k = 0; k < 16; ++k) {
        score += core.rama.coeff[static_cast<std::size_t>(((r * 36 + i) * 36 + j) * 16 + k)] * basis[static_cast<std::size_t>(k)];
    }
    return score;
}

std::vector<double> rama_score_by_residue_impl(const State& state, const Runtime& core)
{
    std::vector<double> scores(static_cast<std::size_t>(core.n_res), 0.0);
    for (int r = 0; r < core.n_res; ++r) scores[static_cast<std::size_t>(r)] = rama_residue_score(state, core, r);
    return scores;
}

double rama_score_state_impl(const State& state, const Runtime& core)
{
    double score = 0.0;
    for (int r = 0; r < core.n_res; ++r) score += rama_residue_score(state, core, r);
    return score;
}
} // namespace

// Expose both residue diagnostics and the summed objective term from one interpolation implementation.
std::vector<double> rama_score_by_residue(const State& state, const Runtime& core)
{
    return rama_score_by_residue_impl(state, core);
}

double rama_score_state(const State& state, const Runtime& core)
{
    return rama_score_state_impl(state, core);
}
} // namespace cc
