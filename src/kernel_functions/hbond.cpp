// Evaluates backbone donor-acceptor geometry and summarizes both energy and structural quality. Smooth distance
// and angular functions reward well-oriented hydrogen bonds, while acceptor oversaturation is tracked separately.
#include "hbond.hpp"

#include "utility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

namespace cc {

namespace {
// Smooth component functions describe the H--acceptor distance and the donor/acceptor orientation. The annealing
// ramp broadens these wells early so incomplete chains can discover hydrogen-bonded arrangements.
double smooth_min(double x)
{
    if (x < -0.1) return x;
    if (x < 0.1) return -0.025 + x / 2.0 - 2.5 * x * x;
    return 0.0;
}

double E_B2BAH_calc(double chi, double BAH, double ramp)
{
    const double d = 0.75, m = 1.6, l = 0.357;
    const double H = (std::cos(2.0 * chi) + 1.0) / 2.0;
    const double xmin = kPi * (2.0 / 3.0 - l);
    const double xmax = kPi * 2.0 / 3.0;
    const double xl = xmin * (1.0 - ramp);
    double F = 0.0, G = 0.0;
    if (BAH > xmax) F = d / 2.0 * std::cos(3.0 * (kPi - BAH)) + (d - 1.0) / 2.0;
    else if (BAH >= xl) {
        const double z = xmin + (BAH - xl) / (xmax - xl) * (xmax - xmin);
        F = m / 2.0 * std::cos(kPi - (2.0 / 3.0 * kPi - z) / l) + (m - 1.0) / 2.0;
    } else F = m - 0.5;
    if (BAH > xmax) G = d - 0.5;
    else if (BAH >= xl) {
        const double z = xmin + (BAH - xl) / (xmax - xl) * (xmax - xmin);
        G = (m - d) / 2.0 * std::cos(kPi - (2.0 / 3.0 * kPi - z) / l) + (m + d - 1.0) / 2.0;
    } else G = m - 0.5;
    return H * F + (1.0 - H) * G;
}

double polynomial_HA(double x, const HbondPacked& hb, double ramp)
{
    const double xl = hb.xmin_HA * (1.0 - ramp);
    const double xr = hb.xmax_HA + (hb.HA_max - hb.xmax_HA) * ramp;
    if (x <= xl) return hb.fmin;
    if (x <= hb.xroot_HA) {
        const double z = hb.xmin_HA + (x - xl) / (hb.xroot_HA - xl) * (hb.xroot_HA - hb.xmin_HA);
        return polyval(hb.C_HA, z);
    }
    if (x <= xr) {
        const double z = hb.xroot_HA + (x - hb.xroot_HA) / (xr - hb.xroot_HA) * (hb.xmax_HA - hb.xroot_HA);
        return polyval(hb.C_HA, z);
    }
    return hb.fmax;
}

double polynomial_AHD(double x, const HbondPacked& hb, double ramp)
{
    const double xl = hb.xmin_AHD * (1.0 - ramp);
    if (x <= xl) return hb.fmin;
    if (x <= hb.xmax_AHD) {
        const double z = hb.xmin_AHD + (x - xl) / (hb.xmax_AHD - xl) * (hb.xmax_AHD - hb.xmin_AHD);
        return polyval(hb.C_AHD, z);
    }
    return hb.fmax;
}

// Favorable atom-level interactions are counted using the final, un-ramped geometry. A topology-aware bonus then
// favors dispersed long-range bonds and penalizes acceptors used by more than two donors.
std::pair<double, int> hbond_bonus(const std::vector<std::array<int, 2>>& hbonds, int n, bool cyclic,
                                   double penalty, double reward)
{
    if (hbonds.empty()) return {0.0, 0};
    double score = 0.0;
    for (auto hb : hbonds) {
        int hd = std::abs(hb[0] - hb[1]);
        if (cyclic) hd = std::min(hd, n - hd);
        score -= reward * std::log(static_cast<double>(std::max(hd - 2, 1)));
    }
    std::vector<int> flat;
    for (auto hb : hbonds) {
        flat.push_back(hb[0]);
        flat.push_back(hb[1]);
    }
    std::sort(flat.begin(), flat.end());
    int max_sep = 0;
    for (std::size_t i = 0; i < flat.size(); ++i) {
        if (!cyclic && i + 1 == flat.size()) break;
        const int next = (i + 1 < flat.size()) ? flat[i + 1] : flat[0] + n;
        max_sep = std::max(max_sep, next - flat[i]);
    }
    const double sigmoid = 1.0 / (1.0 + std::exp(max_sep * 1.5 - 6.0));
    score -= reward * sigmoid;
    int oversat = 0;
    std::map<int, int> acceptors;
    for (auto hb : hbonds) ++acceptors[hb[1]];
    for (auto [_, count] : acceptors) oversat += std::max(count - 2, 0);
    score += oversat * penalty;
    return {score, oversat};
}
} // namespace

// Evaluate all precomputed donor/acceptor pairs and return raw energy, favorable-bond count, and oversaturation.
std::array<double, 3> E_hbond(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp)
{
    const HbondPacked& hb = core.hbond;
    double energy = 0.0;
    int count = 0;
    int oversat = 0;
    if (hb.n_pairs == 0) return {0.0, 0.0, 0.0};
    const std::array<double, 4> Fs_AH{0.0, 0.1, 3.2 + (hb.HA_max - 3.3) * ramp, 3.3 + (hb.HA_max - 3.3) * ramp};
    const std::array<double, 4> F_AHD{-0.95 * ramp - 0.05, -0.95 * ramp, 1.0, 1.05};
    const std::array<double, 4> F_BAH{-0.4371 * ramp - 0.562949, -0.4371 * ramp, 1.0, 1.05};
    std::vector<std::array<int, 2>> hbonds;
    hbonds.reserve(static_cast<std::size_t>(hb.n_pairs));
    for (int p = 0; p < hb.n_pairs; ++p) {
        const Vec3 B2 = coordinates[static_cast<std::size_t>(hb.acceptorCA[p])];
        const Vec3 donorCA = coordinates[static_cast<std::size_t>(hb.donorCA[p])];
        const Vec3 ca_delta = B2 - donorCA;
        if (std::abs(ca_delta.x) + std::abs(ca_delta.y) + std::abs(ca_delta.z) > hb.threshold) continue;
        const Vec3 B = coordinates[static_cast<std::size_t>(hb.acceptorC[p])];
        const Vec3 A = coordinates[static_cast<std::size_t>(hb.acceptorO[p])];
        const Vec3 H = coordinates[static_cast<std::size_t>(hb.donorH[p])];
        const Vec3 D = coordinates[static_cast<std::size_t>(hb.donorN[p])];
        const Vec3 AH = A - H, DH = D - H, BA = B - A, HA = H - A;
        const double d2_HA = norm2(AH);
        if (d2_HA > Fs_AH[3] * Fs_AH[3]) continue;
        const double d_HA = std::sqrt(d2_HA);
        const double AHD = safe_acos(dot(AH / d_HA, DH / norm(DH)));
        const double BAH = safe_acos(dot(BA / norm(BA), HA / d_HA));
        const double chi = torsion(H, A, B, B2);
        const double fs_AH = fade(d_HA, Fs_AH);
        const double f_AHD = fade(-std::cos(AHD), F_AHD);
        const double f_BAH = fade(-std::cos(BAH), F_BAH);
        if (fs_AH != 0.0 && f_AHD != 0.0 && f_BAH != 0.0) {
            const double E_HA = f_AHD * f_BAH * polynomial_HA(d_HA, hb, ramp);
            const double E_AHD = fs_AH * f_BAH * polynomial_AHD(AHD, hb, ramp);
            const double E = smooth_min(E_HA + E_AHD + E_B2BAH_calc(chi, BAH, ramp));
            energy += hb.WH * hb.WA * E;
            if (E < hb.E_cutoff) {
                const double fs0 = fade(d_HA, {0.0, 0.1, 3.2, 3.3});
                const double fa0 = fade(-std::cos(AHD), {-0.05, 0.0, 1.0, 1.05});
                const double fb0 = fade(-std::cos(BAH), {-0.562949, 0.0, 1.0, 1.05});
                if (fs0 != 0.0 && fa0 != 0.0 && fb0 != 0.0) {
                    const double E0 = smooth_min(fa0 * fb0 * polynomial_HA(d_HA, hb, 0.0) +
                                                 fs0 * fb0 * polynomial_AHD(AHD, hb, 0.0) +
                                                 E_B2BAH_calc(chi, BAH, 0.0));
                    if (E0 < hb.E_cutoff) {
                        ++count;
                        hbonds.push_back({hb.donorRes[p], hb.acceptorRes[p]});
                    }
                }
            }
        }
    }
    auto [bonus, os] = hbond_bonus(hbonds, hb.ring_size, hb.cyclic, hb.penalty, hb.reward);
    oversat = os;
    energy += bonus;
    return {energy, static_cast<double>(count), static_cast<double>(oversat)};
}
} // namespace cc
