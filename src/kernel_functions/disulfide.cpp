// Evaluates whether configured cysteine pairs have a backbone arrangement compatible with a disulfide. The
// centroid energy combines a C-beta squared-distance mixture with CA-CB-CB angles and orientation spline potentials.
#include "disulfide.hpp"

#include "utility.hpp"

#include <algorithm>
#include <cmath>

namespace cc {

// The exported empirical angle and dihedral tables are evaluated as piecewise cubic splines.
double Spline::eval(double xq) const
{
    if (breaks.empty() || coeff.empty()) return 0.0;
    auto it = std::upper_bound(breaks.begin(), breaks.end(), xq);
    int hi = static_cast<int>(it - breaks.begin());
    if (hi <= 0) hi = 1;
    if (hi >= static_cast<int>(breaks.size())) hi = static_cast<int>(breaks.size()) - 1;
    const int lo = hi - 1;
    const double dx = xq - breaks[static_cast<std::size_t>(lo)];
    const auto& c = coeff[static_cast<std::size_t>(lo)];
    return ((c[0] * dx + c[1]) * dx + c[2]) * dx + c[3];
}

namespace {
// The C-beta separation is represented as an attractive three-Gaussian mixture in squared-distance space.
// Early annealing remaps broad separations into the fitted region, then returns to the original model at ramp zero.
double cbcb_dist_score(double d, const DisulfidePacked& disulfide)
{
    double score = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double diff = d - disulfide.cbcb_means[static_cast<std::size_t>(i)];
        score -= disulfide.cbcb_prefactor[static_cast<std::size_t>(i)] *
                 std::exp(-(diff * diff) * disulfide.cbcb_inv_2var[static_cast<std::size_t>(i)]);
    }
    return score;
}

double cbcb_dist_score_ramping(double d, double ramp, const DisulfidePacked& disulfide)
{
    const double center = disulfide.cbcb_ramp_center;
    double x = 0.0;
    if (d <= center) {
        x = center - (center - d) /
                         (disulfide.cbcb_ramp_switch - disulfide.cbcb_ramp_lower * (1.0 - ramp)) *
                         (center - disulfide.cbcb_ramp_lower);
    } else {
        const double upper = disulfide.cbcb_ramp_normal_upper +
                             (disulfide.cbcb_ramp_upper - disulfide.cbcb_ramp_normal_upper) * ramp;
        x = center + (d - center) / (upper - center) * (disulfide.cbcb_ramp_normal_upper - center);
    }
    return cbcb_dist_score(x, disulfide);
}
} // namespace

// Sum each configured pair's distance, two CA-CB-CB angles, CA-CB-CB-CA dihedral, and oriented backbone dihedral.
// Both the ramped SA value and un-ramped final-criteria value are returned.
std::array<double, 2> disulfide_score(const std::vector<Vec3>& coordinates, const Runtime& core, double ramp)
{
    const DisulfidePacked& d = core.disulfide;
    double score_ramp = 0.0;
    double score = 0.0;
    for (int p = 0; p < d.n_pairs; ++p) {
        const Vec3 CA1 = coordinates[static_cast<std::size_t>(d.CA1[p])];
        const Vec3 CB1 = coordinates[static_cast<std::size_t>(d.CB1[p])];
        const Vec3 CA2 = coordinates[static_cast<std::size_t>(d.CA2[p])];
        const Vec3 CB2 = coordinates[static_cast<std::size_t>(d.CB2[p])];
        const Vec3 BB1 = coordinates[static_cast<std::size_t>(d.BB1[p])];
        const Vec3 BB2 = coordinates[static_cast<std::size_t>(d.BB2[p])];
        const Vec3 cb12 = CB2 - CB1;
        const double cb_cb_dist2 = norm2(cb12);
        double score_factor = 0.0;
        if (cb_cb_dist2 > 10.0 && cb_cb_dist2 < 22.0) score_factor = 1.0;
        else if (cb_cb_dist2 >= 22.0 && cb_cb_dist2 < 400.0) score_factor = (cb_cb_dist2 - 400.0) / (22.0 - 400.0);
        double pair_score = cbcb_dist_score(cb_cb_dist2, d);
        double pair_score_ramp = ramp == 0.0 ? pair_score : cbcb_dist_score_ramping(cb_cb_dist2, ramp, d);
        if (cb_cb_dist2 > 10.0 && cb_cb_dist2 < 400.0) {
            const double cb_cb_dist = std::sqrt(cb_cb_dist2);
            const Vec3 ca1cb1 = CA1 - CB1;
            const Vec3 ca2cb2 = CA2 - CB2;
            const double angle1 = safe_acos(dot(ca1cb1, cb12) / norm(ca1cb1) / cb_cb_dist);
            const double angle2 = safe_acos(dot(ca2cb2, cb12 * -1.0) / norm(ca2cb2) / cb_cb_dist);
            double angle_score = score_factor * (d.CaCbCb.eval(angle1 * d.rad_to_deg) + d.CaCbCb.eval(angle2 * d.rad_to_deg)) / 2.0;
            double dih1 = -torsion(CA1, CB1, CB2, CA2);
            if (dih1 < 0.0) dih1 += d.two_pi;
            double dih2 = -torsion(BB1, CA1, CA2, BB2);
            if (dih2 < 0.0) dih2 += d.two_pi;
            angle_score += score_factor * d.CaCbCbCa.eval(dih1 * d.rad_to_deg) +
                           score_factor * d.NCaCaC.eval(dih2 * d.rad_to_deg);
            pair_score_ramp += angle_score;
            pair_score += angle_score;
        }
        score_ramp += pair_score_ramp;
        score += pair_score;
    }
    return {score_ramp, score};
}
} // namespace cc
