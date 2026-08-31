// Evaluates and combines the active energy models for a fully built peptide candidate. Raw closure, steric,
// hydrogen-bond, Rama, omega, linker, disulfide, target, and RMSD terms remain visible beside the weighted total.
#include "scoring.hpp"

#include "kernel_functions/disulfide.hpp"
#include "kernel_functions/hbond.hpp"
#include "kernel_functions/omega.hpp"
#include "kernel_functions/rama.hpp"
#include "kernel_functions/repulsion.hpp"
#include "kernel_functions/thioether.hpp"
#include "utility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace cc {
namespace {

// Quaternion-form Kabsch alignment obtains RMSD without introducing a matrix-decomposition dependency.
double largest_eigenvalue_4x4(std::array<std::array<double, 4>, 4> matrix)
{
    std::array<double, 4> vector{1.0, 0.0, 0.0, 0.0};
    for (int iteration = 0; iteration < 80; ++iteration) {
        std::array<double, 4> product{};
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) product[i] += matrix[i][j] * vector[j];
        }
        const double length = std::sqrt(product[0] * product[0] + product[1] * product[1] +
                                        product[2] * product[2] + product[3] * product[3]);
        if (length == 0.0) break;
        for (int i = 0; i < 4; ++i) vector[i] = product[i] / length;
    }
    std::array<double, 4> product{};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) product[i] += matrix[i][j] * vector[j];
    }
    return vector[0] * product[0] + vector[1] * product[1] +
           vector[2] * product[2] + vector[3] * product[3];
}

double kabsch_rmsd(const std::vector<Vec3>& mobile, const std::vector<Vec3>& reference)
{
    const int n = static_cast<int>(mobile.size());
    if (n == 0 || reference.size() != mobile.size()) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    Vec3 mobile_center{};
    Vec3 reference_center{};
    for (int i = 0; i < n; ++i) {
        mobile_center = mobile_center + mobile[static_cast<std::size_t>(i)];
        reference_center = reference_center + reference[static_cast<std::size_t>(i)];
    }
    mobile_center = mobile_center / n;
    reference_center = reference_center / n;

    double e0 = 0.0;
    double Sxx = 0.0, Sxy = 0.0, Sxz = 0.0;
    double Syx = 0.0, Syy = 0.0, Syz = 0.0;
    double Szx = 0.0, Szy = 0.0, Szz = 0.0;
    for (int i = 0; i < n; ++i) {
        const Vec3 p = mobile[static_cast<std::size_t>(i)] - mobile_center;
        const Vec3 q = reference[static_cast<std::size_t>(i)] - reference_center;
        e0 += norm2(p) + norm2(q);
        Sxx += p.x * q.x; Sxy += p.x * q.y; Sxz += p.x * q.z;
        Syx += p.y * q.x; Syy += p.y * q.y; Syz += p.y * q.z;
        Szx += p.z * q.x; Szy += p.z * q.y; Szz += p.z * q.z;
    }
    std::array<std::array<double, 4>, 4> matrix{};
    matrix[0] = {Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx};
    matrix[1] = {Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz};
    matrix[2] = {Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy};
    matrix[3] = {Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz};
    const double lambda = largest_eigenvalue_4x4(matrix);
    return std::sqrt(std::max(0.0, (e0 - 2.0 * lambda) / n));
}

} // namespace

// Gather the mode-specific backbone atom selection and align it to the stored native coordinates.
double candidate_native_rmsd(const std::vector<Vec3>& coordinates,
                             const NativeReference& native_ref)
{
    if (!native_ref.enabled) return std::numeric_limits<double>::quiet_NaN();
    std::vector<Vec3> mobile;
    mobile.reserve(native_ref.atom_indices.size());
    for (int index : native_ref.atom_indices) {
        mobile.push_back(coordinates[static_cast<std::size_t>(index)]);
    }
    return kabsch_rmsd(mobile, native_ref.coordinates);
}

// Evaluate applicable backbone terms and form the weighted SA objective. Final criteria continue to use the raw
// values retained in Scores rather than the weighted contributions.
Scores score_backbone(const std::vector<Vec3>& coordinates, const State& state, const CoordinateGeometry& geom,
                      const Runtime& core, double ramp)
{
    Scores scores;
    // Kernels return raw term values. The configured weights are applied only
    // when forming scores.total so CSV term columns remain raw diagnostics.
    if (core.compute_cyc) scores.cyc = geom.cyc;
    if (core.compute_rep) scores.rep = fa_rep(coordinates, core);
    if (core.compute_hbond) {
        auto hb = E_hbond(coordinates, core, ramp);
        scores.hbond = hb[0];
        scores.hbond_count = hb[1];
        scores.oversat = hb[2];
    }
    if (core.compute_rama) scores.rama = rama_score_state(state, core);
    if (core.compute_omega) scores.omega = omega_score_state(state, core, coordinates);
    if (core.compute_thioether) scores.thioether = thioether_dihedral_score(coordinates, core);
    if (core.compute_disulfide) {
        auto ds = disulfide_score(coordinates, core, ramp);
        scores.disulfide_ramp = ds[0];
        scores.disulfide = ds[1];
    }
    scores.total = core.weights.cyc * scores.cyc + core.weights.rep * scores.rep +
                   core.weights.hbond * scores.hbond + core.weights.rama * scores.rama +
                   core.weights.omega * scores.omega + core.weights.thioether * scores.thioether +
                   core.weights.disulfide * scores.disulfide_ramp;
    return scores;
}

// Target and RMSD terms are optional objective extensions layered onto the same backbone score.
Scores add_target_scores(Scores scores,
                         double target_rep,
                         double target_reward,
                         double rep_weight,
                         double reward_weight)
{
    scores.target_rep = target_rep;
    scores.target_reward = target_reward;
    scores.total += rep_weight * target_rep + reward_weight * target_reward;
    return scores;
}

Scores add_rmsd_score(Scores scores, double rmsd, double rmsd_weight)
{
    scores.rmsd = rmsd;
    scores.total += rmsd_weight * rmsd;
    return scores;
}

// Report all failed final checks in one pass so results.csv directly identifies what requires tuning. A value equal
// to a maximum threshold passes; only strictly larger values fail.
std::vector<std::string> failed_criteria(
    const Scores& scores,
    const Runtime& core,
    std::optional<TargetCriterionState> target,
    std::optional<double> rmsd_maximum)
{
    std::vector<std::string> failed;
    if (scores.cyc > core.criteria.cyc) failed.push_back("cyc");
    const double repulsion = target ? scores.rep + scores.target_rep : scores.rep;
    if (repulsion > core.criteria.rep) {
        failed.push_back(target ? "rep_plus_target_rep" : "rep");
    }
    if (scores.rama > core.criteria.rama) failed.push_back("rama");
    if (scores.hbond_count < core.criteria.hbond_count) failed.push_back("hbond_count");
    if (scores.oversat > core.criteria.oversat) failed.push_back("oversat");
    if (scores.disulfide > core.criteria.disulfide) failed.push_back("disulfide");
    if (target && target->enforce) {
        if (target->target_count <= 0 ||
            static_cast<double>(target->contacts_above_threshold) /
                    static_cast<double>(target->target_count) <=
                target->required_contact_fraction) {
            failed.push_back("target_contact_fraction");
        }
    }
    if (rmsd_maximum && scores.rmsd > *rmsd_maximum) failed.push_back("rmsd");
    return failed;
}

bool satisfies_criteria(
    const Scores& scores,
    const Runtime& core,
    std::optional<TargetCriterionState> target,
    std::optional<double> rmsd_maximum)
{
    return failed_criteria(scores, core, target, rmsd_maximum).empty();
}
} // namespace cc
