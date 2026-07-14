// Score aggregation across the individual raw energy kernels.
#include "scoring.hpp"

#include "kernel_functions/disulfide.hpp"
#include "kernel_functions/hbond.hpp"
#include "kernel_functions/omega.hpp"
#include "kernel_functions/rama.hpp"
#include "kernel_functions/repulsion.hpp"
#include "kernel_functions/thioether.hpp"

namespace cc {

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
    scores.total = core.weights[0] * scores.cyc + core.weights[1] * scores.rep + core.weights[2] * scores.hbond +
                   core.weights[3] * scores.rama + core.weights[4] * scores.omega +
                   core.weights[5] * scores.thioether + core.weights[6] * scores.disulfide_ramp;
    return scores;
}

Scores score_perturbation_backbone(const std::vector<Vec3>& coordinates,
                                   const State& state,
                                   const CoordinateGeometry& geom,
                                   const Runtime& core,
                                   double ramp,
                                   double rmsd,
                                   double rmsd_weight)
{
    Scores scores;
    if (core.compute_cyc) scores.cyc = geom.cyc;
    if (core.compute_rep) scores.rep = fa_rep(coordinates, core);
    if (core.compute_omega) scores.omega = omega_score_state(state, core, coordinates);
    if (core.compute_thioether) scores.thioether = thioether_dihedral_score(coordinates, core);
    if (core.compute_disulfide) {
        auto ds = disulfide_score(coordinates, core, ramp);
        scores.disulfide_ramp = ds[0];
        scores.disulfide = ds[1];
    }
    scores.rmsd = rmsd;
    scores.total = core.weights[0] * scores.cyc + core.weights[1] * scores.rep +
                   core.weights[4] * scores.omega + core.weights[5] * scores.thioether +
                   core.weights[6] * scores.disulfide_ramp + rmsd_weight * scores.rmsd;
    return scores;
}

bool satisfies_criteria(const Scores& scores, const Runtime& core)
{
    return scores.cyc <= core.criteria.cyc && scores.rep <= core.criteria.rep &&
           scores.rama <= core.criteria.rama && scores.hbond_count >= core.criteria.hbond_count &&
           scores.oversat <= core.criteria.oversat && scores.disulfide <= core.criteria.disulfide;
}

bool satisfies_perturbation_criteria(const Scores& scores, const Runtime& core, double rmsd_threshold)
{
    return scores.cyc <= core.criteria.cyc && scores.rep <= core.criteria.rep &&
           scores.rmsd <= rmsd_threshold && scores.disulfide <= core.criteria.disulfide;
}
} // namespace cc
