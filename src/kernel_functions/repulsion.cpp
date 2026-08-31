// Evaluates internal peptide steric clashes using a repulsive Lennard-Jones-style model. Bonded-neighbor exclusions,
// softened four-bond interactions, and a linear short-range continuation keep the score stable during rough SA moves.
#include "repulsion.hpp"

#include "utility.hpp"

#include <cmath>

namespace cc {

namespace {
// Residue-pair CA distances provide a cheap broad-phase filter before individual nonbonded atom pairs are scored.
// The optional atom mask uses the identical kernel for placement fragments without maintaining a second model.
double fa_rep_impl(const std::vector<Vec3>& coordinates,
                   const Runtime& core,
                   std::span<const unsigned char> atom_mask)
{
    const bool filtered = !atom_mask.empty();
    if (filtered) require(atom_mask.size() == coordinates.size(), "Repulsion atom mask size mismatch");

    const RepulsionPacked& rep = core.rep;
    if (rep.n_pairs == 0) return 0.0;
    std::vector<unsigned char> group_active(static_cast<std::size_t>(rep.n_groups), 1);
    for (int g = 0; g < rep.n_groups; ++g) {
        if (rep.group_ca1[g] >= 0) {
            const Vec3 d = coordinates[static_cast<std::size_t>(rep.group_ca1[g])] -
                           coordinates[static_cast<std::size_t>(rep.group_ca2[g])];
            group_active[static_cast<std::size_t>(g)] =
                static_cast<unsigned char>((std::abs(d.x) + std::abs(d.y) + std::abs(d.z)) <= rep.threshold);
        }
    }
    double score = 0.0;
    for (int p = 0; p < rep.n_pairs; ++p) {
        if (filtered && (!atom_mask[static_cast<std::size_t>(rep.a1[p])] ||
                         !atom_mask[static_cast<std::size_t>(rep.a2[p])])) continue;
        if (!group_active[static_cast<std::size_t>(rep.group_id[p])]) continue;
        const Vec3 d = coordinates[static_cast<std::size_t>(rep.a1[p])] - coordinates[static_cast<std::size_t>(rep.a2[p])];
        const double d2 = norm2(d);
        if (d2 <= rep.linear_cutoff2[static_cast<std::size_t>(p)]) {
            score += rep.weighted_linear_m[static_cast<std::size_t>(p)] * std::sqrt(d2) +
                     rep.weighted_linear_b[static_cast<std::size_t>(p)];
        } else if (d2 <= rep.sigma2[static_cast<std::size_t>(p)]) {
            const double ratio2 = rep.sigma2[static_cast<std::size_t>(p)] / d2;
            const double ratio6 = ratio2 * ratio2 * ratio2;
            score += rep.weighted_epsilon[static_cast<std::size_t>(p)] * (ratio6 * ratio6 - 2.0 * ratio6 + 1.0);
        }
    }
    return score;
}
} // namespace

// Public entry points differ only in whether all modeled atoms or a selected fragment participate.
double fa_rep(const std::vector<Vec3>& coordinates, const Runtime& core)
{
    return fa_rep_impl(coordinates, core, {});
}

double fa_rep_subset(const std::vector<Vec3>& coordinates,
                     const Runtime& core,
                     std::span<const unsigned char> atom_mask)
{
    return fa_rep_impl(coordinates, core, atom_mask);
}
} // namespace cc
