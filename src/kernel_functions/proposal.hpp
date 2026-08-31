// Declares torsion-state initialization and simulated-annealing proposal moves. De novo states follow allowed
// Rama and cis/trans regions, whereas native perturbation preserves extracted torsions and moves omegas freely.
#pragma once

#include "types.hpp"
#include "utility.hpp"

#include <span>

namespace cc {

// De novo omega-basin metadata; native perturbation records it for diagnostics but does not enforce it.
struct OmegaClamp {
    double omega = 0.0;
    double target = 0.0;
    double bound = 0.0;
};

// Policy switches let one proposal implementation serve constrained de novo and score-guided perturbation modes.
enum class RamaProposalPolicy {
    EnforceAllowed,
    ScoreOnly,
};

enum class OmegaProposalPolicy {
    EnforceBounds,
    Unconstrained,
};

// State initialization paths and scheduled SA move entry points.
State initialize_state(const Runtime& core, Rng& rng);
State native_state_from_reference(const NativeReference& native_ref, const Runtime& core);
State initialize_perturbed_state(const State& native_state,
                                 const Runtime& core,
                                 double perturb_deg,
                                 Rng& rng,
                                 bool perturb_thioether = false);
State propose_state_move(const State& state,
                         const Runtime& core,
                         int step_index,
                         Rng& rng,
                         RamaProposalPolicy rama_policy = RamaProposalPolicy::EnforceAllowed,
                         OmegaProposalPolicy omega_policy = OmegaProposalPolicy::EnforceBounds);
State propose_residue_torsion_move(const State& state,
                                   const Runtime& core,
                                   std::span<const int> residues,
                                   double phi_psi_radius,
                                   double omega_threshold,
                                   double omega_nsub_threshold,
                                   Rng& rng);
OmegaClamp clamp_omega_to_allowed(double omega, bool is_nsub, bool is_pro);

} // namespace cc
