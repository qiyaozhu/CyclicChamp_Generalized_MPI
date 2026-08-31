// Declares the single-trajectory simulated-annealing engine shared by all workflow modes. Mode-specific
// initialization and optional target/RMSD evaluators feed the same full-chain Metropolis search.
#pragma once

#include "types.hpp"

namespace cc {

struct TargetSamplingContext;
struct RigidPose;

TrajectoryResult run_trajectory(int trajectory_id,
                                const Config& config,
                                const Model& model,
                                const Runtime& core,
                                const TargetSamplingContext* target = nullptr);
TrajectoryResult run_perturbation_trajectory(int trajectory_id,
                                             const Config& config,
                                             const Model& model,
                                             const Runtime& core,
                                             const NativeReference& native_ref,
                                             const State& native_state,
                                             const TargetSamplingContext* target = nullptr,
                                             const RigidPose* native_pose = nullptr);

} // namespace cc
