// Internal I/O helpers shared by the sampler and public facade.
#pragma once

#include "cyclicchamp.hpp"

namespace cc {

double candidate_native_rmsd(const std::vector<Vec3>& coordinates, const NativeReference& native_ref);

} // namespace cc
