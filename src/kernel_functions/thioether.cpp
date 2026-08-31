// Evaluates three coupled dihedrals spanning the C-terminal cysteine and thioether linker. A fitted periodic
// basis returns lower energy for combinations represented in the reference thioether geometry distribution.
#include "thioether.hpp"

#include "utility.hpp"

#include <cmath>

namespace cc {

// The fitted Fourier expansion is split into neighboring torsion pairs (X1, X2) and (X2, X3), allowing the
// central linker torsion to couple the two sides without a prohibitively large four-dimensional table.
double thioether_dihedral_score(const std::vector<Vec3>& coordinates, const Runtime& core)
{
    const int r = core.thioether_res;
    const Vec3 N = coordinates[static_cast<std::size_t>(core.N[0])];
    const Vec3 CO = coordinates[static_cast<std::size_t>(core.linker_CO)];
    const Vec3 CP2 = coordinates[static_cast<std::size_t>(core.linker_CP2)];
    const Vec3 S = coordinates[static_cast<std::size_t>(core.SG[r])];
    const Vec3 CB = coordinates[static_cast<std::size_t>(core.CB[r])];
    const Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
    const double X1 = torsion(S, CP2, CO, N, true);
    const double X2 = torsion(CO, CP2, S, CB, true);
    const double X3 = torsion(CP2, S, CB, CA, true);
    const auto& pot = core.thioether_potential;
    double value = pot.beta.at(0) + pot.y_mean;
    std::size_t i = 1;
    for (int k1 = 0; k1 <= pot.K12; ++k1) {
        for (int k2 = 0; k2 <= pot.K12; ++k2) {
            if (k1 == 0 && k2 == 0) continue;
            const double phase = k1 * X1 + k2 * X2;
            value += std::cos(phase) * pot.beta.at(i) + std::sin(phase) * pot.beta.at(i + 1);
            i += 2;
        }
    }
    for (int k2 = 0; k2 <= pot.K23; ++k2) {
        for (int k3 = 0; k3 <= pot.K23; ++k3) {
            if (k2 == 0 && k3 == 0) continue;
            const double phase = k2 * X2 + k3 * X3;
            value += std::cos(phase) * pot.beta.at(i) + std::sin(phase) * pot.beta.at(i + 1);
            i += 2;
        }
    }
    return value;
}
} // namespace cc
