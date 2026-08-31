// Defines the lightweight vector and matrix types shared by geometry, scoring, and configuration code.
// Arithmetic-heavy operations live in utility.cpp so these data types remain simple value containers.
#pragma once

#include <array>

namespace cc {

constexpr double kPi = 3.141592653589793238462643383279502884;
struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

struct Mat3 {
    std::array<double, 9> m{};
};

} // namespace cc
