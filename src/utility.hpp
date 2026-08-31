// Declares shared string, geometry, random-number, and validation helpers. These small operations provide
// consistent numerical conventions, especially for angle wrapping and internal-coordinate construction.
#pragma once

#include "types.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace cc {

inline constexpr double kTwoPi = 2.0 * kPi;

// Shared validation error and deterministic SplitMix-style random-number stream.
struct Error : public std::runtime_error {
    explicit Error(const std::string& message) : std::runtime_error(message) {}
};

struct Rng {
    std::uint64_t state;

    explicit Rng(std::uint64_t seed) : state(seed ? seed : 0x9e3779b97f4a7c15ULL) {}

    std::uint64_t next_u64()
    {
        std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    double uniform()
    {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }

    int uniform_int(int n)
    {
        if (n <= 0) throw Error("uniform_int requires positive upper bound");
        return static_cast<int>(uniform() * static_cast<double>(n));
    }
};

// Text and periodic-number helpers.
std::string upper(std::string s);
std::string trim(const std::string& s);
std::vector<std::string> split_words(const std::string& s);
double deg2rad(double degrees);
double rad2deg(double radians);
double positive_mod(double x, double m);
int mod_int(long long x, int n);

// Vector and matrix operations used by coordinate construction and pose transforms.
Vec3 operator+(const Vec3& a, const Vec3& b);
Vec3 operator-(const Vec3& a, const Vec3& b);
Vec3 operator*(const Vec3& a, double s);
Vec3 operator/(const Vec3& a, double s);
double dot(const Vec3& a, const Vec3& b);
Vec3 cross(const Vec3& a, const Vec3& b);
double norm2(const Vec3& a);
double norm(const Vec3& a);
Vec3 normalized(const Vec3& a);

Mat3 identity();
double mat_at(const Mat3& a, int r, int c);
double& mat_at(Mat3& a, int r, int c);
Mat3 mat_mul(const Mat3& a, const Mat3& b);
Mat3 mat_transpose(const Mat3& a);
Vec3 mat_col(const Mat3& a, int c);
Mat3 T(double angle);
Mat3 R(double angle);

// Geometry, smooth scoring, validation, output, and reproducible-seed utilities.
double safe_acos(double x);
double torsion(const Vec3& p1, const Vec3& p2, const Vec3& p3, const Vec3& p4, bool negate = false);
Vec3 kinematic_chain(const Vec3& p1, const Vec3& p2, const Vec3& p3, double l, double ba, double da);
double soft_square(double x);
void require(bool condition, const std::string& message);
double optional_or(const std::optional<double>& value, double fallback);
int optional_or(const std::optional<int>& value, int fallback);
double wrap_angle(double angle);
std::uint64_t derive_trajectory_seed(std::uint64_t global_seed, int trajectory_id);
std::uint64_t derive_stream_trajectory_seed(std::uint64_t global_seed, int trajectory_id, std::uint64_t stream_id);
double polyval(const std::array<double, 10>& c, double x);
double fade(double x, const std::array<double, 4>& I);
double angular_difference(double a, double b);
std::string csv_escape(const std::string& text);

} // namespace cc
