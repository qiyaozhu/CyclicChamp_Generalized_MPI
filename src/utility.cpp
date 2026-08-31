// Implements shared string, geometry, random-number, and validation helpers. These routines define numerical
// conventions used throughout the code, including torsions, angle wrapping, and internal-coordinate extension.
#include "utility.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace cc {

// Text normalization and unit/periodic arithmetic shared by parsing and statistical-table lookup.
std::string upper(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

std::string trim(const std::string& s)
{
    const auto begin = s.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return "";
    const auto end = s.find_last_not_of(" \t\r\n");
    return s.substr(begin, end - begin + 1);
}

std::vector<std::string> split_words(const std::string& s)
{
    std::istringstream in(s);
    std::vector<std::string> words;
    std::string word;
    while (in >> word) words.push_back(word);
    return words;
}

double deg2rad(double degrees) { return degrees * kPi / 180.0; }
double rad2deg(double radians) { return radians * 180.0 / kPi; }

double positive_mod(double x, double m)
{
    double r = std::fmod(x, m);
    if (r < 0) r += m;
    return r;
}

int mod_int(long long x, int n)
{
    long long r = x % n;
    if (r < 0) r += n;
    return static_cast<int>(r);
}

// Lightweight vector and matrix operations support internal-coordinate transforms without external linear algebra.
Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
Vec3 operator/(const Vec3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }

double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

Vec3 cross(const Vec3& a, const Vec3& b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double norm2(const Vec3& a) { return dot(a, a); }
double norm(const Vec3& a) { return std::sqrt(norm2(a)); }

Vec3 normalized(const Vec3& a)
{
    const double n = norm(a);
    if (n == 0.0) return {};
    return a / n;
}

Mat3 identity()
{
    Mat3 m;
    m.m = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    return m;
}

double mat_at(const Mat3& a, int r, int c) { return a.m[static_cast<std::size_t>(r * 3 + c)]; }
double& mat_at(Mat3& a, int r, int c) { return a.m[static_cast<std::size_t>(r * 3 + c)]; }

Mat3 mat_mul(const Mat3& a, const Mat3& b)
{
    Mat3 out;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            double v = 0.0;
            for (int k = 0; k < 3; ++k) v += mat_at(a, r, k) * mat_at(b, k, c);
            mat_at(out, r, c) = v;
        }
    }
    return out;
}

Mat3 mat_transpose(const Mat3& a)
{
    Mat3 out;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            mat_at(out, r, c) = mat_at(a, c, r);
        }
    }
    return out;
}

Vec3 mat_col(const Mat3& a, int c)
{
    return {mat_at(a, 0, c), mat_at(a, 1, c), mat_at(a, 2, c)};
}

Mat3 T(double angle)
{
    Mat3 t{};
    const double c = std::cos(kPi - angle);
    const double s = std::sin(kPi - angle);
    t.m = {c, -s, 0, s, c, 0, 0, 0, 1};
    return t;
}

Mat3 R(double angle)
{
    Mat3 r{};
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    r.m = {1, 0, 0, 0, c, -s, 0, s, c};
    return r;
}

// Geometry conventions are centralized here: torsions use a signed atan2 definition, and kinematic_chain extends
// three known atoms by a fixed bond length, bond angle, and dihedral.
double safe_acos(double x)
{
    return std::acos(std::min(1.0, std::max(-1.0, x)));
}

double torsion(const Vec3& p1, const Vec3& p2, const Vec3& p3, const Vec3& p4, bool negate)
{
    const Vec3 b1 = p2 - p1;
    const Vec3 b2 = p3 - p2;
    const Vec3 b3 = p4 - p3;
    const Vec3 n1 = normalized(cross(b1, b2));
    const Vec3 n2 = normalized(cross(b2, b3));
    const Vec3 m = cross(n1, normalized(b2));
    const double x = dot(n1, n2);
    const double y = dot(m, n2);
    const double value = std::atan2(y, x);
    return negate ? -value : value;
}

Vec3 kinematic_chain(const Vec3& p1, const Vec3& p2, const Vec3& p3, double l, double ba, double da)
{
    Vec3 x = normalized(p2 - p1);
    const Vec3 v = p3 - p2;
    const double v_norm = norm(v);
    const double vx = dot(v, x);
    Vec3 y = v - x * vx;
    const double y_norm = norm(y);
    if (v_norm == 0.0 || y_norm == 0.0) return p3;
    y = y / y_norm;
    const Vec3 z = cross(x, y);

    const double cos_theta = -vx / v_norm;
    const double sin_theta = y_norm / v_norm;
    const double cos_ba = std::cos(ba);
    const double sin_ba = std::sin(ba);
    const double cos_da = std::cos(da);
    const double sin_da = std::sin(da);

    const double tx = l * (cos_theta * cos_ba - sin_theta * sin_ba * cos_da);
    const double ty = -l * (sin_theta * cos_ba + cos_theta * sin_ba * cos_da);
    const double tz = l * sin_ba * sin_da;
    return p3 + x * tx + y * ty + z * tz;
}

// Smooth scoring primitives and common validation/default helpers.
double soft_square(double x)
{
    return x <= 1.0 ? x : x * x;
}

void require(bool condition, const std::string& message)
{
    if (!condition) throw Error(message);
}

double optional_or(const std::optional<double>& value, double fallback)
{
    return value ? *value : fallback;
}

int optional_or(const std::optional<int>& value, int fallback)
{
    return value ? *value : fallback;
}

double polyval(const std::array<double, 10>& c, double x)
{
    double y = 0.0;
    for (double a : c) y = y * x + a;
    return y;
}

double fade(double x, const std::array<double, 4>& I)
{
    const double a = I[0], b = I[1], c = I[2], d = I[3];
    if (x <= a) return 0.0;
    if (x <= b) {
        const double z = (x - a) / (b - a);
        return -2.0 * z * z * z + 3.0 * z * z;
    }
    if (x <= c) return 1.0;
    if (x <= d) {
        const double z = (x - c) / (d - c);
        return 2.0 * z * z * z - 3.0 * z * z + 1.0;
    }
    return 0.0;
}

double angular_difference(double a, double b)
{
    return positive_mod(a - b + 180.0, 360.0) - 180.0;
}

// Output escaping and periodic angle normalization preserve canonical diagnostics.
std::string csv_escape(const std::string& text)
{
    if (text.find_first_of(",\"\n\r") == std::string::npos) return text;
    std::string out = "\"";
    for (char c : text) {
        if (c == '"') out += "\"\"";
        else out += c;
    }
    out += '"';
    return out;
}

double wrap_angle(double angle)
{
    return positive_mod(angle + kPi, kTwoPi) - kPi;
}

// Stable integer mixing assigns independent deterministic random streams to trajectories and initialization modes.
std::uint64_t derive_trajectory_seed(std::uint64_t global_seed, int trajectory_id)
{
    std::uint64_t x = global_seed ^ (0x9e3779b97f4a7c15ULL * static_cast<std::uint64_t>(trajectory_id));
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

std::uint64_t derive_stream_trajectory_seed(std::uint64_t global_seed, int trajectory_id, std::uint64_t stream_id)
{
    if (stream_id == 0) return derive_trajectory_seed(global_seed, trajectory_id);
    std::uint64_t mixed_seed = global_seed ^ (0xd1b54a32d192ed03ULL * (stream_id + 0x9e3779b97f4a7c15ULL));
    mixed_seed ^= mixed_seed >> 29;
    mixed_seed *= 0x94d049bb133111ebULL;
    mixed_seed ^= mixed_seed >> 32;
    return derive_trajectory_seed(mixed_seed, trajectory_id);
}

} // namespace cc
