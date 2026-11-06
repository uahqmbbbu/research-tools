module;

#include <array>
#include <cmath>

export module base.geometry;

namespace base {

export struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr auto operator+=(const Vec3 &other) -> Vec3 & {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }

    constexpr auto operator-=(const Vec3 &other) -> Vec3 & {
        x -= other.x;
        y -= other.y;
        z -= other.z;
        return *this;
    }

    constexpr auto operator*=(double factor) -> Vec3 & {
        x *= factor;
        y *= factor;
        z *= factor;
        return *this;
    }
};

export constexpr auto operator+(Vec3 lhs, const Vec3 &rhs) -> Vec3 {
    return lhs += rhs;
}

export constexpr auto operator-(Vec3 lhs, const Vec3 &rhs) -> Vec3 {
    return lhs -= rhs;
}

export constexpr auto operator*(Vec3 value, double factor) -> Vec3 {
    return value *= factor;
}

export constexpr auto operator*(double factor, Vec3 value) -> Vec3 {
    return value *= factor;
}

export constexpr auto SquaredDistance(const Vec3 &lhs, const Vec3 &rhs)
    -> double {
    const auto delta = lhs - rhs;
    return delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
}

export auto Distance(const Vec3 &lhs, const Vec3 &rhs) -> double {
    return std::sqrt(SquaredDistance(lhs, rhs));
}

export using UnitCell = std::array<double, 6>;

} // namespace base
