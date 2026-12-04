module;

#include <cmath>

export module nonbonded;

import base.geometry;

namespace nonbonded {

export struct EnergyForce {
    double energy = 0.0;
    base::Vec3 force_a;
    base::Vec3 force_b;
};

export auto ComputeCoulombinAU(double qa, double qb, const base::Vec3 &posa,
                               const base::Vec3 &posb) -> EnergyForce {
    const auto delta = posa - posb;
    const double r2 = delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;

    const double energy = qa * qb / std::sqrt(r2);
    const double force_scale = energy / r2;
    return {
        .energy = energy,
        .force_a = delta * force_scale,
        .force_b = delta * -force_scale,
    };
}

export auto ComputeLJinAU(double lj3, double lj4, const base::Vec3 &posa,
                          const base::Vec3 &posb) -> EnergyForce {
    const auto delta = posa - posb;
    const double r2 = delta.x * delta.x + delta.y * delta.y + delta.z * delta.z;
    const double r2inv = 1.0 / r2;
    const double r6inv = r2inv * r2inv * r2inv;

    const double energy = r6inv * (lj3 * r6inv - lj4);
    const double force_scale = r6inv * (12.0 * lj3 * r6inv - 6.0 * lj4) * r2inv;
    return {
        .energy = energy,
        .force_a = delta * force_scale,
        .force_b = delta * -force_scale,
    };
}

} // namespace nonbonded
