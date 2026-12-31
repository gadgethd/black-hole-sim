#pragma once

// Page & Thorne (1974) zero-torque Kerr thin disk. Radii in GM/c^2,
// signed spin a = Jc/(GM^2), gas rotating in the positive phi direction.
// See docs/radiance-research.md for the derivation, units and limitations.

#include <algorithm>
#include <array>
#include <cmath>
#include "orbit.hpp"

namespace disk {

namespace detail {

// Stable near a = +1 where the usual quartic has significant cancellation.
inline double stability(double x, double a) {
    const double y = x - 1.0, b = 1.0 - a;
    return y*y*y*(y + 4.0) - b*(8.0*y + 2.0 + 3.0*b);
}

inline double cubic(double x, double a) {
    const double y = x - 1.0;
    return y*y*(x + 2.0) - 2.0*(1.0 - a);
}

inline double integrand(double x, double a) {
    return stability(x, a) / (x * cubic(x, a));
}

// Integrate a single smooth interval using eight Gauss-Legendre nodes.
inline double panel(double x0, double x1, double a) {
    constexpr double nodes[] = {0.1834346424956498, 0.5255324099163290,
                                0.7966664774136267, 0.9602898564975363};
    constexpr double weights[] = {0.3626837833783620, 0.3137066458778873,
                                  0.2223810344533745, 0.1012285362903763};
    const double center = (x0 + x1)*0.5, half = (x1 - x0)*0.5;
    double sum = 0.0;
    for (int i = 0; i < 4; ++i) {
        const double dx = nodes[i]*half;
        sum += weights[i]*(integrand(center - dx, a) + integrand(center + dx, a));
    }
    return sum*half;
}

// Limit panel widths close to the photon orbit, especially at high spin.
inline double integrate(double x0, double x1, double a) {
    double result = 0;
    while (x0 < x1) {
        const double step = a == 1.0 ? x0*0.25 : (x0 - 1.0)*0.25;
        const double end = std::min(x1, x0 + step);
        result += panel(x0, end, a);
        x0 = end;
    }
    return result;
}

inline double profile(double integral, double x, double a) {
    const double r = x*x;
    return std::max(0.0, integral / (r*r*cubic(x, a)));
}

} // namespace detail

// Keep the source's inner edge consistent with the orbital mechanics lab.
using orbit::isco;

// Dimensionless ONE-face flux Q. Physical F = 3 Mdot c^2 Q / (8 pi r_g^2).
// The application restricts spins to subextremal Kerr.
inline double flux(double r, double a) {
    if (std::abs(a) > 1 || !std::isfinite(r)) return 0;
    const double inner = isco(a);
    if (r <= inner) return 0;
    const double x = std::sqrt(r);
    return detail::profile(detail::integrate(std::sqrt(inner), x, a), x, a);
}

struct DiskTable {
    static constexpr int size = 4096;
    std::array<float, size> values{};
    double inner = 0, outer = 0;
    double peak = 0, peak_r = 0;
    double inv_dx = 0;

    // The GPU uses the same linear interpolation on a uniform sqrt(r) grid.
    double sample(double r) const {
        if (r <= inner || r > outer) return 0;
        const double u = std::clamp((std::sqrt(r)-std::sqrt(inner))*inv_dx,
                                    0.0, double(size-1));
        const int i = std::min(int(u), size-2);
        return values[i] + (u-i)*(double(values[i+1]) - values[i]);
    }
};

inline DiskTable make_table(double a, double outer_radius) {
    DiskTable table;
    if (!std::isfinite(a) || std::abs(a) > 1) return table;
    table.inner = table.peak_r = isco(a);
    table.outer = outer_radius;
    if (outer_radius <= table.inner || !std::isfinite(outer_radius)) return table;
    const double base = std::sqrt(table.inner);
    const double dx = (std::sqrt(outer_radius) - base)/(DiskTable::size-1);
    table.inv_dx = 1.0 / dx;
    double previous = base, integral = 0.0;
    for (int i = 1; i < DiskTable::size; ++i) {
        const double x = base + i*dx;
        integral += detail::integrate(previous, x, a);
        const double q = detail::profile(integral, x, a);
        table.values[i] = static_cast<float>(q);
        if (q > table.peak) {
            table.peak = q;
            table.peak_r = x*x;
        }
        previous = x;
    }
    return table;
}

// Ideal binding-energy efficiency, ignoring returning and captured light.
inline double efficiency(double a) {
    return 1.0 - std::sqrt(1.0 - 2.0/(3.0*isco(a)));
}

// Effective temperature in kelvin for a local Q. The Eddington fraction
// is eta Mdot c^2 / L_Edd and L_Edd assumes fully ionized hydrogen.
inline double temperature(double q, double mass_solar, double eddington_fraction, double a) {
    constexpr double c = orbit::c;
    constexpr double mp = 1.67262192595e-27, sigma_T = 6.6524587051e-29;
    constexpr double sigma_SB = 5.67037441918443e-8;
    if (mass_solar <= 0 || eddington_fraction <= 0 || q <= 0 || std::abs(a) > 1) return 0;
    const double rg = orbit::massMeters(mass_solar);
    const double surface_flux = 1.5 * mp * c*c*c / (sigma_T * rg)
                              * (eddington_fraction / efficiency(a)) * q;
    return std::sqrt(std::sqrt(surface_flux / sigma_SB));
}

// Full disk estimate, independent of the displayed outer radius. For a
// cached finite disk use temperature(table.peak, mass, fraction, a).
inline double peak_temperature(double mass_solar, double eddington_fraction, double a) {
    return temperature(make_table(a, 2.0*isco(a)).peak, mass_solar, eddington_fraction, a);
}

} // namespace disk
