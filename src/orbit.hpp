#pragma once

// Host-side Kerr mechanics in G = c = M = 1. Angles in radians, theta
// measured from +z. SI appears only at the conversion boundary. See
// docs/plunge-research.md for the observers, signs and domain of validity.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace orbit {

inline constexpr double pi = 3.141592653589793238462643383279502884;
inline constexpr double c = 299792458.0;       // m/s
inline constexpr double solarGM = 1.3271244e20; // IAU 2015 B3, m^3/s^2
inline constexpr double g0 = 9.80665;          // standard gravity, m/s^2
inline constexpr double massMeters(double mSolar) { return mSolar * (solarGM / (c * c)); }
inline constexpr double massKm(double mSolar) { return massMeters(mSolar) * 0.001; }
inline constexpr double massSeconds(double mSolar) { return massMeters(mSolar) / c; }

inline double horizon(double a) { return 1.0 + std::sqrt((1.0 - a) * (1.0 + a)); }
inline double innerHorizon(double a) { return a * a / horizon(a); }
inline double horizonOmega(double a) { return a / (2.0 * horizon(a)); }
inline double staticLimit(double a, double theta) { return horizon(a * std::cos(theta)); }

// Angular speed of a zero-angular-momentum observer, relative to infinity.
inline double frameDrag(double r, double a, double theta = pi * 0.5) {
    const double b = r * r + a * a;
    const double s = a * std::sin(theta);
    return 2.0 * a * r / (b * b - (b - 2.0 * r) * s * s);
}

// Equatorial circles. dir gives the sign of dphi/dt, not the sign of a.
// With signed a and a fixed +phi disc, a < 0 is a retrograde disc.
inline double isco(double a, int dir = 1) {
    const double s = dir * a;
    // The nested radicals lose the leading spin correction near zero.
    // Refine the regular small-spin series using the stability equation.
    if (std::abs(s) < 0.05) {
        double r = 6.0 - s * (4.0 * std::sqrt(2.0 / 3.0) + s * (7.0 / 18.0));
        for (int i=0; i<2; ++i) {
            const double q = std::sqrt(r);
            r -= (r * (r - 6.0) + 8.0 * s * q - 3.0 * s * s) / (2.0 * r - 6.0 + 4.0 * s / q);
        }
        return r;
    }
    const double z1 = 1.0 + std::cbrt((1.0 - s) * (1.0 + s)) *
                           (std::cbrt(1.0 + s) + std::cbrt(1.0 - s));
    const double z2 = std::sqrt(3.0 * s * s + z1 * z1);
    return 3.0 + z2 - std::copysign(std::sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)), s);
}
inline double photon(double a, int dir = 1) {
    if (dir * a == 1.0) return 1.0;
    return 2.0 * (1.0 + std::cos((2.0 / 3.0) * std::acos(-dir * a)));
}
inline double marginallyBound(double a, int dir = 1) {
    return 2.0 - dir * a + 2.0 * std::sqrt(1.0 - dir * a);
}
inline double omega(double r, double a, int dir = 1) {
    return dir / (r * std::sqrt(r) + dir * a);
}
inline double period(double r, double a, int dir = 1) {
    return 2.0 * pi / std::abs(omega(r, a, dir)); // coordinate time in M
}

// Factor the circular-orbit denominator in sqrt(r)-1 near rapid prograde
// spin. The direct expression loses all significant digits close to a=1.
namespace detail {
inline double circularNorm(double r, double q, double s) {
    const double d = (r - 1.0) / (q + 1.0);
    const double f = q < 1.5 ? d * d * (q + 2.0) - 2.0 * (1.0 - s)
                              : q * (r - 3.0) + 2.0 * s;
    return std::sqrt(std::max(0.0, r * q * f));
}
} // namespace detail

// A timelike circular orbit exists only above the corresponding photon
// orbit. The zero factor at the photon orbit is the limiting d(tau)/dt.
inline double properFactor(double r, double a, int dir = 1) {
    if (r <= photon(a, dir)) return 0.0;
    const double q = std::sqrt(r);
    const double s = dir * a;
    return detail::circularNorm(r, q, s) / (r * q + s);
}
inline double energy(double r, double a, int dir = 1) {
    const double q = std::sqrt(r);
    const double s = dir * a;
    if (s == 1.0 && r == 1.0) return 1.0 / std::sqrt(3.0); // limiting ISCO
    if (r <= photon(a, dir)) return std::numeric_limits<double>::quiet_NaN();
    const double d = (r - 1.0) / (q + 1.0);
    return (d * (r + q - 1.0) - (1.0 - s)) / detail::circularNorm(r, q, s);
}
inline double angularMomentum(double r, double a, int dir = 1) {
    const double q = std::sqrt(r);
    const double s = dir * a;
    if (s == 1.0 && r == 1.0) return dir * 2.0 / std::sqrt(3.0);
    if (r <= photon(a, dir)) return std::numeric_limits<double>::quiet_NaN();
    const double d = (r - 1.0) / (q + 1.0);
    const double t = 1.0 - s;
    return dir * (d * (q * r + r + q - 1.0 + 2.0 * t) + t * t) /
           detail::circularNorm(r, q, s);
}

// Coordinate-time epicyclic angular frequencies squared. A negative
// radial value means an unstable orbit, not an oscillation.
inline double radialFrequencySquared(double r, double a, int dir = 1) {
    const double w = omega(r, a, dir);
    return w * w * (1.0 - 6.0 / r + 8.0 * dir * a / (r * std::sqrt(r))
                        - 3.0 * a * a / (r * r));
}
inline double verticalFrequencySquared(double r, double a, int dir = 1) {
    const double w = omega(r, a, dir);
    return w * w * (1.0 - 4.0 * dir * a / (r * std::sqrt(r)) + 3.0 * a * a / (r * r));
}

// Eigenvalues of -R^i_{0j0} in the freely falling rain frame (E=1, L=Q=0).
// Positive means stretching. These are inverse time squared in M units.
struct TidalAxes {
    double stretch, middle, compression; // largest to smallest, signed
};
inline TidalAxes tidalAxes(double r, double a, double theta) {
    const double x = a * std::cos(theta);
    const double y = a * std::sin(theta);
    const double sigma = r * r + x * x;
    const double inv3 = 1.0 / (sigma * sigma * sigma);
    const double real = r * (r * r - 3.0 * x * x) * inv3;
    const double z = y * y / sigma;
    const double split = 3.0 * std::sqrt(real * real + 4.0 * z * (1.0 + z) * inv3);
    return {0.5 * (real + split), -real, 0.5 * (real - split)};
}
inline double tidalStretch(double r, double a, double theta) {
    return tidalAxes(r, a, theta).stretch;
}
inline double tidesG(double r, double a, double theta, double mSolar, double lengthM = 2.0) {
    const double tg = massSeconds(mSolar);
    return lengthM * tidalStretch(r, a, theta) / (tg * tg * g0);
}

// x+iy = (r+ia) sin(theta) exp(i phi), z = r cos(theta).
// ut, ur and uphi are derivatives with respect to proper time, in
// ingoing Kerr-Schild coordinates. Nothing is singular at r+.
struct FallState {
    double r, theta, phi, tau, tKS;
    double reception; // elapsed reception time of THIS outgoing principal ray
    double shift;     // received/emitted frequency, zero if no signal escapes
    double stretch;   // multiply by length / massSeconds^2 for m/s^2
    double ur, uphi, ut;
    bool outside;
};

// Integrate in radius instead of stepping blindly in time. The three
// monotone-path quadratures have no 1/Delta poles, even inside r+.
// Prefix integrals make scrubbing independent of playback frame rate.
class Plunge {
    struct Integrals { double tau, tKS, phi; };
    struct Knot { double r; Integrals value; };
    static constexpr int intervals = 128;
    std::array<Knot, intervals + 1> knots_{};
    double r0_, a_, theta_, x2_, rp_, rm_, stop_, crossing_;

    Integrals advance(Integrals initial, double outer, double inner) const {
        // Eight-point Gauss-Legendre on [inner, outer]. Integrands are
        // smooth on the positive-r domain including at both horizons.
        constexpr double nodes[] = {0.183434642495649805, 0.525532409916328986,
                                    0.796666477413626740, 0.960289856497536232};
        constexpr double weights[] = {0.362683783378361983, 0.313706645877887287,
                                      0.222381034453374471, 0.101228536290376259};
        const double h = 0.5 * (outer - inner), mid = inner + h;
        double tau = 0.0, extra = 0.0, phi = 0.0;
        for (int j = 0; j < 4; ++j) {
            for (int sign : {-1, 1}) {
                const double r = mid + sign * h * nodes[j];
                const double b = r * r + a_ * a_;
                const double v = std::sqrt(2.0 * r / b);
                const double w = weights[j] / (1.0 + v);
                tau += weights[j] * (r * r + x2_) / (b * v);
                extra += w * v;
                phi -= w * a_ / b;
            }
        }
        return {initial.tau + h * tau, initial.tKS + h * (tau + extra),
                initial.phi + h * phi};
    }

    Integrals path(double r) const {
        if (r >= r0_) return {};
        if (r <= stop_) return knots_.back().value;
        const auto upper = std::lower_bound(knots_.begin(), knots_.end(), r,
            [](const Knot& k, double radius) { return k.r > radius; });
        const auto& prev = *(upper - 1);
        return advance(prev.value, prev.r, r);
    }

    // The common light-travel time to infinity cancels. x measures the
    // logarithm of the horizon gap, log((r0-r+)/(r-r+)). Rewriting with
    // log1p avoids subtracting two large logarithms at high spin.
    double arrival(double tKS, double x, double gap) const {
        const double d = rp_ - rm_;
        const double distance = -(r0_ - rp_) * std::expm1(-x);
        const double logRatio = (x < 32.0)
            ? std::log1p(d * std::expm1(x) / (r0_ - rm_))
            : x + std::log((d + gap) / (r0_ - rm_));
        return tKS + distance + 4.0 * (x + (rm_ / d) * logRatio);
    }

    double redshift(double r, double gap) const {
        const double b = r * r + a_ * a_;
        return gap * (gap + (rp_ - rm_)) / (b * (1.0 + std::sqrt(2.0 * r / b)));
    }

public:
    // Ideal test observer. For Kerr we stay above the inner (Cauchy)
    // horizon. The radius floor is a numerical guard, not new physics.
    static constexpr double radiusFloor = 0.05;
    explicit Plunge(double r0, double a, double theta)
        : r0_(r0), a_(a), theta_(theta), rp_(horizon(a)), rm_(innerHorizon(a)) {
        if (!(std::abs(a) < 1.0 && r0 > rp_ && std::isfinite(r0)
              && theta >= 0.0 && theta <= pi))
            throw std::invalid_argument("Plunge requires |a| < 1, r0 > r+ and 0 <= theta <= pi");
        const double x = a * std::cos(theta);
        x2_ = x * x;
        stop_ = std::max(radiusFloor, rm_ + std::min(0.001, 0.1 * (rp_ - rm_)));
        const double step = std::log(stop_ / r0_) / intervals;
        knots_[0] = {r0_, {}};
        for (int i = 1; i <= intervals; ++i) {
            const auto& prev = knots_[i - 1];
            const double r = i == intervals ? stop_ : r0_ * std::exp(step * i);
            knots_[i] = {r, advance(prev.value, prev.r, r)};
        }
        crossing_ = path(rp_).tau;
    }

    double duration() const { return knots_.back().value.tau; }
    double horizonTau() const { return crossing_; }
    double startRadius() const { return r0_; }
    double stopRadius() const { return stop_; }
    double spin() const { return a_; }
    double theta() const { return theta_; }

    FallState atRadius(double radius) const {
        const double r = std::isnan(radius) ? r0_ : std::clamp(radius, stop_, r0_);
        const auto w = path(r);
        const double b = r * r + a_ * a_;
        const double sigma = r * r + x2_;
        const double v = std::sqrt(2.0 * r / b);
        const double gap = r - rp_;
        const double u = gap > 0.0 ? arrival(w.tKS, std::log1p((r0_ - r) / gap), gap)
                                   : std::numeric_limits<double>::infinity();
        return {r, theta_, w.phi, w.tau, w.tKS, u, gap > 0.0 ? redshift(r, gap) : 0.0,
                tidalStretch(r, a_, theta_), -b * v / sigma,
                -a_ * v / (sigma * (1.0 + v)), 1.0 + 2.0 * r / (sigma * (1.0 + v)),
                gap > 0.0};
    }

    FallState atTau(double tau) const {
        if (!(tau > 0.0)) return atRadius(r0_);
        if (tau >= duration()) return atRadius(stop_);
        if (tau == crossing_) return atRadius(rp_);
        const auto second = std::lower_bound(knots_.begin(), knots_.end(), tau,
            [](const Knot& k, double target) { return k.value.tau < target; });
        const auto& first = *(second - 1);
        const double u = (tau - first.value.tau) / (second->value.tau - first.value.tau);
        double r = first.r + (second->r - first.r) * u;
        for (int iter = 0; iter < 5; ++iter) {
            const double error = advance(first.value, first.r, r).tau - tau;
            const double dr = error * std::sqrt(2.0 * r * (r * r + a_ * a_)) / (r * r + x2_);
            const double next = std::clamp(r + dr, second->r, first.r);
            if (r == next) break;
            r = next;
        }
        if (tau < crossing_) r = std::max(r, std::nextafter(rp_, r0_));
        else r = std::min(r, std::nextafter(rp_, stop_));
        return atRadius(r);
    }

    // What the synchronized distant receivers actually see at an elapsed
    // observation time. No finite time can receive a horizon-crossing ray.
    FallState atReception(double elapsed) const {
        if (!(elapsed > 0.0)) return atRadius(r0_);
        if (!std::isfinite(elapsed)) return atRadius(rp_);
        const double d = rp_ - rm_;
        double lo = 0.0, hi = elapsed * 0.25, x = 0.0;
        for (int iter = 0; iter < 48; ++iter) {
            const double gap = (r0_ - rp_) * std::exp(-x);
            const double r = std::min(r0_, rp_ + gap);
            const double error = arrival(path(r).tKS, x, gap) - elapsed;
            if (std::abs(error) <= 8.0e-15 * std::max(1.0, elapsed)) break;
            if (error > 0.0) hi = x;
            else lo = x;
            const double b = r * r + a_ * a_;
            const double v = std::sqrt(2.0 * r / b);
            const double slope = gap * (1.0 + (r * r + x2_) / (b * v) + v / (1.0 + v))
                               + 4.0 * (1.0 + rm_ / (d + gap));
            const double trial = x - error / slope;
            if (trial == x) break;
            x = (trial > lo && trial < hi) ? trial : 0.5 * (lo + hi);
        }
        // Beyond machine precision in r, keep the gap separately for the
        // frequency ratio. Coordinates saturate just outside the horizon.
        const double gap = (r0_ - rp_) * std::exp(-x);
        auto s = atRadius(std::max(std::nextafter(rp_, r0_), rp_ + gap));
        s.reception = elapsed;
        s.shift = redshift(s.r, gap);
        return s;
    }
};

} // namespace orbit
