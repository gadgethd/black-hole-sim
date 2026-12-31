// Stress the actual plunge geometry, signed-spin camera and production ray
// budgets. The independent equation and curvature checks live in the other
// test binaries. This suite targets continuity, conditioning and refinement.
#include "../src/telescope.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
using namespace orbit;
constexpr double polar = 76*pi/180;

void check(bool ok, const char* label, double a, double sample) {
    if (!ok) {
        std::cerr << "FAIL " << label << " at spin " << a << ", sample " << sample << '\n';
        std::exit(1);
    }
}

void beaconSweep() {
    double worst = 0;
    for (int j = -16; j <= 16; ++j) {
        const double a = .998*j/16;
        const Plunge fall(12, a, polar);
        const Telescope scope(fall);
        const double crossing = fall.atTau(fall.horizonTau()).tKS * scope.lapse();
        const double limit = fall.atTau(fall.duration()).tKS * scope.lapse();
        // Include the receiver-only part of the replay and sample both
        // sides of the local horizon and numerical stop more densely.
        const double end = limit + 42;
        check(scope.duration() > end, "direct image ends early", a, end);
        std::vector<double> times;
        for (int i = 0; i <= 32; ++i) times.push_back(i*end/32);
        for (double t : {crossing, limit})
            for (double dt : {-.01, 0., .01}) times.push_back(t + dt);
        std::sort(times.begin(), times.end());
        TelescopeFrame prev{};
        for (double t : times) {
            const auto v = scope.atReception(t);
            check(v.valid && v.shift > 0 && v.travel > 0, "missing beacon", a, t);
            check(v.rEmit > horizon(a) && v.tauEmit < fall.horizonTau(),
                  "signal from inside horizon", a, t);
            check(std::abs(v.observerKS - v.travel - v.tEmit) < 3e-8,
                  "light travel and reception do not close", a, t);
            if (prev.valid)
                check(v.rEmit < prev.rEmit && v.tauEmit > prev.tauEmit && v.tEmit > prev.tEmit,
                      "beacon reversed", a, t);
            prev = v;
            if (t == 0 || t == end) continue;

            // The same frequency must be recovered three ways: from
            // emitted proper time, radius and KS time, each differentiated
            // with respect to the *receiver's* proper arrival clock.
            constexpr double h = .005;
            const auto l = scope.atReception(t-h), r = scope.atReception(t+h);
            check(l.valid && r.valid, "discontinuous track", a, t);
            const auto e = fall.atRadius(v.rEmit);
            for (double d : {r.tauEmit - l.tauEmit, (r.rEmit - l.rEmit)/e.ur,
                             (r.tEmit - l.tEmit)/e.ut}) {
                const double error = std::abs(d/(2*h*v.shift) - 1);
                check(error < 2e-5, "arrival derivative vs frequency", a, t);
                worst = std::max(worst, error);
            }
        }
    }
    std::cout << "33 signed spins, worst relative arrival derivative error " << worst << '\n';
}

template<class T> double skyDistance(const gr::Hit<T>& h, const gr::Hit<double>& ref) {
    return std::hypot(h.sky.x-ref.sky.x, h.sky.y-ref.sky.y, h.sky.z-ref.sky.z);
}

void inclinedShadow() {
    // Spherical null orbit constants xi=L/E and eta=Q/E² follow from
    // R(s)=R'(s)=0. Project onto a finite-radius ZAMO sky. With no disc,
    // rays on opposite sides of this outline must respectively fall into
    // the shadow and escape to the sky, including off the equatorial plane.
    double worst[3]{};
    for (double a : {-.998, -.94, .94, .998}) {
        const double nearPh = photon(std::abs(a)), farPh = photon(std::abs(a), -1);
        const auto eye = gr::camera(40., a, polar, 0., false);
        for (double f : {.025, .08, .25, .5, .75, .93}) {
            const double s = nearPh + f*(farPh-nearPh), delta = s*s - 2*s + a*a;
            const double xi = (s*s + a*a - 2*s*delta/(s-1))/a;
            const double eta = 4*s*s*delta/((s-1)*(s-1)) - (xi-a)*(xi-a);
            const double pt2 = eta + eye.c*eye.c*(a*a - xi*xi/(eye.s*eye.s));
            check(pt2 > 0, "spherical orbit invisible at this inclination", a, s);
            for (double sign : {-1., 1.}) for (double offset : {-.001, .001}) {
                const double scale = (1+offset)*eye.E0/(1-xi*eye.omega);
                const double y = sign*scale*std::sqrt(pt2)/eye.sqrtSigma;
                const double z = -scale*xi/(eye.s*eye.bScale);
                const gr::Vec3<double> d{-std::sqrt(1-y*y-z*z), y, z};
                const auto ref = gr::trace(eye, d, 0., 0., .003125, 30000);
                check(ref.kind == (offset < 0 ? 0 : 2), "analytic critical curve", a, s);
                for (int j = 0; j < 3; ++j) {
                    const auto h = gr::trace(eye, d, 0., 0., .1/(1<<j), 4096);
                    check(h.kind == ref.kind, "critical endpoint class", a, s);
                    if (ref.kind != 2) continue;
                    double error = skyDistance(h, ref);
                    check(std::isfinite(error), "nonfinite sky direction", a, s);
                    worst[j] = std::max(worst[j], error);
                }
            }
        }
    }
    // RKN4 should reduce the angular error by about 16 on halving the step.
    check(worst[0] < .015 && worst[1] < worst[0]/8 && worst[2] < worst[1]/8 &&
          worst[2] < 5e-5, "critical deflection convergence", 0, worst[2]);
    std::cout << "Inclined Kerr sky chord errors at h=.1, .05, .025: "
              << worst[0] << ", " << worst[1] << ", " << worst[2] << '\n';
}

void plungeEndpoints() {
    struct Stats {
        int wrong = 0, total = 0;
        std::vector<double> errors;
    } stats[2];
    // The low spins straddle the transition between the radius floor and
    // the inner-horizon guard. Reverse spin without reversing the disc.
    for (double a : {-.998, -.318, -.303, .303, .318, .998}) {
        const Plunge fall(12, a, polar);
        const double rp = horizon(a), end = fall.stopRadius(), inner = isco(a);
        for (double r : {rp+1e-6, rp, rp-1e-6, (rp+end)/2, end}) {
            const auto eye = gr::camera(r, a, polar, 0., true);
            const auto single = gr::camera(float(r), float(a), float(polar), 0.f, true);
            constexpr int n = 512;
            for (int i = 0; i < n; ++i) {
                const double x = 2*(i+.5)/n-1, v = std::sqrt(1-x*x);
                const double angle = i*pi*(3-std::sqrt(5.));
                const gr::Vec3<double> d{x, v*std::cos(angle), v*std::sin(angle)};
                const auto ref = gr::trace(eye, d, inner, 26.5, .008, 8000);
                check(ref.kind != 3 && std::isfinite(ref.r+ref.phi+ref.g+ref.dt+
                      ref.sky.x+ref.sky.y+ref.sky.z), "invalid reference endpoint", a, r);
                for (int j = 0; j < 2; ++j) {
                    const auto h = gr::trace(single, {float(x), float(d.y), float(d.z)},
                        float(inner), 26.5f, j ? .05f : .112f, j ? 1024 : 512);
                    check(h.kind != 3 && std::isfinite(h.r+h.phi+h.g+h.dt+h.sky.x+h.sky.y+h.sky.z),
                          "invalid production endpoint", a, r);
                    auto& s = stats[j];
                    ++s.total;
                    if (h.kind != ref.kind || (h.kind == 1 && h.order != ref.order)) {
                        ++s.wrong;
                        continue;
                    }
                    if (h.kind == 0) continue;
                    check(h.g > 0 && h.dt > 0, "negative frequency or lookback", a, r);
                    double error = h.kind == 2 ? skyDistance(h,ref) : std::max({
                        std::abs(std::remainder(h.phi-ref.phi, 2*pi)),
                        std::abs(h.r/ref.r-1), std::abs(h.dt-ref.dt)/(1+ref.dt)});
                    s.errors.push_back(std::max(error, std::abs(h.g/ref.g-1)));
                }
            }
        }
    }
    // A subpixel change can legitimately move a ray across a caustic,
    // the ISCO or the outer disc rim. Limit the fraction, not an exact count.
    for (int j = 0; j < 2; ++j) {
        auto& s = stats[j];
        check(s.wrong*1000 < s.total, "excess class or image-order changes", 0, s.wrong);
        check(s.errors.size() > 1000, "insufficient illuminated rays", 0, s.errors.size());
        std::sort(s.errors.begin(), s.errors.end());
        const double p99 = s.errors[s.errors.size()*99/100];
        // The stricter interactive budget catches loss of the exterior
        // radial step bound for retrograde rain rays near the photon shell.
        check(p99 < (j ? .00015 : .0003), "plunge endpoint 99th percentile", 0, p99);
        std::cout << (j ? "Precision" : "Interactive") << " float, " << s.wrong << '/'
                  << s.total << " class or order changes, p99 residual " << p99 << '\n';
    }
}
} // namespace

int main() {
    beaconSweep();
    inclinedShadow();
    plungeEndpoints();
}
