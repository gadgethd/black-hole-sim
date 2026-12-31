// A finite-distance, moving ZAMO receives light from the plunging probe.
// Compare with independent Hamilton-Jacobi integration in log radius and
// the application's ordinary camera ray recorder.
#include "../src/telescope.hpp"
#include <cstdlib>
#include <iomanip>
#include <iostream>

namespace {
using namespace orbit;
int checks = 0;
double worstAngle = 0, worstTime = 0, worstClock = 0;
void check(bool ok, const char* message) {
    ++checks;
    if (!ok) {
        std::cerr << "FAIL " << message << '\n';
        std::exit(1);
    }
}
void near(double result, double expected, double tol, const char* label) {
    if (!(std::abs(result - expected) <= tol)) {
        std::cerr << std::setprecision(17) << "FAIL " << label << " got " << result
                  << ", expected " << expected << " +/- " << tol << '\n';
        std::exit(1);
    }
    ++checks;
}

void radialBeacon() {
    const Plunge p(12, 0, 1.1);
    const Telescope t(p, 0, 120, p.theta());
    near(t.lapse(), std::sqrt(1-2./120.), 1e-15, "Schwarzschild telescope lapse");
    near(t.startKS(), 108 + 4*std::log(118./10), 1e-12, "Schwarzschild initial travel");
    for(double r : {12., 11.5, 8., 4., 3., 2.1, 2.000001}) {
        const auto s = p.atRadius(r);
        const auto v = t.atReception(s.reception * t.lapse());
        check(v.valid, "radial image");
        near(v.x, 0, 1e-11, "radial x");
        near(v.y, 0, 1e-11, "radial y");
        near(v.rEmit, r, 2e-8, "Schwarzschild radial inverse");
        near(v.shift, s.shift / t.lapse(), 2e-9, "Schwarzschild radial frequency");
        near(v.travel, 120. - r + 4*std::log(118./(r-2.)), 2.1e-8, "radial travel");
    }
}

using Real = long double;
struct State {
    Real z, dz, phi, time;
    State operator+(State b) const {return {z+b.z, dz+b.dz, phi+b.phi, time+b.time};}
    State operator*(Real k) const {return {z*k, dz*k, phi*k, time*k};}
};

// This reference derives constants directly from the observer's orthonormal
// tetrad. It tracks z=cos(theta) and dz/d(Mino time) without the renderer's
// rotating three-vector, coordinate chart changes or RKN path solver.
void independentPath(const Plunge& p, const TelescopeFrame& v) {
    const Real a = p.spin(), ro = v.r, th = v.theta, rp = horizon(a), rm = innerHorizon(a);
    const Real sn = std::sin(th), cs = std::cos(th);
    const Real B = ro*ro + a*a, sigma = ro*ro + a*a*cs*cs, delta = B - 2*ro;
    const Real area = B*B - delta*a*a*sn*sn;
    const Real x = v.x * std::tan(v.fov/2), y = v.y * std::tan(v.fov/2);
    const Real scale = 1/std::sqrt(1+x*x+y*y);
    const Real pt = std::sqrt(sigma)*y*scale;
    const Real L = -std::sqrt(area/sigma)*sn*x*scale;
    const Real E = std::sqrt(delta*sigma/area) + 2*a*ro/area*L;
    const Real Q = pt*pt + cs*cs*(L*L/(sn*sn) - a*a*E*E);
    const Real K = Q + (L-a*E)*(L-a*E);
    const auto deriv = [=](Real logGap, State s) {
        const Real gap = (ro-rp)*std::exp(-logGap), r = rp + gap;
        const Real b = r*r + a*a, P = b*E - a*L;
        const Real radial = std::sqrt(P*P - gap*(r-rm)*K);
        const Real dLambda = gap/radial, sin2 = 1 - s.z*s.z;
        return State{
            dLambda*s.dz,
            dLambda*s.z*(a*a*E*E*(1 - 2*s.z*s.z)-L*L-Q),
            dLambda*(a*E - L/sin2) - a*(P/radial + 1)/(r-rm),
            dLambda*a*(L - a*E*sin2) + (b*P/radial + 2*r)/(r-rm)};
    };
    State s{cs, sn*pt, v.phi, 0};
    constexpr int count = 4096;
    const Real h = std::log((ro-rp)/(v.rEmit-rp))/count;
    for (int i=0; i<count; ++i) {
        const Real t = h*i;
        const auto k1 = deriv(t, s), k2 = deriv(t+h/2, s + k1*(h/2));
        const auto k3 = deriv(t+h/2, s + k2*(h/2)), k4 = deriv(t+h, s + k3*h);
        s = s + (k1 + (k2+k3)*2 + k4)*(h/6);
    }
    const double dphi = std::remainder(s.phi - v.phiEmit, 2*pi);
    const double dtheta = std::acos(s.z) - p.theta();
    worstAngle = std::max(worstAngle, std::hypot(dphi,dtheta));
    worstTime = std::max(worstTime, std::abs(double(s.time)-v.travel));
    near(dphi, 0, 2e-6, "Kerr proper azimuth at emitter");
    near(dtheta, 0, 2e-6, "Kerr polar angle at emitter");
    near(s.time, v.travel, 1e-5, "independent Kerr light travel");

    // Frequency from the emitter's BL four-velocity and BL photon p_r.
    const Real r = v.rEmit, b = r*r+a*a, d = (r-rp)*(r-rm);
    const Real xx = a*std::cos(p.theta()), se = r*r+xx*xx;
    const Real P = b*E - a*L;
    const Real ur = -std::sqrt(2*r*b)/se;
    const Real ut = 1 + 2*r*b/(se*d), up = 2*a*r/(se*d);
    const Real freq = E*ut - L*up - ur*std::sqrt(P*P-d*K)/d;
    near(v.shift, 1/freq, 1e-12, "independent emitter frequency");
}

void cameraTrace(const Plunge& p, const TelescopeFrame& v) {
    auto camera = gr::camera(v.r, p.spin(), v.theta, v.phi, false);
    const double x = v.x * std::tan(v.fov/2), y = v.y * std::tan(v.fov/2);
    const double scale = 1/std::sqrt(1+x*x+y*y);
    const gr::Vec3<double> d{-scale, -y*scale, x*scale};
    bool matched = false;
    double prevR = 0, prevTheta = 0, prevPhi = 0, prevT = 0;
    auto record = [&](double r, double theta, double phi, double t) {
        if (matched) return;
        // Remove the analytic log and radial terms before interpolating
        // recorder output in u. Restore them at the target's exact radius.
        const auto offset = gr::detail::chartShift(r, p.spin(), camera.halfGap);
        phi -= offset.phi;
        t += r + offset.time;
        if (prevR >= v.rEmit && r <= v.rEmit) {
            const double f = (1/v.rEmit-1/prevR) / (1/r-1/prevR);
            const auto correction = gr::detail::chartShift(v.rEmit, p.spin(), camera.halfGap);
            const double coords = prevPhi + f*std::remainder(phi-prevPhi, 2*pi) + correction.phi;
            near(prevTheta + f*(theta-prevTheta), p.theta(), 6e-6, "backend camera latitude");
            near(std::remainder(coords-v.phiEmit, 2*pi), 0, 6e-6, "backend camera azimuth");
            near(prevT + f*(t-prevT)-v.rEmit-correction.time, v.travel, 2e-5, "backend camera travel");
            matched = true;
        }
        prevR = r; prevTheta = theta; prevPhi = phi; prevT = t;
    };
    gr::trace(camera, d, isco(p.spin()), 30., 0.001, 14000, record);
    check(matched, "backend reaches emitter before opaque disk");
}

void movingReceivers() {
    for (double a : {-0.998, -0.75, -0.3, 0., 0.37, 0.62, 0.9, 0.998}) {
        Plunge p(12, a, 76*pi/180);
        Telescope scope(p);
        check(scope.duration() > 85, "direct reception lasts beyond local plunge");
        check(!scope.atReception(-0.001).valid, "no signal before launch reception");
        check(!scope.atReception(scope.duration()+0.001).valid, "no fabricated late images");
        auto last = scope.atReception(0);
        check(last.valid && last.tauEmit == 0, "first image");
        for (int i=1; i<=128; ++i) {
            const double elapsed = scope.duration() * (i/128.0);
            const auto v = scope.atReception(elapsed);
            check(v.valid, "continuous direct track");
            check(v.rEmit < last.rEmit && v.rEmit > horizon(a), "strictly exterior emissions");
            check(v.tauEmit > last.tauEmit && v.shift > 0, "positive arrival derivative");
            check(std::abs(v.x)<1 && std::abs(v.y)<1, "inset framing");
            near(v.tEmit+v.travel, v.observerKS, 2.1e-8, "arrival closure");
            near(v.phi, 0.7 + frameDrag(v.r,a,v.theta)*(v.observerKS-scope.startKS()),
                 1e-13, "ZAMO angular drift");
            last = v;
        }
        for (double elapsed : {0.5, 9.1, 17.4, 23.1, 32.2, 42.3, 55.4, 66.7, 81.2}) {
            const auto v = scope.atReception(elapsed);
            check(v.valid, "reference image");
            independentPath(p, v);
            if (v.rEmit > horizon(a)*1.0001) cameraTrace(p, v);
            constexpr double h = 0.006;
            const auto at = [&](int j) {return scope.atReception(elapsed + h*j).tauEmit;};
            const double g = (8*(at(1)-at(-1)) - (at(2)-at(-2))) / (12*h);
            worstClock = std::max(worstClock, std::abs(g/v.shift-1));
            near(g, v.shift, 2e-5*v.shift, "frequency equals emission/reception clock ratio");
        }
    }
}
} // namespace

int main() {
    radialBeacon();
    movingReceivers();
    std::cout << "PASS " << checks << " telescope checks. Max independent angle error "
              << worstAngle << " rad, time error " << worstTime << " M, clock ratio error "
              << worstClock << '\n';
}
