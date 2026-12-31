// Standalone host tests. These keep checking in release builds.
#include "../src/orbit.hpp"
#include <cstdlib>
#include <iomanip>
#include <iostream>

namespace {
int checks = 0;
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

void radiiAndClocks() {
    using namespace orbit;
    near(massMeters(1), 1476.625038050125, 1e-11, "GM_sun/c^2");
    near(massSeconds(1), 4.9254909476412675e-6, 1e-20, "GM_sun/c^3");
    near(isco(0), 6, 1e-14, "Schwarzschild ISCO");
    near(isco(0.9), 2.320883041761887, 2e-14, "prograde ISCO");
    near(isco(0.9, -1), 8.71735227960649, 2e-14, "retrograde ISCO");
    near(photon(0.9), 1.5578546274233829, 2e-14, "prograde photon radius");
    near(photon(0.9, -1), 3.910267939103037, 2e-14, "retrograde photon radius");
    near(energy(6, 0), std::sqrt(8.0 / 9.0), 2e-15, "ISCO energy");
    near(angularMomentum(6, 0), std::sqrt(12.0), 2e-15, "ISCO angular momentum");
    near(properFactor(6, 0), std::sqrt(0.5), 2e-15, "ISCO clock");
    near(period(6, 0) * massSeconds(10), 0.00454837505642, 1e-15, "10-solar-mass ISCO period");
    near(tidesG(2, 0, 1.3, 10), 21016010.57401758, 1e-7, "stellar tide per 2 m");
    near(tidesG(2, 0, 1.3, 4.3e6), 1.136614958032319e-4, 1e-18, "SMBH tide per 2 m");
    near(tidalStretch(3.0, 0.79, pi / 2), (2 + 3 * 0.79 * 0.79 / 9) / 27,
         1e-15, "Marck equatorial tide");
    near(tidalStretch(std::sqrt(3.0) * 0.9, 0.9, 0), 0, 1e-15, "axial tide zero");
    for (double a : {-0.999999, -0.7, -1e-8, 0., 0.0001, 0.1, 0.98, 0.999999, 0.999999999}) {
        near(horizon(a) + innerHorizon(a), 2, 5e-16, "horizon sum");
        near(frameDrag(horizon(a), a, 1.12), horizonOmega(a), 5e-16, "horizon generator");
        near(staticLimit(a, pi / 2), 2, 5e-16, "equatorial static limit");
        for (int dir : {-1, 1}) {
            const double r = isco(a, dir);
            const double ph = photon(a, dir);
            const double mb = marginallyBound(a, dir);
            check(horizon(a) < ph && ph < mb && mb < r, "orbit ordering");
            near(std::sqrt(ph) * (ph - 3) + 2 * dir * a, 0, 1e-14, "null circular condition");
            near(properFactor(ph, a, dir), 0.0, 0.0, "null circular proper time");
            near(radialFrequencySquared(r, a, dir), 0, 1e-14, "ISCO stability boundary");
            check(radialFrequencySquared(r * 1.002, a, dir) > 0, "stable epicycle");
            check(verticalFrequencySquared(r, a, dir) > 0, "stable vertical oscillation");
            near(energy(mb, a, dir), 1, 1e-9, "marginally bound energy");
            near(energy(r, a, dir), std::sqrt(1 - 2 / (3 * r)), 1e-11, "ISCO energy identity");
            near(energy(r, a, dir) - omega(r, a, dir) * angularMomentum(r, a, dir),
                 properFactor(r, a, dir), 5e-13, "energy minus Omega*L");
        }
    }
}

void schwarzschildAnalytic() {
    using namespace orbit;
    constexpr double r0 = 20.0;
    const Plunge p(r0, 0.0, 1.1);
    const double X = std::sqrt(r0 / 2.0);
    for (double r : {r0, 14., 6., 3., 2.001, 2., 1.998, 0.9, p.stopRadius()}) {
        const auto s = p.atRadius(r);
        const double x = std::sqrt(r / 2.0);
        const double tau = 4.0 / 3.0 * (X * X * X - x * x * x);
        const double tKS = tau + 4 * (X - x - std::log((1 + X) / (1 + x)));
        near(s.tau, tau, 2e-13, "analytic rain proper time");
        near(s.tKS, tKS, 2e-13, "analytic rain Kerr-Schild time");
        near(s.ur, -1.0 / x, 1e-15, "analytic rain velocity");
        near(s.phi, 0, 0, "zero Schwarzschild twist");
        near(s.stretch, 2 / (r * r * r), s.stretch * 1e-14, "Schwarzschild tide");
        if (r > 2.0) {
            near(s.reception, tKS + r0 - r + 4 * std::log((r0 - 2) / (r - 2)),
                 3e-13, "analytic retarded time");
            near(s.shift, 1.0 - 1.0 / x, 2e-15, "outgoing beacon frequency");
        } else {
            check(std::isinf(s.reception) && s.shift == 0.0, "no horizon escape");
        }
    }
    near(p.duration() - p.horizonTau() + std::sqrt(2.0) / 3 * std::pow(p.stopRadius(), 1.5),
         4.0 / 3.0, 1e-13, "horizon-to-singularity rain time");
}

// Independent check of the analytic tidal eigenvalues using the full
// coordinate Riemann tensor. No Carter-frame, Weyl or tidal formulas
// enter this reference. Use binary64 on both Mac architectures, as on
// MSVC. Some virtual Intel Macs returned a nonfinite x87 quadrature.
#if defined(__APPLE__)
using Real = double;
#else
using Real = long double;
#endif

// Cross-check the whole exterior path by integrating in Boyer-Lindquist
// coordinates with a different quadrature and transforming only at the end.
void exteriorComparison() {
    constexpr Real launch = 15.0L, target = 2.9L;
    constexpr int n = 8192;
    constexpr Real step = (launch - target) / n;
    for (Real a : {-0.98L, -0.5L, 0.3L, 0.953L}) for (Real theta : {0.7L, 1.4L}) {
        const Real x = a * std::cos(theta), rp = 1 + std::sqrt(1-a*a), rm = 2-rp;
        Real tau = 0, t = 0, phi = 0, flight = 0;
        for (int i=0; i<=n; ++i) {
            const Real r = launch - step*i;
            const Real b = r*r + a*a, delta = b - 2*r, sigma = r*r + x*x;
            const Real w = step/3 * ((i==0 || i==n) ? 1 : (i%2==0 ? 2 : 4));
            const Real time = w * sigma / std::sqrt(2*r*b);
            tau += time;
            t += time * (1 + 2*r*b/(sigma*delta));
            phi += time * (2*a*r/(sigma*delta));
            flight += w * b/delta;
        }
        const Real lp = std::log((target-rp)/(launch-rp)), lm = std::log((target-rm)/(launch-rm));
        const auto s = orbit::Plunge(launch, a, theta).atRadius(target);
        near(s.tau, tau, 1e-12, "exterior proper time versus BL");
        near(s.tKS, t+2*(rp*lp-rm*lm)/(rp-rm), 1e-12, "KS time versus BL");
        near(s.phi, phi+a*(lp-lm)/(rp-rm), 1e-12, "KS twist versus BL");
        near(s.reception, t+flight, 2e-12, "arrival versus explicit BL null travel");
    }
}

struct Matrix { Real g[4][4]{}; };
Matrix metric(Real r, Real a, Real th) {
    const Real s = std::sin(th), x = a * std::cos(th), b = r*r + a*a;
    const Real sigma = r*r + x*x, h = 2*r / sigma;
    Matrix m;
    m.g[0][0] = -1;
    m.g[1][1] = 1;
    m.g[2][2] = sigma;
    m.g[3][3] = b * s*s;
    m.g[1][3] = m.g[3][1] = -a * s*s;
    const Real l[] = {1, 1, 0, -a * s*s};
    for (int i=0; i<4; ++i) for (int j=0; j<4; ++j) m.g[i][j] += h * l[i] * l[j];
    return m;
}
void curvature(const orbit::Plunge& plunge, double r) {
    const auto state = plunge.atRadius(r);
    const Real a = plunge.spin(), th = state.theta;
    const Real sn = std::sin(th), x = a * std::cos(th);
    const Real b = Real(r)*r + a*a, sigma = Real(r)*r + x*x, h = 2*r / sigma;
    const Real inv[4][4] = {{-1-h,h,0,0}, {h,b/sigma-h,0,a/sigma},
                            {0,0,1/sigma,0}, {0,a/sigma,0,1/(sigma*sn*sn)}};
    const Real u[] = {state.ut, state.ur, 0, state.uphi};
    const auto g = metric(r, a, th);
    Real cov[4]{};
    for(int i=0; i<4; ++i) for(int j=0; j<4; ++j) cov[i] += g.g[i][j] * u[j];
    near(cov[0], -1, 5e-13, "conserved rain energy");
    near(cov[3], 0, 5e-13, "conserved rain Lz");
    near(cov[0]*u[0] + cov[1]*u[1] + cov[3]*u[3], -1, 1e-12, "unit timelike four-velocity");
    if (state.outside) {
        const Real delta = b - 2*r;
        const Real photon[] = {(b+2*r)/delta, 1, 0, 2*a/delta};
        const Real freq = -cov[0]*photon[0] - cov[1] - cov[3]*photon[3];
        near(state.shift, 1 / freq, 4e-14, "frequency from photon contraction");
    }
    Real dg[4][4][4]{}, d2g[4][4][4][4]{};
    // On MSVC and some ARM platforms long double is binary64. Its optimal
    // second-derivative stencil is wider to keep roundoff below truncation.
    constexpr Real dt = std::numeric_limits<Real>::digits <= 53 ? 0.0025L : 0.0005L;
    const Real dr = r * dt;
    const Real first[] = {1, -8, 0, 8, -1}, second[] = {-1, 16, -30, 16, -1};
    for (int p=0; p<5; ++p) for (int q=0; q<5; ++q) {
        const auto point = metric(r + (p-2)*dr, a, th + (q-2)*dt);
        for(int i=0; i<4; ++i) for(int j=0; j<4; ++j) {
            const Real v = point.g[i][j];
            if (q == 2) {
                dg[i][j][1] += v * first[p] / (12*dr);
                d2g[i][j][1][1] += v * second[p] / (12*dr*dr);
            }
            if (p == 2) {
                dg[i][j][2] += v * first[q] / (12*dt);
                d2g[i][j][2][2] += v * second[q] / (12*dt*dt);
            }
            d2g[i][j][1][2] += v * first[p] * first[q] / (144*dr*dt);
            d2g[i][j][2][1] = d2g[i][j][1][2];
        }
    }
    Real gamma[4][4][4]{};
    for(int i=0; i<4; ++i) for(int j=0; j<4; ++j)
    for(int k=0; k<4; ++k) for(int e=0; e<4; ++e)
        gamma[i][j][k] += Real(0.5) * inv[i][e] * (dg[e][j][k]+dg[e][k][j]-dg[j][k][e]);

    Real tide[4][4]{};
    for(int i=0; i<4; ++i) for(int j=0; j<4; ++j)
    for(int k=0; k<4; ++k) for(int l=0; l<4; ++l) {
        Real R = Real(0.5) * (d2g[i][l][k][j] + d2g[j][k][l][i]
                         - d2g[i][k][l][j] - d2g[j][l][k][i]);
        for(int e=0; e<4; ++e) for(int f=0; f<4; ++f)
            R += g.g[e][f] * (gamma[e][j][k]*gamma[f][i][l] - gamma[e][j][l]*gamma[f][i][k]);
        for(int m=0; m<4; ++m) tide[m][k] -= inv[m][i] * R * u[j] * u[l];
    }
    Real trace=0, trace2=0, trace3=0;
    for(int i=0; i<4; ++i) {
        trace += tide[i][i];
        for(int j=0; j<4; ++j) {
            trace2 += tide[i][j]*tide[j][i];
            for(int k=0; k<4; ++k) trace3 += tide[i][j]*tide[j][k]*tide[k][i];
        }
    }
    const auto t = orbit::tidalAxes(r, a, th);
    const double p = t.stretch, q = t.middle, w = t.compression;
    check(p >= q - 1e-15 && q >= w - 1e-15, "ordered tidal axes");
    const double norm = std::max(p, -w);
    near(trace, 0, 1e-8*norm, "vacuum Riemann trace");
    near(trace2, p*p + q*q + w*w, 1e-8*norm*norm, "Riemann tidal trace squared");
    near(trace3, p*p*p + q*q*q + w*w*w, 1e-8*norm*norm*norm, "Riemann tidal trace cubed");
}

void sweep() {
    using namespace orbit;
    for (double a : {-0.998, -0.5, 0., 0.1, 0.87, 0.99999}) {
        for (double th : {0.19, 0.9, pi/2, 2.1}) {
            Plunge p(22.0, a, th);
            const double rp = horizon(a);
            check(p.stopRadius() > innerHorizon(a) && p.stopRadius() < rp, "interior endpoint");
            check(!p.atTau(p.horizonTau()).outside, "horizon event at exact proper time");
            check(p.duration() > p.horizonTau(), "proper time advances inside");
            near(p.atTau(-1).r, p.startRadius(), 0, "clamp to launch");
            near(p.atTau(1e9).r, p.stopRadius(), 0, "clamp to endpoint");
            curvature(p, 9.1);
            curvature(p, 2.07);
            curvature(p, rp);
            curvature(p, 0.5 * (p.stopRadius() + rp));
            double lastTau = -1.0;
            for (int i=0; i<=100; ++i) {
                const double r = p.startRadius() * std::pow(p.stopRadius() / p.startRadius(), i / 100.0);
                const auto s = p.atRadius(r);
                check(s.tau > lastTau && s.tKS >= s.tau, "clock ordering");
                lastTau = s.tau;
                near(p.atTau(s.tau).r, r, 1e-11, "inverse proper time");
                if (s.outside) {
                    check(s.reception >= s.tKS, "retardation");
                    near(p.atReception(s.reception).r, r, 2e-12, "inverse received time");
                } else {
                    check(s.shift == 0 && std::isinf(s.reception), "causal signal cutoff");
                }
            }
            double lastU = -1, lastShift = 1;
            for (double dr : {1., 0.1, 0.001, 1e-8, 1e-12, 1e-14}) {
                const auto s = p.atRadius(rp + dr);
                check(s.reception > lastU && s.shift < lastShift && s.shift > 0, "fading beacon");
                near(p.atReception(s.reception).shift, s.shift, 2e-12*s.shift, "late-time shift");
                lastU = s.reception;
                lastShift = s.shift;
            }
            const auto late = p.atReception(1e6);
            check(late.outside && late.r > rp && late.shift <= lastShift, "no finite-time crossing");
        }
    }
}
} // namespace

int main() {
    radiiAndClocks();
    schwarzschildAnalytic();
    exteriorComparison();
    sweep();
    std::cout << "PASS " << checks << " orbit, plunge, reception and curvature checks\n";
}
