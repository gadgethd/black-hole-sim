// Exercise the CPU phase response without GL, a display or a GPU.
#include "../src/echo.hpp"
#include "geodesic.cuh"
#include "orbit.hpp"
#include <cstdlib>
#include <iomanip>
#include <iostream>

namespace {
using namespace umbra;
using namespace umbra::echo;
constexpr double period = 2*pi;
constexpr double step = period/samples;
using Histogram = std::vector<RayValue>;

void near(double value, double expected, const char* label, double rtol = 1e-12) {
    // Check empty channels exactly and preserve sensitivity to faint images.
    if (!(std::abs(value-expected) <= rtol*std::abs(expected))) {
        std::cerr << std::setprecision(16) << "FAIL " << label << ": " << value
                  << ", expected " << expected << '\n';
        std::exit(1);
    }
}
void checkMoment(Moment m, double flux, double delay, double g, double rtol = 1e-12) {
    near(m.flux, flux, "integrated flux", rtol);
    near(m.delay, delay, "mean delay", rtol);
    near(m.g, g, "mean frequency ratio", rtol);
}

void impulses() {
    Histogram h(bins*orders);
    Curve c;
    h[0] = {.125f, .875f, .25f, 9};
    c.build(h);
    near(c.peak, .125, "unit peak angular response");
    for (int k = 0; k < samples; ++k) {
        const double d = std::min(k, samples-k)*step;
        const double f = d > cutoff*sigma ? 0 : .125*std::exp(-.5*d*d/(sigma*sigma));
        const auto s = c.at(k*step);
        checkMoment(s.image[0], f, f ? 7 : 0, f ? 2 : 0);
        near(s.total(), f, "no order leakage");
    }
    // Resolve the exact cut on the fine bin grid, including the wrapped side.
    h = Histogram(bins*orders);
    const int edge = int(std::floor(sigma*cutoff*bins/period));
    h[bins-edge] = {2, 6, 1, 0};
    h[bins+edge] = {1, 20, 1, 0};
    h[2*bins+edge+1] = {100, 400, 200, 0};
    c.build(h);
    const double f = std::exp(-.5*sq(edge*period/(bins*sigma)));
    checkMoment(c.data[0].image[0], 2*f, 3, .5);
    checkMoment(c.data[0].image[1], f, 20, 1);
    checkMoment(c.data[0].image[2], 0, 0, 0);
    for (const auto& empty : {Histogram(bins*orders), Histogram{}}) {
        c.build(empty);
        near(c.peak, 0, "empty peak after rebuild");
        for (const auto& s : c.data)
            for (const auto& m : s.image) checkMoment(m, 0, 0, 0);
    }
}

void interpolation() {
    Curve c;
    // Across the seam the sampled fluxes differ by a factor of three.
    // At a quarter step each endpoint contributes equal integrated light.
    c.data.back().image[0] = {2, 40, .5};
    c.data.front().image[0] = {6, 6, 2};
    c.data.back().image[1] = {1e-35, 32, .4};
    for (int turns : {-7, -1, 0, 1, 9}) {
        const auto s = c.at(turns*period - .75*step);
        checkMoment(s.image[0], 3, 23, 1.25);
        checkMoment(s.image[1], .75e-35, 32, .4);
        checkMoment(s.image[2], 0, 0, 0);
    }
    checkMoment(c.at(period).image[1], 0, 0, 0);
    checkMoment(c.at(-step).image[1], 1e-35, 32, .4);
}

void photometry() {
    // Synthetic rays exactly on bin centers with unequal projected solid
    // angles, frequencies and delays. Multiple rays collide in some bins.
    // Compare the readback convolution with direct, unbinned ray sums.
    struct Ray { int order; double phi, weight, delay, g; };
    std::vector<Ray> rays;
    Histogram h(bins*orders);
    for (int n = 0; n < 7000; ++n) {
        const int i = (n*811)%bins, j = std::min(n%5, orders-1);
        const double phi = i*period/bins;
        const double omega = (1.1 + std::cos(phi+.6*j))*1e-7;
        const double offset = 4*std::sin(3*phi+.01*n);
        const double g = .85 + .35*std::cos(phi-j);
        const double delay = 10*(1+j) + 7*std::sin(2*phi);
        const double weight = omega*std::exp(-.5*offset*offset)*std::pow(g,4);
        rays.push_back({j, phi, weight, delay, g});
        auto& v = h[j*bins+i];
        v.x += float(weight);
        v.y += float(weight*delay);
        v.z += float(weight*g);
    }
    Curve c;
    c.build(h);
    double peak = 0;
    constexpr double floatTolerance = 4e-7;
    for (int k = 0; k < samples; ++k) {
        std::array<Moment, orders> raw{};
        for (const auto& ray : rays) {
            const double d = std::abs(ray.phi-k*step);
            const double z = std::min(d, period-d)/sigma;
            if (z > cutoff) continue;
            const double weight = ray.weight*std::exp(-.5*z*z);
            auto& m = raw[ray.order];
            m.flux += weight;
            m.delay += weight*ray.delay;
            m.g += weight*ray.g;
        }
        double total = 0;
        for (int j = 0; j < orders; ++j) {
            const auto& m = raw[j];
            total += m.flux;
            checkMoment(c.data[k].image[j], m.flux, m.delay/m.flux, m.g/m.flux,
                        floatTolerance);
        }
        near(c.data[k].total(), total, "summed image orders", floatTolerance);
        peak = std::max(peak, total);
    }
    near(c.peak, peak, "peak of total flux", floatTolerance);
}
// Three past light paths simultaneously meet a single orbiting
// worldline at different emission events. Coordinates are given in
// half-heights relative to the optical axis, independent of resolution.
void images(){
    const Scene s;
    const auto& v=s.view;
    auto cam=gr::camera(v.r,s.spin,v.theta,v.phi,false);
    const double xs[]={-.3692049156864147,.2800719505460178,-.11219359955610647};
    const double ys[]={.2995370459072507,-.43706561606825267,.32767772387331107};
    const double seconds[]={1297.0628072,1319.3741981,2020.0191365};
    const double omega=orbit::omega(8.,s.spin);
    for(int i=0;i<3;i++){
        auto d=v.axes().sight(xs[i],ys[i]);
        auto h=gr::trace(cam,{d.x,d.y,d.z},orbit::isco(s.spin),s.outer,.009,2800);
        near(h.kind,1.,"disc endpoint");near(h.order,i,"order");
        near(h.r,8.,"common radius",1.e-8);
        near(wrapped(h.phi+omega*h.dt),phase0,"common phase",1.e-8);
        near(h.dt*orbit::massSeconds(s.mass),seconds[i],"lookback",1.e-8);
        near(h.g,orbit::properFactor(8.,s.spin)/(h.E-omega*h.L),"orbital frequency shift",1.e-8);
    }
}
} // namespace

int main() {
    impulses();
    interpolation();
    photometry();
    images();
    std::cout << "PASS echo response, periodicity and direct ray photometry\n";
}
