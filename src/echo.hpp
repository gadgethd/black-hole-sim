#pragma once

// Phase response of a finite orbiting source. The GPU has already folded
// projected solid angle, radial emissivity and g^4 into each ray's weight.
#include "engine.hpp"
#include <array>
#include <limits>

namespace umbra::echo {
inline constexpr int bins = 4096, samples = 512, orders = 3;
inline constexpr double sigma = .065, cutoff = 5., phase0 = -.6;

struct Moment {
    double flux = 0, delay = 0, g = 0;
};
struct Sample {
    std::array<Moment, orders> image{}; // direct, one crossing, two or more
    double total() const {
        double flux = 0;
        for (const auto& m : image) flux += m.flux;
        return flux;
    }
};

struct Curve {
    std::array<Sample, samples> data{};
    double peak = 0;

    void build(const std::vector<RayValue>& histogram) {
        static_assert(bins % samples == 0);
        constexpr int stride = bins / samples;
        constexpr int radius = int(cutoff*sigma*bins/(2*pi));
        static_assert(2*radius < bins);
        // Bin zero and sample zero are both centered at zero. The Gaussian
        // represents source brightness, so its peak, not its integral, is 1.
        static const auto kernel = [] {
            std::array<double, 2*radius+1> k{};
            for (int i = -radius; i <= radius; ++i)
                k[i+radius] = std::exp(-.5*sq(i*(2*pi/(bins*sigma))));
            return k;
        }();
        peak = 0;
        if (histogram.size() != bins*orders) {
            data = {};
            return;
        }
        for (int j = 0; j < orders; ++j) {
            // Scatter only occupied bins to nearby sample centers. Shift by
            // one full turn so integer ceiling and remainder stay positive.
            std::array<Moment, samples> sums{};
            for (int i = 0; i < bins; ++i) {
                const auto& v = histogram[j*bins+i];
                if (!(v.x > 0) || !std::isfinite(v.x) ||
                    !std::isfinite(v.y) || !std::isfinite(v.z)) continue;
                const int first = (bins+i-radius+stride-1)/stride;
                const int last = (bins+i+radius)/stride;
                for (int k = first; k <= last; ++k) {
                    const double w = kernel[k*stride-(bins+i)+radius];
                    auto& m = sums[k%samples];
                    m.flux += w*v.x;
                    m.delay += w*v.y;
                    m.g += w*v.z;
                }
            }
            for (int k = 0; k < samples; ++k) data[k].image[j] = mean(sums[k]);
        }
        for (const auto& s : data) peak = std::max(peak, s.total());
    }

    Sample at(double phaseRad) const {
        if (!std::isfinite(phaseRad)) return {};
        const double x = wrapped(phaseRad)*(samples/(2*pi));
        // At an exact table knot, rounding in phase reduction must not leak a
        // neighboring image's delay or color into an otherwise empty sample.
        const int knot = int(std::round(x));
        if (std::abs(x-knot) < 4*samples*std::numeric_limits<double>::epsilon())
            return data[(knot+samples)%samples];
        const int k = int(std::floor(x));
        const double t = x-k;
        const auto& a = data[(k+samples)%samples];
        const auto& b = data[(k+1+samples)%samples];
        Sample out;
        for (int j = 0; j < orders; ++j) {
            // Interpolate integrated moments, then divide by the new flux.
            const Moment& l = a.image[j];
            const Moment& r = b.image[j];
            const double u = (1-t)*l.flux, v = t*r.flux;
            out.image[j] = mean({u+v, u*l.delay+v*r.delay, u*l.g+v*r.g});
        }
        return out;
    }

private:
    static Moment mean(const Moment& sum) {
        if (!(sum.flux > 0)) return {};
        return {sum.flux, sum.delay/sum.flux, sum.g/sum.flux};
    }
};
} // namespace umbra::echo
