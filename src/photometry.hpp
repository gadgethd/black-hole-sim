#pragma once

// Blackbody radiance in the CIE 1931 visible band. The GPU table retains
// relative brightness. Only the optional chromaticity() palette removes it.
// Equations, sources and measured errors are in docs/photometry.md.

#include <algorithm>
#include <array>
#include <cmath>

namespace photometry {

using Triple = std::array<double, 3>;
inline constexpr int size = 8192;
inline constexpr double min_kelvin = 400.0;
inline constexpr double max_kelvin = 1.0e10;
inline constexpr double reference_kelvin = 6500.0;
using Table = std::array<float, 3 * size>;

namespace detail {

inline constexpr int first_nm = 360, last_nm = 830;
inline constexpr double c = 299792458.0;
inline constexpr double h = 6.62607015e-34;
inline constexpr double k = 1.380649e-23;

// B_lambda in W m^-2 sr^-1 nm^-1. Wavelength in nm, temperature in K.
// Precompute the wavelength-only terms once per integration band.
struct PlanckBand {
    double amplitude, exponent;
    explicit PlanckBand(double nm) {
        const double m = nm * 1.0e-9;
        amplitude = (2.0 * h * c * c * 1.0e-9) / (m*m*m*m*m);
        exponent = h*c / (m*k);
    }
    double operator()(double kelvin) const {
        return amplitude / std::expm1(exponent / kelvin);
    }
};

// Wyman, Sloan & Shirley (JCGT 2013), equation 4 and table 1.
// Asymmetric Gaussian fits to the 2-degree standard observer.
inline Triple observer(double nm) {
    auto lobe = [nm](double center, double left, double right) {
        const double x = (nm - center) * (nm < center ? left : right);
        return std::exp(-0.5*x*x);
    };
    return {
        0.362*lobe(442.0,0.0624,0.0374) + 1.056*lobe(599.8,0.0264,0.0323)
                                          - 0.065*lobe(501.1,0.0490,0.0382),
        0.821*lobe(568.8,0.0213,0.0247) + 0.286*lobe(530.9,0.0613,0.0322),
        1.217*lobe(437.0,0.0845,0.0278) + 0.681*lobe(459.0,0.0385,0.0725)
    };
}

struct Band {
    double exponent;
    Triple weights;
};

// Trapezoidal integration with 1 nm spacing and half-weight endpoints.
inline Triple integrate(double kelvin) {
    static const auto bands = [] {
        std::array<Band, last_nm - first_nm + 1> values{};
        for (int nm = first_nm; nm <= last_nm; ++nm) {
            const PlanckBand band(nm);
            Triple weights = observer(nm);
            const double factor = (nm == first_nm || nm == last_nm) ? 0.5 : 1.0;
            for (double& w : weights) w *= band.amplitude * factor;
            values[nm - first_nm] = {band.exponent, weights};
        }
        return values;
    }();
    Triple xyz{};
    for (const auto& band : bands) {
        const double occupation = 1.0 / std::expm1(band.exponent / kelvin);
        for (int j = 0; j < 3; ++j) xyz[j] += band.weights[j] * occupation;
    }
    return xyz;
}

// XYZ D65 to linear-light sRGB from the sRGB primaries and white point.
// Clamping here would change Y and bias subpixel interpolation.
inline Triple to_rgb(const Triple& xyz) {
    const auto [x,y,z] = xyz;
    return {
         3.240969941904523*x - 1.537383177570094*y - 0.498610760293003*z,
        -0.969243636280880*x + 1.875967501507720*y + 0.041555057407176*z,
         0.055630079696994*x - 0.203976958888977*y + 1.056971514242879*z
    };
}

} // namespace detail

// Unit Y is the luminance of a 6500 K Planck emitter. A 6500 K blackbody
// has a slightly different chromaticity from the sRGB D65 illuminant.
inline Triple xyz(double kelvin) {
    if (!(kelvin > 0.0) || !std::isfinite(kelvin)) return {};
    static const double y0 = detail::integrate(reference_kelvin)[1];
    auto result = detail::integrate(kelvin);
    for (double& v : result) v /= y0;
    return result;
}

inline double luminance(const Triple& rgb) {
    return 0.212639005871510*rgb[0] + 0.715168678767756*rgb[1] + 0.072192315360734*rgb[2];
}

// Upload to one GL_RGB32F 1D texture with linear filtering and clamped
// edges. Samples include both endpoints of a log-temperature axis.
inline const Table& table() {
    static const Table values = [] {
        Table lut{};
        const double step = std::log(max_kelvin/min_kelvin) / (size-1);
        for (int i = 0; i < size; ++i) {
            const double kelvin = min_kelvin * std::exp(i*step);
            const auto rgb = detail::to_rgb(xyz(kelvin));
            for (int j = 0; j < 3; ++j) lut[3*i+j] = static_cast<float>(rgb[j]);
        }
        return lut;
    }();
    return values;
}

// Match the shader lookup, using T_observed = g * T_emitted. The spectral
// shift and intensity transformation are both included in this evaluation.
inline Triple sample(double kelvin) {
    if (!(kelvin >= min_kelvin)) return {};
    const auto& lut = table();
    const double u = std::log2(std::min(kelvin,max_kelvin) / min_kelvin)
                   * ((size-1) / std::log2(max_kelvin / min_kelvin));
    const int i = std::min(static_cast<int>(u), size-2);
    const double f = std::min(u - i, 1.0);
    Triple rgb{};
    for (int j = 0; j < 3; ++j) {
        const double a = lut[3*i+j], b = lut[3*(i+1)+j];
        rgb[j] = a + (b-a)*f;
    }
    return rgb;
}

// One scalar per camera exposure. Multiply every ray by this same factor.
inline double inverse_y(double reference_temperature) {
    const double y = luminance(sample(reference_temperature));
    return y > 0.0 ? 1.0 / y : 0.0;
}

// For the illustrative thermal palette only. Clip out-of-gamut channels
// and normalize the remaining color to unit photopic luminance.
inline Triple chromaticity(double kelvin) {
    auto rgb = sample(kelvin);
    for (double& value : rgb) value = std::max(0.0, value);
    const double y = luminance(rgb);
    if (y > 0.0) for (double& value : rgb) value /= y;
    return rgb;
}

} // namespace photometry
