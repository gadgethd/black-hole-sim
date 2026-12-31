// Standalone checks. Optionally pass the original CIE 1931 2-degree CSV
// as the only argument to independently recompute the reference results.
#include "../src/photometry.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>

namespace {
using photometry::Triple;
using photometry::detail::PlanckBand;

void require(bool ok, const char* what, double value = 0) {
    if (!ok) {
        std::fprintf(stderr, "Photometry failure: %s (%.12g)\n", what, value);
        std::exit(EXIT_FAILURE);
    }
}

void physics() {
    const double anchor = PlanckBand(555)(6500);
    require(std::abs(anchor / 42706.32590871602 - 1) < 1e-12,
            "555 nm spectral radiance per nm", anchor);
    // For I_nu/nu^3 invariant, the wavelength form is
    // I_obs(lambda) = g^5 I_emit(g lambda) = B_lambda(lambda, g T).
    for (double t : {1800., 6500., 2.5e5, 1.e7}) {
        for (double nm : {360., 437., 555., 695., 830.}) {
            for (double g : {0.2, 0.65, 1.0, 1.8, 5.0}) {
                const double shift = std::pow(g,5) * PlanckBand(g*nm)(t);
                const double camera = PlanckBand(nm)(g*t);
                require(std::abs(shift/camera-1) < 2e-13, "spectral redshift", g);
            }
        }
        const double peak_nm = 2.897771955185173e6 / t;
        const double peak = PlanckBand(peak_nm)(t);
        require(peak > PlanckBand(peak_nm*.999)(t) && peak > PlanckBand(peak_nm*1.001)(t),
                "Wien displacement", t);

        // Integrate all wavelengths independently of the visible band in
        // log lambda. A Lambertian blackbody emits pi times the radiance.
        constexpr double sigma = 5.67037441918443e-8;
        constexpr double pi = 3.14159265358979323846;
        constexpr int n = 2048;
        constexpr double step = 16.0 / n;
        double total = 0;
        for (int i=0; i<n; ++i) {
            const double nm = peak_nm * std::exp(-4.0 + (i+.5)*step);
            total += PlanckBand(nm)(t) * nm * step;
        }
        const double ratio = pi*total / (sigma*std::pow(t,4));
        require(std::abs(ratio-1) < 5e-12, "Stefan-Boltzmann integration", ratio);
    }
    // A high-temperature optical passband tends to linear scaling in T.
    const double high = photometry::luminance(photometry::sample(1.e10));
    const double half = photometry::luminance(photometry::sample(5.e9));
    require(std::abs(high/half-2) < 5e-6, "Rayleigh-Jeans limit", high/half);

    const auto white = photometry::detail::to_rgb({0.3127/0.3290,1.,0.3583/0.3290});
    for (double v : white) require(std::abs(v-1) < 1.e-12, "D65 white", v);
    require(photometry::xyz(6500)[1] == 1., "relative Y reference");
}

struct Reference { double kelvin, x, y, relative_y; };

// Integrated xy chromaticities and relative photopic radiances, computed
// separately from CIE data DOI 10.25039/CIE.DS.xvudnb9b. These numbers
// are test results for complete spectra. No observer table is embedded.
constexpr Reference references[] = {
    {400,    .7304701416, .2695196373, 4.28667670517e-24},
    {800,    .6813341312, .3179315383, 2.63286027092e-12},
    {1000,   .6527506433, .3444617081, 8.74514471900e-10},
    {1500,   .5857179312, .3931213205, 2.51920022837e-6},
    {2000,   .5266774843, .4132970081, 1.50939072316e-4},
    {2856,   .4475351653, .4074283255, 6.42786136283e-3},
    {4000,   .3804396009, .3767469502, 8.22799649440e-2},
    {5772,   .3265531623, .3358339513, 6.00064269755e-1},
    {6500,   .3135260347, .3236286621, 1.0},
    {10000,  .2806337846, .2882884140, 4.31582311176},
    {40000,  .2472034110, .2447212542, 5.97130824756e1},
    {1.e5,   .2425826496, .2380284683, 1.84780352895e2},
    {1.e7,   .2399028663, .2340763485, 2.11231204495e4},
    {1.e10,  .2398772798, .2340383788, 2.11510495199e7}
};

double delta_xy(const Triple& xyz, const Reference& r) {
    const double sum = xyz[0]+xyz[1]+xyz[2];
    return std::hypot(xyz[0]/sum-r.x, xyz[1]/sum-r.y);
}

void check_reference_csv(const char* path) {
    std::ifstream file(path);
    std::array<Triple,471> observer{};
    for (int nm=360; nm<=830; ++nm) {
        auto& data = observer[nm-360];
        int wave = 0;
        char a=0,b=0,c=0;
        file >> wave >> a >> data[0] >> b >> data[1] >> c >> data[2];
        require(file && wave==nm && a==',' && b==',' && c==',', "CIE CSV row", nm);
    }
    auto integrate = [&](double t) {
        // Use B_nu and the frequency-to-wavelength Jacobian to check
        // the production B_lambda function. Integrate on a 1 nm grid.
        Triple result{};
        for (int i=0; i<=470; ++i) {
            const double speed = 299792458.0, planck = 6.62607015e-34, k = 1.380649e-23;
            const double lambda = (360+i)*1.e-9, nu = speed/lambda;
            const double bnu = 2*planck*std::pow(nu,3)/(speed*speed*std::expm1(planck*nu/(k*t)));
            const double weight = (i==0 || i==470) ? .5 : 1.;
            for (int j=0; j<3; ++j)
                result[j] += bnu * (nu/lambda) * 1.e-9 * weight * observer[i][j];
        }
        return result;
    };
    const double y6500 = integrate(6500)[1];
    require(std::abs(y6500/4498563.658692545-1)<1.e-11, "CIE Y for 6500 K", y6500);
    for (const auto& r : references) {
        const auto xyz = integrate(r.kelvin);
        require(delta_xy(xyz,r)<8e-11, "CIE reference xy", r.kelvin);
        require(std::abs(xyz[1]/y6500/r.relative_y-1)<8e-12, "CIE reference Y", r.kelvin);
    }
    std::puts("Recomputed test references from the supplied CIE data.");
}

void observer_fit() {
    double worst_y = 0, worst_xy = 0;
    for (const auto& r : references) {
        const auto xyz = photometry::xyz(r.kelvin);
        const double error_y = std::abs(xyz[1]/r.relative_y-1);
        const double error_xy = delta_xy(xyz,r);
        if (r.kelvin >= 2000) {
            worst_y = std::max(worst_y,error_y);
            worst_xy = std::max(worst_xy,error_xy);
        } else {
            // The Gaussian approximation is weakest in the far red.
            // Below 800 K even the reference Y is less than 3e-12.
            require(error_y < (r.kelvin >= 800 ? .009 : .26), "cold emitter Y", r.kelvin);
            require(error_xy < (r.kelvin >= 800 ? .027 : .15), "cold emitter xy", r.kelvin);
        }
    }
    std::printf("CIE fit at test spectra >= 2000 K: max relative Y %.6g, max xy distance %.6g\n",
                worst_y,worst_xy);
    require(worst_y < .0022 && worst_xy < .0038, "observer fit");
}

void lookup() {
    const auto& table = photometry::table();
    const double dt = std::log(photometry::max_kelvin/photometry::min_kelvin)/(photometry::size-1);
    double worst_y=0, worst_rgb=0, worst_hot=0, previous=0;
    for (int i=0; i<photometry::size; ++i) {
        const Triple node{table[i*3],table[i*3+1],table[i*3+2]};
        const double y = photometry::luminance(node);
        require(std::isfinite(y) && y > previous, "monotonic finite radiance", i);
        previous = y;
        if (i==photometry::size-1) break;
        const double t = photometry::min_kelvin * std::exp((i+.5)*dt);
        const auto interpolated = photometry::sample(t);
        const auto xyz = photometry::xyz(t);
        const auto direct = photometry::detail::to_rgb(xyz);
        const double error = std::abs(photometry::luminance(interpolated)/xyz[1]-1);
        worst_y = std::max(worst_y,error);
        if (t>=2000) worst_hot = std::max(worst_hot,error);
        const double peak = std::max({direct[0],direct[1],direct[2]});
        for (int j=0; j<3; ++j)
            worst_rgb = std::max(worst_rgb,std::abs(interpolated[j]-direct[j])/peak);
        const double unit_y = photometry::luminance(photometry::chromaticity(t));
        require(std::abs(unit_y-1)<1.e-12, "unit-Y palette", t);
        require(std::abs(photometry::inverse_y(t)*photometry::luminance(interpolated)-1)<1.e-12,
                "camera exposure reference",t);
    }
    std::printf("Table midpoint errors: relative Y %.6g, Y >= 2000 K %.6g, RGB/peak %.6g\n",
                worst_y,worst_hot,worst_rgb);
    require(worst_y < .002 && worst_rgb < .002 && worst_hot < .0001, "log-temperature table");
    require(photometry::sample(399.) == Triple{}, "cold cutoff");
    require(photometry::sample(std::numeric_limits<double>::quiet_NaN()) == Triple{}, "invalid T");
    require(photometry::sample(1.e11) == photometry::sample(1.e10), "upper saturation");
    require(photometry::inverse_y(0.) == 0, "zero reference");
}
} // namespace

int main(int argc, char** argv) {
    if (argc==2) check_reference_csv(argv[1]);
    physics();
    observer_fit();
    lookup();
    std::puts("Visible photometry checks passed.");
}
