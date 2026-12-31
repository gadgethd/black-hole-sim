// Standalone CPU validation. Compile with c++ -O2 -std=c++17 tests/disk.cpp.
#include "../src/disk.hpp"
#include "../src/geodesic.cuh"

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {

void require(bool ok, const char* label, double a = 0, double error = 0) {
    if (!ok) {
        std::fprintf(stderr, "%s failed at a=%+.9f, error %.9g\n", label, a, error);
        std::exit(EXIT_FAILURE);
    }
}

// Evaluate Page & Thorne 1974 Eq. 15n in extended precision. The renderer
// instead integrates the angular-momentum equation directly. Special-case
// Schwarzschild to avoid the simultaneous zero of the cubic and s.
double closed_form(double r, double a) {
    const long double x = std::sqrt((long double)r);
    const long double z = std::sqrt((long double)disk::isco(a));
    if (x <= z) return 0;
    long double integral = x - z;
    if (a == 0) {
        const long double t = std::sqrt(3.0L);
        integral -= t/2 * std::log(((x-t)*(z+t))/((x+t)*(z-t)));
    } else {
        const auto pi = std::acos(-1.0L);
        integral -= 1.5L * a * std::log(x / z);
        for (int j = 0; j < 3; ++j) {
            const auto root = 2*std::cos((std::acos(-(long double)a) + 2*j*pi)/3);
            const auto residue = (root-a)*(root-a) / (root*(root*root-1));
            integral -= residue * std::log((x-root)/(z-root));
        }
    }
    return double(integral / (x*x*x*x*(x*x*x-3*x+2*a)));
}

// Integrate E(r)*4 pi r F(r) dr from the ISCO to infinity, for both
// faces, using Simpson quadrature in u = 1/sqrt(r).
double luminosity(double a) {
    constexpr int n = 8192;
    const double h = 1.0 / (n * std::sqrt(disk::isco(a)));
    double result = 0;
    for (int i = 1; i < n; ++i) {
        const double u = i*h, u2 = u*u, u3 = u2*u;
        const double energy = (1-2*u2+a*u3)/std::sqrt(1-3*u2+2*a*u3);
        const double integrand = 3*energy*disk::flux(1/u2,a)/(u2*u3);
        result += ((i&1) ? 4 : 2)*integrand;
    }
    return h*result/3;
}

// A second calculation of the frequency ratio. Use a local stationary
// observer at the hit, followed by the special-relativistic boost into
// the orbiting gas. This avoids the integrator's direct k.u formula.
double gas_shift(double a, double r, double energy, double angular_momentum) {
    const double circumference_radius = std::sqrt(r*r + a*a + 2*a*a/r);
    const double lapse = std::sqrt(r*r - 2*r + a*a) / circumference_radius;
    const double drag = orbit::frameDrag(r,a);
    const double local_frequency = (energy - drag*angular_momentum)/lapse;
    const double cos_angle = angular_momentum / (local_frequency*circumference_radius);
    const double beta = (orbit::omega(r,a) - drag)*circumference_radius/lapse;
    return std::sqrt(1-beta*beta) / ((1-beta*cos_angle)*local_frequency);
}

void frequency_tests() {
    constexpr double rc = 31, east = 0.35, south = 0.1;
    const double radial = -std::sqrt(1-east*east-south*south);
    for (double a : {-0.9, 0.0, 0.9, 0.998}) {
        for (double theta : {0., 1.2}) {
            const auto cam = gr::camera(rc,a,theta,0.,false);
            auto view = [&](double azimuth) {
                auto hit = gr::trace(cam,{radial,south,azimuth},disk::isco(a),40.,0.02,2048);
                require(hit.kind==1 && hit.dt>0 && hit.g>0, "finite retarded disk hit", a);
                const double check = gas_shift(a,hit.r,hit.E,hit.L);
                require(std::abs(hit.g/check-1)<1e-12, "ZAMO to emitter boost", a,
                        hit.g/check-1);
                return hit;
            };
            auto left = view(-east), right = view(east);
            if (theta == 0) {
                require(std::abs(left.g-right.g)<1e-12, "axisymmetry at the pole", a);
                if (a == 0) {
                    const double transverse = std::sqrt((1-3/left.r)/(1-2/rc));
                    require(std::abs(left.g-transverse)<1e-12, "Schwarzschild pole redshift");
                }
            } else if (a == 0) {
                require(std::abs(left.r-right.r)<1e-11, "reflected hit radii");
                require(left.g>1 && right.g<1, "approaching left and receding right");
                const double b = rc*std::sin(theta)*east/std::sqrt(1-2/rc);
                const double v = b*orbit::omega(left.r,0);
                const double ratio = std::pow((1+v)/(1-v),4);
                require(std::abs(std::pow(left.g/right.g,4)/ratio-1)<1e-12,
                        "bolometric beaming asymmetry");
            }
        }
    }
}

} // namespace

int main() {
    const double cases[][2] = {{-0.998,8.99437445480357}, {-0.9,8.71735227960649},
                               {0,6.0}, {0.5,4.23300252953083}, {0.9,2.32088304176189},
                               {0.98,1.61402966763547}, {0.998,1.23697065517518}};
    std::puts("Signed spin   ISCO        eta        closed-form   luminosity   table/peak");
    for (auto& c : cases) {
        const double a = c[0], inner = disk::isco(a);
        require(std::abs(inner-c[1]) < 1e-12, "ISCO", a, inner-c[1]);
        require(disk::flux(inner, a) == 0 && disk::flux(inner*.9, a) == 0,
                "zero torque and no emission inside ISCO", a);
        const auto table = disk::make_table(a,100);
        require(table.peak_r > inner && table.peak_r < inner*2, "position of peak", a);
        require(table.sample(inner) == 0 && table.sample(100.001) == 0, "table support", a);
        double analytic_error = 0, sampling_error = 0;
        for (int i = 0; i < disk::DiskTable::size - 1; ++i) {
            const double x = std::sqrt(inner) + (i+0.5)/table.inv_dx;
            const double r = x*x, ref = closed_form(r,a), q = disk::flux(r,a);
            require(q > 0 && std::isfinite(q), "positive regular flux", a);
            analytic_error = std::max(analytic_error, std::abs(q-ref)/table.peak);
            sampling_error = std::max(sampling_error, std::abs(table.sample(r)-q)/table.peak);
        }
        const double eta = disk::efficiency(a), integral_error = std::abs(luminosity(a) / eta - 1);
        std::printf("%+7.3f    %9.6f   %.7f    %.3g       %.3g        %.3g\n",
                    a, inner, eta, analytic_error, integral_error, sampling_error);
        require(analytic_error < 1e-11, "Page-Thorne closed form", a, analytic_error);
        require(integral_error < 1e-9, "binding-energy recovery", a, integral_error);
        require(sampling_error < 0.0015, "interpolation", a, sampling_error);
    }
    const double q = disk::flux(10,0);
    require(std::abs(q-0.0001136733330408) < 2e-14, "Schwarzschild flux");
    require(std::abs(disk::temperature(q,10,.1,0)-3940982.94) < 0.1, "stellar T");
    require(std::abs(disk::temperature(q,4.3e6,.1,0)-153899.58) < 0.01, "SMBH T");
    require(std::abs(disk::temperature(q,10,.16,0)/disk::temperature(q,10,.01,0)-2.0)
            < 1e-12, "T proportional to accretion rate^0.25");
    require(disk::peak_temperature(10,.1,0) > disk::temperature(q,10,.1,0),
            "peak temperature");
    require(disk::temperature(q,10,0,0)==0, "inactive disk");
    require(disk::make_table(0,5).peak==0, "empty disk");
    frequency_tests();
    std::puts("Thin-disk checks passed.");
    return 0;
}
