#include "../src/corona.hpp"
#include "orbit.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using corona::Moments;
using Ray=gr::Vec3<double>;
constexpr double pi=3.14159265358979323846;

void require(bool ok,const char* test) {
    if (!ok) {std::fprintf(stderr,"FAIL %s\n",test);std::exit(1);}
}
double relative(Moments a,Moments b) {
    double worst=0;
    for (int i=0;i<2;++i) {
        require(std::isfinite(a[i]) && std::isfinite(b[i]) && a[i]>=0. && b[i]>=0.,
                "finite nonnegative plasma moments");
        worst=std::max(worst,std::abs(a[i]-b[i])/std::max(1.e-18,b[i]));
    }
    return worst;
}
double smooth(double a,double b,double x) {
    double t=std::clamp((x-a)/(b-a),0.,1.);
    return t*t*(3.-2.*t);
}
template<class F>
Moments quadrature(double low,double high,F integrand) {
    constexpr int N=32768;
    Moments total{};
    for (int i=0;i<=N;++i) {
        auto sample=integrand(low+(high-low)*i/N);
        double w=(i==0 || i==N)?1:i%2?4:2;
        for (int j=0;j<2;++j) total[j]+=w*sample[j];
    }
    for (double& x : total) x*=(high-low)/(3.*N);
    return total;
}
Moments radialIntegral(double r0,double lower,double upper,double range,double z) {
    // Schwarzschild radial null geodesic, dr/d(affine) = ±E.
    double E=std::sqrt(1.-2./r0);
    return quadrature(lower,upper,[&](double r) {
        double g=std::sqrt((1.-2./r)*(1.-.84*.84*(1.-z*z)/r))/E;
        double j=std::pow(6./r,3)/6*std::exp(-.5*std::pow(z/.177,2))
            *smooth(2,2.8,r)*(1.-smooth(.48*range,range,r));
        double value=j*std::pow(g,3)/E;
        return Moments{value,value*g};
    });
}
void radial() {
    const double range=40.;
    double worst=0;
    for (double r : {2.14,4.,13.,39.,70.}) {
        for (double z : {0.,.15,-.38,1.}) {
            auto eye=gr::camera(r,0.,std::acos(z),0.,false);
            for (double x : {-1.,1.}) {
                auto measured=corona::moments(eye,{x,0.,0.},6.,0.,.8,range);
                auto expected=radialIntegral(r,x<0?2.:std::min(r,range),
                                             x<0?std::min(r,range):range,range,z);
                worst=std::max(worst,relative(measured,expected));
            }
        }
    }
    std::printf("40 radial Schwarzschild integrals, worst relative residual %.3g\n",worst);
    require(worst<1.e-6,"radial quadrature");

    // Closed-form g-weighted difference in the untapered equatorial band.
    // E^5 Ig = integral 36 u (1−2u)^2 (1−b u)^2 du, with b=0.84^2.
    auto primitive=[](double u) {
        constexpr double b=.84*.84;
        return 36*u*u*(.5+u*(-(4+2*b)/3+u*((4+8*b+b*b)/4+
               u*(-(8*b+4*b*b)/5+u*(4*b*b)/6))));
    };
    auto tail=[&](double r) {
        auto eye=gr::camera(r,0.,pi/2,0.,false);
        return std::pow(eye.E0,5)*corona::moments(eye,{1.,0.,0.},6.,0.,0.,range)[1];
    };
    double exact=primitive(.25)-primitive(.125);
    double err=std::abs((tail(4.)-tail(8.))/exact-1.);
    std::printf("Analytic radial Ig, relative residual %.3g\n",err);
    require(err<1.e-8,"closed-form second moment");
}

void obscuration() {
    constexpr double r0=40., outer=48., C=.8, z=.011;
    // Find the nearer face on a radial path in ordinary radius. At the
    // chosen latitude, the disk has two radial intersections.
    double lo=13.5, hi=r0;
    for (int i=0;i<60;++i) {
        double r=.5*(lo+hi);
        double H=C*(1.-std::sqrt(6./r))*(1.-smooth(.56,1.,r/outer));
        if (r*z>H) hi=r;
        else lo=r;
    }
    const auto expected=radialIntegral(r0,hi,r0,outer,z);
    double worst=0;
    for (double side : {-1.,1.}) {
        auto eye=gr::camera(r0,0.,std::acos(side*z),.3,false);
        auto hit=corona::moments(eye,{-1.,0.,0.},6.,outer,C,outer);
        auto plane=corona::moments(eye,{-1.,0.,0.},6.,outer,0.,outer);
        auto hidden=corona::moments(eye,{-1.,0.,0.},6.,0.,C,outer);
        worst=std::max(worst,relative(hit,expected));
        require(hit[0]<plane[0] && relative(plane,hidden)<1.e-12,"opaque first face");
    }
    std::printf("Finite photosphere cutoff r %.8g M, relative residual %.3g\n",hi,worst);
    require(worst<1.e-8,"nearer surface truncates integral");
}

void spherical() {
    // Exact Kerr spherical photon orbit at r=3, outside the prograde
    // ISCO. Its first contact latitude is known analytically. Integrate
    // in theta with the separated angular potential and normalize the
    // plasma four-velocity by a direct metric contraction.
    constexpr double r=3.,a=.95,range=26.,theta0=1.1;
    const double delta=r*r-2*r+a*a, inner=orbit::isco(a);
    const double xi=(r*r+a*a-2*r*delta/(r-1))/a;
    const double eta=4*r*r*delta/((r-1)*(r-1))-(xi-a)*(xi-a);
    double worst=0;
    for (double side : {-1.,1.}) {
        auto eye=gr::camera(r,a,side>0?theta0:pi-theta0,.43,false);
        double E=eye.E0/(1-eye.omega*xi), L=xi*E;
        double dz=-L/(eye.s*eye.bScale);
        Ray d{0.,side*std::sqrt(1-dz*dz),dz};
        require(r>inner && std::abs(gr::constants(eye,d).Q/(E*E)-eta)<1.e-11,
                "spherical ray initialization");
        for (double C : {0.,.1,.8,1.3}) {
            double end=std::acos(C*(1.-std::sqrt(inner/r))/r);
            auto expected=quadrature(theta0,end,[&](double theta) {
                double s=std::sin(theta), z=std::cos(theta), sigma=r*r+a*a*z*z;
                double F=2*r/sigma, gtt=F-1, gtp=-a*F*s*s;
                double gpp=(r*r+a*a+a*a*F*s*s)*s*s;
                double alpha=std::sqrt(-gtt+gtp*gtp/gpp);
                double omega=-gtp/gpp+alpha*(.84*s/std::sqrt(r))/std::sqrt(gpp);
                double g=std::sqrt(-gtt-2*omega*gtp-omega*omega*gpp)/(E-omega*L);
                double thetaRate=E*std::sqrt(eta+a*a*z*z-xi*xi*z*z/(s*s));
                double j=std::pow(6./r,3)/6*std::exp(-.5*std::pow(z/.177,2));
                double I=j*g*g*g*sigma/thetaRate;
                return Moments{I,I*g};
            });
            auto measured=corona::moments(eye,d,inner,range,C,range);
            worst=std::max(worst,relative(measured,expected));
        }
    }
    std::printf("8 inclined Kerr spherical-orbit integrals, worst relative residual %.3g\n",worst);
    require(worst<1.e-8,"inclined Kerr reference");
}

void convergence() {
    // Off-axis rays through a finite disc, an equatorial disc and a
    // transparent scene with the plasma still present. The offset grid
    // includes short paths through the taper just before occultation.
    double worst=0;
    for (int i=0;i<3;++i) {
        const double a=i==0?.56:i==1?.998:-.92;
        const double r=i==0?40.:i==1?22.:29.;
        const double theta=i==0?86.6*pi/180:i==1?1.19:1.35;
        const auto eye=gr::camera(r,a,theta,0.,false);
        const double inner=orbit::isco(a),outer=i==2?0.:26.5,C=i==0?.8:0.,range=26.5;
        for (int j=0;j<4;++j) {
            for (int k=0;k<6;++k) {
                const double x=(k+.52-3)*.18, y=(j+.57-2)*.17;
                const double s=1/std::sqrt(1+x*x+y*y);
                const Ray d{-s,-s*y,s*x};
                const auto measured=corona::moments(eye,d,inner,outer,C,range);
                const corona::detail::Path fine{eye,gr::constants(eye,d),inner,outer,C,range};
                const auto expected=fine.integrate(.0005);
                require(measured[0]>0 && measured[1]>0,"positive off-axis plasma");
                worst=std::max(worst,relative(measured,expected));
            }
        }
    }
    std::printf("72 off-axis rays, worst step-halving relative residual %.3g\n",worst);
    require(worst<1.e-7,"corona quadrature convergence");
}
}

int main() {
    radial();
    obscuration();
    spherical();
    convergence();
}
