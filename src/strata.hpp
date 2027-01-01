#pragma once

// Axisymmetric absorption and emission reference for the exterior ZAMO.
// No turbulence, colour, tone mapping or separate corona is applied here.
// Radii and pressure are in M, flare is the floor on H/r, depth and core
// are optical depths. Zero height leaves just the midplane layer.
#include "corona.hpp"
#include "disk.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace strata {
struct Model {
    double inner,outer,pressure,flare,depth,core;
};
// Cap the pressure term before adding a small flared component.
// Maximum H/r is then .68/9 + .012 * heightScale (at most 0.100).
inline Model model(double spin,double outer,double edd,double heightScale,double depth) {
    const double inner=disk::isco(spin);
    const double pressure=std::min(.75*inner,1.5*edd*heightScale/disk::efficiency(spin));
    return {inner,outer,.68*pressure,.012*heightScale,depth,.1517*depth};
}
struct Result {
    // The first midplane hit has its own shading pass. Return only its
    // absorbed fraction, including attenuation by gas in front of it.
    double gas=0.,first=0.,other=0.,transmission=1.;
    int crossings=0; // in-range crossings, even if transparent or behind opaque gas
};

namespace detail {
using corona::detail::State;
using corona::detail::smooth;
struct Transfer {
    const Model& m;
    const disk::DiskTable& table;
    const corona::detail::Path& path;
    Result out{};

    double aspect(double u) const {
        return m.flare+m.pressure*u*(1.-std::sqrt(m.inner*u));
    }
    bool inDisk(State p) const {
        return p.u>=1./m.outer && p.u<=1./m.inner;
    }
    bool inGas(State p) const {
        if (!inDisk(p)) return false;
        const double H=aspect(p.u);
        return H>0 && std::abs(p.z)<=5*H;
    }
    double window(double r) const {
        return smooth((1.-r/m.outer)/.48)*smooth((1.-m.inner/r)/.18);
    }
    double shift(double r,double z,double sigma) const {
        const double a=path.eye.a, omega=1./(r*std::sqrt(r)+a);
        const double s2=std::max(0.,1.-z*z), B=1.-a*omega*s2;
        // -(g_tt + 2 Omega g_t_phi + Omega^2 g_phi_phi) at this latitude.
        const double norm=1.-omega*omega*(r*r+a*a)*s2-2*r/sigma*B*B;
        const double energy=path.k.E-omega*path.k.L;
        if (!(energy>0 && norm>0))
            throw std::runtime_error("Invalid circular emitter in atmosphere reference");
        return std::sqrt(norm)/energy;
    }
    double source(double r,double g) const {
        return table.sample(r)/table.peak*smooth((1.-r/m.outer)/.23)*smooth((.88-r/m.outer)/.64)*g*g*g*g;
    }
    double absorb(double tau) {
        const double absorbed=-out.transmission*std::expm1(-tau);
        out.transmission*=std::exp(-tau);
        return absorbed;
    }
    void layer(State p) {
        if (!inDisk(p)) return;
        const double r=1./p.u, g=shift(r,0.,r*r);
        const double mu=g*std::sqrt(std::max(0.,path.k.Q))/r;
        const double weight=absorb(m.core*window(r)/std::max(1.e-4,mu));
        if (out.crossings++==0) out.first=weight;
        else out.other+=weight*source(r,g);
    }
    struct Sample {double opacity,radiance;};
    Sample gas(State p) const {
        if (!inGas(p)) return {};
        constexpr double sqrtTwoPi=2.50662827463100050242;
        const double r=1./p.u, H=aspect(p.u), y=p.z/H, az=path.eye.a*p.z;
        const double sigma=r*r+az*az, g=shift(r,p.z,sigma);
        const double kappa=m.depth*window(r)*std::exp(-.5*y*y)/(sqrtTwoPi*r*H);
        // Unit photon frequency at the eye. The comoving path element
        // is Sigma d(lambda_Mino)/g, while bolometric radiance gets g^4.
        return {kappa*sigma/g,source(r,g)};
    }

    // Each subinterval stays on one side of the midplane. Clip to the
    // finite atmosphere before sampling so a thin layer cannot fall
    // between quadrature nodes when viewed nearly face on.
    void volume(State p,State q,double h,int level=0) {
        if (!(h>0 && m.depth>0 && out.transmission>0)) return;
        const bool left=inGas(p),right=inGas(q);
        if (!left && !right) {
            if ((std::max(p.u,q.u)<1./m.outer || std::min(p.u,q.u)>1./m.inner)
                && p.du*q.du>=0) return;
            const State mid=path.step(p,.5*h);
            if (inGas(mid)) {
                volume(p,mid,.5*h,level+1);
                volume(mid,q,.5*h,level+1);
            }
            return;
        }
        if (left!=right) {
            const double cut=path.locate(p,0.,h,[&](State v){return inGas(v)!=left;});
            if (left) {q=path.step(p,cut);h=cut;}
            else {p=path.step(p,cut);h-=cut;}
        }
        // Keep a quadrature panel within one smooth piece of each
        // radial window. Their second derivatives jump at these joins.
        for (double edge : {.82/m.inner,1./(.24*m.outer),1./(.52*m.outer),1./(.77*m.outer),1./(.88*m.outer)}) {
            if ((p.u-edge)*(q.u-edge)>=0.) continue;
            const double t=path.locate(p,0.,h,[&](State v){return (v.u-edge)*(p.u-edge)<=0.;});
            State cut=path.step(p,t);
            cut.u=edge;
            volume(p,cut,t,level+1);
            volume(cut,q,h-t,level+1);
            return;
        }

        // Two-node Gauss-Legendre optical depth with an exponential
        // transfer update. Normalize the attenuated emission weights
        // so a constant source gives exactly S (1-exp(-tau)).
        constexpr double gap=.57735026918962576451;
        const Sample a=gas(path.step(p,.5*(1.-gap)*h));
        const Sample b=gas(path.step(p,.5*(1.+gap)*h));
        const double tau=.5*h*(a.opacity+b.opacity);
        const double hp=aspect(p.u),hq=aspect(q.u);
        if (level<18 && (tau>.12 ||
            (hp>0 && hq>0 && std::abs(p.z/hp-q.z/hq)>.1))) {
            const State mid=path.step(p,.5*h);
            volume(p,mid,.5*h,level+1);
            volume(mid,q,.5*h,level+1);
            return;
        }
        if (!(tau>0)) return;
        const double w=b.opacity*std::exp(-gap*tau);
        const double mean=a.opacity==0 ? b.radiance :
            (a.opacity*a.radiance+w*b.radiance)/(a.opacity+w);
        out.gas+=absorb(tau)*mean;
    }

    Result run(double scale) {
        const auto& eye=path.eye;
        const auto& k=path.k;
        State p{1./eye.r,eye.c,k.du,k.m*eye.s};
        for (int i=0;i<500000;++i) {
            const double stiffness=k.L*k.L+std::abs(k.Q)+4*k.E*k.E+6*k.K*p.u
                +6*eye.a*eye.a*std::abs(k.Q)*p.u*p.u;
            double h=scale/std::sqrt(stiffness);
            if (p.du!=0.) h=std::min(h,2*scale*std::max(p.u,1./m.outer)/std::abs(p.du));
            State q=path.step(p,h);
            const bool stop=q.u<=0 || q.u>=eye.horizonU;
            if (stop) {
                h=path.locate(p,0.,h,[&](State s){return s.u<=0 || s.u>=eye.horizonU;});
                q=path.step(p,h);
            }
            const bool cross=(p.z>0 && q.z<=0)||(p.z<0 && q.z>=0);
            if (cross) {
                const double t=path.locate(p,0.,h,[&](State s){return s.z*p.z<=0;});
                State hit=path.step(p,t);
                hit.z=0;
                volume(p,hit,t);
                layer(hit);
                volume(hit,q,h-t);
            } else volume(p,q,h);
            if (stop) return out;
            p=q;
        }
        throw std::runtime_error("Atmosphere reference ray did not terminate");
    }
};
} // namespace detail

inline Result integrate(const gr::Camera<double>& eye,gr::Vec3<double> d,
                        const Model& model,const disk::DiskTable& table,double step=.001) {
    if (eye.rain || eye.r<=eye.horizon || !(step>0))
        throw std::invalid_argument("Atmosphere requires an exterior ZAMO and positive step");
    if (model.outer<=model.inner) return {};
    if (!(table.peak>0 && model.inner>eye.horizon && model.pressure>=0 &&
          model.flare>=0 && model.depth>=0 && model.core>=0))
        throw std::invalid_argument("Invalid atmosphere model or disk table");
    const corona::detail::Path path{eye,gr::constants(eye,d),model.inner,model.outer,0.,model.outer};
    return detail::Transfer{model,table,path}.run(step);
}
} // namespace strata
