#pragma once

// Double-precision reference for a prescribed optically thin plasma.
// Exterior ZAMO camera, unit photon frequency in the observer's frame.
// The two outputs are integrated bolometric radiance and its g moment.
#include "geodesic.cuh"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace corona {
using Moments = std::array<double,2>;
namespace detail {

inline double smooth(double x) {
    x=std::clamp(x,0.,1.);
    return x*x*(3.-2.*x);
}
struct State {
    double u,z,du,dz; // 1/r, cos(theta), and derivatives in past Mino time
    State add(State d,double h) const {
        return {u+h*d.u,z+h*d.z,du+h*d.du,dz+h*d.dz};
    }
};
struct Path {
    const gr::Camera<double>& eye;
    gr::Constants<double> k;
    double inner,outer,height,range;
    // Differentiated radial and polar potentials. Both momenta evolve
    // continuously through turns without picking a square-root branch.
    State rhs(State p) const {
        const double a2=eye.a*eye.a, b=a2*k.E*k.E;
        const double common=b-k.L*k.L-k.Q;
        return {p.du,p.dz,p.u*(common+p.u*(3*k.K-2*a2*k.Q*p.u)),
                p.z*(common-2*b*p.z*p.z)};
    }
    State step(State p,double h) const {
        auto a=rhs(p), b=rhs(p.add(a,h*.5)), c=rhs(p.add(b,h*.5)), d=rhs(p.add(c,h));
        return p.add(a,h/6).add(b,h/3).add(c,h/3).add(d,h/6);
    }
    Moments density(State p) const {
        if (p.u<=1./range || p.u>=eye.horizonU) return {};
        const double u=p.u, r=1./u, z=p.z, a=eye.a;
        const double s2=std::max(0.,1.-z*z), sigma=r*r+a*a*z*z;
        const double delta=(r-eye.horizon)*(r-1.+eye.halfGap);
        const double A=(r*r+a*a)*sigma+2*r*a*a*s2;
        // sin(theta) cancels analytically between v and sqrt(g_phi_phi).
        const double omega=(2*a*r+.84*sigma*std::sqrt(u*delta))/A;
        const double v2=.84*.84*u*s2;
        const double energy=k.E-omega*k.L;
        if (!(energy>0)) throw std::runtime_error("Nonpositive plasma-frame energy");
        const double g=std::sqrt(delta*sigma/A*(1.-v2))/energy;
        const double j=36.*u*u*u*std::exp(-.5*z*z/(.177*.177))
            *smooth((r-eye.horizon)/.8)*smooth((1.-r/range)/.52);
        // d(affine parameter) = Sigma d(Mino time). Converting to
        // comoving path length contributes 1/g to the bolometric g^4.
        const double I=j*g*g*g*sigma;
        return {I,I*g};
    }
    double gap(State p) const {
        if (p.u<1./outer) return std::abs(p.z)+1./outer-p.u;
        if (p.u>1./inner) return std::abs(p.z)+p.u-1./inner;
        const double H=height*(1.-std::sqrt(inner*p.u))*smooth((1.-1./(p.u*outer))/.44);
        return std::abs(p.z)-p.u*H;
    }
    // Reintegrate trial substeps with RK4. The production solver instead
    // interpolates its third-order position polynomial for intersections.
    template<class Reached>
    double locate(State p,double lo,double hi,Reached reached) const {
        for (int j=0;j<42;++j) {
            const double t=.5*(lo+hi);
            if (reached(step(p,t))) hi=t;
            else lo=t;
        }
        return .5*(lo+hi);
    }
    double contact(State p,State q,double h) const {
        if (!(outer>inner && inner>0)) return -1;
        const bool cross=(p.z>0 && q.z<=0)||(p.z<0 && q.z>=0);
        double middle=h;
        if (cross) middle=locate(p,0,h,[&](State s){return p.z*s.z<=0;});
        if (!(height>0)) {
            if (!cross) return -1;
            const double u=step(p,middle).u;
            return u>=1./outer && u<=1./inner ? middle : -1;
        }
        // Splitting at z=0 catches a complete transit through both faces
        // within a single step, including arbitrarily small thickness.
        const double side=gap(p)<0 ? -1. : 1.;
        auto entered=[&](State s){return side*gap(s)<=0;};
        double begin=0;
        State a=p;
        for (int j=0;j<(cross?2:1);++j) {
            const double end=j?h:middle;
            const State b=end==h?q:step(p,end);
            if (entered(b)) return locate(p,begin,end,entered);
            // Same-side grazing contact. A local quadratic estimates the
            // extremum, and the actual RK path must reach the surface.
            const double left=side*gap(a), right=side*gap(b);
            if (std::min(left,right)<.003) {
                const double mid=.5*(begin+end);
                const double center=side*gap(step(p,mid));
                if (center<=0) return locate(p,begin,mid,entered);
                const double curvature=left-2*center+right;
                if (curvature>0) {
                    const double t=mid+.25*(end-begin)*(left-right)/curvature;
                    if (t>begin && t<end && entered(step(p,t)))
                        return locate(p,begin,t,entered);
                }
            }
            begin=end; a=b;
        }
        return -1;
    }
    Moments integrate(double scale) const {
        State p{1./eye.r,eye.c,k.du,k.m*eye.s};
        Moments sum{},left=density(p);
        for (int n=0;n<500000;++n) {
            // Resolve polar motion, radial curvature and nearly radial
            // rays whose angular momentum alone would allow very long steps.
            const double stiffness=k.L*k.L+std::abs(k.Q)+4*k.E*k.E+6*k.K*p.u
                +6*eye.a*eye.a*std::abs(k.Q)*p.u*p.u;
            double h=scale/std::sqrt(stiffness);
            if (p.du!=0.)
                h=std::min(h,2*scale*std::max(p.u,1./range)/std::abs(p.du));
            State q=step(p,h);
            bool stop=q.u<=0 || q.u>=eye.horizonU;
            if (stop) {
                h=locate(p,0,h,[&](State s){return s.u<=0 || s.u>=eye.horizonU;});
                q=step(p,h);
            }
            const double cut=contact(p,q,h);
            if (cut>=0) {h=cut;q=step(p,h);stop=true;}
            // Clip the quadrature to the emitting volume. This matters
            // for an observer just inside its edge looking away from it.
            const double edge=1./range;
            double start=0.,end=h;
            if ((p.u-edge)*(q.u-edge)<0) {
                const double t=locate(p,0,h,[&](State s){return (s.u-edge)*(p.u-edge)<=0;});
                if (p.u>edge) end=t;
                else start=t;
            }
            const Moments mid=density(step(p,.5*(start+end))),right=density(q);
            for (int i=0;i<2;++i) sum[i]+=(end-start)/6*(left[i]+4*mid[i]+right[i]);
            if (stop) return sum;
            p=q;
            left=right;
        }
        throw std::runtime_error("Corona reference ray did not terminate");
    }
};
} // namespace detail

inline std::array<double,2> moments(const gr::Camera<double>& c,gr::Vec3<double> d,
                                    double inner,double outer,double photosphere,double range) {
    if (c.rain || c.r<=c.horizon)
        throw std::invalid_argument("The corona reference requires an exterior ZAMO camera");
    if (range<=c.horizon) return {};
    return detail::Path{c,gr::constants(c,d),inner,outer,photosphere,range}.integrate(.001);
}
} // namespace corona
