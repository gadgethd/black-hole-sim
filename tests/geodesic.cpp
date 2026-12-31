// Deterministic, standalone scientific regression tests. No CUDA or test
// framework is required to exercise the exact production tracing template.
#include "../src/geodesic.cuh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
constexpr double pi = 3.14159265358979323846;
using Sight = gr::Vec3<double>;
using Camera = gr::Camera<double>;
using Hit = gr::Hit<double>;

[[noreturn]] void fail(const char* test, double value = 0, double expected = 0) {
    std::fprintf(stderr, "FAIL %s (got %.16g, expected %.16g)\n", test, value, expected);
    std::exit(1);
}
void require(bool p, const char* test) { if (!p) fail(test); }
void near(double value, double expected, double tol, const char* test) {
    if (!(std::abs(value - expected) <= tol)) fail(test, value, expected);
}
Sight dir(double x, double beta) {
    const double perp = std::sqrt(1 - x*x);
    return {x, perp * std::cos(beta), perp * std::sin(beta)};
}
double sq(double x) { return x*x; }
double length(Sight d) { return std::sqrt(sq(d.x)+sq(d.y)+sq(d.z)); }

// Independent Hamiltonian reference in advanced Kerr coordinates (v,r,theta,
// phi), retaining canonical momenta p_r and p_theta. Neither the production
// inverse-radius equations nor its rotating-vector angular chart are used.
struct Hamiltonian {
    using State = std::array<double,6>; // v, r, theta, phi, p_r, p_theta
    double a, E, L;
    State p;

    Hamiltonian(const Camera& c, Sight d) : a(c.a) {
        const double r = c.r, s = std::sin(c.theta), C = r*r+a*a;
        const double sigma = C - sq(a*s), delta = C-2*r;
        const double A = C*C - delta*sq(a*s), F = 2*r/sigma;
        double kv, kr, kphi;
        if (c.rain) {
            const double w = std::sqrt(2*r/C);
            kv = 1 - (C*w + d.x * std::sqrt(A)) / (sigma*(1+w));
            kr = -(C*w + d.x*std::sqrt(A)) / sigma;
            kphi = -a*w / (sigma*(1+w))
                 - d.x*a*(sigma+2*r/(1+w))/(sigma*std::sqrt(A));
        } else {
            const double norm = std::sqrt(delta*sigma);
            kv = (std::sqrt(A)-d.x*C) / norm;
            kr = -d.x*std::sqrt(delta/sigma);
            kphi = (2*r*a/std::sqrt(A) - d.x*a) / norm;
        }
        kphi -= d.z*std::sqrt(sigma/A)/s;
        const double kth = -d.y / std::sqrt(sigma);
        // Lower the indices with the actual advanced-coordinate metric.
        E = (1-F)*kv - kr + F*a*s*s*kphi;
        L = s*s*(-a*F*kv - a*kr + (C+F*sq(a*s))*kphi);
        const double pr = kv - a*s*s*kphi, pth = sigma*kth;
        near(-E*kv + pr*kr + pth*kth + L*kphi, 0, 1e-12, "null camera metric contraction");
        p = {r, r, c.theta, c.phi, pr, pth};
    }
    State rhs(const State& q) const {
        const double r=q[1], s=std::sin(q[2]), c=std::cos(q[2]), D=q[4];
        const double C=r*r+a*a;
        return {a*a*E*s*s-C*D-a*L,
                C*E-a*L-(C-2*r)*D,
                -q[5],
                a*E-a*D-L/(s*s),
                (r-1)*D*D-2*r*E*D,
                a*a*E*E*s*c-L*L*c/(s*s*s)};
    }
    State plus(State q, const State& k, double h) const {
        for (int i=0; i<6; ++i) q[i] += h*k[i];
        return q;
    }
    State rk(double h) const {
        auto k1=rhs(p), k2=rhs(plus(p,k1,h/2)), k3=rhs(plus(p,k2,h/2)), k4=rhs(plus(p,k3,h));
        State out=p;
        for (int i=0; i<6; ++i) out[i] += h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
        return out;
    }
    State firstCrossing() {
        for (int n=0; n<100000; ++n) {
            const double h=0.00025/(1+p[1]+std::abs(L)+std::abs(p[5]));
            auto next=rk(h);
            if (next[2]>=pi/2) {
                double lo=0, hi=h;
                for (int i=0; i<42; ++i) {
                    const double mid=(lo+hi)/2;
                    if (rk(mid)[2] >= pi/2) hi=mid;
                    else lo=mid;
                }
                return rk((lo+hi)/2);
            }
            p=next;
        }
        fail("independent Hamiltonian failed to intersect");
    }
};

void hamiltonianComparison() {
    struct Case { double r,a,dx,beta; bool rain; };
    const Case cases[] = {
        {30,0,-.93,1.10,false}, {30,.70,-.50,1.10,false}, // radial turn
        {30,.98,-.93,-.60,false}, {30,-.92,.10,1.10,false},
        {3,.98,-.5,.35,false}, {3,.7,.6,-.6,false},
        {1.4,0,.6,-.6,true}, {1,.7,.1,-.6,true}, {1,.98,.6,.35,true},
        {.8,-.92,-.5,1.10,true}, {.8,.98,.1,-.6,true}
    };
    double maxR=0, maxPhi=0, maxDt=0;
    for (auto t: cases) {
        auto c=gr::camera(t.r,t.a,1.22,.46,t.rain);
        auto d=dir(t.dx,t.beta);
        Hamiltonian ref(c,d);
        auto q=ref.firstCrossing();
        const auto hit=gr::trace(c,d,1.15,90.,.004,10000);
        require(hit.kind==1 && hit.order==0, "disk as first crossing");
        near(hit.E,ref.E,2e-13,"conserved E");
        near(hit.L,ref.L,2e-13,"conserved L");
        const double dr=std::abs(hit.r-q[1]);
        const double dp=std::abs(std::remainder(hit.phi-q[3],2*pi));
        const double dt=std::abs(hit.dt-(q[1]-q[0]));
        maxR=std::max(maxR,dr); maxPhi=std::max(maxPhi,dp); maxDt=std::max(maxDt,dt);
        near(dr,0,2e-7,"Hamiltonian hit radius");
        near(dp,0,2e-8,"Hamiltonian hit azimuth");
        near(dt,0,2e-7,"Hamiltonian travel time");
    }
    std::printf("11 independent Hamiltonian intersections, max |dr| %.3g M, |dphi| %.3g rad, |dt| %.3g M\n",
                maxR,maxPhi,maxDt);
}

void criticalCurves() {
    // Finite ZAMO screen. b = L/E; the equatorial circular null orbits
    // have b = a +/- r_ph^(3/2). Test capture either side of both edges.
    for (double a : {-.998,-.8,0.,.55,.95,.998}) {
        auto c=gr::camera(30.,a,pi/2,0.,false);
        for (double sense : {-1.,1.}) {
            const double rph=2*(1+std::cos((2./3)*std::acos(-sense*a)));
            const double critical=a+sense*rph*std::sqrt(rph);
            if (a==0) near(std::abs(critical),3*std::sqrt(3.),1e-13,"Schwarzschild shadow radius");
            for (double f : {1-1e-6,1+1e-6}) {
                const double b=f*critical, L=b*c.E0/(1-c.omega*b), z=-L/c.bScale;
                const auto h=gr::trace(c,{-std::sqrt(1-z*z),0.,z},0.,0.,.012,18000);
                near(h.L/h.E,b,1e-13,"camera impact parameter");
                if (h.kind!=(f<1?0:2)) fail("critical equatorial curve",h.kind,f<1?0:2);
            }
        }
    }
    const double halfAngle=2*std::atan(2./std::sqrt(27.));
    auto c=gr::camera(2.,0.,pi/2,0.,true);
    for (double sense : {-1.,1.}) {
        const double psi=halfAngle+sense*1e-5;
        auto h=gr::trace(c,{-std::cos(psi),0.,std::sin(psi)},0.,0.,.012,10000);
        if (h.kind!=(sense<0?0:2)) fail("rain shadow angle on horizon",h.kind,sense<0?0:2);
    }
    std::printf("12 equatorial critical impact parameters bracketed at 1 ppm, horizon rain shadow %.6f deg\n",
                halfAngle*180/pi);
}

void scattering() {
    // Independent quadrature of the Schwarzschild orbit equation.
    // Substitute u = up - (up-u0) x^2 to remove the turning-point pole.
    const double r=250.;
    auto c=gr::camera(r,0.,pi/2,0.,false);
    double worst=0;
    for (double b : {5.1962,5.21,5.4,8.,20.,100.}) {
        double lo=0, hi=1./3;
        for (int i=0; i<60; ++i) {
            const double u=(lo+hi)/2;
            if (sq(1/b)-u*u*(1-2*u)>0) lo=u;
            else hi=u;
        }
        const double up=(lo+hi)/2;
        auto leg=[&](double u0) {
            constexpr int n=8192;
            double total=0;
            for (int i=0;i<=n;++i) {
                const double u=up-(up-u0)*sq(double(i)/n);
                const double y=2*std::sqrt((up-u0)/(up+u-2*(up*up+u*up+u*u)));
                total+=(i==0 || i==n ? 1 : (i%2 ? 4 : 2))*y;
            }
            return total/(3*n);
        };
        const double phi=leg(1/r)+leg(0.);
        const double z=b*std::sqrt(1-2/r)/r;
        auto h=gr::trace(c,{-std::sqrt(1-z*z),0.,z},0.,0.,.002,20000);
        require(h.kind==2,"scattered light reaches the sky");
        const double err=std::hypot(h.sky.x-std::cos(phi),h.sky.y-std::sin(phi));
        near(err,0,1e-6,"Schwarzschild deflection vs quadrature");
        worst=std::max(worst,err);
    }
    std::printf("Schwarzschild bend against independent quadrature, worst sky chord %.3g\n",worst);
}

void sphericalPhoton() {
    // Non-equatorial bound orbit. Exhaustion is expected for a ray placed
    // on the critical curve rather than to either side of it.
    const double r=2.4, a=.9, delta=r*r-2*r+a*a;
    const double xi=(r*r+a*a-2*r*delta/(r-1))/a;
    const double eta=4*r*r*delta/sq(r-1)-sq(xi-a);
    const auto c=gr::camera(r,a,pi/2,0.,false);
    const double z=-xi*c.E0/((1-c.omega*xi)*c.bScale);
    double err=0, last=-1, low=pi, high=0;
    auto h=gr::trace(c,{0.,std::sqrt(1-z*z),z},0.,0.,.018,360,
        [&](double radius,double theta,double phi,double dt) {
            require(dt>last && std::isfinite(phi),"spherical orbit clock");
            last=dt;
            low=std::min(low,theta);
            high=std::max(high,theta);
            err=std::max(err,std::abs(radius-r));
        });
    require(h.kind==3 && h.steps==360,"bounded spherical photon");
    require(low<1 && high>2.1,"spherical photon samples both hemispheres");
    near(h.Q/sq(h.E),eta,2e-12,"spherical Carter parameter");
    near(err,0,2e-10,"spherical photon radius drift");
    std::printf("Inclined spherical photon radial drift %.3g M over %d steps\n",err,h.steps);
}

void radialTiming() {
    for (double r : {30.,2.1,2.,1.8,1.,.05}) {
        auto c=gr::camera(r,0.,1.15,.7,true);
        const auto h=gr::trace(c,{1.,0.,0.},0.,0.,.06,1000,
            [&](double radius,double theta,double phi,double dt) {
                near(dt,radius-r,1e-9,"advanced KS radial lookback");
                near(theta,c.theta,1e-14,"constant theta");
                near(phi,c.phi,1e-14,"constant phi");
            });
        require(h.kind==2,"sky exists behind horizon");
        near(h.g,1./(1+std::sqrt(2/r)),2e-14,"rain redshift");
        near(length(h.sky),1.,5e-15,"sky normalization");
    }
    const double r=18;
    auto c=gr::camera(r,0.,1.3,.7,false);
    auto h=gr::trace(c,{-1.,0.,0.},0.,0.,.031,1000,
        [&](double R,double,double,double dt) {
            near(dt,r-R-4*std::log((R-2)/(r-2)),1e-9,"outgoing KS radial lookback");
        });
    require(h.kind==0,"captured radial light");
    auto outward=gr::trace(c,{1.,0.,0.},0.,0.,.1,1000);
    near(outward.g,1/std::sqrt(1-2/r),1e-14,"static gravitational blueshift");
    std::puts("Schwarzschild radial null timing and frequency, including r = 0.05 M, passed");
}

void convergence() {
    const auto c=gr::camera(17.,.87,1.15,.4,false);
    const auto k=gr::constants(c,dir(-.93,.62));
    const auto f=gr::detail::systemFor(c.a,k);
    double errs[3]{};
    for (int level=0;level<3;++level) {
        gr::detail::State<double> b{{1/c.r,c.s,0.,c.c},{k.du,-k.m*c.c,-k.b,k.m*c.s}};
        const int steps=32<<level;
        const double h=.31/steps;
        for (int i=0;i<steps;++i) {
            b=gr::detail::advance(f,b,h,b.v.u>0?1.:-1.).end;
            const auto q=b.q, v=b.v;
            const double u=q.u, z=q.z, ae2=sq(c.a*k.E), j2=k.Q+sq(k.L);
            const double radial=sq(k.E)+u*u*(ae2-j2+u*(2*k.K-u*c.a*c.a*k.Q));
            const double polar=k.Q+z*z*(ae2-j2-z*z*ae2);
            const double err=std::max({std::abs(sq(v.u)-radial),std::abs(sq(v.z)-polar),
                                      std::abs(q.x*v.y-q.y*v.x+k.L),
                                      std::abs(sq(q.x)+sq(q.y)+sq(z)-1)});
            errs[level]=std::max(errs[level],err);
        }
    }
    const double ratio1=errs[0]/errs[1], ratio2=errs[1]/errs[2];
    require(ratio1>12 && ratio1<22 && ratio2>12 && ratio2<22,"fourth order convergence");
    require(errs[2]<1e-7,"bounded null and angular invariant drift");
    std::printf("Invariant drift %.3g -> %.3g -> %.3g, step-halving ratios %.2f and %.2f\n",
                errs[0],errs[1],errs[2],ratio1,ratio2);
}

void floatRegression() {
    // Deterministic equal-area sky samples include the rotation axis,
    // the ergoregion, the event horizon and the interior cutoff.
    int count=0, matched=0, directions=0, outliers=0;
    double sum=0;
    for (double a : {0.,.3,.9,.998,-.998}) {
        const double rh=1+std::sqrt(1-a*a), end=std::max(.05,2-rh+.001);
        for (double r : {30.,rh+.01,rh,end}) {
            const bool rain=r<30;
            const double theta=rain ? 1.30 : 0.;
            const auto c=gr::camera(r,a,theta,.5,rain);
            const auto cf=gr::camera(float(r),float(a),float(theta),.5f,rain);
            for (int i=0; i<384; ++i) {
                Sight d=dir(2*(i+.5)/384-1,i*2.399963229728653);
                auto ref=gr::trace(c,d,6.,25.,.012,10000);
                auto h=gr::trace(cf,{float(d.x),float(d.y),float(d.z)},6.f,25.f,.085f,640);
                require(h.kind!=3,"ray budget");
                require(std::isfinite(h.phi+h.r+h.dt+h.g+h.sky.x+h.sky.y+h.sky.z),
                        "finite production ray");
                ++count;
                if (ref.kind!=h.kind) continue;
                ++matched;
                if (h.kind==0) continue;
                require(h.dt>0 && h.g>0,"clock and frequency positive");
                const double error=h.kind==2 ?
                    length({h.sky.x-ref.sky.x,h.sky.y-ref.sky.y,h.sky.z-ref.sky.z}) :
                    std::hypot((h.r-ref.r)/ref.r,std::remainder(h.phi-ref.phi,2*pi));
                ++directions;
                sum+=error;
                if (error>.001) ++outliers;
            }
        }
    }
    require(count-matched<=2,"float and reference endpoint class agreement");
    require(outliers*100<directions && sum/directions<.0002,"float directional accuracy");
    std::printf("Float vs fine double, %d/%d endpoint classes agree, mean positional error %.3g, "
                "%d/%d above 0.001\n",matched,count,sum/directions,outliers,directions);
}
} // namespace

int main() {
    criticalCurves();
    scattering();
    sphericalPhoton();
    radialTiming();
    hamiltonianComparison();
    convergence();
    floatRegression();
    return 0;
}
