#include "strata.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
using strata::Model;
using strata::Result;
using Eye=gr::Camera<double>;
using Ray=gr::Vec3<double>;
constexpr double pi=3.14159265358979323846;

void require(bool condition,const char* reason) {
    if (!condition) {std::fprintf(stderr,"FAIL %s\n",reason); std::exit(1);}
}
void physical(Result v) {
    require(v.gas>=0 && v.other>=0 && std::isfinite(v.gas+v.other) &&
            v.transmission>=0 && v.first>=0 && v.first+v.transmission<=1.+1.e-12,
            "nonnegative radiance and attenuation");
}
double residual(Result a,Result b) {
    physical(a); physical(b);
    require(a.crossings==b.crossings,"in-range crossing count");
    return std::max({std::abs(a.gas-b.gas),std::abs(a.first-b.first),
                     std::abs(a.other-b.other),std::abs(a.transmission-b.transmission)});
}
void radial() {
    const auto table=disk::make_table(0.,42.);
    const Model m{6.,42.,0.,.04,.12,.4};
    double worst=0;
    for (double z : {0.,.02,-.067,.14,.201}) {
        // A radial Schwarzschild sight stays at fixed latitude. In the
        // untapered band d tau = C dr / (r sqrt(1-(3-z^2)/r)).
        const double C=std::abs(z)>5*m.flare ? 0. :
            m.depth*std::exp(-.5*z*z/(m.flare*m.flare))/(std::sqrt(2*pi)*m.flare);
        auto primitive=[&](double r){return 2*C*std::atanh(std::sqrt(1.-(3.-z*z)/r));};
        for (double sign : {-1.,1.}) {
            auto tail=[&](double r){
                const Eye eye=gr::camera(r,0.,std::acos(z),0.,false);
                const Result v=strata::integrate(eye,{sign,0.,0.},m,table);
                physical(v);
                require(!v.crossings && v.first==0 && v.other==0,"radial ray misses core");
                if (!C) require(v.gas==0 && v.transmission==1,"five-height cutoff");
                return v.transmission;
            };
            const double tau=sign*std::log(tail(17.)/tail(9.));
            worst=std::max(worst,std::abs(tau-(primitive(17.)-primitive(9.))));
        }
    }
    std::printf("Radial Schwarzschild optical depths, maximum absolute error %.3g\n",worst);
    require(worst<1.e-10,"analytic optical depth");
}

void thinLimit() {
    // Choose the observer latitude by integrating the Schwarzschild
    // bending angle from r0 to a known first equatorial radius R.
    constexpr double r0=30.,R=12.,b=4.;
    constexpr int n=2048;
    const double du=(1./R-1./r0)/n, E=std::sqrt(1.-2./r0), s=b*E/r0;
    double angle=0;
    for (int i=0;i<=n;++i) {
        const double u=1./r0+i*du;
        angle+=(i==0||i==n ? 1 : i%2 ? 4 : 2)*b/std::sqrt(1.-b*b*u*u*(1.-2*u));
    }
    const Eye eye=gr::camera(r0,0.,pi/2-angle*du/3.,0.,false);
    const Ray d{-std::sqrt(1.-s*s),s,0.};
    const auto table=disk::make_table(0.,40.);
    Model m{6.,40.,0.,1.e-7,.12,.18};
    // In the height -> 0 limit the two half-Gaussians bracket a core.
    // The local source and incidence cosine are constant across them.
    const double g=std::sqrt(1.-3./R)/E, mu=g*b*E/R;
    const double F=std::exp(-.5*m.depth*std::erf(5/std::sqrt(2.))/mu);
    const double C=std::exp(-m.core/mu), t=(.88-R/m.outer)/.64;
    const double S=std::pow(g,4)*table.sample(R)/table.peak*t*t*(3.-2.*t);
    const Result expected{S*(1.-F)*(1.+F*C),F*(1.-C),0.,F*C*F,1};
    const double error=residual(strata::integrate(eye,d,m,table),expected);
    std::printf("Unresolved Gaussian and ordered core, thin-limit discrepancy %.3g\n",error);
    require(error<5.e-7,"thin atmosphere limit");

    m.depth=0;
    require(residual(strata::integrate(eye,d,m,table),{0.,1.-C,0.,C,1})<1.e-10,
            "single transparent layer");
    m.core=0;
    require(residual(strata::integrate(eye,d,m,table),{0.,0.,0.,1.,1})==0,
            "vacuum counts geometric crossings");
    // sin(incidence above the plane) < 1e-4, W=1, so tau=0.36.
    const Eye grazing=gr::camera(12.,0.,pi/2-1.e-7,0.,false);
    m.core=.000036;
    const Result v=strata::integrate(grazing,{-std::sqrt(1.-1.e-12),1.e-6,0.},m,table);
    require(residual(v,{0.,1.-std::exp(-.36),0.,std::exp(-.36),1})<1.e-12,
            "grazing incidence floor");
}

// Independent canonical Kerr Hamiltonian in outgoing coordinates. Integrate
// r, theta, their covariant momenta, transmission and gas radiance together.
// This also uses the direct Page-Thorne integral and lapse/dragging form
// of the emitter normalization instead of lookup interpolation and g_ab.
struct Canonical {
    using State=std::array<double,6>;
    double a,L,E,peak;
    Model m;
    State p;
    Canonical(const Eye& c,Ray d,Model model,double peakQ):a(c.a),peak(peakQ),m(model) {
        const double r=c.r,B=r*r+a*a,D=B-2*r,s=std::sin(c.theta);
        const double sigma=B-a*a*s*s,A=B*B-a*a*D*s*s;
        L=-d.z*s*std::sqrt(A/sigma);
        E=std::sqrt(D*sigma/A)+2*r*a*L/A;
        p={r,c.theta,(a*L-B*E-d.x*std::sqrt(D*sigma))/D,-d.y*std::sqrt(sigma),1.,0.};
    }
    static double ramp(double t) {
        t=std::clamp(t,0.,1.);
        return t*t*(3-2*t);
    }
    double W(double r) const {
        return ramp((r-m.inner)/(.18*r))*ramp((m.outer-r)/(.48*m.outer));
    }
    double source(double r,double g) const {
        return disk::flux(r,a)/peak*ramp((m.outer-r)/(.23*m.outer))*ramp((.88*m.outer-r)/(.64*m.outer))*std::pow(g,4);
    }
    double shift(double r,double s,double sigma) const {
        const double B=r*r+a*a,D=B-2*r,A=B*B-D*a*a*s*s;
        const double omega=1/(std::pow(r,1.5)+a), relative=omega-2*r*a/A;
        return std::sqrt(sigma*D/A-A*s*s/sigma*relative*relative)/(E-omega*L);
    }
    State rhs(const State& v) const {
        const double r=v[0],s=std::sin(v[1]),z=std::cos(v[1]);
        const double B=r*r+a*a,pr=v[2],sigma=r*r+a*a*z*z;
        State k{a*L-B*E-(B-2*r)*pr,-v[3],(r-1)*pr*pr+2*r*E*pr,
                a*a*E*E*s*z-L*L*z/(s*s*s),0.,0.};
        if (r>m.inner && r<m.outer) {
            const double H=m.flare*r+m.pressure*(1.-std::sqrt(m.inner/r));
            if (std::abs(r*z)<=5*H) {
                const double g=shift(r,s,sigma);
                const double density=std::exp(-.5*std::pow(r*z/H,2))/(std::sqrt(2*pi)*H);
                k[4]=-v[4]*m.depth*W(r)*density*sigma/g;
                k[5]=-k[4]*source(r,g);
            }
        }
        return k;
    }
    State step(double h) const {
        auto next=[&](State k,double t) {
            for (int j=0;j<6;++j) k[j]=p[j]+t*k[j];
            return k;
        };
        const auto k1=rhs(p),k2=rhs(next(k1,h/2)),k3=rhs(next(k2,h/2)),k4=rhs(next(k3,h));
        State q=p;
        for (int j=0;j<6;++j) q[j]+=h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
        return q;
    }
    Result run() {
        Result result;
        for (int i=0;i<200000;++i) {
            const double h=.0005/(E*(1.+p[0])+std::abs(L)+std::abs(p[3]));
            auto q=step(h);
            if ((p[1]-pi/2)*(q[1]-pi/2)<0) {
                double lo=0,hi=h;
                for (int j=0;j<42;++j) {
                    const double t=.5*(lo+hi);
                    if ((p[1]-pi/2)*(step(t)[1]-pi/2)<=0) hi=t;
                    else lo=t;
                }
                q=step(.5*(lo+hi));
                q[1]=pi/2;
                const double r=q[0];
                if (r>=m.inner && r<=m.outer) {
                    const double g=shift(r,1.,r*r);
                    const double mu=g*std::abs(q[3])/r;
                    const double T=q[4]*std::exp(-m.core*W(r)/std::max(1.e-4,mu));
                    if (result.crossings++==0) result.first=q[4]-T;
                    else result.other+=(q[4]-T)*source(r,g);
                    q[4]=T;
                }
            }
            if (q[0]<=orbit::horizon(a) || (q[0]>m.outer && q[0]>p[0])) {
                result.gas=q[5];
                result.transmission=q[4];
                return result;
            }
            p=q;
        }
        require(false,"canonical ray terminated");
        return {};
    }
};
void independent() {
    struct Case {double a,beta,b; int hits;};
    const Case trials[]={{-.93,-.95,8.5,2},{-.93,.42,7.3,2},{0.,-.42,5.2,2},
                         {.56,-.42,6.1,2},{.998,-.42,3.7,3},{.998,.42,5.7,3},
                         {.998,-.95,3.7,2},{.56,.95,3.2,1}};
    double worst=0;
    for (auto [a,beta,b,hits] : trials) {
        const Eye eye=gr::camera(40.,a,1.38,.42,false);
        const auto table=disk::make_table(a,36.);
        const Model m{table.inner,36.,.8,.02,.15,.25};
        const double s=b*std::sqrt(.95)/40.;
        const Ray d{-std::sqrt(1-s*s),s*std::cos(beta),s*std::sin(beta)};
        const Result v=strata::integrate(eye,d,m,table);
        const Result exact=Canonical(eye,d,m,table.peak).run();
        const double error=residual(v,exact);
        require(v.crossings==hits,"multi-layer coverage");
        worst=std::max(error,worst);
    }
    // A camera embedded in the Gaussian must not see a full column
    // in every direction. Cover outgoing and horizon-bound rays.
    const Eye eye=gr::camera(12.,.82,1.56,.12,false);
    const auto table=disk::make_table(eye.a,36.);
    const Model m{table.inner,36.,.8,.024,.6,.3};
    const Ray embedded[]={{.12,.12,std::sqrt(1.-.0288)},
                          {-.95,-.3,std::sqrt(1.-.95*.95-.09)}};
    for (auto d : embedded) {
        const Result v=strata::integrate(eye,d,m,table);
        require(v.gas>0 && v.transmission<1,"embedded atmosphere");
        worst=std::max(worst,residual(v,Canonical(eye,d,m,table.peak).run()));
    }
    std::printf("Canonical Kerr transfer, maximum absolute discrepancy %.3g\n",worst);
    require(worst<3.e-7,"canonical transfer");
}
void convergence() {
    struct Case { double a,r,theta; };
    const Case cameras[]={{.56,40.,1.51},{.998,22.,1.19},{-.92,29.,1.35}};
    double halving=0,symmetry=0;
    int n=0,multiple=0,gas=0;
    for (auto [a,r,theta] : cameras) {
        const auto tab=disk::make_table(a,26.5);
        const Model m{tab.inner,26.5,.8,.02,.3,.6};
        const Eye eye=gr::camera(r,a,theta,0.,false);
        const Eye mirror=gr::camera(r,a,pi-theta,1.,false);
        for (int i=0;i<6;++i) for (int j=0;j<4;++j) {
            const double x=.18*(i+.52-3),y=.17*(j+.57-2),w=1/std::sqrt(1+x*x+y*y);
            const Ray d{-w,-w*y,w*x};
            const Result v=strata::integrate(eye,d,m,tab);
            const Result fine=strata::integrate(eye,d,m,tab,.0005);
            const Result reflected=strata::integrate(mirror,{d.x,-d.y,d.z},m,tab);
            halving=std::max(halving,residual(v,fine));
            symmetry=std::max(symmetry,residual(v,reflected));
            ++n;
            if (v.crossings>=2) ++multiple;
            if (v.gas>1.e-6) ++gas;
        }
    }
    std::printf("%d rays (%d emitting, %d repeated hits), maximum step-halving change %.3g, reflection %.3g\n",
                n,gas,multiple,halving,symmetry);
    require(gas>35 && multiple>0,"off-axis coverage");
    require(halving<1.e-7 && symmetry<1.e-9,"transfer convergence and symmetry");
}
} // namespace

int main() {
    radial();
    thinLimit();
    independent();
    convergence();
}
