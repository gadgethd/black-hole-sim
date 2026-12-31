// Independent photosphere intersections in advanced Kerr coordinates.
#include "../src/geodesic.cuh"
#include "../src/orbit.hpp"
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

void require(bool pass,const char* test) {
    if (!pass) {
        std::fprintf(stderr,"FAIL %s\n",test);
        std::exit(1);
    }
}
double sq(double x) {return x*x;}
Sight direction(double x,double beta) {
    double a=std::sqrt(1-x*x);
    return {x,a*std::cos(beta),a*std::sin(beta)};
}
struct Disc {
    double inner,outer,C;
    double height(double r) const {
        if (r<inner||r>outer) return 0;
        double x=std::clamp((r/outer-.56)/.44,0.,1.);
        return C*(1-std::sqrt(inner/r))*(1-x*x*(3-2*x));
    }
    Hit shoot(const Camera& eye,Sight d,double step,double* colatitude=nullptr) const {
        return gr::trace(eye,d,inner,outer,step,24000,
            [colatitude](double,double theta,double,double){if(colatitude)*colatitude=theta;},C);
    }
};

void radial() {
    // A radial ray in Schwarzschild has fixed theta. On the untapered
    // part H/r peaks at 9 r_in/4. At this inclination the ray grazes
    // the surface exactly, without crossing the equator or changing side.
    const Disc disk{6,44,.8};
    const double peak=2.25*disk.inner, mu=disk.height(peak)/peak;
    for (double side : {-1.,1.}) {
        for (double perturbation : {1.e-5,0.,-1.e-5,-.85}) {
            double z=mu*(1+perturbation);
            const auto eye=gr::camera(51.,0.,std::acos(side*z),.3,false);
            auto h=disk.shoot(eye,{-1.,0.,0.},.112);
            if (perturbation>0.) {
                require(h.kind==0,"ray clears tangent");
                continue;
            }
            double lo=peak, hi=disk.outer;
            for (int i=0;i<60;++i) {
                double mid=.5*(hi+lo);
                if (disk.height(mid)/mid>=z) lo=mid;
                else hi=mid;
            }
            double r=perturbation==0?peak:hi;
            require(h.kind==1 && h.order==0,"first radial surface");
            require(std::abs(h.r-r)<(perturbation==0?2.e-5:1.e-8),"radial radius");
            double dt=51-r+4*std::log(49/(r-2));
            require(std::abs(h.dt-dt)<3.e-5,"radial KS lookback");
        }
        const auto inside=gr::camera(peak,0.,std::acos(.5*side*mu),0.,false);
        for(double dx : {-1.,1.}) {
            auto h=disk.shoot(inside,{dx,0.,0.},.112);
            require(h.kind==1 && dx*(h.r-peak)>0. && h.dt>0,"first exit of embedded observer");
            require(std::abs(disk.height(h.r)-.5*mu*h.r)<1.e-8,"embedded exit lies on surface");
        }
    }
    const auto equator=gr::camera(51.,0.,pi/2,0.,false);
    auto edge=disk.shoot(equator,{-1.,0.,0.},.112);
    require(edge.kind==1 && std::abs(edge.r-disk.outer)<1.e-7,"equatorial ray meets outer lip");
    std::puts("Radial tangency, equatorial lip and embedded camera exits passed");
}

// Independent first-order canonical ODE for the past ray. The same
// constants of motion initialize the two solvers, but this one uses
// r, theta, ingoing momenta and RK4 instead of inverse radius, a rotating
// angular vector, RKN steps or interpolated photosphere events.
struct Hamiltonian {
    using State=std::array<double,6>; // r,theta,phi,lookback,p_r,p_theta
    double a,E,L;
    State p;
    Hamiltonian(const Camera& c,Sight d) : a(c.a) {
        const auto k=gr::constants(c,d);
        E=k.E;L=k.L;
        const double r=c.r, P=(r*r+a*a)*E-a*L, D=r*r-2*r+a*a;
        const double pr=k.du<0?k.K/(P-r*r*k.du):(P+r*r*k.du)/D;
        p={r,c.theta,c.phi,0.,pr,k.m};
    }
    State rhs(const State& q) const {
        const double r=q[0], s=std::sin(q[1]), c=std::cos(q[1]), D=q[4];
        const double C=r*r+a*a;
        return {C*E-a*L-(C-2*r)*D,-q[5],a*E-a*D-L/(s*s),
                (r*r+a*a*c*c)*E+2*r*D,(r-1)*D*D-2*r*E*D,
                a*a*E*E*s*c-L*L*c/(s*s*s)};
    }
    State plus(const State& k,double h) const {
        State q=p;
        for (int j=0;j<6;++j) q[j]+=h*k[j];
        return q;
    }
    State step(double h) const {
        auto k1=rhs(p), k2=rhs(plus(k1,h/2)), k3=rhs(plus(k2,h/2)), k4=rhs(plus(k3,h));
        State q=p;
        for (int j=0;j<6;++j) q[j]+=h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
        return q;
    }
    int firstHit(Disc disc) {
        auto inside=[&](const State& q){
            return std::abs(q[0]*std::cos(q[1])) < disc.height(q[0]);
        };
        bool embedded=inside(p);
        int order=0;
        for (int i=0;i<90000;++i) {
            const double h=.0007/(E*(1+p[0])+std::abs(L)+std::abs(p[5]));
            auto next=step(h);
            const bool hit=inside(next)!=embedded;
            if (hit) {
                double lo=0,hi=h;
                for (int j=0;j<44;++j) {
                    double x=.5*(lo+hi);
                    if (inside(step(x))==embedded) lo=x;
                    else hi=x;
                }
                next=step(.5*(lo+hi));
            }
            if ((p[1]-pi/2)*(next[1]-pi/2)<0 && p[0]>orbit::horizon(a)) ++order;
            p=next;
            if(hit) return order;
            if(p[0]>disc.outer+80 || !std::isfinite(p[0])) break;
        }
        return -1;
    }
    double shift() const {
        const double r=p[0], s2=sq(std::sin(p[1])), F=2*r/(r*r+a*a*(1-s2));
        const double gtt=F-1,gtp=-a*F*s2,gpp=s2*(r*r+a*a+a*a*F*s2);
        const double omega=1/(r*std::sqrt(r)+a);
        return std::sqrt(-(gtt+2*gtp*omega+gpp*omega*omega))/(E-omega*L);
    }
};
void reference() {
    int count=0,rain=0,higher=0;
    double worst[4]{};
    for (double a : {-.93,0.,.58,.998}) {
        for (double r : {32.,orbit::horizon(a)-.02}) {
            bool plunge=r<3;
            const auto eye=gr::camera(r,a,plunge?1.30:1.53,.37,plunge);
            Disc disk{orbit::isco(a),36.,.8};
            int found=0;
            for (int i=0;i<500 && found<8;++i) {
                const auto d=direction(2*(i+.5)/500-1,i*2.399963229728653);
                double theta=0;
                auto h=disk.shoot(eye,d,.004,&theta);
                if(h.kind!=1 || std::abs(h.L)<.02 || h.E<.17)continue;
                Hamiltonian ray(eye,d);
                int order=ray.firstHit(disk);
                require(order==h.order,"earliest surface and equator order");
                const double error[]={std::abs(h.r-ray.p[0]),std::abs(std::remainder(h.phi-ray.p[2],2*pi)),
                                      std::abs(h.dt-ray.p[3]),std::abs(h.g/ray.shift()-1)};
                for(int j=0;j<4;++j) {
                    require(std::isfinite(error[j]),"finite shift and event");
                    worst[j]=std::max(worst[j],error[j]);
                }
                require(std::abs(h.r*std::abs(std::cos(theta))-disk.height(h.r))<1.e-7,
                        "recorder follows emitting latitude");
                ++found;++count;rain+=plunge;higher+=order>0;
            }
        }
    }
    std::printf("%d independent intersections, %d plunging, %d indirect, "
                "max dr %.3g, dphi %.3g, dt %.3g, dg/g %.3g\n",
                count,rain,higher,worst[0],worst[1],worst[2],worst[3]);
    require(count>=48 && rain>=16 && higher>0,"independent comparison coverage");
    require(worst[0]<1.e-5 && worst[1]<1.e-6 && worst[2]<1.e-5 && worst[3]<1.e-6,
            "advanced Kerr reference");
}

void convergence() {
    // The source event generally lies between integration nodes. Its
    // fractional position therefore changes at every step halving.
    // Compare an ensemble rather than a single fortuitous alignment.
    double error[3]{};
    for (double a : {-.97,0.,.58,.98}) {
        const auto eye=gr::camera(32.,a,1.33,.1,false);
        const Disc disk{orbit::isco(a),40.,.8};
        for (int j=0;j<11;++j) {
            const auto d=direction(-.98+.025*j,.55);
            auto fine=disk.shoot(eye,d,.001);
            require(fine.kind==1,"reference photosphere");
            for (int i=0;i<3;++i) {
                auto h=disk.shoot(eye,d,.1/(1<<i));
                require(h.kind==1,"step-halved photosphere");
                error[i]+=std::abs(h.r/fine.r-1)+std::abs(h.g/fine.g-1)+
                    std::abs(h.dt/fine.dt-1)+std::abs(std::remainder(h.phi-fine.phi,2*pi));
            }
        }
    }
    const double rate=std::log2(error[0]/error[2])*.5;
    require(rate>3.2 && rate<4.8 && error[0]>error[1] && error[1]>error[2],
            "fourth-order event convergence");
    std::printf("44 surface intersections, step-halving errors %.4g, %.4g, %.4g, rate %.3f\n",
                error[0],error[1],error[2],rate);
}

void critical() {
    // The Schwarzschild critical impact is 3 sqrt(3). These rays turn
    // outside the photon sphere, crossing the inner hole several times.
    const auto eye=gr::camera(32.,0.,1.1,0.,false);
    const Disc disk{6.,50.,.8};
    for (int i=0;i<3;++i) {
        double b=(1+std::pow(.1,i+3))*std::sqrt(27.);
        double lateral=b*eye.E0/eye.r;
        auto d=direction(-std::sqrt(1-lateral*lateral),2*pi*(13-3*i)/40);
        auto h=disk.shoot(eye,d,.006), fine=disk.shoot(eye,d,.002);
        require(h.kind==1 && fine.kind==1 && h.order==i+2 && fine.order==h.order,
                "near-critical image order");
        require(std::abs(h.r/fine.r-1)<2.e-6,"near-critical emitting radius");
    }
    std::puts("Second-, third- and fourth-order images near the critical curve passed");
}

void regression() {
    int n=0,different=0,large=0,disc=0;
    double error=0;
    for (double a : {-.998,0.,.65,.998}) {
        const double rh=orbit::horizon(a), ri=orbit::isco(a);
        for(double r : {40.,rh,std::max(.05,2-rh+.001)}) {
            const double theta=r>30 ? 1.51 : 1.30;
            auto c=gr::camera(r,a,theta,.2,r<30);
            auto cf=gr::camera(float(r),float(a),float(theta),.2f,r<30);
            for(double coefficient : {.1,.8,.75*ri}) {
                for (int i=0;i<384;++i) {
                    auto d=direction(2*(i+.5)/384-1,i*2.399963229728653);
                    auto ref=gr::trace(c,d,ri,26.5,.009,10000,{},coefficient);
                    float step=r<30 && std::abs(a)>.9 ? .066f:.112f;
                    auto h=gr::trace(cf,{float(d.x),float(d.y),float(d.z)},float(ri),26.5f,
                                     step,1024,{},float(coefficient));
                    require(h.kind!=3 && std::isfinite(h.dt+h.g+h.r+h.phi),"finite termination");
                    ++n;
                    if (ref.kind!=h.kind) {++different;continue;}
                    if (h.kind!=1) continue;
                    ++disc;
                    require(h.g>0 && h.dt>0,"future frequency and past lookback");
                    double q=std::max({std::abs(h.r/ref.r-1),std::abs(h.g/ref.g-1),
                                       std::abs(std::remainder(h.phi-ref.phi,2*pi)),
                                       std::abs(h.dt-ref.dt)/(1+ref.dt),double(std::abs(h.order-ref.order))});
                    if (q>.001) ++large;
                    error+=q;
                }
            }
        }
    }
    std::printf("Adaptive float versus fine double, %d/%d classes match, %d/%d "
                "disc residuals above 0.001, mean %.4g\n",n-different,n,large,disc,error/disc);
    require(different<=4 && large<disc/50 && error/disc<.0004,"adaptive agreement");
}
}

int main() {
    for(double dz:{-1.e-7,-1.e-9,0.,1.e-9,1.e-7}){
        auto host=gr::camera(40.,.998,pi*.5+dz,0.,false);
        auto gpu=gr::gpuCamera(40.,.998,pi*.5+dz,false);
        require(gpu.c==float(host.c),"equatorial camera orientation");
    }
    radial();
    reference();
    convergence();
    critical();
    regression();
}
