#pragma once

#include "engine.hpp"
#include "orbit.hpp"

namespace umbra {

// Independent construction of the vacuum capture boundary for a local
// zero-angular-momentum observer. There are no sampled geodesics here.
// The normalized Kerr radial potential has a double root p:
// R(r) = (r-p)^2 ((r+p)^2 - K/p), K = Q/E^2 + (L/E-a)^2.
struct CriticalSample {
    V direction;
    double photonRadius, xi, K;
};
class CriticalCurve {
    double r,a,s,sigma,rootA,alpha,omega,minP,maxP;
    double rootK(double p) const {
        return 2*p*std::sqrt((p-1)*(p-1)-(1-a*a))/(p-1);
    }
public:
    CriticalCurve(double radius,double spin,double theta):
        r(radius),a(spin),s(std::sin(theta)),sigma(r*r+sq(a*std::cos(theta))),
        rootA(std::sqrt((r*r+a*a)*sigma+2*r*sq(a*s))),
        alpha(std::sqrt(sigma*(sq(r-1)-(1-a*a)))/rootA),
        omega(2*a*r/sq(rootA)),
        minP(orbit::photon(std::abs(a))),maxP(orbit::photon(-std::abs(a))){}

    CriticalSample at(double chi) const {
        // Parameterize the angular momentum ellipse at the observer.
        // This avoids dividing by small spin or sin(theta) at the pole.
        const double c=std::cos(chi);
        double lo=minP,hi=maxP;
        for(int i=0;i<52 && hi-lo>5e-16;i++){
            double p=(lo+hi)*.5;
            double delta=sq(p-1)-(1-a*a);
            double ax=p*p+a*a-2*p*delta/(p-1);
            if(ax>a*s*(a*s+rootK(p)*c))lo=p;else hi=p;
        }
        const double p=a==0?3.:(lo+hi)*.5;
        const double k=rootK(p),b=a*s+k*c,xi=s*b;
        const double denom=1-omega*xi,energy=alpha/denom;
        // The signed radial factor remains smooth if the observer is
        // inside the photon region or exactly at the spherical orbit.
        double dr=-(r-p)*std::sqrt(std::max(0.,sq(r+p)-k*k/p))/(rootA*denom);
        return {{dr,-energy*k*std::sin(chi)/std::sqrt(sigma),
                     -energy*b*std::sqrt(sigma)/rootA},p,xi,k*k};
    }
};
}
