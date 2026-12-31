#pragma once
#include "engine.hpp"
#include <array>
#include <iterator>

namespace umbra {
// A camera move through a sequence of local ZAMO frames. This is a
// viewing path in Explore. Fall has its own time-like geodesic.
struct Flyby {
    bool active=false;
    double elapsed=0;
    View origin{};
    static constexpr double period=84.,join=5.;
    View at(double seconds) const {
        // Equal-time control points, in units M and degrees. Interpolate
        // the camera and lens only. All photons are traced at each pose.
        using Key=std::array<double,5>;
        static constexpr Key keys[]={
            // r    inclination  azimuth    roll    vertical field
            {40,     87.05,       0,        -7.6,   33.8},
            {36,     89.15,      19,        -4,     39},
            {32,     78.8,       46,       -12,     44},
            {25,     61,         81,       -23,     59},
            {28,     26,        134,       -32,     71},
            {31,     47,        201,        -3,     56},
            {33,     82,        252,        14,     44},
            {42,     95,        294,         7,     38},
            {46,     90.8,      332,        -4,     34}
        };
        constexpr int n=int(std::size(keys));
        double phase=std::fmod(seconds,period)*(n/period);
        int j=std::min(n-1,int(phase));
        double t=phase-j;
        auto channel=[&](int k){
            auto value=[&](int i){
                double turns=(i<0?-1:i>=n?1:0);
                return keys[(i+n)%n][k]+(k==2?turns*360.:0.);
            };
            auto slope=[](double a,double b){
                return a*b>0.?2.*a*b/(a+b):0.;
            };
            double b=value(j),c=value(j+1);
            double in=slope(b-value(j-1),c-b),out=slope(c-b,value(j+2)-c);
            return mix(b,c,t*t*(3.-2.*t))+t*(1.-t)*((1.-t)*in-t*out);
        };
        double u=std::min(seconds/join,1.);
        double w=u*u*u*(10.+u*(-15.+6.*u));
        return {mix(origin.r,channel(0),w),mix(origin.theta,channel(1)*rad,w),
                wrapped(origin.phi+channel(2)*rad*w),origin.yaw*(1.-w),origin.pitch*(1.-w),
                wrapped(origin.roll+w*wrapped(channel(3)*rad-origin.roll)),
                mix(origin.fov,channel(4)*rad,w)};
    }
};
}
