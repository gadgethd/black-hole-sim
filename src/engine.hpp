#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace umbra {
inline constexpr double pi = 3.14159265358979323846;
inline constexpr double rad = pi / 180.;
template<class T> constexpr T sq(T x){return x*x;}
template<class T> constexpr T clamp(T x,T l,T h){return x<l?l:x>h?h:x;}
template<class T> constexpr T mix(T a,T b,T t){return a+(b-a)*t;}
inline double wrapped(double a) { return std::remainder(a,2*pi); }
struct V {
    double x{}, y{}, z{};
    V operator+(V q) const {return {x+q.x,y+q.y,z+q.z};}
    V operator-(V q) const {return {x-q.x,y-q.y,z-q.z};}
    V operator*(double q) const {return {x*q,y*q,z*q};}
    double length() const {return std::sqrt(x*x+y*y+z*z);}
    V unit() const {return *this*(1.0/std::max(1e-15,length()));}
};
inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}

// In the observer's orthonormal tetrad components are out, south, east.
// A stereographic lens is useful for the wide celestial sphere during a fall.
struct Frame { V forward,right,up; double tanHalf; bool stereo;
    V sight(double x, double y) const {
        const V p=right*(tanHalf*x)+up*(tanHalf*y);
        if(!stereo) return (forward+p).unit();
        double q=dot(p,p); return (forward*(1-q)+p*2)*(1/(1+q));
    }
};
struct View {
    double r=40, theta=86.6*rad, phi=0, yaw=0, pitch=0, roll=-4.8*rad, fov=37.5*rad;
    bool rain=false,stereo=false;
    Frame axes() const {
        double cy=std::cos(yaw),sy=std::sin(yaw),cp=std::cos(pitch),sp=std::sin(pitch);
        double cr=std::cos(roll),sr=std::sin(roll);
        V forward={-cy*cp,-sp,sy*cp},right={sy,0,cy},up={cy*sp,-cp,-sp*sy};
        return {forward,right*cr+up*sr,up*cr-right*sr,std::tan(fov*(stereo?.25:.5)),stereo};
    }
};
enum class Layer : int { Thermal, Shift, Temperature, Order, Delay, Visible };
enum class Quality : int { Adaptive, Native, Precision, Settled };
struct Scene {
    View view;
    double spin=.56, mass=4.3e6, edd=.07, outer=26.5, turbulence=1.16;
    double time=0, exposure=0, sky=.85, optics=.28;
    double shutter=0, drift=0;
    // The thermal palette is a scaled temperature axis. Visible is independent.
    double paletteK=3860, heightScale=0, corona=0, gas=0;
    // Positive only in the orbital light-curve experiment.
    double emitter=0, emitterPhase=0, background=1;
    bool disk=true,atmosphere=false;
    Layer layer=Layer::Thermal;
    bool inAtmosphereMode() const {
        return atmosphere&&heightScale>0&&disk&&!view.rain&&layer==Layer::Thermal&&emitter==0;
    }
    bool hasGas() const {return inAtmosphereMode()&&gas>0;}
    bool hasDisc() const {return disk&&(!inAtmosphereMode()||gas>0);}
};
struct Scan {
    View view;
    double spin,inner,outer;
    float step;
    int limit,width,height;
    float aspect,shiftX,shiftY;
    int refine=0;
    float photosphere=0;
    bool improve=false, complete=false, hold=false;
    bool same(const Scan& p) const {
        // Axisymmetry removes phi from the expensive part of the calculation.
        return photosphere==p.photosphere && refine==p.refine && spin==p.spin && inner==p.inner && outer==p.outer && step==p.step
            && limit==p.limit && width==p.width && height==p.height && aspect==p.aspect
            && shiftX==p.shiftX && shiftY==p.shiftY && view.r==p.view.r
            && view.theta==p.view.theta && view.rain==p.view.rain && view.stereo==p.view.stereo
            && view.fov==p.view.fov && view.yaw==p.view.yaw && view.pitch==p.view.pitch
            && view.roll==p.view.roll;
    }
};
struct Hardware {
    std::string name,driver,display;
    int major{},minor{},vram{},gpu{-1},used{},appUsed{},temp{},watts{};
};
struct RayValue { float x,y,z,w; };
struct Integrator {
    struct Impl;
    Impl* p;
    Hardware card;
    Integrator();
    ~Integrator();
    Integrator(const Integrator&)=delete;
    void allocate(size_t pixels);
    // A nonzero batch count upgrades the previous edge bundles in place.
    void trace(const Scan& scan,unsigned batch=0,unsigned batches=0);
    unsigned buffer() const;
    float milliseconds(bool sync=false);
    void updateSensor();
    std::vector<RayValue> read(int count) const;
};
}
