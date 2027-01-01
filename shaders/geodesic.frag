#version 410 core
// Fragment counterpart of src/geodesic.cuh and src/integrate.cu.
// Draw a fullscreen triangle to an unblended RGBA32F target at (0,0).
// Compute the tetrad once on the host using gr::camera<float>.
#ifndef UMBRA_REFINE
layout(location=0) out vec4 hitData;
#endif
uniform vec3 uFront, uRight, uUp;
uniform vec2 uResolution; // width, height
uniform vec4 uLens;       // aspect, tanHalf, shiftX, shiftY
uniform vec4 uCamera;     // r, a, s, c
uniform vec4 uBasis;      // sqrtSigma, bScale, omega, halfGap
uniform vec4 uRates;      // E0, Eslope, u0, uSlope
uniform vec3 uStart;      // startShift.phi, startShift.time, phi
uniform vec3 uDisk;       // inner radius, outer radius, nominal angular step
uniform ivec3 uFlags;     // rain, stereographic, step limit

// q = (u, n.x, n.y, n.z), u = 1/r. n lives in a rotating meridional
// frame on the unit sphere, so axis crossings do not require polar charts.
struct System {
    float a, aa, E, L, K, aE2, j2, cubic, quad;
};
vec4 force(System f, vec4 q) {
    float zc = -f.j2 - 2.0 * f.aE2 * q.w * q.w;
    float uc = (f.cubic * q.x + 3.0 * f.K) * q.x + (f.aE2 - f.j2);
    return q * vec4(uc, zc, zc, zc + f.aE2);
}

// Differences between retarded and advanced Kerr charts.
vec2 chartShift(float r, float a) {
    float b = r - 1.0, gap = uBasis.w;
    if (a == 0.0) return vec2(0.0, 4.0 * log(r - 2.0));
    if (gap == 0.0) return vec2(-2.0*a/b, 4.0*(log(b)-1.0/b));
    float logs = log((b - gap) / (b + gap)) / gap;
    return vec2(a*logs, 2.0*(log((b - gap)*(b + gap)) + logs));
}

// Azimuth and time derivatives with the large analytic coordinate terms
// subtracted. The advanced chart is regular at the future horizon.
vec2 rates(System f, float u, float z, float du, float side) {
    float u2 = u * u;
    float p = f.E + f.quad * u2;
    float F = f.K / (p + side*du);
    if (p < 0.0 && u > 0.5)
        F = (p - side*du) / (u2 * (1.0 - 2.0*u + f.aa*u2));
    float da = f.a * (f.E - u2 * F);
    return vec2(da, F + f.a * (f.L + f.a * f.E * z * z - da));
}

float crossing(float a, float b, float ha, float hb) {
    float delta = b - a;
    float q = 3.0*delta - 2.0*ha - hb;
    float c = ha + hb - 2.0*delta;
    float t = clamp(-a/delta, 0.0, 1.0);
    for (int i=0; i<2; ++i) {
        float y = a + t*(ha + t*(q + t*c));
        float dy = ha + t*(2.0*q + 3.0*t*c);
        if (dy != 0.0) t = clamp(t - y/dy, 0.0, 1.0);
    }
    return t;
}

vec4 hermite(vec4 a, vec4 b, vec4 ha, vec4 hb, float t) {
    vec4 delta = b - a;
    return a + t*(ha + t*((3.0*delta - 2.0*ha - hb) + t*(ha + hb - 2.0*delta)));
}
vec2 integrate(vec2 d0, vec2 dm, vec2 d1, float h, float t) {
    vec2 q = 2.0*dm - 0.5*(3.0*d0 + d1);
    vec2 c = (2.0/3.0)*(d0 - 2.0*dm + d1);
    return h*t*(d0 + t*(q + t*c));
}

// Two opaque faces. See the CPU/CUDA counterpart SurfaceStep in
// geodesic.cuh. The gap is positive in vacuum outside the finite annulus.
uniform float uHeight;
bool surfacePossible(vec4 b,vec4 e,vec4 db,vec4 de) {
    vec2 low = min(min(b.xw,e.xw),min(b.xw+db.xw/3.0,e.xw-de.xw/3.0));
    vec2 high = max(max(b.xw,e.xw),max(b.xw+db.xw/3.0,e.xw-de.xw/3.0));
    if (high.x*uDisk.y < 1.0 || low.x*uDisk.x > 1.0) return false;
    float zMin = max(low.y,-high.y);
    if (zMin <= 0.0) return true;
    if (zMin*uDisk.x > uHeight*(4.0/27.0)+2.e-7) return false;
    float peak = clamp((4.0/9.0)/uDisk.x,low.x,high.x);
    float taper = smoothstep(0.0,.44,1.0-1.0/(uDisk.y*high.x));
    return zMin <= uHeight*peak*(1.0-sqrt(uDisk.x*peak))*taper + 2.e-7;
}
// (u, cos(theta), du/dt, dcos(theta)/dt), t is fraction of the step.
vec2 clearance(vec4 b,vec4 e,vec4 db,vec4 de,float t,int side) {
    vec2 delta=e.xw-b.xw;
    vec2 A=3.0*delta-2.0*db.xw-de.xw, B=db.xw+de.xw-2.0*delta;
    vec2 y=b.xw+t*(db.xw+t*(A+t*B));
    vec2 dy=db.xw+t*(2.0*A+3.0*t*B);
    float u=y.x, z=y.y;
    float value, slope;
    if (u*uDisk.y <= 1.0) {
        value=uHeight*(u-1.0/uDisk.y);
        slope=uHeight;
    } else {
        float v=sqrt(uDisk.x*u);
        value=uHeight*u*(1.0-v);
        slope=uHeight*(1.0-1.5*v);
        if (u*uDisk.y<1.0/.56) {
            float x=1.0/(uDisk.y*u), s=clamp((1.0-x)/.44,0.0,1.0), f=s*s*(3.0-2.0*s);
            slope=slope*f+uHeight*(1.0-v)*(6.0/.44)*s*(1.0-s)*x;
            value*=f;
        }
    }
    if (side!=0) return vec2(-value,float(side)*abs(dy.y)-slope*dy.x);
    return vec2(abs(z)-value,(z<0.0?-dy.y:dy.y)-slope*dy.x);
}
float findSurface(vec4 b,vec4 e,vec4 db,vec4 de,float equator) {
    if (!surfacePossible(b,e,db,de)) return -1.0;
    float lo=0.0;
    vec2 left=clearance(b,e,db,de,lo,b.w==0.0?1:0);
    float sense=left.x<0.0 || (left.x==0.0 && left.y<0.0)?-1.0:1.0;
    bool wide=abs(b.x-e.x)*uDisk.y>.17 && (b.x*uDisk.y<1.8 || e.x*uDisk.y<1.8);
    int n=wide?8:1;
    int i=1;
    for (int segment=0;segment<9 && i<=n;++segment) {
        float hi=float(i)/float(n);
        if (equator>lo && equator<hi) hi=equator;
        else ++i;
        vec2 right=clearance(b,e,db,de,hi,hi==equator?-1:0);
        if (sense*right.x>0.0 && sense*left.y<0.0 && sense*right.y>0.0) {
            float a=lo, d=hi;
            for (int j=0;j<13;++j) {
                float m=.5*(a+d);
                vec2 q=clearance(b,e,db,de,m,0);
                if (sense*q.x<=0.0) {hi=m;right=q;break;}
                if (abs(q.x)<1.e-8 && j>=11) return m;
                if (sense*q.y<0.0) a=m;
                else d=m;
            }
        }
        if (sense*right.x<=0.0) {
            if (left.x==right.x) return hi;
            float t=lo+(hi-lo)*left.x/(left.x-right.x);
            for (int j=0;j<16;++j) {
                vec2 q=clearance(b,e,db,de,t,0);
                if (abs(q.x)<1.e-6*(abs(q.y)+1.e-6)) break;
                if (sense*q.x>0.0) lo=t;
                else hi=t;
                float next=q.y!=0.0?t-q.x/q.y:lo;
                if (next==t && q.y!=0.0) break;
                if (!(next>lo && next<hi)) next=.5*(lo+hi);
                t=next;
            }
            return t;
        }
        lo=hi;left=hi==equator?clearance(b,e,db,de,hi,1):right;
    }
    return -1.0;
}

#if defined(UMBRA_CORONA) || defined(UMBRA_GAS)
#include "corona.glsl"
#endif
#ifdef UMBRA_GAS
#include "strata.glsl"
#endif
vec4 traceRay(vec3 d) {
    float r0 = uCamera.x, a = uCamera.y, s = uCamera.z, c = uCamera.w;
    float horizon = 1.0 + uBasis.w, horizonU = 1.0 / horizon;
    float m = -uBasis.x*d.y;
    float b = -uBasis.y*d.z;
    float L = s*b;
    float x = d.x;
    if (uFlags.x != 0)
        x = x < -0.5 ? dot(d.yz,d.yz)/(1.0-x) : 1.0+x;
    float E = uRates.x + uRates.y*x + uBasis.z*L;
    if (r0 <= horizon && 2.0*horizon*E <= a*L) return vec4(0.0);
    float aE = a*E;
    float Q = m*m + c*c*(b*b - aE*aE);
    float mb = b - s*aE;
    float K = m*m + mb*mb;
    float J2 = L*L + Q;
    float du = uRates.z + uRates.w*x;
    System f = System(a, a*a, E, L, K, aE*aE, J2, -2.0*a*a*Q, a*(aE-L));

    vec4 q = vec4(1.0/r0, s, 0.0, c);
    vec4 v = vec4(du, -m*c, -b, m*s);
    float side = du > 0.0 && r0 > horizon ? 1.0 : -1.0;
    vec2 A = side > 0.0 ? vec2(uStart.z - uStart.x, r0 + uStart.y)
                        : vec2(uStart.z, -r0);
    float stiff = J2 + 2.0*f.aE2 + 0.5*E*E;
    float maxH = uDisk.z * inversesqrt(stiff);
#ifdef UMBRA_CORONA
    // Radial rays have little angular momentum but can traverse most
    // of the source in a single angular step. Resolve the radial taper.
    maxH=min(maxH,.35*uDisk.z/max(.001,abs(E)));
#endif
    bool elevated=uHeight>0.0 && uDisk.y>uDisk.x && uDisk.x>0.0;
    float order = 0.0;
    for (int i=0; i<uFlags.z; ++i) {
        float u = q.x;
        float freq2 = (1.3*K + abs(f.cubic)*u)*u;
        float freqHi = uFlags.x!=0 ? (6.0*K + abs(f.cubic)*u)*u : freq2;
        float h = freqHi > stiff ? uDisk.z*inversesqrt(freqHi) : maxH;
#ifdef UMBRA_CORONA
        h=min(h,maxH);
#endif
#ifdef UMBRA_GAS
        // Resolve long radial traversals even on rays with very little
        // angular momentum. The local transfer quadrature subdivides again.
        h=min(h,2.*uDisk.z*max(u,1./uRange)/max(.001,abs(v.x)));
        // An angular path length proxy selects strongly deflected rays.
        // No screen-space assumption about the shadow's shape or position.
        deflection+=h*sqrt(max(J2+f.aE2,0.));
#endif
        if (u > horizonU) {
            // Enforce the unique physical radial branch in the interior.
            float u2 = u*u, p = E + f.quad*u2;
            float delta = (1.0 - horizon*u)*(1.0 - (1.0-uBasis.w)*u);
            v.x = -sqrt(max(0.0, p*p - K*u2*delta));
            float deep = J2 + 2.0*f.aE2 + 0.75*E*E/u2;
            h = uDisk.z * inversesqrt(deep + 3.0*freq2);
        }

        // Fourth-order Runge-Kutta-Nystrom with Simpson quadrature.
        float hh = h*h;
        vec4 f0 = force(f,q);
        vec4 mid = q + (h*0.5)*v + (hh*0.125)*f0;
        vec4 fm = force(f,mid);
        vec4 drift = q + h*v;
        vec4 f1 = force(f,drift + (hh*0.5)*fm);
        vec4 qe = drift + (hh/6.0)*(f0 + 2.0*fm);
        vec4 ve = v + (h/6.0)*(f0 + f1 + 4.0*fm);
        float midDu = v.x + (h/24.0)*(5.0*f0.x + 8.0*fm.x - f1.x);
        vec2 d0 = rates(f,q.x,q.w,v.x,side);
        vec2 dm = rates(f,mid.x,mid.w,midDu,side);
        vec2 d1 = rates(f,qe.x,qe.w,ve.x,side);

        bool crosses=(q.w>0.0 && qe.w<=0.0) || (q.w<0.0 && qe.w>=0.0);
        float equator=crosses?crossing(q.w,qe.w,h*v.w,h*ve.w):-1.0;
        float t=equator;
        if (elevated) t=findSurface(q,qe,h*v,h*ve,equator);
#ifdef UMBRA_CORONA
        // Only integrate up to the first opaque source. The remainder
        // of a step past infinity or the horizon has zero emissivity.
        float fraction=1.;
        if(t>=0.) {
            float uc=hermite(q,qe,h*v,h*ve,t).x;
            if(uc>0. && uc<horizonU && (elevated||(uc*uDisk.x<=1.&&uc*uDisk.y>=1.)))fraction=t;
        }
        float start=0.,edge=1./uRange;
        if((q.x-edge)*(qe.x-edge)<0.){
            float cut=crossing(q.x-edge,qe.x-edge,h*v.x,h*ve.x);
            if(q.x<edge)start=min(cut,fraction);else fraction=min(cut,fraction);
        }
        if(qe.x>horizonU)fraction=min(fraction,crossing(q.x-horizonU,qe.x-horizonU,h*v.x,h*ve.x));
        // Two-point Gauss-Legendre quadrature at the radial tapers.
        // Elsewhere one midpoint suffices for the slowly varying source.
        float ds=max(0.,fraction-start);
        bool gauss=min(q.x,qe.x)*uRange<2.09||max(q.x,qe.x)*(horizon+.8)>=1.;
        float offset=gauss?.28867513459*ds:0.;
        vec4 point=hermite(q,qe,h*v,h*ve,start+.5*ds-offset);
        vec2 density=emission(point.x,point.w,horizon,f);
        if(gauss){
            point=hermite(q,qe,h*v,h*ve,start+.5*ds+offset);
            density=.5*(density+emission(point.x,point.w,horizon,f));
        }
        moments+=density*(h*ds);
#endif
#ifdef UMBRA_GAS
        // Carry radiation beyond the midplane. A transparent sheet can
        // reveal a later encounter on the other side of the hole.
        float edge=1./uRange;
        if(max(q.x,qe.x)>edge){
            float lo=0.,hi=1.;
            if(q.x<edge)lo=crossing(q.x-edge,qe.x-edge,h*v.x,h*ve.x);
            if(qe.x<edge)hi=crossing(q.x-edge,qe.x-edge,h*v.x,h*ve.x);
            if(qe.x>horizonU)hi=crossing(q.x-horizonU,qe.x-horizonU,h*v.x,h*ve.x);
            if(crosses&&equator>=lo&&equator<=hi){
                gasInterval(f,q,qe,v,ve,A,d0,dm,d1,h,side,horizon,lo,equator);
                layerGas(f,hermite(q,qe,h*v,h*ve,equator),A+integrate(d0,dm,d1,h,equator),side,Q);
                lo=equator;
            }
            gasInterval(f,q,qe,v,ve,A,d0,dm,d1,h,side,horizon,lo,hi);
#ifndef UMBRA_TEST
            if(trans<.0004)return vec4(0.);
#endif
        }
#else
        if (crosses && (t<0.0 || equator<t)) {
            float uEq=hermite(q,qe,h*v,h*ve,equator).x;
            if (uEq>0.0 && uEq<horizonU) order+=1.0;
        }
        if (t>=0.0) {
            vec4 at = hermite(q,qe,h*v,h*ve,t);
            if (at.x > 0.0 && at.x < horizonU) {
                float r = 1.0/at.x;
                if (elevated) r=clamp(r,uDisk.x,uDisk.y);
                if (r >= uDisk.x && r <= uDisk.y) {
                    float u32 = at.x*sqrt(at.x);
                    float den = 1.0 - 3.0*at.x + 2.0*a*u32;
                    if (elevated) {
                        float z2=at.w*at.w, p=a*u32, aa=a*a*at.x*at.x;
                        den+=at.x*z2*(1.0+aa-2.0*(2.0*p-aa+p*p*z2)/(1.0+aa*z2));
                    }
                    float freq = E*(1.0 + a*u32) - L*u32;
                    if (den > 0.0 && freq > 0.0) {
                        vec2 w = A + integrate(d0,dm,d1,h,t);
                        if (side > 0.0) {
                            vec2 delta = chartShift(r,a);
                            w += vec2(delta.x, -r-delta.y);
                        } else w.y += r;
                        float phi = w.x + atan(at.z,at.y);
                        phi -= 6.28318530718*roundEven(phi*0.15915494309);
                        return vec4(r,phi + 8.0*order,w.y,sqrt(den)/freq);
                    }
                }
                if (crosses && equator>=t) order+=1.0;
            }
        }
#endif
        if (qe.x >= horizonU && ve.x >= 0.0) return vec4(0.0);
        if (qe.x <= 0.0) {
            if (!(E > 0.0)) return vec4(0.0);
            float t = crossing(q.x,qe.x,h*v.x,h*ve.x);
            vec3 n = normalize(hermite(q,qe,h*v,h*ve,t).yzw);
            float phi = A.x + integrate(d0,dm,d1,h,t).x;
            float sn = sin(phi), cs = cos(phi);
            return vec4(cs*n.x-sn*n.y,sn*n.x+cs*n.y,n.z,-1.0/E);
        }

        A += (h/6.0)*(d0 + 4.0*dm + d1);
        if (side*ve.x < 0.0 && qe.x < horizonU) {
            float r = 1.0/qe.x;
            vec2 delta = chartShift(r,a);
            A += side*vec2(delta.x,-2.0*r-delta.y);
            side = -side;
        }
        q = qe;
        v = ve;
    }
    return vec4(-1.0,0.0,0.0,0.0);
}

vec4 tracePixel(vec2 position) {
    vec2 uv = ((2.0*position/uResolution - 1.0)*vec2(uLens.x,1.0)
               + uLens.zw)*uLens.y;
    float q = dot(uv,uv);
    bool stereo = uFlags.y != 0;
    float r = stereo ? 1.0/(1.0+q) : inversesqrt(1.0+q);
    float f = stereo ? (1.0-q)*r : r;
    float s = stereo ? 2.0*r : r;
    return traceRay(f*uFront + s*(uv.x*uRight + uv.y*uUp));
}

#ifndef UMBRA_REFINE
void main() {
#ifdef UMBRA_RESOLVE
    vec2 uv=gl_FragCoord.xy/uResolution;
    vec4 nearby=textureGather(gasLight,uv,3);
    // Never interpolate between a weight for the first sheet and one
    // for the celestial sphere. Recompute the boundary at sensor resolution.
    float minimum=min(min(nearby.x,nearby.y),min(nearby.z,nearby.w));
    float maximum=max(max(nearby.x,nearby.y),max(nearby.z,nearby.w));
    if(minimum>=0.||(minimum>=-1.5&&maximum<=0.)){
        hitData=textureLod(gasLight,uv,0.);
        hitData.a=abs(hitData.a);
        return;
    }
    // Re-integrate all rays whose reconstruction footprint touches a
    // strongly bent ray. The four-point pattern integrates a pixel area.
    const vec2 offsets[4]=vec2[4](vec2(-.375,-.125),vec2(.125,-.375),
                                   vec2(.375,.125),vec2(-.125,.375));
    int n=samplesPerPixel;
    vec4 sum=vec4(0.);
    for(int k=0;k<n;k++){
        emittedGas=vec3(0.);
        trans=1.;firstLayer=0.;crossedSheet=false;
        vec2 d=n==1?vec2(0.):offsets[k];
        vec4 endpoint=tracePixel(gl_FragCoord.xy+d);
        sum+=resolveGas(endpoint);
    }
    hitData=sum/float(n);
#else
    hitData = tracePixel(gl_FragCoord.xy);
#ifdef UMBRA_CORONA
    hitData=vec4(moments,0.,1.);
#endif
#ifdef UMBRA_GAS
    hitData=resolveGas(hitData);
#ifndef UMBRA_TEST
    // Signed boundary coefficient. A fully absorbed ray has a zero
    // weight compatible with either boundary. Reserve -2 for long paths.
    if(deflection>6.6)hitData.a=-2.;
    else if(crossedSheet)hitData.a=-max(1.e-6,hitData.a);
    else if(trans<.0004)hitData.a=0.;
#endif
#endif
#endif
}
#endif
