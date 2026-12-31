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
    float order = 0.0;
    for (int i=0; i<uFlags.z; ++i) {
        float u = q.x;
        float freq2 = (1.3*K + abs(f.cubic)*u)*u;
        float freqHi = uFlags.x!=0 ? (6.0*K + abs(f.cubic)*u)*u : freq2;
        float h = freqHi > stiff ? uDisk.z*inversesqrt(freqHi) : maxH;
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

        if ((q.w > 0.0 && qe.w <= 0.0) || (q.w < 0.0 && qe.w >= 0.0)) {
            float t = crossing(q.w,qe.w,h*v.w,h*ve.w);
            vec4 at = hermite(q,qe,h*v,h*ve,t);
            if (at.x > 0.0 && at.x < horizonU) {
                float r = 1.0/at.x;
                if (r >= uDisk.x && r <= uDisk.y) {
                    float u32 = at.x*sqrt(at.x);
                    float den = 1.0 - 3.0*at.x + 2.0*a*u32;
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
                order += 1.0;
            }
        }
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
    hitData = tracePixel(gl_FragCoord.xy);
}
#endif
