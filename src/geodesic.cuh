#pragma once

// Separated Kerr null geodesics, in M = G = c = 1 units. Shared by the
// CUDA transfer-map kernel and the double-precision CPU inspection tools.
// See docs/geodesics-research.md for the tetrads, charts and conventions.
#include <cmath>
#include <type_traits>

#if defined(__CUDACC__)
#  define GR_INLINE __host__ __device__ __forceinline__
#else
#  define GR_INLINE inline
#endif

namespace gr {

template<class T> struct Vec3 { T x, y, z; };

template<class T> struct Hit {
    int kind;                      // 0 captured, 1 disk, 2 sky, 3 exhausted
    T r, phi, g, dt;               // ingoing KS; g = nu_observer/nu_emitter
    Vec3<T> sky;                   // unit direction at past null infinity
    int steps, order;              // order counts earlier equator crossings
    T E, L, Q;                     // future photon, unit observer frequency
};

namespace detail {
template<class T> GR_INLINE T root(T v) {
    if constexpr (std::is_same_v<T, float>) return ::sqrtf(v);
    else return ::sqrt(v);
}
template<class T> GR_INLINE T invroot(T v) {
#if defined(__CUDA_ARCH__)
    if constexpr (std::is_same_v<T, float>) return ::rsqrtf(v);
#endif
    return T(1) / root(v);
}
template<class T> GR_INLINE T ln(T v) {
    if constexpr (std::is_same_v<T, float>) return ::logf(v);
    else return ::log(v);
}
template<class T> GR_INLINE T angle(T y, T x) {
    if constexpr (std::is_same_v<T, float>) return ::atan2f(y, x);
    else return ::atan2(y, x);
}
template<class T> GR_INLINE void sincosPair(T v, T& s, T& c) {
    if constexpr (std::is_same_v<T, float>) { s = ::sinf(v); c = ::cosf(v); }
    else { s = ::sin(v); c = ::cos(v); }
}
template<class T> GR_INLINE T absval(T v) { return v < T(0) ? -v : v; }
template<class T> GR_INLINE T larger(T a, T b) { return a < b ? b : a; }
template<class T> GR_INLINE T clip01(T x) {
    return x < T(0) ? T(0) : (x > T(1) ? T(1) : x);
}

template<class T> struct Rate { T phi, time; };

// Change between retarded and advanced coordinates at a fixed exterior
// radius. time = 2(r* - r), phi = 2 integral a/Delta dr. The arbitrary
// constants cancel between endpoints. Factor the logs to avoid cancellation.
template<class T> GR_INLINE Rate<T> chartShift(T r, T a, T halfGap) {
    const T b = r - T(1);
    if (a == T(0)) return {T(0), T(4) * ln(r - T(2))};
    if (halfGap == T(0))
        return {-T(2) * a / b, T(4) * (ln(b) - T(1) / b)};
    const T logs = ln((b - halfGap) / (b + halfGap)) / halfGap;
    return {a * logs, T(2) * (ln((b - halfGap) * (b + halfGap)) + logs)};
}
} // namespace detail

template<class T> struct Camera {
    T r, a, theta, phi;
    bool rain;
    T s, c, sqrtSigma, bScale, omega, E0, Eslope, u0, uSlope;
    T halfGap, horizon, horizonU;
    detail::Rate<T> startShift;
};

// Coordinates x + i y = (r + i a) sin(theta) exp(i phi), z = r cos(theta).
// Outside the horizon: ZAMO. Rain: E=1, Lz=Q=0 infall from infinity, using
// the radial Lorentz boost of the ZAMO basis continued through the horizon.
template<class T> GR_INLINE Camera<T> camera(T r, T a, T theta, T phi, bool rain) {
    using namespace detail;
    Camera<T> c{};
    c.r = r; c.a = a; c.theta = theta; c.phi = phi; c.rain = rain;
    sincosPair(theta, c.s, c.c);
    constexpr T halfEps = std::is_same_v<T, float> ? T(0x1p-24f) : T(0x1p-53);
    if (absval(c.c) <= halfEps) c.c = T(0);
    const T aa = a * a;
    const T rr = r * r;
    c.halfGap = root(larger(T(0), T(1) - aa));
    c.horizon = T(1) + c.halfGap;
    c.horizonU = T(1) / c.horizon;
    const T delta = (r - c.horizon) * (r - T(1) + c.halfGap);
    const T sigma = rr + aa * c.c * c.c;
    const T A = (rr + aa) * sigma + T(2) * r * aa * c.s * c.s;
    const T sqrtA = root(A);
    c.sqrtSigma = root(sigma);
    c.bScale = sqrtA / c.sqrtSigma;
    c.omega = T(2) * a * r / A;
    if (rain) {
        const T W = root(T(2) * r * (rr + aa));
        // Rationalized sqrt(A) - W. Remains accurate at the horizon.
        const T diff = delta * sigma / (sqrtA + W);
        c.E0 = diff / sqrtA;
        c.Eslope = W / sqrtA;
        c.u0 = diff / rr;
        c.uSlope = -sqrtA / rr;
    } else {
        const T norm = root(larger(T(0), delta * sigma));
        c.E0 = norm / sqrtA;
        c.uSlope = -norm / rr;
    }
    if (r > c.horizon) c.startShift = chartShift(r, a, c.halfGap);
    return c;
}

// Avoid losing the hemisphere when a small observer latitude is
// subtracted from pi/2 before conversion to a GPU parameter. At the
// pole the analogous cancellation occurs in the sine. Keep the same
// float tetrad construction and horizon convention on both devices.
inline Camera<float> gpuCamera(double r,double a,double theta,bool rain){
    auto c=camera(float(r),float(a),float(theta),0.f,rain);
    if(std::abs(c.c)<.0001f){
        double z=std::cos(theta);
        c.c=std::abs(z)<=0x1p-53?0.f:float(z);
    }
    if(std::abs(c.s)<.0001f)c.s=float(std::sin(theta));
    return c;
}

template<class T> struct Constants {
    T E, L, Q, K, m, b, du;
};

// Unit comoving camera sight: outward, increasing theta, increasing phi.
// The future-directed photon has local momentum (1,-d).
template<class T> GR_INLINE Constants<T> constants(const Camera<T>& c, Vec3<T> d) {
    const T m = -c.sqrtSigma * d.y;
    const T b = -c.bScale * d.z;
    const T L = c.s * b;
    T x = d.x;
    if (c.rain) x = (x < T(-0.5)) ?
        (d.y * d.y + d.z * d.z) / (T(1) - x) : T(1) + x;
    const T E = c.E0 + c.Eslope * x + c.omega * L;
    const T aE = c.a * E;
    const T Q = m * m + c.c * c.c * (b * b - aE * aE);
    const T mb = b - c.s * aE;
    return {E, L, Q, m * m + mb * mb, m, b, c.u0 + c.uSlope * x};
}

namespace detail {
// Inverse radius and a unit angular vector in the rotating meridional
// frame. All four second derivatives depend only on position.
template<class T> struct Pos { T u, x, y, z; };
template<class T> struct State { Pos<T> q, v; };
template<class T> struct System {
    T a, aa, E, L, K, aE2, j2, cubic, quad, stiff;
};

template<class T> GR_INLINE System<T> systemFor(T a, Constants<T> k) {
    const T ae = a * k.E;
    const T j2 = k.L * k.L + k.Q;
    return {a, a * a, k.E, k.L, k.K, ae * ae, j2,
            -T(2) * a * a * k.Q, a * (ae - k.L),
            j2 + T(2) * ae * ae + T(0.5) * k.E * k.E};
}

template<class T> GR_INLINE Pos<T> force(const System<T>& f, Pos<T> q) {
    const T zc = -f.j2 - T(2) * f.aE2 * q.z * q.z;
    const T uc = (f.cubic * q.u + T(3) * f.K) * q.u + (f.aE2 - f.j2);
    return {uc * q.u, zc * q.x, zc * q.y, (zc + f.aE2) * q.z};
}

template<class T> GR_INLINE Pos<T> shift(Pos<T> x, T h, Pos<T> v) {
    return {x.u + h * v.u, x.x + h * v.x, x.y + h * v.y, x.z + h * v.z};
}
template<class T> GR_INLINE Pos<T> plus(Pos<T> a, Pos<T> b) {
    return {a.u + b.u, a.x + b.x, a.y + b.y, a.z + b.z};
}

// s = +1 uses retarded variables for a past ray moving inward, -1 advanced
// variables for a past ray moving outward. The denominators are the large
// roots of the radial potential, including at the physical future horizon.
template<class T> GR_INLINE Rate<T> rates(
        const System<T>& f, T u, T z, T du, T s) {
    const T u2 = u * u;
    const T p = f.E + f.quad * u2;
    const T denom = p + s * du;
    T F = f.K / denom;
    if (p < T(0) && u > T(0.5)) {
        // Between the two horizons P can change sign.
        F = (p - s * du) / (u2 * (T(1) - T(2) * u + f.aa * u2));
    }
    const T da = f.a * (f.E - u2 * F);
    return {da, F + f.a * (f.L + f.a * f.E * z * z - da)};
}

template<class T> struct Step {
    State<T> end;
    Rate<T> d0, dm, d1;
};

// Classical fourth-order Runge-Kutta-Nystrom. Three force evaluations;
// Simpson quadrature uses a third-order estimate for the midpoint speed.
template<class T> GR_INLINE Step<T> advance(
        const System<T>& f, State<T> b, T h, T s) {
    const T hh = h * h;
    const Pos<T> f0 = force(f, b.q);
    const Pos<T> mid = shift(shift(b.q, h * T(0.5), b.v), hh * T(0.125), f0);
    const Pos<T> fm = force(f, mid);
    const Pos<T> drift = shift(b.q, h, b.v);
    const Pos<T> f1 = force(f, shift(drift, hh * T(0.5), fm));
    const Pos<T> q = shift(drift, hh / T(6), shift(f0, T(2), fm));
    const Pos<T> v = shift(b.v, h / T(6), shift(plus(f0, f1), T(4), fm));
    const T midDu = b.v.u + h / T(24) * (T(5) * f0.u + T(8) * fm.u - f1.u);
    return {{q, v}, rates(f, b.q.u, b.q.z, b.v.u, s),
            rates(f, mid.u, mid.z, midDu, s), rates(f, q.u, q.z, v.u, s)};
}

template<class T> GR_INLINE T hermite(T a, T b, T hda, T hdb, T t) {
    const T d = b - a;
    return a + t * (hda + t * ((T(3) * d - T(2) * hda - hdb)
            + t * (hda + hdb - T(2) * d)));
}
template<class T> GR_INLINE T crossing(T a, T b, T hda, T hdb) {
    const T d = b - a;
    const T q = T(3) * d - T(2) * hda - hdb;
    const T c = hda + hdb - T(2) * d;
    T t = clip01(-a / d);
    for (int i = 0; i != 2; ++i) {
        const T y = a + t * (hda + t * (q + t * c));
        const T dy = hda + t * (T(2) * q + t * T(3) * c);
        if (dy != T(0)) t = clip01(t - y / dy);
    }
    return t;
}
template<class T> GR_INLINE Pos<T> sample(State<T> b, State<T> e, T h, T x) {
    return {hermite(b.q.u, e.q.u, h * b.v.u, h * e.v.u, x),
            hermite(b.q.x, e.q.x, h * b.v.x, h * e.v.x, x),
            hermite(b.q.y, e.q.y, h * b.v.y, h * e.v.y, x),
            hermite(b.q.z, e.q.z, h * b.v.z, h * e.v.z, x)};
}
// A thin layer in Kerr coordinates, with two faces at n_z = ±H(r)/r.
// u=1/r and z=n_z are already integrated. The taper gives zero height
// and slope at the finite outer edge. Continue the gap with a positive
// radial distance outside the annulus, so an equator crossing in vacuum
// cannot be mistaken for a photosphere.
template<class T> GR_INLINE T smaller(T a, T b) { return a < b ? a : b; }

template<class T> struct Surface {
    T inner, outer, height;
    GR_INLINE T taper(T u) const {
        if (outer*u >= T(1)/T(.56)) return T(1);
        T s = clip01((T(1)-T(1)/(outer*u))/T(.44));
        return s*s*(T(3)-T(2)*s);
    }
    GR_INLINE T elevation(T u, T& slope) const {
        if (outer*u <= T(1)) {
            slope = height;
            return height*(u-T(1)/outer);
        }
        const T v = root(inner*u), value = height*u*(T(1)-v);
        slope = height*(T(1)-T(1.5)*v);
        if (outer*u >= T(1)/T(.56)) return value;
        const T x = T(1)/(outer*u);
        const T s = clip01((T(1)-x)/T(.44)), t = s*s*(T(3)-T(2)*s);
        slope = slope*t + height*(T(1)-v)*(T(6)/T(.44))*s*(T(1)-s)*x;
        return value*t;
    }
    // Convex hull of the two Hermite cubics. The untapered elevation is
    // concave, with its maximum at u = 4/(9 r_in). The taper is monotone.
    GR_INLINE bool possible(const State<T>& b, const State<T>& e, T h) const {
        const T k = h/T(3);
        const T low = smaller(smaller(b.q.u,e.q.u),smaller(b.q.u+k*b.v.u,e.q.u-k*e.v.u));
        const T high = larger(larger(b.q.u,e.q.u),larger(b.q.u+k*b.v.u,e.q.u-k*e.v.u));
        if (high*outer < T(1) || low*inner > T(1)) return false;
        const T hi = larger(larger(b.q.z,e.q.z),larger(b.q.z+k*b.v.z,e.q.z-k*e.v.z));
        const T lo = smaller(smaller(b.q.z,e.q.z),smaller(b.q.z+k*b.v.z,e.q.z-k*e.v.z));
        const T zMin = larger(lo,-hi);
        if (zMin <= T(0)) return true;
        if (zMin*inner > height*(T(4)/T(27)) + T(2.e-7)) return false;
        const T peak = smaller(high,larger(low,(T(4)/T(9))/inner));
        return zMin <= height*peak*(T(1)-root(inner*peak))*taper(high) + T(2.e-7);
    }
};

template<class T> GR_INLINE T hermiteDerivative(T a, T b, T ha, T hb, T t) {
    const T d = b-a;
    return ha + t*(T(2)*(T(3)*d-T(2)*ha-hb)+T(3)*t*(ha+hb-T(2)*d));
}
template<class T> struct Gap {
    T value, derivative;
};
template<class T> struct SurfaceStep {
    const State<T>& b;
    const State<T>& e;
    T h;
    Surface<T> disk;
    GR_INLINE Gap<T> gap(T t,int side=0) const {
        const T u = hermite(b.q.u,e.q.u,h*b.v.u,h*e.v.u,t);
        const T z = hermite(b.q.z,e.q.z,h*b.v.z,h*e.v.z,t);
        const T du = hermiteDerivative(b.q.u,e.q.u,h*b.v.u,h*e.v.u,t);
        const T dz = hermiteDerivative(b.q.z,e.q.z,h*b.v.z,h*e.v.z,t);
        T slope;
        const T elevation = disk.elevation(u,slope);
        // Use the correct one-sided derivative of |z| at a known
        // mid-plane crossing, even if its interpolant rounds off-axis.
        if (side) return {-elevation,T(side)*absval(dz)-slope*du};
        return {absval(z)-elevation,(z<T(0)?-dz:dz)-slope*du};
    }
    GR_INLINE T rootIn(T lo,T hi,T left,T right,T sense) const {
        // Safeguarded Newton interpolation of the actual surface. A
        // secant of endpoint heights alone biases narrow images.
        if (left==right) return hi;
        T t = lo+(hi-lo)*left/(left-right);
        constexpr T eps = std::is_same_v<T,float> ? T(1.e-6) : T(2.e-14);
        for (int j=0; j<16; ++j) {
            const auto q = gap(t);
            if (absval(q.value) < eps*(absval(q.derivative)+T(1.e-6))) break;
            if (sense*q.value > T(0)) lo=t;
            else hi=t;
            T next = q.derivative!=T(0) ? t-q.value/q.derivative : lo;
            if (next==t && q.derivative!=T(0)) break;
            if (!(next>lo && next<hi)) next=(lo+hi)*T(.5);
            t=next;
        }
        return t;
    }
    GR_INLINE T intersect(T equator) const {
        if (!disk.possible(b,e,h)) return T(-1);
        T lo=0;
        Gap<T> left = gap(T(0),b.q.z==T(0)?1:0);
        // A camera embedded in the gas sees the first exit. An exterior
        // camera sees the nearest of the two opaque faces.
        const T sense = left.value < T(0) || (left.value==T(0) && left.derivative<T(0)) ? T(-1) : T(1);
        // Split wide radial sweeps over the outer taper, and always test
        // the equator itself. A step can pass through both faces.
        const bool wide = absval(b.q.u-e.q.u)*disk.outer>T(.17) &&
                          (b.q.u*disk.outer<T(1.8) || e.q.u*disk.outer<T(1.8));
        const int n=wide?8:1;
        int i=1;
        for (int segment=0;segment<9 && i<=n;++segment) {
            T hi = T(i)/T(n);
            if (equator>lo && equator<hi) hi=equator;
            else ++i;
            auto right = gap(hi,hi==equator?-1:0);
            if (sense*right.value <= T(0))
                return rootIn(lo,hi,left.value,right.value,sense);
            // A tangent can clip a face without changing sign between
            // endpoints. Bracket the extremum of the signed clearance.
            if (sense*left.derivative<T(0) && sense*right.derivative>T(0)) {
                T a=lo, d=hi;
                constexpr T eps = std::is_same_v<T,float> ? T(1.e-8) : T(1.e-15);
                constexpr int probes = std::is_same_v<T,float> ? 13 : 28;
                for (int j=0; j<probes; ++j) {
                    const T m=(a+d)*T(.5);
                    const auto q=gap(m);
                    if (sense*q.value <= T(0))
                        return rootIn(lo,m,left.value,q.value,sense);
                    if (absval(q.value)<eps && j>=probes-2) return m;
                    if (sense*q.derivative < T(0)) a=m;
                    else d=m;
                }
            }
            lo=hi; left=hi==equator ? gap(hi,1) : right;
        }
        return T(-1);
    }
};

// Multiply -g_tt-2 Omega g_tphi-Omega² g_phiphi by (1+a u^(3/2))².
// Writing the latitude term as a correction preserves the equatorial
// result exactly and avoids subtracting large terms near a fast ISCO.
template<class T> GR_INLINE T circularNorm(T u,T z,T a,T u32) {
    const T z2=z*z, p=a*u32, aa=a*a*u*u;
    return T(1)-T(3)*u+T(2)*p +
        u*z2*(T(1)+aa-T(2)*(T(2)*p-aa+p*p*z2)/(T(1)+aa*z2));
}

template<class T> GR_INLINE T integrate(T d0, T dm, T d1, T h, T t) {
    const T q = T(2) * dm - T(0.5) * (T(3) * d0 + d1);
    const T c = (T(2) / T(3)) * (d0 - T(2) * dm + d1);
    return h * t * (d0 + t * (q + t * c));
}
template<class T> GR_INLINE Rate<T> integrate(Rate<T> A, const Step<T>& k, T h, T t) {
    return {A.phi + integrate(k.d0.phi, k.dm.phi, k.d1.phi, h, t),
            A.time + integrate(k.d0.time, k.dm.time, k.d1.time, h, t)};
}
template<class T> GR_INLINE Rate<T> ingoing(const Camera<T>& c,
        Rate<T> A, T r, T s) {
    if (s > T(0)) {
        const auto shift = chartShift(r, c.a, c.halfGap);
        A.phi += shift.phi;
        A.time -= r + shift.time;
    } else A.time += r;
    return A;
}
template<class T> GR_INLINE void flipChart(const Camera<T>& c, Rate<T>& A, T r, T s) {
    const auto shift = chartShift(r, c.a, c.halfGap);
    A.phi += s * shift.phi;
    A.time -= s * (T(2) * r + shift.time);
}

struct Noop {
    template<class T> GR_INLINE void operator()(T, T, T, T) const {}
};

template<class T, class Recorder> GR_INLINE void record(
        Recorder& recorder, const Camera<T>& c, const Pos<T>& q, Rate<T> A, T s) {
    const T r = T(1) / q.u;
    const auto w = ingoing(c, A, r, s);
    recorder(r, angle(root(q.x * q.x + q.y * q.y), q.z),
             w.phi + angle(q.y, q.x), w.time);
}
} // namespace detail

// hAngle is the nominal angular step (radians), e.g. 0.10 for interaction
// and 0.055 for inspection. Recording is compiled out of the fast path.
// Optional photosphere is the half-height coefficient in M. Zero
// retains the equatorial model, including the original crossing test.
// For each accepted finite point, recorder(r,theta,phi,dt) gets KS values.
template<class T, class Recorder = detail::Noop>
GR_INLINE Hit<T> trace(const Camera<T>& c, Vec3<T> d, T inner, T outer,
                       T hAngle, int maxSteps, Recorder recorder = {}, T photosphere = T(0)) {
    using namespace detail;
    constexpr bool recordPath = !std::is_same_v<Recorder, Noop>;
    constexpr T skyRadius = T(100000);
    const auto k = constants(c, d);
    const auto f = systemFor(c.a, k);
    Hit<T> hit{};
    hit.E = k.E; hit.L = k.L; hit.Q = k.Q;
    if constexpr (recordPath) recorder(c.r, c.theta, c.phi, T(0));
    // A past-directed ray from behind the future horizon can reach our
    // exterior only for positive horizon-generator energy. P_H <= 0
    // would lead to a different sheet in the analytic extension.
    if (c.r <= c.horizon && (T(2) * c.horizon * k.E <= c.a * k.L)) return hit;

    State<T> b{{T(1) / c.r, c.s, T(0), c.c},
               {k.du, -k.m * c.c, -k.b, k.m * c.s}};
    T sign = (k.du > T(0) && c.r > c.horizon) ? T(1) : T(-1);
    Rate<T> A{c.phi, -c.r};
    if (sign > T(0)) A = {c.phi - c.startShift.phi, c.r + c.startShift.time};
    const T maxH = hAngle * invroot(f.stiff);
    const bool elevated = photosphere>T(0) && outer>inner && inner>T(0);
    bool reachedSky = false;
    for (int i = 0; i < maxSteps; ++i) {
        hit.steps = i + 1;
        // Extra resolution for deep-interior rays. Most of the exterior
        // has a constant Mino step because u reaches zero at infinity.
        const T u = b.q.u;
        const T freq2 = (T(1.3) * f.K + absval(f.cubic) * u) * u;
        // Rays launched in the rain frame can linger near a high-spin
        // turning point. Resolve the 6 K u radial force derivative there.
        const T freqHi = c.rain ? (T(6)*f.K + absval(f.cubic)*u)*u : freq2;
        T h = freqHi > f.stiff ? hAngle * invroot(freqHi) : maxH;
        if (u > c.horizonU) {
            // Between the horizons all past-directed physical rays move
            // toward increasing r. Enforce Carter's first integral on
            // this unique branch, avoiding energy drift as 1/r gets large.
            const T u2 = u * u;
            const T p = f.E + f.quad * u2;
            const T delta = (T(1) - c.horizon * u) * (T(1) - (T(1) - c.halfGap) * u);
            b.v.u = -root(larger(T(0), p * p - f.K * u2 * delta));
            const T deep = f.j2 + T(2) * f.aE2 + (T(0.75) * f.E * f.E) / u2;
            h = hAngle * invroot(deep + T(3) * freq2);
        }
        const Step<T> kstep = advance(f, b, h, sign);
        const State<T>& e = kstep.end;
        const bool cross = (b.q.z > T(0) && e.q.z <= T(0)) ||
                           (b.q.z < T(0) && e.q.z >= T(0));
        const T midplane = cross ? crossing(b.q.z,e.q.z,h*b.v.z,h*e.v.z) : T(-1);
        T x = midplane;
        if (elevated) {
            const SurfaceStep<T> surface{b,e,h,{inner,outer,photosphere}};
            x = surface.intersect(midplane);
        }
        if (cross && (x<T(0)||midplane<x)) {
            const T uEq=hermite(b.q.u,e.q.u,h*b.v.u,h*e.v.u,midplane);
            if (uEq>T(0) && uEq<c.horizonU) ++hit.order;
        }
        if (x>=T(0)) {
            const auto q = sample(b, e, h, x);
            if (q.u > T(0) && q.u < c.horizonU) {
                T r = T(1) / q.u;
                // At the inner and outer lips a valid rounded root can
                // lie one ulp beyond the closed emitting annulus.
                if (elevated) r=larger(inner,smaller(outer,r));
                if (r >= inner && r <= outer) {
                    const T ut = T(1) + c.a * q.u * root(q.u);
                    const T den = elevated ? circularNorm(q.u,q.z,c.a,q.u*root(q.u)) :
                        T(1) - T(3) * q.u + T(2) * c.a * q.u * root(q.u);
                    const T freq = k.E * ut - k.L * q.u * root(q.u);
                    if (den > T(0) && freq > T(0)) {
                        const auto w = ingoing(c, integrate(A, kstep, h, x), r, sign);
                        hit.kind = 1; hit.r = r; hit.g = root(den) / freq;
                        hit.phi = w.phi + angle(q.y, q.x); hit.dt = w.time;
                        if constexpr (recordPath) recorder(r,
                            elevated ? angle(root(q.x*q.x+q.y*q.y),q.z) : T(1.57079632679489661923),
                            hit.phi, hit.dt);
                        return hit;
                    }
                }
                if (cross && midplane>=x) ++hit.order;
            }
        }
        if (e.q.u >= c.horizonU && e.v.u >= T(0)) {
            if constexpr (recordPath) {
                const T stop = c.horizonU * (T(1) - T(0.00001));
                if (b.q.u < stop && sign > T(0)) {
                    const T x = crossing(b.q.u - stop, e.q.u - stop, h * b.v.u, h * e.v.u);
                    auto q = sample(b, e, h, x);
                    q.u = stop;
                    record(recorder, c, q, integrate(A, kstep, h, x), sign);
                }
            }
            return hit;
        }
        if constexpr (recordPath) {
            const T target = T(1) / skyRadius;
            if (e.q.u <= target && !reachedSky) {
                const T x = crossing(b.q.u - target, e.q.u - target, h * b.v.u, h * e.v.u);
                auto q = sample(b, e, h, x);
                q.u = target;
                const auto w = integrate(A, kstep, h, x);
                record(recorder, c, q, w, sign);
                hit.dt = w.time + skyRadius;
                reachedSky = true;
            }
        }
        if (e.q.u <= T(0)) {
            if (!(k.E > T(0))) return hit;
            const T x = crossing(b.q.u, e.q.u, h * b.v.u, h * e.v.u);
            const auto q = sample(b, e, h, x);
            const auto w = integrate(A, kstep, h, x);
            T sn, cs;
            sincosPair(w.phi, sn, cs);
            const T len = invroot(q.x * q.x + q.y * q.y + q.z * q.z);
            hit.sky = {(cs * q.x - sn * q.y) * len,
                       (sn * q.x + cs * q.y) * len, q.z * len};
            hit.kind = 2; hit.g = T(1) / k.E;
            if constexpr (!recordPath) hit.dt = w.time + skyRadius;
            hit.r = skyRadius;
            hit.phi = w.phi + angle(q.y, q.x);
            return hit;
        }
        const T h6 = h / T(6);
        A.phi += h6 * (kstep.d0.phi + T(4) * kstep.dm.phi + kstep.d1.phi);
        A.time += h6 * (kstep.d0.time + T(4) * kstep.dm.time + kstep.d1.time);
        if (sign * e.v.u < T(0) && e.q.u < c.horizonU) {
            flipChart(c, A, T(1) / e.q.u, sign);
            sign = -sign;
        }
        if constexpr (recordPath) {
            if (!reachedSky) record(recorder, c, e.q, A, sign);
        }
        b = e;
    }
    hit.kind = 3;
    return hit;
}

} // namespace gr
#undef GR_INLINE
