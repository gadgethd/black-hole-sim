#pragma once

// Boundary-value problem for a specific, finite-distance receiver.
// Coordinates, affine normalization and lens projection match geodesic.cuh
// and engine.hpp. See docs/plunge-research.md for the clock conventions.
#include "orbit.hpp"
#include "geodesic.cuh"
#include <vector>

namespace orbit {

struct TelescopeFrame {
    bool valid = false;
    double x{}, y{};             // perspective coordinates, up positive. Both in half-heights.
    double shift{};              // frequency at receiver divided by frequency at emitter
    double rEmit{}, tauEmit{}, tEmit{}, phiEmit{};
    double travel{}, reception{}, observerKS{};
    double r{}, theta{}, phi{}, fov{};
};

class Telescope {
    struct Point {
        double x{}, y{};
        Point operator+(Point b) const { return {x + b.x, y + b.y}; }
        Point operator-(Point b) const { return {x - b.x, y - b.y}; }
        Point operator*(double s) const { return {x * s, y * s}; }
        double norm2() const { return x*x + y*y; }
        double det(Point b) const { return x*b.y - y*b.x; }
    };
    struct Shot {
        bool valid = false, direct = false;
        Point residual{};
        double travel{}, shift{};
    };
    struct Node {
        double logGap{}, reception{};
        Point point{};
    };

    Plunge fall_;
    gr::Camera<double> eye_;
    double fov_, phi0_, gap0_, start_{};
    std::vector<Node> nodes_;

    // Integrate a past ray to its first inward crossing of the specified
    // emitter sphere. Retarded variables avoid loss of precision near r+.
    Shot shoot(Point p, const FallState& e, bool launch) const {
        using namespace gr::detail;
        const double a = eye_.a, target = 1.0 / e.r;
        const double scale = 1.0 / std::sqrt(eye_.r*eye_.r + p.norm2());
        const gr::Vec3<double> direction{-eye_.r*scale, -p.y*scale, p.x*scale};
        const auto k = gr::constants(eye_, direction);
        const auto f = systemFor(a, k);
        State<double> state{{1/eye_.r, eye_.s, 0, eye_.c},
                            {k.du, -k.m*eye_.c, -k.b, k.m*eye_.s}};
        Rate<double> accum{-eye_.startShift.phi, eye_.r + eye_.startShift.time};
        const double h = 0.020 / std::sqrt(f.stiff);
        bool direct = true;
        for (int i = 0; i < 500; ++i) {
            auto step = advance(f, state, h, 1.0);
            if (step.end.q.u >= target) {
                // Finish with an actual shortened step. Use the exact target
                // radius, not a rounded estimate, inside the chart logarithms.
                double dx = h * crossing(state.q.u - target, step.end.q.u - target,
                                         h*state.v.u, h*step.end.v.u);
                for (int j = 0; j < 3; ++j) {
                    step = advance(f, state, dx, 1.0);
                    if (!(step.end.v.u > 0)) return {};
                    const double error = step.end.q.u - target;
                    if (std::abs(error) < 4e-15) break;
                    dx -= error / step.end.v.u;
                }
                const auto q = step.end.q;
                if (std::abs(q.u - target) > 1e-10) return {};
                const auto w = ingoing(eye_, integrate(accum, step, dx, 1.0), e.r, 1.0);
                const double observerPhi = phi0_ + (launch ? 0 : eye_.omega * (e.tKS + w.time - start_));
                const double az = observerPhi + w.phi + std::atan2(q.y, q.x);
                const double th = std::atan2(std::sqrt(q.x*q.x + q.y*q.y), q.z);
                const Point residual{std::sin(e.theta) * std::remainder(az - e.phi, 2*pi),
                                     th - e.theta};

                // Outgoing future photon. In ingoing KS coordinates its
                // covariant p_r is (P+sqrt(R))/Delta - E. The receiver
                // tetrad sets its measured frequency to exactly one.
                const double delta = (e.r - eye_.horizon) * (e.r - 1 + eye_.halfGap);
                const double P = k.E * (e.r*e.r + a*a) - a * k.L;
                const double R = P*P - delta*k.K;
                if (!(R >= 0 && delta > 0 && P > 0)) return {};
                const double den = delta * (k.E * (e.ut + e.ur) - k.L * e.uphi)
                                 - (P + std::sqrt(R)) * e.ur;
                if (!(den > 0 && w.time > 0 && std::isfinite(residual.norm2()))) return {};
                return {true, direct, residual, w.time, delta / den};
            }

            if (!(step.end.v.u > 0)) return {}; // radial turning point before the source
            direct = direct && step.end.q.z * eye_.c >= -1e-10;
            accum = integrate(accum, step, h, 1.0);
            state = step.end;
        }
        return {};
    }

    // Damped 2D Newton shooting in the observer's tangent plane. Positivity
    // of the radial derivative and one-hemisphere motion select the primary.
    Shot solve(Point& p, const FallState& e, bool launch = false) const {
        auto s = shoot(p, e, launch);
        for (int i=0; i<11 && s.valid; ++i) {
            if (s.residual.norm2() < 1e-20) return s.direct ? s : Shot{};
            constexpr double step = 1e-5;
            const auto u = shoot(p + Point{step, 0}, e, launch);
            const auto v = shoot(p + Point{0, step}, e, launch);
            if (!(u.valid && v.valid)) return {};
            const Point dx = u.residual - s.residual, dy = v.residual - s.residual;
            const double det = dx.det(dy);
            if (std::abs(det) < 1e-19) return {};
            const Point dp = Point{s.residual.det(dy), dx.det(s.residual)} * (-step / det);
            bool improved = false;
            for (double k=1.0; k>=1.0/64.0; k*=0.5) {
                const Point trial = p + dp*k;
                const auto next = shoot(trial, e, launch);
                if (next.valid && next.residual.norm2() < s.residual.norm2()) {
                    s = next;
                    p = trial;
                    improved = true;
                    break;
                }
            }
            if (!improved) return {};
        }
        return {};
    }

    FallState emission(double x) const {
        return fall_.atRadius(eye_.horizon + gap0_ * std::exp(-x));
    }

    void build() {
        const double a = eye_.a;
        const auto e = fall_.atRadius(fall_.startRadius());
        // The flat-space projection seeds the first boundary-value solve.
        // Every stored position then comes from the curved null geodesic.
        const double az = std::atan2(a, e.r) - std::atan2(a, eye_.r) - phi0_;
        const double rho = std::hypot(e.r, a) * std::sin(e.theta);
        const double z = e.r * std::cos(e.theta), x = rho * std::cos(az);
        const double distance = eye_.r - x * eye_.s - z * eye_.c;
        Point p = Point{rho * std::sin(az), z * eye_.s - x * eye_.c} * (eye_.r/distance);
        const auto launch = solve(p, e, true);
        if (!launch.valid) return;
        start_ = launch.travel;
        nodes_.reserve(192);
        nodes_.push_back({0, 0, p});

        // Continue the direct image in log horizon gap. Limit the advance
        // through a winding and subdivide again where the image turns fast.
        double step = 0.055;
        const double endTime = fall_.atTau(fall_.duration()).tKS + 100.0;
        while (nodes_.size() < 1024 && nodes_.back().reception < endTime) {
            const Node& last = nodes_.back();
            const double gap = gap0_ * std::exp(-last.logGap);
            const double d = 2 * eye_.halfGap + gap;
            step = std::min(step, std::min(0.14, 0.065 * d / std::max(0.01, std::abs(a))));
            const double xx = last.logGap + step;
            const auto source = emission(xx);
            if (!(source.r > eye_.horizon)) break;
            Point next = last.point;
            if (nodes_.size() > 1) {
                const auto& prev = nodes_[nodes_.size()-2];
                next = next + (last.point - prev.point) * (step/(last.logGap - prev.logGap));
            }
            const auto shot = solve(next, source);
            const double time = eye_.E0 * (source.tKS + shot.travel - start_);
            if (!shot.valid || !(time > last.reception) || (next-last.point).norm2() > 0.64) {
                step *= 0.5;
                if (step < 1e-5) break;
                continue;
            }
            nodes_.push_back({xx, time, next});
            if (shot.shift < 1e-7) break;
            step *= 1.30;
        }
    }

public:
    explicit Telescope(const Plunge& fall, double phi0 = 0.7, double radius = 120.0,
                       double theta = 69.0*pi/180, double fov = 10.0*pi/180)
        : fall_(fall), eye_(gr::camera(radius, fall.spin(), theta, phi0, false)),
          fov_(fov), phi0_(phi0), gap0_(fall.startRadius() - eye_.horizon) {
        if (radius > fall.startRadius() && fov > 0 && fov < pi && theta > 0 && theta < pi)
            build();
    }
    double duration() const { return nodes_.empty() ? 0.0 : nodes_.back().reception; }
    double startKS() const { return start_; }
    double lapse() const { return eye_.E0; }

    // The argument is proper time at the telescope in M, measured from
    // arrival of the launch beacon. Solve again between continuation knots
    // so no interpolated marker is displayed without an actual photon.
    TelescopeFrame atReception(double elapsed) const {
        TelescopeFrame frame{};
        frame.reception = elapsed;
        frame.observerKS = start_ + elapsed / eye_.E0;
        frame.r = eye_.r;
        frame.theta = eye_.theta;
        frame.phi = phi0_ + eye_.omega * elapsed / eye_.E0;
        frame.fov = fov_;
        if (nodes_.size() < 2 || !(elapsed >= 0 && elapsed <= duration())) return frame;

        const auto high = std::lower_bound(nodes_.begin()+1, nodes_.end(), elapsed,
            [](const Node& n, double t) { return n.reception < t; });
        const auto& low = *(high-1);
        const double f = (elapsed-low.reception) / (high->reception-low.reception);
        double x = low.logGap + f*(high->logGap-low.logGap);
        Point point = low.point + (high->point - low.point)*f;
        for (int iter=0; iter<6; ++iter) {
            const auto e = emission(x);
            const auto s = solve(point, e);
            if (!s.valid) return frame;
            const double error = eye_.E0 * (e.tKS + s.travel - start_) - elapsed;
            if (std::abs(error) < 2e-8) {
                const double scale = 1 / (eye_.r * std::tan(0.5*fov_));
                frame.valid = true;
                frame.x = point.x * scale;
                frame.y = point.y * scale;
                frame.shift = s.shift;
                frame.rEmit = e.r;
                frame.tauEmit = e.tau;
                frame.tEmit = e.tKS;
                frame.phiEmit = e.phi;
                frame.travel = s.travel;
                return frame;
            }
            // d(tau_emitted)/d(tau_received) = frequency ratio.
            x = std::clamp(x + error * s.shift * e.ur / (e.r - eye_.horizon),
                           low.logGap, high->logGap);
        }
        return frame;
    }
};

} // namespace orbit
