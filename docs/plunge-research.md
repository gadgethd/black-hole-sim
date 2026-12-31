# Falling through the horizon

The camera is an ideal, freely falling test observer. It can receive light from the exterior after crossing the event horizon. No signal it emits there can reach a distant observer. The local view and the distant beacon therefore need different clocks.

The [NASA Goddard plunge by Schnittman and Powell](https://svs.gsfc.nasa.gov/14585/) illustrates this distinction for a nonrotating black hole of 4.3 million solar masses. That flight includes orbital motion. Our choice of trajectory has zero axial angular momentum and a different duration inside the horizon. The equations below define our flight and its independent checks.

## Scales and conventions

The host calculations in [orbit.hpp](../src/orbit.hpp) use signature `−+++`, polar angle θ measured from +z, and dimensionless spin `a = cJ/(GM²)`. Length and time are measured in `r_g = GM/c²` and `t_g = GM/c³`. The conversion uses the [IAU 2015 B3 nominal solar mass parameter](https://arxiv.org/abs/1510.07674), `GM☉ = 1.3271244 × 10²⁰ m³/s²`. This gives 1.47662504 km and 4.92549095 µs per solar mass.

For a Schwarzschild hole, the following values refer to the same dimensionless geodesic. Stretch is differential acceleration over a two-metre separation aligned with the strongest stretching direction.

| Mass | Horizon radius | Stretch at horizon | Proper time from horizon to numerical stop | Formal time from horizon to r = 0 |
|---|---:|---:|---:|---:|
| 10 M☉ | 29.53 km | 21,016,011 g | 65.41 µs | 65.67 µs |
| 4.3 million M☉ | 12.70 million km | 0.0001137 g | 28.13 s | 28.24 s |

The finite result for the last column is an integral up to a singular boundary. There is no observer state at that boundary.

## The plunge

Set the specific energy `E = 1`, axial angular momentum `L_z = 0` and Carter constant `Q = 0`. This is the Kerr “rain” family, with zero velocity at infinity and fixed θ. At the first displayed radius the camera already has inward velocity. The separated equations and the free-fall frame follow [Doran, Phys. Rev. D 61, 067503](https://arxiv.org/abs/gr-qc/9910099) and [Hamilton and Lisle, American Journal of Physics 76, 519](https://arxiv.org/abs/gr-qc/0411060).

Define
```
B = r² + a²                   Σ = r² + a² cos²θ
Δ = B − 2r                    v = √(2r/B)
r± = 1 ± √(1 − a²)
```

Here v is an algebraic variable. Inside the horizon it can exceed 1 and has no interpretation as a locally measured material speed. In Boyer–Lindquist coordinates, with dots denoting proper-time derivatives,
```
ṙ = −B v / Σ
ṫ_BL = 1 + 2r B/(Σ Δ)
φ̇_BL = 2ar/(Σ Δ)
```

Apply `dt_KS = dt_BL + 2r dr/Δ` and `dφ_KS = dφ_BL + a dr/Δ`. The azimuth convention is `x + iy = (r + ia) sin θ exp(i φ_KS)`, `z = r cos θ`. Cancel the factors of `1 − v` before evaluating the derivatives. This gives
```
ṫ_KS = 1 + 2r/[Σ (1 + v)]
φ̇_KS = −a v/[Σ (1 + v)]
```

The four-velocity is regular at the event horizon. For positive spin the KS azimuth decreases while the ordinary Cartesian azimuth `φ_KS + atan(a/r)` increases at rate `a v²/[Σ (1 + v)]`. This distinction matters when matching the camera to the sky.

The CPU integrates `(dτ, dt_KS, dφ_KS)/d(−r)` using
```
Σ/(B v),    Σ/(B v) + v/(1 + v),    −a/[B (1 + v)].
```

A table of prefix integrals covers 128 logarithmically spaced radial intervals. Eight-point Gauss–Legendre quadrature handles each interval and the remaining fractional segment. A bracketed Newton update inverts the proper-time integral. Scrubbing and playing to the same instant evaluate the same worldline regardless of the graphics frame rate. In Schwarzschild this has the analytic check `τ = √2 (r₀^(3/2) − r^(3/2))/3`, so the formal horizon-to-singularity interval for this geodesic is `4 t_g/3`.

## A telescope at a finite distance

[The secondary telescope](../src/telescope.hpp) occupies a fixed radius and polar angle. The defaults are `r = 120`, `θ = 69°`, a 10° vertical field of view and a launch-reception azimuth of 0.7 radians relative to the starting probe. It is a zero-angular-momentum observer (ZAMO). Its small angular drift and its proper-time rate relative to Kerr–Schild time are

```
A = B² − Δ a² sin²θ
ω = dφ/dt_KS = 2ar/A      α = dτ_obs/dt_KS = √(Σ Δ/A).
```

The telescope has its own past light cone. Its clock reads zero on arrival of the first launch beacon, at coordinate time `T₀`. For a later reading `u`, the telescope is at `t_KS = T₀ + u/α` and `φ = 0.7 + ω u/α`. The first-person movie and the telescope movie can therefore advance by equal coordinate-time increments after aligning the first signal. This convention removes the initial propagation delay from playback while preserving the changing delay.

### Finding the image

The solver shoots past-directed null rays from the lens, using the same observer tetrad, Mino-time equations and chart transformations as [the main geodesic integrator](../src/geodesic.cuh). For a specified emission radius, damped Newton iteration adjusts both components of the observed direction until the ray intersects the camera worldline at its actual latitude and azimuth. The solution includes the telescope's angular drift over the change in arrival time. A flat-space projection seeds only the first iteration. No marker is drawn from that estimate.

The solver follows the direct branch from the near-side launch, requiring a monotone radius and no intervening equator crossing. These restrictions select the primary image for this geometry. Heavily bent secondary images of the probe are omitted. See [Gralla and Lupsasca on direct and highly bent Kerr rays](https://arxiv.org/abs/1910.12873) and [Wong on the successive arrival times of orbiting images](https://arxiv.org/abs/2009.06641). The method does not enumerate every branch or guarantee the globally first ray for arbitrary observer locations.

Given the photon's conserved energy `Eγ`, angular momentum `Lγ` and separation constant `Kγ = Qγ + (Lγ − a Eγ)²`, define

```
P = B Eγ − a Lγ                         R = P² − Δ Kγ
p_r,KS = (P + √R)/Δ − Eγ                 (outgoing future ray)
g = 1 / (Eγ U^t − p_r,KS U^r − Lγ U^φ).
```

The emitter's four-velocity `U` is the rain solution. The received frequency equals one by the normalization of the camera ray. This gives the actual frequency ratio g for this telescope sight line. Consecutive wavefronts also imply `g = dτ_emit/dτ_obs`, an independent check and the derivative used to invert reception time.

Stored solutions form brackets in log horizon gap. At display time the code solves the null connection again inside the bracket, enforcing `t_emit + travel = T₀ + u/α`. Image coordinates are in vertical half-heights, with y up. For a viewport of aspect ratio `W/H`, fractional pixel locations from the upper left are `(½ + xH/(2W), ½ − y/2)`.

The direct track ends when the frequency ratio drops below `10⁻⁷`, the precomputed late-time window reaches 100 M beyond the local flight's KS duration, or a direct solution can no longer be resolved. These are computational limits. Outside the solved interval the image is marked unavailable. All received emission events remain strictly exterior, including after the local camera crosses the horizon.

## Two-camera playback and exported measurements

Press **T** in Fall to switch between the inset and synchronized half-width cameras. The wider stereographic field on the left keeps the limb in view. On the right the rectilinear telescope changes its field to keep the direct beacon in frame. The marker is an instrument overlay. It disappears with **H**. The camera orientation, arrival time and observed frequency are all computed before this overlay.

The default 36-second presentation spends 68% of its time reaching the outer horizon and another 20% reaching the local integration limit. Each interval maps a normalized playback coordinate $x$ to the fraction $x(1+b-bx)$ of that interval's proper time, with $b=0.88$ before crossing and $b=0.76$ after crossing. The last 12% lets only the distant clock run on. **L** switches to real time by inverting these same curves. The clock follows local proper seconds until the stop and then receiver proper seconds. Toggling the clock preserves the current event.

Use **F9** or `umbra --mass 4300000 --spin 0.56 --fall-csv plunge.csv`. The command also runs headless without creating a graphics context. It writes a complete track in 1,001 samples, including the outer horizon at row index 680 (counting the first data row as zero) and the numerical guard at index 880. The grid is uniform in presentation fraction. Use the time columns for physical derivatives.

- `proper_s`, `t_KS_s`, `r_M`, `r_km`, polar angle `theta_rad` measured from the spin axis and azimuth `phi_KS_rad` specify the local event. The dimensionless velocity columns use geometric units and `dphiKS_dtau_M` is per $t_g$.
- The three signed `tide_*_g_2m` values are differential accelerations in standard gravities over two metres. Their sum vanishes in vacuum.
- `receiver_elapsed_s` begins at the first signal's arrival. The absolute coordinate time `observer_tKS_s` includes the initial propagation delay. `emission_tKS_s + KS_travel_s` reproduces it within the shooting tolerance. `frequency_ratio` is the received frequency divided by the emitted frequency.
- After the numerical guard the local state is left blank. The telescope continues receiving strictly exterior emissions.

## An analytic comparison at infinity

Separately, for each exterior event consider a ray along the outgoing principal null direction. In Boyer–Lindquist coordinates take `k^μ = (B/Δ, 1, 0, a/Δ)`, with `−k_t = 1`. See [Bonga, Grant and Prabhu, Appendix C, Eqs. C.3–C.4](https://arxiv.org/pdf/1911.04514#page=39) at zero charge. In Kerr these principal rays reach different azimuths at infinity. A synchronized ring of ideal receivers measures the signal. In Schwarzschild a single radial receiver suffices. This analytic comparison has its own light path and frequency ratio.

Subtract the first signal’s common travel time to infinity. Every later reception outside the horizon then has elapsed time
```
X± = ln[(r₀ − r±)/(r − r±)]
u  = t_KS + r₀ − r + 4 (r+ X+ − r− X−)/(r+ − r−).
```
The frequency ratio follows from the photon four-momentum and the emitter four-velocity,
```
ν_received / ν_emitted = (−k_t)/(−k_μ U^μ) = 1 − v
                       = (r − r+) (r − r−) / [B (1 + v)].
```

`atRadius(r).reception` answers when the specified beacon will arrive. It diverges as the camera approaches the event horizon. On and inside that horizon the state marks reception as infinite and the escaping signal as zero. `atReception(u)` solves the inverse question, which emission a distant receiver measures at a specified elapsed time. It solves in `X+`, retaining the horizon gap separately for the frequency ratio even after double precision can no longer resolve the absolute radius. Any finite reception time corresponds to an exterior emission. A shared zero on the two clocks identifies the first emission and its first reception. There is no invariant notion of simultaneous events at two distant locations.

## Tidal acceleration in the camera frame

The camera reads zero local proper acceleration along its geodesic. Nearby freely falling points can nevertheless accelerate apart or together. Geodesic deviation gives relative acceleration `−R^i_{0j0} ξ^j` in the local orthonormal frame. For the rain geodesic the separation constant used in Marck’s tetrad is `K = Q + (L_z − a E)² = a²`.

Setting the arbitrary spatial frame rotation to zero and diagonalizing the resulting 2×2 block of the tidal matrix in [Lima Junior, Crispino and Higuchi, Appendix A, Eqs. A40–A49](https://arxiv.org/pdf/2003.09506#page=12) gives the signed acceleration eigenvalues
```
x = a cos θ                     z = a² sin²θ / Σ
I = r(r² − 3x²) / Σ³           D = 3 √[I² + 4z (1 + z)/Σ³]
λ = ((I + D)/2, −I, (I − D)/2).
```

The eigenvalues sum to zero, as required in vacuum. The largest is `2/r³` in Schwarzschild and `(2 + 3a²/r²)/r³` on the Kerr equator, matching [Mummery, Eq. 55](https://arxiv.org/pdf/2312.00557#page=7). For a separation L metres the largest instantaneous differential acceleration is `L λ_max / t_g²` in m/s². Divide by 9.80665 to express this in standard gravities. The inverse-square mass dependence is why a horizon can be relatively gentle at supermassive scales. This linear, local measurement does not model material failure, heating, radiation exposure or survival.

## Limits of the calculation

The background is stationary, uncharged vacuum Kerr with `|a| < 1`, including Schwarzschild at zero spin. The accretion flow is a test source. The calculation ignores backreaction, collisions and changes in mass or spin during a single geodesic.

The worldline stops at `max(0.05, r− + min(0.001, 0.1 (r+ − r−)))` in gravitational radii. For appreciable rotation this stays above the inner Cauchy horizon, where perturbations can invalidate the stationary interior. See [Luk and Sbierski on linear instability](https://arxiv.org/abs/1512.08259) and [Dafermos and Luk on the distinction between metric continuity and singular behavior](https://arxiv.org/abs/1710.01722). The buffer and the 0.05 floor are conservative numerical choices. No universal radius for the onset of quantum gravity is known. For Schwarzschild, classical GR predicts divergent curvature at zero radius. The displayed flight ends earlier and never continues through a singularity.

## Circular orbits and checks

The equatorial circular-orbit functions use [Bardeen, Press and Teukolsky, ApJ 178, 347](https://articles.adsabs.harvard.edu/pdf/1972ApJ...178..347B#page=4). With `d = ±1` the sign of angular motion about +z, define `s = d a` and `q = √r`. Then `Ω = d/(r q + s)` and `dτ/dt = √[r q (q(r − 3) + 2s)]/(r q + s)`. The photon orbit is the limiting null circle. The ISCO solves `r² − 6r + 8s√r − 3s² = 0` on the exterior stable branch. Below the ISCO and above the photon orbit, circular timelike geodesics still exist but are radially unstable. Changing the sign of the black hole spin with d fixed exchanges prograde and retrograde motion.

Run [the orbit checks](../tests/orbit.cpp) and [the telescope checks](../tests/telescope.cpp) from the project root, substituting your configured CMake build directory as needed.

```sh
cmake --build build --target test_orbit test_telescope --config Release
ctest --test-dir build -C Release -R "^(orbit|telescope)$" --output-on-failure
```

These checks include closed-form Schwarzschild time and frequency shifts, a separate Simpson integration in Boyer–Lindquist coordinates, circular-orbit limits, inverse clock calculations, and direct finite differencing of the four-dimensional Kerr–Schild metric. The curvature check constructs the Christoffel symbols and full Riemann tensor independently of the analytic tidal formula. It compares the first three traces of powers of the tidal operator outside, on and inside the horizon at several spins and inclinations. These checks cover the host model. GPU null rays have their own tests.

The telescope suite derives the incident photon momentum independently, integrates the boundary ray with fourth-order Runge–Kutta in logarithmic radius, and checks the emitter location, flight time, frequency ratio and proper-time derivatives. It also replays the image positions through the ordinary camera ray recorder with the disk enabled. The direct Schwarzschild radial case is compared with the exact finite-distance propagation time and frequency ratio.
