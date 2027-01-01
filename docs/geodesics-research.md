# Tracing light through Kerr spacetime

[The shared C++ and CUDA solver](../src/geodesic.cuh) and [the OpenGL 4.1 fragment solver](../shaders/geodesic.frag) integrate past-directed null geodesics from the camera. Each sample either intersects the opaque disc, reaches the sky, approaches the dark horizon boundary, or exhausts a finite step budget. The first three outcomes are physical classifications. The fourth is a numerical diagnostic.

The solver assumes a stationary, uncharged Kerr spacetime with signed spin $a=cJ/(GM^2)$. Setting $a=0$ gives Schwarzschild. Distances are measured in $GM/c^2$ and times in $GM/c^3$. Changing the mass at fixed dimensionless radius and spin rescales the lengths, clocks and physical source properties while preserving the ray geometry.

## What makes the image

[NASA Goddard’s disc visualization](https://science.nasa.gov/svs/black-hole-accretion-disk-visualization/) illustrates two useful checks. The far side of the disc appears above and below the central dark region at high inclination. The approaching side brightens relative to the receding side. The azimuthal Doppler asymmetry vanishes on the spin axis. [Goddard’s plunge](https://science.nasa.gov/svs/nasa-black-hole-visualization-takes-viewers-beyond-the-brink/) also illustrates the need for a wide local sky when the shadow occupies much of the field of view.

The bright arc above the hole generally contains a strongly lensed image of the disc. Light close to an unstable spherical photon orbit can wind around the hole before escaping. This produces progressively thinner higher-order images near the critical curve. A dark patch seen against a finite disc can have a different boundary from the capture region seen against an all-sky background. See [Gralla, Holz and Wald on shadows and lensing rings](https://arxiv.org/abs/1906.00873) and [Gralla and Lupsasca on Kerr lensing](https://arxiv.org/abs/1910.12873).

The solver counts earlier equator crossings outside the horizon before the first emitting hit. This gives a useful image-order label for an equatorial disc. An image order can correspond to a fraction of an orbit. No ring intensity is painted into the transfer map. Extremely narrow subrings can lie below one pixel, and the unstable orbit makes the last resolved subring sensitive to roundoff.

The camera and sampling design draws on [James, von Tunzelmann, Franklin and Thorne’s DNGR paper](https://arxiv.org/abs/1502.03808). DNGR propagates elliptical light bundles. Here the renderer traces individual rays and estimates texture footprints using neighboring samples. The two techniques have different aliasing limits at silhouettes and caustics.

## Coordinates and directions

The metric signature is $(-,+,+,+)$. Let $s=\sin\theta$ and $c_\theta=\cos\theta$ with the north pole at $\theta=0$. Define

$$
B=r^2+a^2,\qquad \Sigma=r^2+a^2c_\theta^2,\qquad
\Delta=B-2r,\qquad \mathcal A=B^2-\Delta a^2 s^2.
$$

The horizons are $r_\pm=1\pm\sqrt{1-a^2}$. The ingoing Kerr–Schild (KS) coordinates used for emission and travel time satisfy

$$
dt=dt_{\rm BL}+\frac{2r}{\Delta}dr,\qquad
d\phi=d\phi_{\rm BL}+\frac a\Delta dr.
$$

For a Cartesian plot use $x+iy=(r+ia)s\,e^{i\phi}$ and $z=r c_\theta$. The Cartesian azimuth equals $\phi+\arctan(a/r)$. The sign matters when matching a ray path to the [plunging camera](plunge-research.md). [Chan et al., GRay2](https://arxiv.org/abs/1706.07062), discuss the horizon and axis problems that motivate KS coordinates. This implementation uses a separated inverse-radius formulation with a rotating angular vector.

Write $k^\mu$ for the *future-directed* photon momentum, normalized to frequency one at the observer. The simulation traces it backward. With a past-increasing Mino parameter $\lambda$, the derivative is $x^{\mu\prime}=-\Sigma k^\mu$. This preserves the standard signs of $E=-k_t$, $L=k_\phi$ and the Carter constant $Q$. The separation used here follows [Gralla and Lupsasca](https://arxiv.org/abs/1910.12881) and [Cieślik, Hackmann and Mach](https://arxiv.org/abs/2305.07771). The implementation retains $E,L,Q$ in the observer’s normalization because $E$ can vanish or change sign inside the ergoregion.

### Camera basis

A unit sight direction $d=(d_r,d_\theta,d_\phi)$ has components outward, toward increasing polar angle and toward increasing azimuth in the observer's orthonormal basis. Thus $k=U-d_i e_i$ with $-k\cdot U=1$ and $k\cdot k=0$.

For the exterior zero-angular-momentum observer (ZAMO) the lapse and angular velocity are

$$
\alpha=\sqrt{\Sigma\Delta/\mathcal A},\qquad
\omega=2ar/\mathcal A.
$$

In Boyer–Lindquist coordinates the observer and spatial axes are

$$
U=\alpha^{-1}(\partial_t+\omega\partial_\phi),\qquad
e_r=\sqrt{\Delta/\Sigma}\,\partial_r,\qquad
e_\theta=\partial_\theta/\sqrt{\Sigma},\qquad
e_\phi=\sqrt{\Sigma/\mathcal A}\,\partial_\phi/s.
$$

For the plunging observer let $W=\sqrt{2rB}$. Outside the horizon its frame is the radial boost of the ZAMO by velocity $-W/\sqrt{\mathcal A}$ and Lorentz factor $1/\alpha$. The velocity expression is only an exterior interpretation. The resulting photon constants below extend regularly into the interior. The camera axes form a local orthonormal frame whose orientation can be controlled. They do not simulate a parallel-transported gyroscope.

Set $u=1/r$, $m=-\sqrt{\Sigma}\,d_\theta$, $b=-\sqrt{\mathcal A/\Sigma}\,d_\phi$ and $L=s b$. The momentum $b$ is the regular extension of $L/s$ to the axis. It differs from the frequently used impact parameter $L/E$.

| Frame | $E$ | $u'$ at the camera |
| --- | --- | --- |
| ZAMO | $\alpha+\omega L$ | $-d_r\sqrt{\Sigma\Delta}/r^2$ |
| Rain | $1+(W/\sqrt{\mathcal A})d_r+\omega L$ | $-(W+\sqrt{\mathcal A}d_r)/r^2$ |

For rain at $d_r\simeq-1$ and $r\simeq r_+$, use $\sqrt{\mathcal A}-W=\Delta\Sigma/(\sqrt{\mathcal A}+W)$ and $1+d_r=(d_\theta^2+d_\phi^2)/(1-d_r)$ to avoid subtracting nearly equal floats. In both frames,

$$
Q=m^2+c_\theta^2(b^2-a^2E^2),\qquad
K=Q+(L-aE)^2=m^2+(b-asE)^2,\qquad
J^2=L^2+Q.
$$

Here $J^2$ denotes a convenient coefficient and need not be positive for every null geodesic.

## The equations advanced on the GPU

The radial potential $R=P^2-\Delta K$ with $P=BE-aL$ gives the first integral

$$
(u')^2=E^2+(a^2E^2-J^2)u^2+2Ku^3-a^2Qu^4.
$$

Differentiating and continuing smoothly through radial turning points gives the polynomial acceleration

$$
u''=(a^2E^2-J^2)u+3Ku^2-2a^2Qu^3.
$$

The sky lies at $u=0$, reachable in finite Mino parameter for escaping positive-energy rays. Only the coordinate time to infinity diverges.

For the angular part, separate off the frame-dragging azimuth $\psi$. Let $\boldsymbol n$ be the unit vector with polar angle $\theta$ and remaining azimuth $\tilde\phi$, so $\phi=\psi+\tilde\phi$ in the ingoing chart. At launch,

$$
\boldsymbol n=(s,0,c_\theta),\qquad
\boldsymbol n'=(-m c_\theta,-b,ms).
$$

The conserved relation $(\boldsymbol n\times\boldsymbol n')_z=-L$ reproduces $\tilde\phi'=-L/\sin^2\theta$ wherever this longitude exists. The polar first integral is

$$
(n_z')^2=Q+(a^2 E^2-J^2)n_z^2-a^2 E^2n_z^4.
$$

Since $|\boldsymbol n'|^2=J^2+a^2E^2 n_z^2$, the acceleration preserving these relations is

$$
\boldsymbol n''=-(J^2+2a^2E^2 n_z^2)\boldsymbol n
               +a^2E^2 n_z \hat{\boldsymbol z}.
$$

There is no division by $\sin\theta$ in the numerical angular update. Crossing a pole or reversing latitude therefore requires no root selection. The sky vector comes from rotating $\boldsymbol n$ about $+z$ by the accumulated $\psi$ and removing the small norm drift.

Between the two horizons all physical past-directed photons move toward increasing $r$. In this interval the integrator projects the radial speed onto the negative square root of the first integral at each accepted state. This avoids amplification of small energy errors as a ray leaves the deep interior. It retains the second-order equation across exterior turning points. A ray from behind the horizon must have positive future-horizon generator energy $E-\Omega_H L$ to have crossed from the chosen exterior, with $\Omega_H=a/(2r_+)$. Directions that fail this condition receive no light from a speculative additional universe.

### Smooth azimuth and clock integrals

The ingoing chart is regular on a photon entering the future horizon. A ray followed back toward the horizon from an exterior observer can instead encounter large logarithmic terms. Integrating those terms directly at fixed angular step would damage the time and azimuth. The renderer changes variables when the radial direction reverses and evaluates the chart difference analytically.

Let $\epsilon=+1$ when following a past ray inward ($u'>0$) and $\epsilon=-1$ when following it outward. Set

$$
p=E+a(aE-L)u^2,\qquad
F=\frac{K}{p+\epsilon u'}=
\frac{p-\epsilon u'}{u^2(1-2u+a^2u^2)}.
$$

The first form uses the large denominator in the exterior. For $p<0$ between the horizons the second form avoids cancellation. The two integrated scalar rates are

$$
\psi'=a(E-u^2F),\qquad
T'=F+a(L+aE n_z^2-\psi').
$$

In the advanced chart $T$ measures the negative change of $t+r$ up to a constant. In the retarded chart the corresponding time is $t+r-2r_*$ with $dr_*/dr=B/\Delta$. For $d=\sqrt{1-a^2}$ and exterior $r$, write

$$
\ell=\frac{1}{d}\log\frac{r-r_+}{r-r_-},\quad
X=2(r_*-r)=2(\log\Delta+\ell),\quad
Y=2\int\frac a\Delta\,dr=a\ell.
$$

The camera starts at $(t_0,r_0,\phi_0)$. Store the values below so that the returned $dt$ is the positive KS lookback $t_0-t$.

| Chart | Initial $(\psi,T)$ | Recover $(\phi,dt)$ |
| --- | --- | --- |
| Advanced | $(\phi_0,-r_0)$ | $(\psi+\tilde\phi,T+r)$ |
| Retarded | $(\phi_0-Y_0,r_0+X_0)$ | $(\psi+\tilde\phi+Y,T-r-X)$ |

Switching from retarded to advanced adds $(Y,-2r-X)$ at the transition radius. The reverse switch subtracts the same pair. This also removes the large radial time derivative near the sky. Disc azimuth and emission time retain the correct frame dragging and travel delay when a ray first approaches the hole, turns around it and then hits the far side of the disc.

### Numerical step and intersections

Each step uses a fourth-order Runge–Kutta–Nyström method for the four position variables $q=(u,n_x,n_y,n_z)$ with velocity $v=q'$ and acceleration $f(q)$. The three force evaluations are

$$
f_0=f(q),\quad
f_m=f(q+hv/2+h^2f_0/8),\quad
f_1=f(q+hv+h^2f_m/2).
$$

Then $q_1=q+hv+h^2(f_0+2f_m)/6$ and $v_1=v+h(f_0+4f_m+f_1)/6$. Simpson quadrature of the clock and azimuth rates uses $v_m=v+h(5f_0+8f_m-f_1)/24$ for the midpoint. Cubic Hermite interpolation and two Newton corrections locate equatorial and sky crossings within the step. For a fractional step the rate integral uses the antiderivative of the quadratic through the three samples.

The nominal input step is an angular scale. Outside the horizon, the Mino step divides this scale by the square root of the larger of $J^2+2a^2E^2+E^2/2$ and $1.3 K u+2a^2|Q|u^2$. Rays from the plunging camera use $6K u$ in place of $1.3K u$ in the exterior to account for the radial force derivative. The interior uses a separate positive scale to control the fractional change in inverse radius. These are numerical heuristics. Reducing the angular step and raising the ray budget are both important near the critical curve.

## Analytic reference on the camera sky

Press **C** in Explore or Science Lab to overlay the vacuum capture boundary. This is an independent [double-precision construction](../src/critical.hpp) for the local ZAMO. Its inputs are the camera pose and the metric. Hiding it leaves every ray and every image order unchanged. Toggle the disc with **B** to see where an opaque foreground image eclipses part of the boundary.

Write $p$ for an unstable spherical photon radius, $\xi=L/E$ and $\kappa=K/E^2$. Imposing a double root of $R$ at $p$ gives the spherical-orbit relations used in [Kerr lensing](https://arxiv.org/abs/1910.12873),

$$
\kappa = \frac{4p^2\Delta(p)}{(p-1)^2},\qquad
a\xi=p^2+a^2-\frac{2p\Delta(p)}{p-1}.
$$

For each angle $\chi$ around the sky set $\xi=s(as+\sqrt{\kappa}\cos\chi)$. Bracket the radius between the two equatorial light rings and solve the second relation for $p$ by bisection. This avoids a division by spin or by the sine of the polar angle. The factorization $R/E^2=(r-p)^2[(r+p)^2-\kappa/p]$ supplies the smoothly signed radial component at observers both inside and outside the photon region. For Schwarzschild, $p=3$, $\kappa=27$ and the local critical angle satisfies $\sin\vartheta=\sqrt{27(1-2/r)}/r$.

[The curve tests](../tests/critical.cpp) perturb the predicted direction by $10^{-5}$ radians on either side of the curve. They check that the numerical solver finds one captured ray and one escaping ray for each of 5,040 pairs, spanning seven spins, five polar angles and six camera radii.

## Frequency and radiance

In the thin limit the source is an opaque equatorial surface rotating in the positive azimuthal direction. The optional surface model in Explore extends it to [two elevated faces](height.md) and uses the full metric at the intersection to normalize the circular velocity. The [volume integral](corona.md) can add emission before this first hit. Negative spin therefore places the disc in retrograde motion relative to the hole. The first opaque intersection ends a ray. In the [absorbing model](atmosphere.md) the primary map supplies the first midplane event. A second integration follows the same equations through later crossings until escape, capture or a small transmission cutoff. Setting the outer radius to zero removes the surface. A ray launched exactly in the plane has no initial self-intersection. A ray that stays precisely in that plane is a grazing, zero-measure case.

For a circular equatorial orbit let $\Omega=1/(r^{3/2}+a)$ and $U^t=(1+a/r^{3/2})/\sqrt{1-3/r+2a/r^{3/2}}$. With unit measured frequency at the camera,

$$
g=\frac{\nu_\mathrm{obs}}{\nu_\mathrm{em}}=
\frac{1}{U^t(E-\Omega L)}
=\frac{\sqrt{1-3u+2a u^{3/2}}}{E(1+a u^{3/2})-Lu^{3/2}}.
$$

For a stationary emitter at infinity $g=1/E$. The same invariant contraction accounts for gravitational shift, orbital Doppler shift and camera motion. Vacuum propagation preserves $I_\nu/\nu^3$, so integrating over frequency gives the bolometric factor $g^4$. See [Gates, Hadar and Lupsasca on circular Kerr emitters](https://arxiv.org/abs/2010.07330) and [the radiance model](radiance-research.md) for the assumptions behind the displayed colors.

## Reproducible validation

From the project root, compile the standalone tests with any C++17 compiler and syntax-check the portable shader with glslang.

```sh
g++ -std=c++17 -O3 tests/geodesic.cpp -o geodesic-test
./geodesic-test
glslangValidator -S frag shaders/geodesic.frag
```

[The tests](../tests/geodesic.cpp) use two independent reference paths. One integrates a Schwarzschild scattering quadrature with the turning-point singularity removed by substitution. The other initializes a null four-vector in advanced Kerr coordinates, lowers its indices through the metric and integrates the canonical Hamiltonian with ordinary RK4 in $r,\theta,p_r,p_\theta$. Neither reference uses the production inverse-radius acceleration or angular-vector update.

A representative GCC 15 run on x86-64 gave the following results. Different libm and fused-operation choices can shift the last digits.

| Check | Observed result |
| --- | --- |
| Six signed spins and both equatorial capture boundaries | All 12 bracketed at relative impact perturbations of $10^{-6}$ |
| Schwarzschild scattering, $5.1962 \leq \lvert L/E\rvert \leq 100$ | Maximum unit-sky chord error $6.52\times10^{-9}$ in fine double precision |
| Inclined spherical photon at $r=2.4$, $a=0.9$ | Stayed at the analytic radius for 360 steps, then reported step exhaustion |
| Analytic Schwarzschild rain shadow at $r=2$ | Half angle $2\arctan(2/\sqrt{27})=42.103449^\circ$ |
| Independent Hamiltonian, 11 first disc intersections | Maximum absolute errors $3.54\times10^{-9}$ in radius, $5.43\times10^{-10}$ radians in azimuth and $3.29\times10^{-9}$ in time |
| Null and angular invariant drift under two step halvings | Error ratios 16.39 and 16.20, consistent with fourth order |
| Single precision at step 0.085 against double at 0.012 | All 7,680 endpoint classes agreed. Of 6,493 visible rays, 12 had position error above 0.001 |

Position error for the last row is the sky unit-vector chord or the Euclidean norm of relative disc radius error and wrapped azimuth error in radians. The fine double-precision checks do not imply comparable precision at interactive settings.

A separate offscreen check on Fedora exercised the fragment path in an NVIDIA OpenGL 4.1 context and under Mesa llvmpipe. The six 3840×2160 cases included a polar observer, a nearly extremal spin, the Schwarzschild horizon, and a deep Kerr plunge. All pixels were finite. Sampling every twelfth pixel in each axis yielded 57,600 class comparisons per scene against the CPU implementation with no disagreements. This checks the Linux implementations only.

### Full-resolution checks

Run `./bin/umbra --validate-4k` on a machine with a hardware OpenGL 4.1 context. The CUDA build runs both backends on a compatible NVIDIA card. `--portable` restricts the test to OpenGL. This check uses the moving Adaptive camera's primary rays before edge refinement. Each of 18 scenes produces a $3840\times2160$ transfer map. The map is read back to host memory and released after that scene. Readback is exclusive to validation and capture operations.

1. Cases 0 and 1 place an inward-facing Schwarzschild ZAMO at 40 and 6 gravitational radii with vertical fields of 37.5° and 109°. All pixels are compared to the analytic sky-versus-capture boundary. The projected radius in pixels is $H\tan\vartheta/[2\tan(\mathrm{FOV}/2)]$ for image height $H$.
2. Cases 2 to 5 cover an almost edge-on disc, a nearly polar observer, a retrograde disc and the bare shadow of a rotating hole.
3. Cases 6 to 11 are horizon crossings and local limits for spin $0$, $+0.998$ and $-0.998$. For rapidly rotating holes the interactive plunge's angular step decreases smoothly as the camera moves from $r=3$ to $r=2$. The maximum reduction is from 0.112 to 0.066, reached at $|a|\geq0.99$. The reduction starts at $|a|=0.90$. Settled and Precision views already use 0.05.
4. Cases 12 to 14 test a [finite photosphere](height.md) at the opening view, at 89.9° for spin +0.998 and at an Eddington ratio of 0.3 for spin −0.84. The maximum angular step for a finite surface in motion is 0.098.
5. Cases 15 to 17 check the primary midplane events used for the new gas presets, at spins +0.27, +0.998 and −0.84. The [atmosphere tests](atmosphere.md#numerical-checks) check the subsequent transport separately.

All 149,299,200 primary rays per backend are tested for nonfinite output and exhausted integration budgets. A 16-pixel lattice with a different offset in each scene selects 32,400 rays for comparison to the same equations in double precision at step 0.009 and a 5,000-step cap. The independent Hamiltonian and analytic tests above check the equations separately.

For an illuminated ray the reported residual is the maximum of fractional frequency error and source errors. The sky error is a unit-vector chord. Disc errors are relative radius, wrapped azimuth in radians, absolute image-order error and absolute travel-time error divided by $1+|t|$. The p99 column below gives the largest scene-level 99th percentile across all 18 views. It includes illuminated rays with matching endpoint types. Captured rays have no illuminant to compare.

| RTX 4060 Ti, driver 620.85.02 | Shadow disagreements / 16,588,800 | Nonfinite | Exhausted | Wrong endpoint / 583,200 | Largest p99 | Residual above 0.01 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CUDA | 0 | 0 | 0 | 0 | 0.000143 | 6 |
| OpenGL | 0 | 0 | 0 | 0 | 0.000146 | 9 |

A matching class only establishes capture, disc or sky. Finite steps, float roundoff and the instability of nearly spherical rays limit how closely two implementations can agree on individual source positions. The test prints the per-scene counts, including outliers, so unexpected differences remain visible.

## Transfer map contract

The host computes `gr::camera<float>` once per view and passes the same coefficients into CUDA or the uniforms documented at the top of [geodesic.frag](../shaders/geodesic.frag). The portable pass draws an unblended full-screen triangle into `GL_RGBA32F` with viewport origin $(0,0)$. Both paths sample pixel centers with $+y$ pointing up. Azimuthal symmetry lets the host set the tracing azimuth to zero, then apply the real camera azimuth during shading.

| Outcome | Packed RGBA |
| --- | --- |
| Captured | $(0,0,0,0)$ |
| Disc | $(r,\operatorname{wrap}(\phi)+8\,\mathrm{order},dt,g)$ |
| Sky | $(n^\infty_x,n^\infty_y,n^\infty_z,-g)$ |
| Budget exhausted | $(-1,0,0,0)$ |

For a recorded CPU path, sky direction is evaluated at infinity and the last plotted event is at $100{,}000$ gravitational radii. Its finite time is the lookback to that reference sphere. The fast path omits a separate sphere interpolation and uses the asymptotic advanced-time limit plus the same radius for its unused sky clock. The GPU map stores no sky clock. A captured path ends just outside the horizon when approached from the exterior. The divergent outgoing coordinate delay at the exact horizon is never stored as a finite arrival time.
