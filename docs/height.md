# Finite disc height

This page describes **Explore → Surface**. For the default **Gas** model see the [atmosphere and radiative transfer](atmosphere.md).

Varying the height changes the first place each photon can reach emitting material. Near an edge-on view, the nearer face of an opaque disc can hide part of a hotter inner annulus or a higher-order image. The shadow in vacuum is unchanged.

## Photosphere

Both faces use the radial factor in [Taylor & Reynolds, equation 4](https://arxiv.org/pdf/1712.05418#page=3). Their model distinguishes pressure scale height from the location of the emitting or scattering surface. Here the amplitude $C$ is an adjustable geometric parameter in units of $GM/c^2$. The model uses Kerr radius $r$ as an approximation to the cylindrical radius and adds a smooth taper at the finite disc edge.

~~~text
x = clamp((r / r_out − 0.56) / 0.44, 0, 1)
H(r) = C (1 − sqrt(r_in / r)) (1 − 3 x² + 2 x³)
cos θ = ±H(r) / r                  for r_in ≤ r ≤ r_out
~~~

The inner radius is the ISCO. The coefficient sets a scale for **half** the thickness. For instance, before tapering, the maximum $H/r$ is $4C/(27r_\mathrm{in})$ at $r=9r_\mathrm{in}/4$. The taper can only lower the maximum. Setting $C=0$ restores the original equatorial surface exactly.

In Explore the **Disc height** control multiplies the radiation pressure scale. With slider value $s$, Eddington ratio $\lambda$ and ISCO efficiency $\eta=1-E_\mathrm{ISCO}$, we use $C=\min(0.75r_\mathrm{in},1.5s\lambda/\eta)$. The upper bound keeps $H/r\leq1/9$ and the slider indicates when the cap is active. The opening preset uses $s=1.07$. Press **M** to view its opaque surface. Set `--height 0` to remove this geometric thickness. Fall and Science Lab always use the thin limit.

## Intersections and frequency

The [shared CPU/CUDA solver](../src/geodesic.cuh) and [OpenGL solver](../shaders/geodesic.frag) locate events inside each accepted geodesic step using the same cubic Hermite interpolants for $1/r$ and $\cos\theta$. The convex hulls of the cubics bound the radial and vertical ranges before evaluating any detailed intersection. Candidate steps split at equator crossings and subdivide broad sweeps over the outer taper. A safeguarded Newton iteration solves for contact. When the signed clearance has a bracketed minimum, the solver also tests for grazing contact between endpoints. Equator crossings before contact still count toward image order. A camera inside the material sees the first exit surface. This convention allows navigation through the model without simulating internal radiation transport.

The prescribed angular velocity is $\Omega=1/(r^{3/2}+a)$ on either face. The observer normalizes the photon to unit frequency. With conserved photon energy $E$ and angular momentum $L_z$, the frequency ratio is

~~~text
g = sqrt(−g_tt − 2 Ω g_tφ − Ω² g_φφ) / (E − Ω L_z)
~~~

The metric coefficients are evaluated at the latitude of the actual hit. The velocity field assumes vertical support for the gas. The heating law still uses the thin-disc flux at the hit radius. The model omits vertical radiative transfer, scattering, irradiation, returning radiation and dynamical thickness fluctuations. An extremely narrow grazing image can change classification under finite integration steps or roundoff.

## Checks

[The standalone test](../tests/thickness.cpp) includes an analytic radial tangent in Schwarzschild, an exactly equatorial sightline, first exits from embedded cameras and second- through fourth-order images. A separate RK4 integrator in advanced Kerr coordinates locates the first face by bisection and contracts the full metric for a reference frequency. Other cases compare step halvings and adaptive single precision against finer double precision across both signs of spin, through the horizon and down to the plunge cutoff.
