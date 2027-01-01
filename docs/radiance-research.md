# Light from an accretion disc

The model combines a steady relativistic flux with illustrative fluctuations. The default [atmosphere in Explore](atmosphere.md) has grey absorption, emission and an embedded equatorial layer. The alternative opaque surfaces have [adjustable thickness](height.md) and the thermal view can include [a transparent emitting volume](corona.md). Fall and Science Lab use an opaque equatorial plane. The circular disc ends at the ISCO on its inner side and has a finite outer edge. The thermodynamic normalization assumes a full disc extending to large radius. The simulation omits magnetohydrodynamic evolution, frequency-dependent opacity, returning radiation, polarization and radiation forces.

## The radial profile

Use units of gravitational radius `r_g = GM/c²` and time `GM/c³`. A signed `a = Jc/(GM²)` describes the hole. Gas moves in the positive azimuthal direction for either sign. Negative spin puts the disk on the retrograde branch. The equatorial circular geodesics and the inner edge `r_in = r_ISCO` follow [Bardeen, Press & Teukolsky (1972), equations 2.12–2.21](https://articles.adsabs.harvard.edu/pdf/1972ApJ...178..347B).

Write `x = √r`, `x₀ = √r_in` and `D = 1 − 3/x² + 2a/x³`. Energy and angular momentum below are per unit gas rest mass.

~~~text
Ω = 1/(x³ + a)
uᵗ = (1 + a/x³) / √D
E = (1 − 2/x² + a/x³) / √D
L = (x − 2a/x² + a²/x³) / √D
E − Ω L = 1/uᵗ
~~~

For a disk with vanishing torque at its inner edge, the conservation laws couple the shear to an integral of `(E − Ω L) dL`. Substituting the circular orbits in [Page & Thorne (1974), equations 11–12 and 34](https://articles.adsabs.harvard.edu/pdf/1974ApJ...191..499P) gives the following expression for the flux through **one face**.

~~~text
J(x) = ∫[x₀,x] (s⁴ − 6s² + 8as − 3a²) / [s (s³ − 3s + 2a)] ds
Q(r) = J(x) / [x⁴ (x³ − 3x + 2a)]
F(r) = 3 Ṁ c² Q(r) / (8 π r_g²)                         W m⁻²
~~~

Here Q denotes the radial flux profile. The identically named Carter constant in the geodesic solver is unrelated. The large-radius behavior is `Q ~ r⁻³`. On the Schwarzschild branch the integral reduces to a useful check.

~~~text
J(x) = x − √6 − (√3/2) ln[(x−√3)(√6+√3) / ((x+√3)(√6−√3))]
~~~

[The CPU implementation](../src/disk.hpp) evaluates the integral by composite eight-point Gauss–Legendre quadrature. It factors the radial polynomials around `s=1` to limit cancellation at high spin. A 4,096-entry table spans the accepted emitting range on an evenly spaced grid in `√r`. Entry zero is dark at the ISCO. Linear interpolation uses `(√r − √r_in) × inv_dx`. The array stores dimensionless Q values before any display normalization.

## Temperature and luminosity

The Eddington ratio is defined using fully ionized hydrogen and the ideal binding energy of the circular orbit at the inner edge. The conversion uses the [IAU 2015 nominal solar mass parameter](https://arxiv.org/abs/1605.09788) and [NIST CODATA constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). For the force balance underlying the Eddington scale see [Dubus (2002), Thin discs, thick discs and transition zones](https://arxiv.org/abs/astro-ph/0206218).

~~~text
η = 1 − E_ISCO = 1 − √(1 − 2/(3 r_in))
L_Edd = 4 π GM m_p c / σ_T
λ = η Ṁ c² / L_Edd
T_eff = (F/σ_SB)^(1/4)                                 K
~~~

At fixed dimensionless radius, spin and λ, temperature scales as `M^(−1/4)`. At `r=10`, `a=0`, `λ=0.1`, a ten-solar-mass hole has a local effective temperature of about 3.94 million K. At 4.3 million solar masses the same calculation gives about 154,000 K. Most radiation then lies outside the visible band. Treat a colorful thermal display as a visualization of relative temperature and brightness. The physical numbers belong to the model, independent of the display exposure. An Eddington ratio alone cannot establish that a particular observed object has a thin disk.

## From a ray to a pixel

[The solver](../src/geodesic.cuh) starts from the observer and integrates back in time. Photon constants describe the future-directed photon with unit frequency at the camera, `Eγ = −p_t`, `Lγ = p_φ`. Gas moves on a circular orbit. Its four-velocity has only time and azimuth components, so the measured frequency ratio at a disk hit is

~~~text
g = ν_camera / ν_gas = 1 / [uᵗ (Eγ − Ω Lγ)]
~~~

This combines the observer’s motion, frame dragging, orbital Doppler shift and gravitational time dilation. For a distant stationary source, `g = 1/Eγ`. For a static Schwarzschild observer on the axis at radius R, disk light has `g = √[(1−3/r)/(1−2/R)]`. Face-on viewing removes the left/right Doppler contrast while retaining transverse and gravitational shifts.

Conservation of `Iν / ν³` in vacuum gives `Iν,obs(ν) = g³ Iν,em(ν/g)`. Integrating over frequency contributes one more factor of g. The bolometric surface brightness thus transforms by `g⁴`. A blackbody spectrum transforms to temperature `g T_eff`. When computing spectral intensity directly from a shifted Planck function, its amplitude already contains that transformation. Applying another `g⁴` would double count it. Lensing changes an extended source’s apparent area. Surface brightness requires no extra magnification multiplier. See [Bruneton (2020), section 3.4](https://arxiv.org/pdf/2010.08735).

For an opaque surface, the first intersection with emitting material blocks more distant light. In the atmosphere the transmission at each point determines the intensity reaching the camera. Rays can cross the equatorial plane in the inner gap or outside the outer edge, turn, and strike the opposite side of the disk. The solver tracks those earlier exterior plane crossings. Image order counts crossings. A single orbit can have several crossings. Progressively narrower higher-order images form near the critical curve. The broad lensed image of the far side and the much narrower photon subrings have distinct origins. Their visibility depends strongly on the source and the sampling resolution. See [Gralla, Holz & Wald (2019)](https://arxiv.org/abs/1906.00873).

## What moves

Each ray samples the gas at its own emission time, in the azimuthal coordinate of the source. The [flow atlas](../shaders/flow.frag) represents two strengths of fluctuating dissipation. Two passes reduce each annulus to its mean, then [divide by that mean](../shaders/normalize.frag) before the image pyramid is generated. Strength zero is smooth. At strengths 1 and 2 the shader selects the respective channels. Intermediate values interpolate in linear flux. A final outer window, `smoothstep(0, 0.23, 1 − r/r_out)`, tapers the emission. The Page–Thorne temperature measurement omits both the fluctuations and the window.

The [shared material shader](../shaders/material.glsl) advects material at Ω(r). Two overlapping patterns renew smoothly on time scales of 52 and 13 GM/c³ to limit accumulated shear. The short-lived structure alternates 11 and 13 repeats in azimuth. Angular compression includes its positive Jacobian so the substitution preserves the annular mean. These lengths, times and contrasts are model choices. Neighbouring rays estimate the footprint in log radius, azimuth and emission time. Across an image discontinuity the shader falls back to the local mean. In motion a finite exposure broadens the footprint along the flow, with a default duration of 40% of a 60 Hz frame at the chosen simulation rate. There is no history buffer of past photographs.

In the thermal display the color lookup temperature is `palette × (g T / T_ref)^1.42`, where T includes the window and the local fluctuations, and the reference is the peak temperature at Eddington ratio 0.07 for the same mass and spin. This false color is independent of the bolometric intensity factor. Extreme display values use finite guard limits. The [visible band](photometry.md) uses spectral integration instead. Both displays apply the camera response after combining samples in linear light.

## Visual references and interpretation

- [NASA Goddard’s 2019 disk visualization](https://science.nasa.gov/svs/black-hole-accretion-disk-visualization/) demonstrates the change from edge-on asymmetry to face-on symmetry and the shearing of luminous knots. A time-dependent emissivity pattern can follow the local angular velocity Ω. Sampling at the emission time `t_camera − Δt_ray` lets delayed images show different phases of the pattern.
- [NASA Goddard’s 2024 plunge](https://science.nasa.gov/svs/beyond-the-brink-tracking-a-simulated-plunge-into-a-black-hole/) uses a disk and a stellar background as orientation cues during infall. Here the far source uses [a separate NASA stellar atlas](../assets/sky/README.md). Its colors, orientation and exposure are illustrative. Only rays that reach the external sky may sample the atlas.
- [James, von Tunzelmann, Franklin & Thorne (2015), sections 2 and 4 and Appendix A](https://arxiv.org/pdf/1502.03808) describe DNGR’s propagation of elliptical ray bundles and the cinematic choices for a fictional cool disk. Their analysis motivates filtering strongly stretched images. A sampled transfer map with texture filtering remains an approximation to full ray-bundle integration. Subpixel caustics and high-order images can flicker, particularly in motion.

## Reproducible validation

Run the stand-alone checks from the project root.

~~~sh
c++ -std=c++17 -O3 tests/disk.cpp -o /tmp/umbra-test-disk
/tmp/umbra-test-disk
~~~

[The tests](../tests/disk.cpp) compare the direct integral to the independent logarithmic closed form in Page & Thorne’s equation 15n. For each of seven spins between −0.998 and +0.998, they evaluate all 4,095 interval midpoints out to `r=100`. The peak-normalized error uses the maximum absolute difference divided by the peak profile value. This avoids division by a vanishing flux at the inner edge.

The second check integrates both faces of the full disk from the ISCO to infinity. Weighting by the circular orbit energy accounts for the energy defined with respect to stationarity at infinity. With photon capture omitted, the predicted luminosity in units of Ṁc² satisfies

~~~text
(3/2) ∫[r_in,∞] E(r) r Q(r) dr = 1 − E_ISCO
~~~

A separate Simpson quadrature in `u = 1/√r` includes the endpoint at infinity. Additional tests check temperature scaling, face-on symmetry, Schwarzschild beaming and a second frequency-shift calculation using a zero-angular-momentum observer boosted into the moving gas frame.

| Check | Largest observed error in the CPU test |
| --- | ---: |
| Radial profile against closed form, as a fraction of peak | 2.8 × 10⁻¹⁵ |
| Full-disk binding energy, relative | 8.6 × 10⁻¹⁴ |
| Linear interpolation of the float table, as a fraction of peak | 8.9 × 10⁻⁴ |

These measurements characterize the disk model in isolation. They exclude ray integration, GPU rounding, finite camera resolution, image filtering and deliberate display transforms.
