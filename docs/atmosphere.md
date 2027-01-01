# An atmosphere around the disc

Look just below the shadow in [the opening view](../screenshots/explore.jpg). Some light from the underside of the disc bends around the hole and crosses the near side on its way to the camera. A denser patch of foreground gas absorbs more of that light. Moving the camera a few degrees changes which parts are visible.

## Try the experiment

Pause with **Space**. Press **P** and keep the camera, time, mass and spin fixed.

1. Set **Corona** to zero, choose **Gas** and leave **Disc height** above zero. Turn **Gas optical depth** all the way down. This gives the vacuum view.
2. Increase optical depth gradually. Overlapping images can remain visible through a low column of gas. The amount of light transmitted depends on the length of the path through the gas.
3. Set **Turbulence** to zero to see the smooth, axisymmetric model. Restore it and run time forward to watch overdense material shear around the hole.
4. Press **M** to compare the [opaque photosphere](height.md). Press it again to restore the gas settings. The two prescriptions have different vertical profiles. Setting **Disc height** to zero selects the razor-thin opaque reference.

**B** toggles the disc and its atmosphere together. The separate optically thin corona can stay on. Fall and Science Lab use the thin opaque reference for their instruments. The measurement and visible-light layers in Explore use a surface, since a transparent column can have many source temperatures, velocities and emission times.

## What the model describes

The disc is flattened by orbital motion. A pressure scale height, a dense equatorial layer and a more diffuse atmosphere give the model vertical structure. Ionized gas is treated as a continuous emitting and absorbing medium. The shadow is an absence of background light on captured rays. Any light there comes from radiation in front of the capture point or the camera's optical response. A higher-order image is a result of geodesic bending.

The inspiration for variable brightness is [NASA's visualization of sheared knots in a disc](https://www.nasa.gov/universe/nasa-visualization-shows-a-black-holes-warped-world/). See also [Lee and Gammie on anisotropic fluctuations](https://arxiv.org/abs/2011.07151) and [Hawley and Balbus on hot accretion flows](https://arxiv.org/abs/astro-ph/0203309). These describe different physical regimes. Umbra prescribes a fluctuating density and heat source. It does not solve for the magnetic field, fluid dynamics, electron thermodynamics, ionization state, radiation feedback or the development of a jet. The model parameters are illustrative. No observational fit is implied.

## Vertical structure

Use units of $GM/c^2$ and $GM/c^3$. Set $z=\cos\theta$, $u=1/r$, $r_i=r_\mathrm{ISCO}$ and $r_o$ to the outer radius. Approximate vertical position by $rz$. With disc height multiplier $s$, Eddington ratio $\lambda$ and binding efficiency $\eta$, the atmosphere uses

~~~text
C = min(0.75 r_i, 1.5 λ s / η)
h = H/r = 0.012 s + 0.68 C u (1 − sqrt(r_i u))
W = smoothstep(0, 0.48, 1 − r/r_o) × smoothstep(0, 0.18, 1 − r_i/r)
κ = τ₀ W ρ exp(−z² / (2 h²)) / (sqrt(2π) r h)
~~~

The pressure contribution has the shape of the [finite-height prescription](height.md). The cap and the small flared component keep $h < 0.10$ throughout the slider range. The opacity vanishes outside the annulus and is truncated beyond five scale heights. The optical depth control $\tau_0$ sets a reference vertical column through the smooth Gaussian away from tapers. The density multiplier $\rho$ varies in three spatial dimensions. The actual ray optical depth depends on position and direction.

A thin core adds optical depth $0.1517\,\tau_0 W\rho/\max(10^{-4},\mu)$ at each in-range equatorial crossing. Here $\mu=g\sqrt{Q}/r$ is the absolute cosine of the local ray angle with the disc normal and $Q$ is the Carter constant for a unit observed photon frequency. The core fraction, flaring floor, tapers and grazing-angle guard are model choices. The core can transmit light, including radiation from later crossings.

## Radiation transport

The [GPU implementation](../shaders/strata.glsl) follows each past-directed path from the observer. For circular motion with $\Omega=1/(r^{3/2}+a)$, compute the shift from the normalized four-velocity at the actual latitude,

~~~text
g = sqrt(−g_tt − 2 Ω g_tφ − Ω² g_φφ) / (E − Ω L_z)
Σ = r² + a² z²
dℓ = Σ |dλ_Mino| / g
dτ = κ dℓ
~~~

The off-equatorial velocity is prescribed. Such orbits would require pressure support. The comoving path length follows from the local photon frequency and the relation between affine and Mino parameters. The grey, frequency-integrated transfer rule is the constant-source solution on one segment. See [Younsi, Wu and Fuerst, section 2](https://arxiv.org/abs/1207.4234) for covariant radiative transfer.

~~~text
T = 1, I = 0
For each segment or sheet crossing, in order from near to far
    A = 1 − exp(−Δτ)
    I ← I + T A g⁴ S
    T ← T (1 − A)
At the far endpoint
    I ← I + T I_sky       for an escaping ray
    I ← I                 for a captured ray
~~~

The comoving source function $S$ scales with [Page–Thorne flux](radiance-research.md) divided by its peak, the local fluctuating heating, the accretion-rate gain and a smooth outer taper. For $x=1-r/r_o$, the taper is `smoothstep(0, .23, x) × smoothstep(.12, .76, x)`. The fourth power of $g$ includes the bolometric frequency shift. A separate [corona](corona.md) contributes along the path with the foreground transmission. Live integration stops when transmission falls below 0.0004. The diagnostic test disables this shortcut. Scattering within the plasma and returning radiation that changes the gas state are omitted.

The [thermal palette](../shaders/thermal.glsl) uses the same false colors for the disc in both models. Its RGB values have unit linear luminance before multiplication by radiance. Optical scatter, exposure and the camera response are applied after combining sources. Use the [visible band](photometry.md) for a surface spectrum in human-visible wavelengths.

## Motion and sampling

The GPU builds a periodic [three-dimensional field](../shaders/clouds.frag) with five scales of variation. Two partially correlated combinations drive density and heating. Their fluctuations are bounded, with a higher heating ceiling at larger radius. At a given point they evolve with the local orbital frequency and the retarded Kerr–Schild time of emission. Two fields crossfade over 26 M to keep the shear finite. Each starts with 29 M of differential winding. The [dense core](../shaders/material.glsl) has its own annulus-normalized emissivity. Direct and repeated encounters evaluate the same source law, with a local approximation to the footprint for rays lacking adjacent source samples. The atmospheric fluctuations have no exact annulus-by-annulus energy constraint.

In motion the renderer integrates the atmosphere on a separate grid. At full 4K primary resolution it uses 1280 × 720 paths plus local reintegration at the detector. It staggers material samples across neighboring rays. A [directional reconstruction](../shaders/reconstruct.frag) uses the incidence angle and derivatives of radius, azimuth and travel time to average unresolved structure along the sheared flow. The first core's brightness comes from the primary geodesics. Other sources and the attenuation of that boundary come from the transport pass. A change in boundary type or a long, strongly bent path triggers direct integration at the sensor. Narrow features and stars seen *through* the disc can lose contrast in motion.

Pausing an Adaptive view builds a fresh atmosphere exposure in bands. The display keeps the last complete image until the bands are ready. Precision and still captures resolve the medium at the output resolution, with four subrays at selected boundaries. Changing the pose, material or emission time invalidates the held exposure.

## Numerical checks

The [CPU reference](../src/strata.hpp) integrates the smooth problem in double precision. The [standalone tests](../tests/strata.cpp) check analytic radial optical depth in Schwarzschild spacetime, the narrow Gaussian limit, ten independent Hamiltonian Kerr trajectories, reflection symmetry and step halving. A Fedora x86-64 run gave a maximum absolute optical-depth error of $6.83\times10^{-14}$, maximum Hamiltonian discrepancy of $2.04\times10^{-8}$ and maximum step-halving change of $1.37\times10^{-9}$ over 72 rays.

The GPU check samples 378 rays over six scenes, including 13 rays with repeated crossings. It compares four terms separately, using $|x-x_\mathrm{ref}|/\max(1,x_\mathrm{ref})$. The terms are volume radiance, first-core weight, later-core radiance and final transmission. Turbulence and the additional corona are disabled for this comparison.

| Nominal angular step | Maximum error | RMS error |
| --- | ---: | ---: |
| 0.135 | 0.000538 | 0.0000575 |
| 0.058 | 0.00000267 | 0.000000337 |
| 0.020 | 0.0000252 | 0.000000923 |

These are measurements on the RTX 4060 Ti in single precision. More integration steps also introduce more floating-point operations. The table gives measured errors, with no assumption of monotonic convergence. An additional check compares the composed HDR detector on 108 smooth direct rays with the CPU result. Its maximum normalized error was 0.000256. The test also checks a clock wrap, evolving gas, partial-frame isolation, invalidation on camera and depth changes, and agreement of a held image with an immediate photograph. The numerical checks validate the specified model. They cannot establish how a particular astrophysical black hole would look.

~~~sh
ctest --test-dir build --output-on-failure -R strata
./bin/umbra --validate --test-controls
./bin/umbra --clean --gas 0.4 --height 1 --time 18 --capture thin.png
./bin/umbra --clean --gas 2.4 --height 1 --time 18 --capture thick.png
./bin/umbra --clean --surface --height 1 --time 18 --capture surface.png
~~~
