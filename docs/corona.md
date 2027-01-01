# Light from optically thin plasma

The corona is a separate extended source. This page describes its isolated moments and the treatment with an opaque disc. When **Gas** is active, [transfer through the atmosphere](atmosphere.md) also attenuates coronal light on its way to the observer.

The [CPU reference](../src/corona.hpp) measures two quantities on a single viewing ray. The first is integrated bolometric intensity in model units. The second is the same intensity weighted by the local frequency ratio $g$. Dividing the second by the first gives the intensity-weighted mean $g$ wherever the ray carries nonzero intensity. The calculation ends at the first opaque disc surface, the horizon or the sky. It omits the radiance of the terminating surface.

## Physical assumptions

The camera is an exterior zero-angular-momentum observer (ZAMO). Normalize the photon to unit observed frequency. With $u=1/r$ and $z=\cos\theta$, the prescribed gas speed relative to the local ZAMO is $v=0.84\sqrt{u}\sin\theta$ in the direction of increasing azimuth. Write $\alpha$ for the lapse, $\omega$ for the angular velocity of frame dragging, and $E,L_z$ for the photon constants.

~~~text
Ω = ω + α v / sqrt(g_φφ)
g = α sqrt(1 − v²) / (E − Ω L_z)
j = 36 u³ exp(−0.5 (z / 0.177)²)
    × smoothstep(r₊, r₊ + 0.8, r)
    × smoothstep(0, 0.52, 1 − r / range)
~~~

The apparent division by zero on the spin axis cancels because both $v$ and $\sqrt{g_{\phi\phi}}$ contain $\sin\theta$. The radial cutoff of the plasma applies even when the opaque disc is disabled.

In the absence of absorption the invariant specific intensity is $I_\nu/\nu^3$. Frequency integration adds one power of $g$, giving $g^4$ for bolometric intensity per unit comoving length. The comoving length increment is the magnitude of the affine increment divided by $g$ under the chosen photon normalization. See [Younsi, Wu & Fuerst, equations 9–13](https://arxiv.org/pdf/1207.4234#page=3). Since the magnitude of the affine increment is $\Sigma\,d\lambda_\mathrm{Mino}$, the two integrals have the following weights.

~~~text
dI   = j g³ Σ dλ_Mino
dI_g = g dI
~~~

The speed, Gaussian vertical profile and radial tapers are illustrative model choices. The calculation omits absorption, scattering, turbulent time evolution, ionization and any spectral model. It does not predict a calibrated brightness or observed color.

## Live integration

With the disc off or set to **Surface**, the [GPU integrand](../shaders/corona.glsl) runs inside the [geodesic solver](../shaders/geodesic.frag) on both rendering paths. It clips the segment to the radiating range and first surface contact. Two-point Gauss quadrature resolves the radial tapers. Smooth interior segments use a midpoint sample. The [thermal view](../shaders/plasma.frag) adds the intensity in linear light, using the mean frequency ratio to tint the emission. Since no spectrum is assumed, the visible and measurement layers omit this component.

The gas extends to the selected outer radius even with the opaque surface off. The command-line gain in `--corona` multiplies $I$ by the gain times $\lambda/0.07$, where $\lambda$ is the Eddington ratio. On the slider, 1× corresponds to a gain of 0.01. The prescribed emissivity is stationary and axisymmetric, so its moments can be cached as the disc evolves. While the camera moves the integral runs at half linear resolution, or one third for a faint component over a disc at 1080p and above. At rest Adaptive and Precision resolve the volume at sensor resolution. This approximation can smooth narrow features during movement.

With an absorbing atmosphere the renderer evaluates the same emissivity inside each clipped geodesic segment. It samples the broader corona at the transmission-weighted mean position, using the mean transmission within each constant-opacity panel. This component is recomputed with the evolving gas.

## Independent numerical check

The reference shares the camera tetrad and conserved quantities with the renderer. It evolves the scalar radial and polar equations with fourth-order Runge–Kutta steps in Mino time, including both velocities to cross turns. It integrates the emitted moments with Simpson quadrature. For a candidate intersection it bisects the step, reintegrating the trajectory to each trial time. It clips the final integral to that event and also clips at the outer plasma boundary. A ray can enter the emitting region just before encountering the nearer photosphere.

The angular step scale is 0.001, with a second limit on changes in inverse radius. The finite-height case uses a tapered two-face model and checks for shallow grazing intersections within a step. A nearly tangent contact can remain sensitive to step size and floating-point roundoff. An exactly bound photon orbit without an opaque intersection has no finite natural endpoint. The reference reports an error on exhaustion of the finite step budget.

[The standalone test](../tests/corona.cpp) compares both moments with radial quadratures in Schwarzschild spacetime and checks a closed-form difference of two equatorial $I_g$ measurements. It tests occultation from both hemispheres. At $r=3$ and spin $0.95$, a spherical Kerr photon orbit stays at constant radius outside the ISCO. Its analytically known first contact latitude allows an independent integral in polar angle using the separated angular potential and the full metric normalization of the gas velocity. A final step-halving test samples 72 off-axis rays across a finite photosphere, an equatorial disc and a disc-free plasma.

The GPU validation command `./bin/umbra --validate` compares 150 moment values to the CPU reference. On the RTX 4060 Ti, the largest normalized error was 0.001993 and the root mean square was 0.000340. This compares numerical integration under the assumptions above. The density and emissivity profiles still need observational constraints for an astrophysical prediction.
