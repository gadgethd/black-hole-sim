# Light echoes from an orbiting spot

In **Science Lab → Echoes**, one bright patch can appear in several places at once. Each light path reveals a different moment on the orbit. Drag the graph to see the images brighten and fade over one cycle at fixed camera geometry. The white curve sums all images. All curves share a logarithmic scale, with 1 at the peak of the **total** flux.

## Three views at one instant

Take a black hole of 4.3 million solar masses with signed spin $a=0.56$. Put the spot at radius $R=8$, the disc edge at 26.5 and the camera at radius 40, inclination 86.6° and azimuth zero. Radii use $GM/c^2$ and times use $GM/c^3$, about 21.180 seconds here. At observation time zero the spot phase is 325.62253°. One orbit takes 51.428 minutes in coordinate time.

These three numerically selected rays hit the **center** at their respective emission times. The Lab reports flux-weighted mean travel times and frequency ratios over the **whole visible patch** in each image group.

| Image order | Emission azimuth (rad) | Lookback ($GM/c^3$) | Lookback (s) | Frequency ratio $g$ |
| --- | ---: | ---: | ---: | ---: |
| 0 | 3.04204999 | 61.241106 | 1297.063 | 1.031607 |
| 1 | 2.99661857 | 62.294543 | 1319.374 | 0.719267 |
| 2 | 1.56993508 | 95.375648 | 2020.019 | 0.865763 |

Image order counts equator crossings outside the horizon before a backward ray first hits the opaque disc. The order 1 ray crosses beyond the disc edge. The order 2 ray crosses twice inside the central gap. The graph combines orders 2 and higher.

The order 2 image shows the spot about **723 seconds earlier** than the direct image. These rays arrive together from different emission events. Measuring the arrival delay of a single flash would require fixing the emission event and comparing arrival times. [Wong et al. (2024)](https://arxiv.org/abs/2410.10950) discuss how to search for delayed images of variable emission.

## Reconstructing the emission

The spot is a steady brightness pattern on a thin disc. Its center lies between the innermost stable circular orbit and the outer edge. Both pattern and gas move toward increasing azimuth. The circular frequency follows [Bardeen, Press and Teukolsky (1972), equation 2.16](https://articles.adsabs.harvard.edu/pdf/1972ApJ...178..347B). At fixed radius, switching to ingoing Kerr–Schild time and azimuth adds constant offsets, preserving the frequency.

$$
\Omega(r)=\frac{1}{r^{3/2}+a}, \qquad
\psi=\big[-0.6+\Omega(R)t_{\rm obs}-\phi_{\rm cam}\big]\bmod 2\pi .
$$

The graph runs from 0° to 360° in the spot's phase $\psi$ relative to the camera at observation. For each ray, $\phi$ is the hit azimuth relative to the camera and $\Delta t$ is the Kerr–Schild coordinate lookback. At emission time $t_{\rm obs}-\Delta t$, the shortest signed angle from the spot center to the hit is

$$
\delta=\operatorname{wrap}_{[-\pi,\pi)}\big(\phi+\Omega(R)\Delta t-\psi\big).
$$

For the direct ray, $3.04204999 + 0.043126839 \times 61.241106 \simeq 5.68318531$ radians, the observed phase. With unrounded inputs all three rays recover that phase within $10^{-12}$ rad. This checks the center condition only.

The emitted excess has unit peak and Gaussian widths $\sigma=0.065$ radians and $\sigma R$ in radius. It vanishes beyond five widths in either coordinate or outside the disc.

$$
I_{\rm excess}=\exp\left[-\tfrac12\left(
\left(\frac{r-R}{\sigma R}\right)^2+\left(\frac{\delta}{\sigma}\right)^2
\right)\right].
$$

This follows the retarded-time approach of [Schnittman and Bertschinger (2004), section 4](https://arxiv.org/pdf/astro-ph/0309458). The pattern keeps its shape by assumption. The model omits plasma dynamics, shear evolution and magnetic fields.

## What the detector measures

The frequency ratio $g=\nu_{\rm camera}/\nu_{\rm gas}$ uses the gas velocity at **each hit radius** $r$. Conservation of $I_\nu/\nu^3$ in vacuum gives a factor $g^3$ at corresponding frequencies and one more factor of $g$ when integrating over frequency. See [Gralla, Holz and Wald (2019), equations 10–11](https://arxiv.org/pdf/1906.00873).

For pinhole coordinates $X,Y$ on a plane one focal length away, the solid angle is $dX\,dY/(1+X^2+Y^2)^{3/2}$. Projecting onto the detector supplies another factor of $(1+X^2+Y^2)^{-1/2}$. The bolometric excess flux per unit peak emitted intensity is

$$
F(\psi)=\int_{\rm viewport} I_{\rm excess}\,g^4
\frac{dX\,dY}{(1+X^2+Y^2)^2}.
$$

The integral covers the entire rectangular viewport, including the area behind the instruments. Each image's share is its fraction of the current total. Thermal and Visible render the spot with the surrounding scene. Dimming the background changes the picture alone.

The GPU distributes each ray between the two bins bracketing $\phi+\Omega(R)\Delta t$, with 4,096 angular bins per image group. Linear weights preserve the total flux and the local mean phase. The detector accumulates the radial Gaussian times $g^4$ and projected solid angle, plus the same weights multiplied by $\Delta t$ and by $g$. The CPU applies the angular Gaussian around the circle at 512 phases, then divides the weighted sums by the corresponding flux to obtain means wherever there is signal.

The brightness of the spot in the photograph is set to six times the peak of the smooth disc profile. The **Dim background** switch lowers the rest of the disc to 1.5% of its ordinary emissivity and attenuates the sky. The curve and exported irradiance retain unit normalization for the isolated excess. A change of layer can replace the photograph with a diagnostic such as image order.

## Measurement and resolution

During motion in Adaptive mode and at all times in Native mode, the photometer uses the primary grid. After the camera settles in Adaptive mode, or in Precision mode, it subdivides disc edges and regions of rapid variation. The highest sampling density goes to subrings. Each refined group replaces its original pixel and divides its projected area among the subrays. The atlas stores at most 4,194,304 subrays. Excessively dense boundaries can force a lower subdivision level or a return to the primary grid. Changing the emitter phase reuses the detector response. Changing the geometry rebuilds it.

A 3840 × 2160 test of the scene above with the interface visible gave the following results on an RTX 4060 Ti. The table reports the sum of absolute flux differences over one cycle divided by the sum of the Precision fluxes for that image group.

| Mode | Primary grid | Subdivisions at ordinary edges | Subdivisions near subrings | Direct | Order 1 | Order 2+ |
| --- | --- | --- | --- | ---: | ---: | ---: |
| Native | 3840 × 2160 | None | None | 0.00012% | 0.01561% | 7.84% |
| Adaptive, settled | 3840 × 2160 | 4 × 4 | 16 × 16 | 0.00016% | 0.00127% | 0.345% |
| Precision reference | 7680 × 4320 | 2 × 2 | 10 × 10 | — | — | — |

These are convergence comparisons. Individual phases can differ more, especially when a highly demagnified arc crosses a pixel boundary. Some images remain below the sampling limit. Separate checks in `--validate` compare the GPU histogram with a direct sum at all 512 phases, and the orbit-averaged flux with the analytic integral of the truncated Gaussian on a shifted detector.

## Reproduce the experiment

Run these commands from the project root. **Find peak** pauses at the largest total signal. Select a row in the table to pause at that image group's maximum. **F9** saves the current response as CSV. Each phase has three rows. The first column is the relative phase in radians, and the second gives degrees. The mean time and frequency fields are empty wherever an image has no sampled light.

```sh
./bin/umbra --lab echo --paused --quality precision
./bin/umbra --emitter 8 --echo-csv curve.csv --size 3840x2160 --quality precision
```

The photon inspector also accepts continuous coordinates in half-heights from the optical axis, positive right and up. These three commands reproduce the center rays in the table without rounding a subpixel direction to a mouse position.

```sh
./bin/umbra --ray -0.3692049156864147 0.2995370459072507 --ray-csv order-0.csv
./bin/umbra --ray 0.2800719505460178 -0.43706561606825267 --ray-csv order-1.csv
./bin/umbra --ray -0.11219359955610647 0.32767772387331107 --ray-csv order-2.csv
```

Omit the CSV option to open the inspector at the specified ray. See the [center-ray and convolution tests](../tests/echo.cpp), the [GPU photometry checks](../src/checks.cpp) and the [ray integration method](geodesics-research.md).
