# Umbra

A native desktop black hole simulator for Linux, Windows and macOS. Fly around a spinning black hole, fall through the event horizon and follow individual photons back to their source.

![The far side of the disc bends into two arcs behind a turbulent band of foreground gas](screenshots/explore.jpg)

The band across the foreground is orbiting plasma. The bright arch above the shadow is light from the far side of the same disc. Change the viewing angle and watch one turn into the other.

Umbra integrates Kerr null geodesics on the GPU. Spin zero gives Schwarzschild. The disc, its multiple images and the lensed Milky Way all share the same photon paths. CUDA and OpenGL share device memory on an NVIDIA Linux build. A portable OpenGL 4.1 renderer runs the same equations without CUDA. The application works offline.

## Downloads

Choose a package under **Releases** on the GitHub project page. Extract the entire archive and leave the assets next to the executable. Every archive includes the complete sky.

| System | Package and launch |
| --- | --- |
| Fedora 45 x86-64, NVIDIA Ada | Use the CUDA archive with a recent NVIDIA driver and NVML. Run `./umbra`. |
| Fedora 45 x86-64, other graphics | Use the OpenGL archive. Run `./umbra`. |
| Windows x64 | Open `Umbra/umbra.exe`. The executable is unsigned. |
| macOS 13 or later | Choose arm64 for Apple silicon or x64 for Intel. Open `Umbra.app`. The bundle is ad hoc signed and has no Apple notarization. |

The Fedora packages depend on the system SDL 3, FreeType, libpng and OpenGL libraries. Run `./install-menu.sh` in the extracted folder to add the launcher to the current user's desktop menu. The desktop launcher follows this copy, so rerun the script after moving it. Source builds can use `./scripts/install-menu.sh`.

## First flight

Press **J** to start an 84-second flyby and **H** to hide the instruments. Watch the near side cut across the inner disc as you approach the equatorial plane. Pause with **Space**, then drag to take the camera. Press **H** again for the controls.

**Explore** by dragging to orbit, scrolling to change radius or right-dragging to look freely. Click the title at lower left for nine starting configurations. Press **P** to change mass, signed spin, inclination and the properties of the accreting gas.

![Explore with the controls for disc height, turbulence, optical depth and corona open](screenshots/parameters.jpg)

Try lowering **Gas optical depth** while watching the lower arc. Light from the far side can pass through thinner patches of foreground gas. **Disc height** changes the vertical scale. **Turbulence** changes the contrast of the density and heating fluctuations. Press **M** to compare the opaque surface with the [absorbing atmosphere](docs/atmosphere.md). Each ray encounters the material at its own emission time.

| Grazing view · preset 8 | High above the disc · preset 2 |
| --- | --- |
| ![Narrow lensed images emerging through an edge-on disc](screenshots/rings.jpg) | ![A spiral of orbiting plasma viewed near the polar axis](screenshots/polar.jpg) |
| **Optically thin corona · preset 6** | **Starlight in vacuum · preset 5** |
| ![Emission integrated through a transparent corona](screenshots/corona.jpg) | ![A Schwarzschild shadow with the lensed Milky Way behind it](screenshots/vacuum.jpg) |

## Fall and Science Lab

- **Fall** — Follow a zero-angular-momentum observer in free fall from infinity, starting the replay at 12 gravitational radii. Drag the timeline or jump to the horizon. Compare the local clock and tides with a second telescope 120 gravitational radii away. Change mass at the same point in the plunge to compare physical scales.
- **Science Lab** — Pick a pixel and inspect its path, constants of motion, source and frequency ratio. Rotate the trajectory plot or export it as CSV. Compare stable and unstable circular orbits, move a light source in a Kerr–Schild spacetime diagram and measure the light curve of an orbiting hot spot.

| First-person fall and delayed telescope | Photon inspector |
| --- | --- |
| ![Horizon passage](screenshots/fall.jpg) | ![Science Lab](screenshots/lab.jpg) |

Press **T** in Fall to fill the screen with both cameras. At this instant the probe crosses the horizon. The receiver still sees a much earlier emission, from a radius of 6.22 GM/c². The marker follows the ray that connects the emitter and receiver.

![Two clocks at horizon crossing](screenshots/comparison.jpg)

Open **Science Lab → Echoes** and choose **Find peak**. The bright arcs are different views of a single orbiting patch of gas. Drag the light curve to scrub through its orbit or select any image row to jump to its own maximum. The [worked example](docs/echoes.md) follows three paths that arrive together, with the oldest view showing the patch about twelve minutes earlier than the direct image.

![Multiple images of an orbiting emitter and live bolometric light curves](screenshots/echoes.jpg)

### Controls

| Key | Action |
| --- | --- |
| 1 / 2 / 3 | Explore, Fall, Science Lab |
| W A S D · E Q · Shift | Move, rise or descend, boost |
| J | Start or stop the flyby in Explore |
| F · R · O | Free flight or look back in Fall, reset, auto orbit |
| Z X · Ctrl + wheel | Roll, change field of view |
| Space · − / + | Play or pause, change rate |
| P · B · V | Parameters, disc visibility, observation layer |
| M | Compare gas and opaque surface in Explore |
| C | Overlay the analytic vacuum capture boundary in Explore or Science Lab |
| T · L · ← → | In Fall, compare both views, match the physical clock, step through the replay |
| F9 | Export the photon trajectory, orbital light curve or free-fall measurements |
| H · G · F3 | Interface, guides, performance monitor |
| F11 · F12 | Fullscreen, save a clean PNG |
| Shift + F12 | Save a PNG with the instruments |
| F1 · Esc | Field guide, close panel or exit fullscreen |

Images and measurements go to the Umbra folder inside Pictures. The split view stays active with the interface hidden. The first connected 3840 × 2160 screen is preferred when starting on a multi-display system. Use `--windowed` to launch in a resizable window.

## Build

Use a C++17 compiler, CMake 3.25 or newer, SDL 3.2 or newer, a desktop OpenGL 4.1 driver, FreeType and libpng. No additional sky download is required. Keep the four sky tiles, compact star map, fonts and GLSL sources alongside the installed program.

### Fedora

```sh
sudo dnf install gcc-c++ cmake ninja-build SDL3-devel freetype-devel libpng-devel libglvnd-devel
./build.sh -DUMBRA_CUDA=OFF
./bin/umbra
```

For an RTX 4060 Ti with the NVIDIA driver, CUDA Toolkit and a compatible host compiler installed, build the CUDA backend as follows. Change the architecture for other NVIDIA devices.

```sh
./build.sh -DUMBRA_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=89
./bin/umbra
```

The helper also detects `nvcc` automatically. Pass `--portable` to compare the OpenGL path in a CUDA build. For a relocatable tree, run `cmake --install build --prefix build/package`.

### Windows and macOS

See [native build and packaging instructions](scripts/README.md) for Windows x64, Apple silicon and Intel Macs. The portable backend needs a working OpenGL 4.1 core driver. macOS packages use ad hoc signing and have no Apple notarization.

## Sampling and color

**Adaptive** targets 60 fps. It can reduce the primary ray grid during motion and refines silhouettes and narrow image orders where needed. At a steady viewpoint, compatible CUDA systems can build up to four primary disc samples per pixel. At 4K output this second map measures 7680 × 4320. **Native** keeps one primary ray per display pixel. **Precision** uses finer integration and a 2 × 2 primary grid up to 4K, subject to hardware limits.

The [atmosphere](docs/atmosphere.md) has a separate integration grid. A moving full-grid 4K view uses 1280 × 720 atmospheric rays plus local reintegration at the detector. Pause with **Space** and the GPU progressively resolves the gas at the full output resolution. **F12** waits for the fine image. Press **F3** to see both grids, timings and available GPU counters. See [measured performance and tradeoffs](docs/performance.md).

Use **Settings → Thermal palette** to change the display colors of the thermal layer. It leaves the gas temperature unchanged. Press **V** to cycle through the thermal, frequency shift, temperature, image order, light travel time and visible light layers. The five additional layers use surface intersections. The last one integrates the disc spectrum from 360 to 830 nm with an approximation of the CIE 1931 standard observer. It uses relative photographic exposure. The color scale in each measurement layer shares its shader with the corresponding legend. Each mode remembers its own camera exposure.

| Light in the visible band | Image order and critical curve |
| --- | --- |
| ![Visible light from an optically thick disc](screenshots/visible.jpg) | ![The vacuum boundary and successive orders of the disc image](screenshots/critical.jpg) |

## Experiments and validation

```sh
ctest --test-dir build --output-on-failure
./bin/umbra --validate --test-controls
./bin/umbra --validate-4k
./bin/umbra --fullscreen --quality adaptive --flyby 0 --clean
./bin/umbra --clean --size 3840x2160 --capture opening.png
./bin/umbra --panel parameters --time 18 --size 3840x2160 --capture controls.png
./bin/umbra --gas 0.4 --height 1.1 --turbulence 1.5 --time 18
./bin/umbra --surface --height 1.1 --turbulence 1.5 --time 18
./bin/umbra --preset 8 --time 51 --clean --size 3840x2160 --capture rings.png
./bin/umbra --preset 6 --clean --size 3840x2160 --capture plasma.png
./bin/umbra --height 0 --corona 0 --turbulence 0 --scatter 0
./bin/umbra --capture shadow.png --clean --size 3840x2160 --spin 0 --no-disc
./bin/umbra --capture visible.png --layer visible --clean --quality precision --size 3840x2160
./bin/umbra --capture horizon.png --mode fall --progress 0.68 --size 3840x2160
./bin/umbra --compare --progress 0.68 --capture clocks.png --size 3840x2160
./bin/umbra --mode fall --proper-clock --mass 4300000
./bin/umbra --mass 10 --spin 0 --fall-csv stellar.csv
./bin/umbra --lab ray --layer order --critical --preset 3
./bin/umbra --lab echo --paused --quality precision
./bin/umbra --emitter 8 --echo-csv light.csv --size 3840x2160 --quality precision
./bin/umbra --ray -0.11219359955610647 0.32767772387331107 --ray-csv secondary.csv
./bin/umbra --benchmark 1008 --size 3840x2160 --quality adaptive --scenario flyby --profile flyby.csv
./bin/umbra --benchmark 600 --present --fullscreen --scenario fall --profile plunge.csv
```

The numerical suite checks the critical curve, weak and strong bending, a second Hamiltonian integration, Page–Thorne luminosity, independent tidal-tensor invariants and the delayed telescope. `--validate` compares the running GPU program to fine-step double-precision solutions, including interior views. It also checks the mean emissivity of each sampled annulus and the first two intensity moments of the optically thin plasma. The [atmosphere checks](docs/atmosphere.md#numerical-checks) compare GPU absorption, emission and repeated crossings against an independent CPU calculation. For a slower check, `--validate-4k` reads back eighteen 3840 × 2160 transfer maps per enabled backend. It compares two complete shadows to the analytic solution, checks every ray for finite output and compares 583,200 primary rays to fine-step double precision. See the [full-grid results](docs/geodesics-research.md#full-resolution-checks). CLI captures and benchmarks render into an offscreen framebuffer by default. `--present` includes display presentation. Use `--moving-capture` for a snapshot of the moving ray grid. The default capture lets the finer grid finish. The `--shutter` duration is in GM/c³. Use `--help` for all flags.

## Reading the image

Radii are in GM/c² and times in GM/c³. At fixed dimensionless radius and spin the shadow is independent of mass. The mass changes physical lengths, times, temperatures and tidal forces. In Explore the camera samples a local zero-angular-momentum frame. Free flight is a camera control. In Fall the camera follows a timelike geodesic and uses a stereographic lens. Playback stretches the crossing so it can be inspected. The displayed proper time always comes from the geodesic. In clock-matched mode one second of local proper time elapses per wall second. The 10-solar-mass plunge takes less than one millisecond. Use the default time-scaled replay or scrub the timeline to see it in detail.

In the default thermal view, the disc has a dense equatorial layer and a three-dimensional emitting, absorbing atmosphere. The gas rotates faster at smaller radii. Its clumps stretch into filaments and the foreground can partially obscure the lensed image behind it. **Surface** switches to two opaque faces at a pressure-dependent height. **B** toggles the disc and its atmosphere together. The separate **Corona** control sets the brightness of a more diffuse, optically thin plasma. For a vacuum view, choose **Bare Schwarzschild** or use `--no-disc`. Use `--no-disc --corona 0.32` to isolate the corona.

Fall and Science Lab keep the equatorial thin-disc limit, with no coronal light. All modes share a zero-torque ISCO, finite outer edge and orbiting emissivity fluctuations. The flux profile comes from [Page and Thorne](https://articles.adsabs.harvard.edu/pdf/1974ApJ...191..499P). Brightness includes the relativistic fourth-power frequency factor. The thermal view maps the ultraviolet or X-ray peak into a visible color range, with photographic exposure and adjustable optical scatter. Use the temperature and shift layers for quantitative work. The fluctuations are illustrative. This is a test-particle and radiative-transfer model, without a magnetohydrodynamics solver or a self-gravitating disc.

The simulation ends before the inner horizon of a rotating hole or at a finite numerical radius near the Schwarzschild singularity. It makes no prediction of quantum gravity. The second telescope follows the direct image of a beacon with both emission and reception times solved. It can receive earlier light after the local calculation stops.

- [4K performance on the RTX 4060 Ti](docs/performance.md)
- [Ray equations, charts and accuracy](docs/geodesics-research.md)
- [Infall, tidal forces and receiver timing](docs/plunge-research.md)
- [Turbulent gas, optical depth and radiative transfer](docs/atmosphere.md)
- [Finite thickness and occultation](docs/height.md)
- [Integrating light through transparent plasma](docs/corona.md)
- [Radiance, temperature and image order](docs/radiance-research.md)
- [Visible spectra and photometry tests](docs/photometry.md)
- [Orbital light curves and multiply imaged emission](docs/echoes.md)

The images above are captures from Umbra. Visual and scientific references include [NASA Goddard’s disc simulation](https://science.nasa.gov/svs/black-hole-accretion-disk-visualization/), [NASA’s plunge](https://science.nasa.gov/universe/black-holes/supermassive-black-holes/new-nasa-black-hole-visualization-takes-viewers-beyond-the-brink/) and [James, von Tunzelmann, Franklin and Thorne on DNGR](https://arxiv.org/abs/1502.03808). Umbra uses its own numerical implementation and sampled filtering.

## Data and credits

The far sky uses [NASA Scientific Visualization Studio’s Deep Star Maps 2020](https://science.nasa.gov/svs/deep-star-maps-2020/), by Ernie Wright for NASA Goddard, including ESA Hipparcos, Tycho and Gaia catalogues. [Atlas provenance and conversion](assets/sky/README.md) and the [Inter](assets/fonts/Inter-LICENSE.txt) and [Source Code Pro](assets/fonts/SourceCodePro-LICENSE.md) font notices accompany the project. The scientific and visual references imply no endorsement.
