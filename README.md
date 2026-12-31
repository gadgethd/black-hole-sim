# Umbra

A native desktop black hole simulator for Linux, Windows and macOS. Fly around a spinning black hole, fall through the event horizon and follow individual photons back to their source.

![Explore view with a near-edge-on disc](screenshots/explore.jpg)

Umbra integrates Kerr null geodesics on the GPU. Spin zero gives Schwarzschild. The disc, its multiple images and the lensed Milky Way all share the same photon paths. CUDA and OpenGL share device memory on an NVIDIA Linux build. A portable OpenGL 4.1 renderer runs the same equations without CUDA. The application works offline.

## First flight

- **Explore** — Drag to orbit. Scroll to change radius, or right-drag to look freely. Press **P** to tune mass, signed spin, inclination, the disc and its accretion rate. The title at lower left opens six starting configurations.
- **Fall** — Follow a zero-angular-momentum observer in free fall from infinity, starting the replay at 12 gravitational radii. Drag the timeline or jump to the horizon. Compare the local clock and tides with a second telescope 120 gravitational radii away. Change mass at the same point in the plunge to compare physical scales.
- **Science Lab** — Pick any pixel. Inspect its path, constants of motion, source and frequency ratio. Rotate the trajectory plot or export it as CSV. Compare stable and unstable circular orbits, then move the light source in a Kerr–Schild spacetime diagram.

| First-person fall and delayed telescope | Photon inspector |
| --- | --- |
| ![Horizon passage](screenshots/fall.jpg) | ![Science Lab](screenshots/lab.jpg) |

### Controls

| Key | Action |
| --- | --- |
| 1 / 2 / 3 | Explore, Fall, Science Lab |
| W A S D · E Q · Shift | Move, rise or descend, boost |
| F · R · O | Free flight or look back in Fall, reset, auto orbit |
| Z X · Ctrl + wheel | Roll, change field of view |
| Space · − / + | Play or pause, change rate |
| P · B · V | Parameters, disc visibility, observation layer |
| H · G · F3 | Interface, guides, performance monitor |
| F11 · F12 | Fullscreen, save a clean PNG |
| Shift + F12 | Save a PNG with the instruments |
| F1 · Esc | Field guide, close panel or exit fullscreen |

Images and trajectory exports go to the Umbra folder inside Pictures. The first connected 3840 × 2160 screen is preferred when starting on a multi-display system. Use `--windowed` to launch in a resizable window.

## Build

Use a C++17 compiler, CMake 3.25 or newer, SDL 3.2 or newer, a desktop OpenGL 4.1 driver, FreeType and libpng. No additional sky download is required. Keep the four sky tiles, fonts and GLSL sources alongside the installed program.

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

**Adaptive** targets 60 frames per second. It spends extra rays near silhouettes, high image orders and rapid changes in the source location. The GPU uses a finer integration step when the camera settles. Rotation about the spin axis, time, exposure and temperature can change without recalculating the primary light paths. On CUDA the extra samples also stay in GPU memory. **Native** uses one geodesic per display pixel. **Precision** uses fine integration and a 2 × 2 primary grid per pixel up to 4K on supported devices, with further local refinement. Use Precision for stills.

Press **V** to cycle through the thermal, frequency shift, temperature, image order, light travel time and visible light layers. The last one integrates the disc spectrum from 360 to 830 nm with an approximation of the CIE 1931 standard observer. It uses relative photographic exposure. The color scale in each measurement layer shares its shader with the corresponding legend.

## Experiments and validation

```sh
ctest --test-dir build --output-on-failure
./bin/umbra --validate --test-controls
./bin/umbra --capture shadow.png --clean --size 3840x2160 --spin 0 --no-disc
./bin/umbra --capture visible.png --layer visible --clean --quality precision --size 3840x2160
./bin/umbra --capture horizon.png --mode fall --progress 0.68 --size 3840x2160
./bin/umbra --benchmark 600 --size 3840x2160 --quality native --scenario motion --profile motion.csv
./bin/umbra --benchmark 600 --present --fullscreen --scenario fall --profile plunge.csv
```

The numerical suite checks the critical curve, weak and strong bending, a second Hamiltonian integration, Page–Thorne luminosity, independent tidal-tensor invariants and the delayed telescope. `--validate` compares the running GPU program to fine-step double-precision solutions, including interior views. CLI captures and benchmarks render into an offscreen framebuffer by default. `--present` includes display presentation. Use `--help` for all flags.

## Reading the image

Radii are in GM/c² and times in GM/c³. At fixed dimensionless radius and spin the shadow is independent of mass. The mass changes physical lengths, times, temperatures and tidal forces. In Explore the camera samples a local zero-angular-momentum frame. Free flight is a camera control. In Fall the camera follows a timelike geodesic and uses a stereographic lens. Playback stretches the crossing so it can be inspected. The displayed proper time always comes from the geodesic.

The default disc is an idealized optically thick equatorial surface with a zero-torque ISCO, a finite outer edge and orbiting emissivity fluctuations. The flux profile comes from [Page and Thorne](https://articles.adsabs.harvard.edu/pdf/1974ApJ...191..499P). Brightness includes the relativistic fourth-power frequency factor. The thermal view maps the ultraviolet or X-ray peak into a visible color range, with photographic exposure and adjustable optical scatter. Use the temperature and shift layers for quantitative work. The fluctuations are illustrative. This is a test-particle and radiative-transfer model, without a magnetohydrodynamics solver or a self-gravitating disc.

The simulation ends before the inner horizon of a rotating hole or at a finite numerical radius near the Schwarzschild singularity. It makes no prediction of quantum gravity. The second telescope follows the direct image of a beacon with both emission and reception times solved. It can receive earlier light after the local calculation stops.

- [Ray equations, charts and accuracy](docs/geodesics-research.md)
- [Infall, tidal forces and receiver timing](docs/plunge-research.md)
- [Radiance, temperature and image order](docs/radiance-research.md)
- [Visible spectra and photometry tests](docs/photometry.md)

Visual and scientific references include [NASA Goddard’s disc simulation](https://science.nasa.gov/svs/black-hole-accretion-disk-visualization/), [NASA’s plunge](https://science.nasa.gov/universe/black-holes/supermassive-black-holes/new-nasa-black-hole-visualization-takes-viewers-beyond-the-brink/) and [James, von Tunzelmann, Franklin and Thorne on DNGR](https://arxiv.org/abs/1502.03808). Umbra uses its own numerical implementation and sampled filtering.

## Data and credits

The far sky uses [NASA Scientific Visualization Studio’s Deep Star Maps 2020](https://science.nasa.gov/svs/deep-star-maps-2020/), by Ernie Wright for NASA Goddard, including ESA Hipparcos, Tycho and Gaia catalogues. [Atlas provenance and conversion](assets/sky/README.md) and the [Inter](assets/fonts/Inter-LICENSE.txt) and [Source Code Pro](assets/fonts/SourceCodePro-LICENSE.md) font notices accompany the project. The scientific and visual references imply no endorsement.
