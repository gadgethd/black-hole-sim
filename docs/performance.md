# 4K rendering and frame times

Umbra 1.1 targets 3840 × 2160 at 60 Hz in Adaptive mode. These measurements are from a Fedora 45 Wayland desktop with an NVIDIA GeForce RTX 4060 Ti (8 GB), driver 620.85.02 and CUDA 13.2. Other systems and drivers will differ. The camera moves through newly integrated views. There is no frame generation.

## On a 60 Hz display

The fullscreen flyby averaged **59.8 fps**, with a **16.65 ms** median and **16.96 ms** p95. All 1,008 frames used a 3840 × 2160 primary ray grid. Sampled GPU utilization averaged 73.8% and peaked at 87%. Peak application VRAM was 1,021 MiB. Median times for CUDA integration and GL lighting were 6.63 and 4.16 ms.

The display timing includes the presentation call, compositor waits and completion of the GPU work. Five frames exceeded 24 ms. In each, the blocking swap call took over 30 ms. That call includes waiting for queued GPU work and display synchronization, so its duration cannot be added to the kernel times. The slowest frame took 50.58 ms. The controller treats isolated late swaps separately from sustained high rendering costs. A second run can give different results, particularly with other applications on the desktop.

## Rendering throughput

Only the first row includes presentation. The others use an offscreen framebuffer and run uncapped. **Min grid** is the smallest primary ray width as a fraction of the corresponding sensor width. A 100% grid means one primary ray per output pixel, plus any local refinement. Two half-width cameras each have a 1920 × 2160 sensor. The portable backend has no NVML counters.

| Workload | Frames | Mean ms | p50 ms | p95 ms | p99 ms | FPS | Min grid | GPU mean | Peak app MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Flyby · display | 1008 | 16.72 | 16.65 | 16.96 | 20.09 | 59.8 | 100% | 73.8% | 1021 |
| Flyby | 1008 | 12.07 | 11.84 | 14.48 | 15.75 | 82.8 | 100% | 99.1% | 933 |
| Moving camera | 600 | 11.47 | 11.24 | 13.57 | 14.58 | 87.2 | 100% | 99.2% | 933 |
| Fixed camera, evolving gas | 600 | 11.47 | 11.33 | 12.59 | 13.40 | 87.2 | 100% | 99.4% | 1987 |
| Pan, hold and return | 720 | 9.23 | 10.79 | 13.62 | 14.67 | 108.4 | 100% | 99.0% | 1987 |
| Plunge with inset | 600 | 9.28 | 9.08 | 11.46 | 12.44 | 107.8 | 100% | 97.4% | 938 |
| Plunge, two equal views | 600 | 9.09 | 8.99 | 10.66 | 11.46 | 110.0 | 100% | 96.7% | 863 |
| Plunge, spin −0.998 | 540 | 11.99 | 11.19 | 16.22 | 16.94 | 83.4 | 85% | 98.7% | 938 |
| Echoes, moving | 512 | 9.70 | 9.60 | 11.12 | 11.71 | 103.0 | 100% | 95.5% | 925 |
| Echoes, fixed | 512 | 8.09 | 8.19 | 9.27 | 9.79 | 123.6 | 100% | 94.4% | 1028 |
| Portable GL, moving | 360 | 12.80 | 12.70 | 14.80 | 17.45 | 78.1 | 95% | — | — |
| Precision, moving | 120 | 96.69 | 96.17 | 109.14 | 112.50 | 10.3 | 200% | 100.0% | 1722 |
| Precision, fixed | 240 | 11.62 | 11.52 | 12.77 | 13.20 | 86.0 | 200% | 98.8% | 1722 |

The flyby benchmark samples the entire 84-second route in the specified frame count. For a real-time pass at 60 Hz, use 5,041 frames including the endpoint. The pan-and-hold sequence measures two complete cycles of motion and refinement. The spin −0.998 plunge tests particularly expensive paths near the horizon. The controller can lower resolution and local edge sampling in demanding views. Precision prioritizes fine integration and spatial resolution, so use Adaptive for flight.

## Where the extra samples go

- With a moving camera, Adaptive uses the current ray grid and selectively traces bundles of four subpixel rays at discontinuities and higher image orders. At reduced grid sizes it can disable this extra work.
- When the camera rests, the source can keep evolving while the geometry stays cached. On CUDA, Explore refines edge bundles to as many as 64 rays and progressively integrates a second 7680 × 4320 map for disc samples at 4K. The full map adds about 506 MiB in RGBA32F. The renderer skips this allocation under memory pressure and can step down from four to two or one disc sample on sustained lighting overruns. It resolves subpixel light in linear radiance. A fully refined view never reuses the previous frame's colors.
- The optically thin component uses a separate [volume integral](corona.md). The sky uses a [stellar footprint model](../assets/sky/README.md). Neither is evaluated four times in the Adaptive disc pass.
- At 4K on this GPU, Precision traces a 7680 × 4320 primary grid across the whole image and resolves it to the sensor. The grid stays cached at a fixed view. The telescope and [Echoes detector](echoes.md) have their own sampling rules. Echoes reuses a computed light curve at fixed geometry. Moving it includes integration, binning, readback and convolution. In the fixed Echoes test one frame took 51.18 ms when the instrument switched to the refined detector after motion stopped.

## Measurement method

The program uses 36 warmup frames and forces completion with `glFinish` at the end of each benchmark frame. With presentation enabled, five initial swaps let the compositor establish pixel density. The benchmark measures update, drawing, presentation when enabled and synchronization. Event draining, the explicit sensor poll before drawing and CSV output are outside the measured interval. Frame rate is the reciprocal of the mean frame time. Percentiles use the sorted sample at index `floor(p × (n − 1))`.

CUDA events and OpenGL timer queries measure primary integration and lighting respectively. The GL-only renderer times both with queries. NVML polls every 12 benchmark frames. Utilization describes the entire GPU across its sampling window. Device memory includes other programs and the desktop. Process memory is NVML's attribution to Umbra. The CSV uses −1 for unavailable utilization and zero for unavailable memory. The `disc_samples` field counts the extra map's live sampling factor, separate from the primary grid and sparse refinement. A factor of one uses the primary map.

A separate Nsight Systems capture of a 360-frame flyby plus warmup recorded 396 launches of each CUDA kernel. Primary geodesics consumed 85.0% of CUDA kernel time (6.313 ms mean), bundle selection 8.0% (0.594 ms), and local integration 6.9% (0.515 ms). These percentages exclude OpenGL. The CUDA kernels use 8 × 16 thread blocks for the elevated surface and plunge cameras and 16 × 8 for thin exterior views.

## Reproduce

Run from a release build. Pick the 4K display from `--list-displays` if automatic selection does not match the desired output. The benchmark takes over the selected screen only when `--present` is supplied. Press Escape to end a presentation test early.

```sh
./bin/umbra --list-displays
./bin/umbra --benchmark 1008 --present --fullscreen --scenario flyby --profile display.csv
./bin/umbra --benchmark 1008 --size 3840x2160 --scenario flyby --profile flyby.csv
./bin/umbra --benchmark 600 --size 3840x2160 --scenario motion --profile motion.csv
./bin/umbra --benchmark 600 --size 3840x2160 --scenario stationary --profile rest.csv
./bin/umbra --benchmark 720 --size 3840x2160 --scenario transitions --profile stops.csv
./bin/umbra --benchmark 600 --size 3840x2160 --scenario fall --profile plunge.csv
./bin/umbra --benchmark 600 --size 3840x2160 --compare --profile dual.csv
./bin/umbra --benchmark 540 --size 3840x2160 --scenario fall --spin -0.998 --profile stress.csv
./bin/umbra --benchmark 512 --size 3840x2160 --scenario echo-motion --profile orbit.csv
./bin/umbra --benchmark 512 --size 3840x2160 --scenario echo --profile still-orbit.csv
./bin/umbra --benchmark 360 --size 3840x2160 --scenario motion --portable --profile gl.csv
./bin/umbra --benchmark 120 --size 3840x2160 --scenario motion --quality precision --profile fine.csv
./bin/umbra --benchmark 240 --size 3840x2160 --scenario stationary --quality precision --profile photo.csv
```
