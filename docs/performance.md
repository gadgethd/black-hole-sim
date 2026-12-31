# 4K profiling

The primary target is 3840 × 2160 at 60 Hz. These are observations on one Fedora 45 Wayland workstation with an NVIDIA GeForce RTX 4060 Ti (8 GB), driver 620.85.02 and CUDA 13.2, using the release build. No frame generation or prerecorded data enters these tests. Every Adaptive run here maintained its full primary pixel grid.

## With the display connected

The fullscreen motion test presented 360 measured frames to a 3840 × 2160, 60 Hz display with vertical sync. The median frame was **16.64 ms**, p95 was **16.83 ms** and p99 was **17.31 ms**. Mean sampled GPU utilization was **46.1%** and peak reported application memory was **870 MiB**. The median primary CUDA pass took 3.79 ms and median primary lighting took 2.13 ms. This measured interval includes the swap call, synchronization and any compositor wait. Wayland applied its output scale before measurement began.

## Offscreen throughput

The native desktop program also rendered to a framebuffer at the same output dimensions without waiting for a display. These rates describe rendering throughput. A 60 Hz monitor displays at most 60 distinct frames each second.

| Workload | Frames | Mean ms | p50 ms | p95 ms | p99 ms | FPS | GPU mean | Peak app MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Adaptive, moving | 600 | 6.77 | 6.60 | 8.30 | 8.78 | 147.7 | 97.9% | 774 |
| Adaptive, free fall with inset | 600 | 7.75 | 7.62 | 9.42 | 10.13 | 129.0 | 96.9% | 786 |
| Adaptive, two half-width views | 600 | 6.88 | 6.81 | 8.24 | 8.80 | 145.4 | 97.6% | 712 |
| Adaptive, fixed camera | 600 | 4.66 | 4.56 | 5.13 | 5.56 | 214.7 | 93.7% | 774 |
| Native, moving | 420 | 6.22 | 5.99 | 7.98 | 8.47 | 160.8 | 98.7% | 774 |
| Precision, moving | 120 | 56.92 | 56.09 | 68.15 | 71.91 | 17.6 | 99.9% | 1508 |
| Precision, fixed camera | 240 | 12.85 | 12.79 | 13.72 | 14.01 | 77.8 | 99.2% | 1508 |
| Portable GL, Adaptive, moving | 360 | 7.64 | 7.35 | 9.44 | 9.87 | 130.9 | — | — |
| Portable GL, Native, moving | 360 | 6.41 | 6.19 | 7.88 | 8.14 | 155.9 | — | — |

Select **Adaptive** for flight and **Precision** for stills. Precision traces a 7680 × 4320 primary grid for 4K on this card. It resolves the linear radiance before the camera response. Static views reuse the transfer map while the light source evolves. Fall uses an independent, cached OpenGL map for the telescope. When viewing both cameras side by side, the near and far sensors each cover 1920 × 2160 pixels. The CSV reports the primary sensor's dimensions.

### Orbital photometry

The [Echoes experiment](echoes.md) measures a full detector response for each camera geometry. The moving camera run includes GPU integration, angular binning, readback and convolution each frame. A stationary camera reuses the computed light curve during playback. The fixed-camera number excludes the initial calculation and the change to the finer grid after motion stops. Both use 512 frames in Adaptive mode at full 3840 × 2160 resolution.

| Camera | Mean ms | p95 ms | p99 ms | FPS | GPU mean | Peak app MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Moving | 8.22 | 9.48 | 10.03 | 121.6 | 94.4% | 774 |
| Fixed | 4.35 | 5.04 | 5.54 | 229.8 | 87.1% | 877 |

Use `--benchmark 512 --scenario echo-motion` for the moving camera or `--benchmark 512 --scenario echo` for fixed playback.

### Near-extremal plunges

An additional 540-frame stress run tested the smaller integration step used during the final phase of high-spin plunges. The grid stayed at full scale in all three cases. With a spin of −0.998, the original 0.112 step had two endpoint disagreements among the 32,400 sampled rays at the local guard. The [revised step](geodesics-research.md#full-resolution-checks) eliminated both on the test GPU. It adds work only for rapidly rotating holes near the end of the descent.

| Adaptive at 3840 × 2160, offscreen | Mean ms | p95 ms | p99 ms | FPS | Peak app MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| +0.998, inset | 8.23 | 12.56 | 13.23 | 121.5 | 786 |
| −0.998, inset | 10.90 | 15.12 | 15.83 | 91.7 | 786 |
| −0.998, side by side | 10.46 | 13.01 | 13.97 | 95.6 | 712 |

Append `--spin -0.998` to the plunge benchmark below, set the count to 540 and add `--compare` for the side-by-side version.

## Method

Each run discards 36 warmup frames. The motion path changes radius, inclination and azimuth. The plunge sweeps through the local stop. The stationary case holds the camera still while advancing emission time. End-to-end timings include drawing the instruments, both cameras where applicable, and a GPU synchronization per frame. They exclude initialization, events, the periodic hardware sensor poll and file output. With presentation enabled, five initial buffer swaps let the compositor establish pixel density. Fractional differences from the refresh period can occur over a finite run.

CUDA events and OpenGL timer queries measure primary integration and lighting respectively. The GL-only build times both with queries. The reported frame time includes the other GPU work and CPU overhead. On the NVIDIA path, NVML polls every 12 benchmark frames. GPU utilization covers the whole device and its sampling window can span multiple frames. Device memory includes other running applications and the desktop. The application value is NVML's process attribution. The portable renderer makes no vendor-specific utilization or memory estimate. The CSV uses −1 for unknown utilization and zero for unavailable memory values.

A separate Nsight Systems capture of the moving Adaptive case, including warmup, recorded 396 launches of each CUDA kernel. Primary geodesics took 80.2% of CUDA kernel time (3.493 ms mean), selecting high-gradient bundles 14.0% (0.610 ms), and subpixel integration 5.8% (0.252 ms). Those percentages exclude OpenGL. Changing the size of a thread block had different effects for the two camera families. This build uses 16 × 8 for exterior views and 8 × 16 for plunge views.

## Reproduce

Run from the source tree after a release build. Use the matching `--benchmark` count from the table to reproduce a particular row. The desktop can be busy and driver clocks vary, so results will differ between runs.

```sh
./bin/umbra --list-displays
./bin/umbra --benchmark 360 --present --fullscreen --quality adaptive --scenario motion --profile display.csv
./bin/umbra --benchmark 600 --size 3840x2160 --quality adaptive --scenario motion --profile motion.csv
./bin/umbra --benchmark 600 --size 3840x2160 --quality adaptive --scenario fall --profile plunge.csv
./bin/umbra --benchmark 600 --size 3840x2160 --quality adaptive --compare --profile comparison.csv
./bin/umbra --benchmark 240 --size 3840x2160 --quality precision --scenario stationary --profile still.csv
./bin/umbra --benchmark 360 --size 3840x2160 --quality adaptive --scenario motion --portable --profile gl.csv
```

**F3** shows the rolling on-screen measurements during normal interactive use. A fixed camera can say “Cached” while still producing new images. Moving the camera, changing the spin, changing the lens or changing an emitting boundary invalidates its path map. Azimuthal rotations use the spacetime's symmetry.
