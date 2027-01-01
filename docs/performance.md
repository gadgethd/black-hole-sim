# 4K rendering and frame times

Umbra 1.2 targets 60 fps in Adaptive mode. These tests used a GeForce RTX 4060 Ti with 8 GB of VRAM on Fedora 45, NVIDIA driver 620.85.02 and CUDA 13.2. The output is 3840 × 2160 pixels. The tests render offscreen on the local GPU. A desktop compositor, refresh synchronization and other active software can change the displayed frame rate.

## The 84-second flyby

The long run traces one pose for every 1/60 second of camera time, including both endpoints. The 5,041 frames averaged **74.5 fps** with a median of **13.37 ms** and p95 of **15.56 ms**. **98.5%** of the frames finished within the 16.67 ms budget. Adaptive used a mean primary width of 90.3% of the output width, with a minimum of 80%. The run averaged 99.1% GPU utilization and reached 934 MiB of graphics memory for this process.

The second flyby samples the same path in 1,008 frames. Faster changes in the camera position can trigger the quality controller at other points. Both tests measure throughput, so neither waits for a monitor refresh. Every frame uses newly evaluated light. No frame interpolation or prerecorded data is used.

## The full primary grid

The **Native** moving-camera run keeps the primary grid at 3840 × 2160. It averaged **62.4 fps**. Its p95 frame time of 18.61 ms exceeds the 60 Hz budget. Native fixes the primary resolution. The gas uses the separate sampling strategy below. For interactive use, start with Adaptive. Use **F3** to check the grids on your own GPU.

| Workload | Frames | Mean ms | p50 ms | p95 ms | p99 ms | fps | Primary width min / mean | GPU | App MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Flyby, 60 camera steps/s | 5,041 | 13.42 | 13.37 | 15.56 | 16.95 | 74.5 | 80% / 90.3% | 99.1% | 934 |
| Flyby, 12 camera steps/s | 1,008 | 13.09 | 13.01 | 15.37 | 17.22 | 76.4 | 80% / 90.6% | 99.0% | 934 |
| Moving camera | 600 | 13.52 | 13.81 | 16.18 | 17.12 | 73.9 | 85% / 90.9% | 99.1% | 934 |
| Moving camera, Native | 600 | 16.02 | 15.86 | 18.61 | 19.91 | 62.4 | 100% / 100.0% | 99.3% | 963 |
| Fixed camera, evolving gas | 600 | 16.07 | 16.00 | 16.99 | 18.59 | 62.2 | 100% / 100.0% | 98.9% | 1953 |
| Pan, hold and return | 720 | 14.99 | 15.78 | 19.78 | 20.78 | 66.7 | 90% / 95.4% | 99.0% | 1953 |
| Plunge with inset | 600 | 9.32 | 9.35 | 11.37 | 11.89 | 107.3 | 100% / 100.0% | 97.9% | 938 |
| Plunge, two equal views | 600 | 9.66 | 9.59 | 11.26 | 12.04 | 103.5 | 100% / 100.0% | 96.7% | 863 |
| Plunge, spin −0.998 | 540 | 11.71 | 11.15 | 17.30 | 18.22 | 85.4 | 85% / 95.9% | 98.0% | 938 |
| Echoes, moving | 512 | 10.04 | 9.91 | 11.53 | 12.39 | 99.6 | 100% / 100.0% | 95.4% | 925 |
| Echoes, fixed | 512 | 7.70 | 7.65 | 8.32 | 8.84 | 129.9 | 100% / 100.0% | 98.5% | 996 |
| Portable GL, moving | 360 | 13.72 | 13.57 | 15.26 | 18.08 | 72.9 | 85% / 91.8% | — | — |
| Precision, moving | 48 | 446.14 | 440.59 | 496.86 | 515.64 | 2.2 | 200% / 200.0% | 100.0% | 1744 |
| Precision, evolving gas | 48 | 399.64 | 399.25 | 407.71 | 408.37 | 2.5 | 200% / 200.0% | 100.0% | 1744 |

Workloads use CUDA and Adaptive unless marked otherwise. In the equal split, percentages refer to each half of the display. App MiB is peak sampled process memory. The portable OpenGL backend has no NVML counters. A fixed camera keeps the spacetime and viewing rays cached. In the evolving-gas cases, the simulation clock still advances on every frame. An actually paused, finished exposure can reuse its entire linear-light image.

## Where the samples go

- Adaptive adjusts the primary grid during camera motion. It spends extra rays near material boundaries and strongly lensed images. With a steady camera, supported CUDA systems build a 7680 × 4320 primary subpixel map for a 4K sensor if memory allows. The renderer can shade one, two or four samples per pixel according to GPU time.
- The [atmosphere](atmosphere.md) has a separate integration budget. At a 3840 × 2160 primary grid, the live medium uses 1280 × 720 paths. Its reconstruction follows differential orbital motion in emission coordinates. Strong bending and mixed endpoints trigger additional paths at primary resolution. The primary map supplies the direct midplane light.
- Pause to refine the atmosphere in bands at sensor resolution. The display holds a complete exposure during this process. A photograph completes the refinement immediately. In selected pixels the high-quality pass integrates four subrays per detector pixel, each with its own emission and absorption.
- Precision is intended for photographs. At 4K it evaluates a 7680 × 4320 primary grid, resolves the medium at 3840 × 2160, and uses smaller integration steps. The fine transport pass also runs when a larger monitor or device limit prevents doubling the primary width.
- Fall and Science Lab use an equatorial surface. Their frame times exclude the atmospheric solve. The telescope uses a second set of geodesics in its own camera frame.

## Method

Each run discards 36 warmup frames. Wall time includes CPU submission and GPU completion, enforced with `glFinish`. The mean frame rate is 1,000 divided by the mean frame duration in milliseconds. Quantiles use sorted zero-based index `floor((n−1) p)`. Frame times include the interface. GPU timings are diagnostic. CUDA events or OpenGL queries measure primary integration, while OpenGL queries measure lighting and postprocessing. The timings need not sum to the total.

NVML is sampled every 12 frames. Utilization is device-wide and can include unrelated desktop work. The profile records device and process memory separately. Temperature, power, drivers and other applications affect results. The source tree includes the benchmark in [checks.cpp](../src/checks.cpp).

## Reproduce

~~~sh
./bin/umbra --size 3840x2160 --quality adaptive --scenario flyby --benchmark 5041 --profile tour.csv
./bin/umbra --size 3840x2160 --quality adaptive --scenario flyby --benchmark 1008 --profile flyby.csv
./bin/umbra --size 3840x2160 --quality native --scenario motion --benchmark 600 --profile native.csv
./bin/umbra --size 3840x2160 --quality adaptive --scenario stationary --benchmark 600 --profile stationary.csv
./bin/umbra --size 3840x2160 --quality adaptive --scenario transitions --benchmark 720 --profile transitions.csv
./bin/umbra --size 3840x2160 --scenario fall --mode fall --compare --benchmark 600 --profile dual.csv
./bin/umbra --size 3840x2160 --scenario echo --lab echo --benchmark 512 --profile echo.csv
./bin/umbra --size 3840x2160 --quality precision --scenario motion --benchmark 48 --profile precision.csv
~~~

Pass `--portable` for OpenGL, or `--present --fullscreen` to include the swap call and display pacing. The CSV includes the actual width, height, ray grid, frame time, integration and lighting times, available GPU counters, sample count, refinement fraction and swap duration.
