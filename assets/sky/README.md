# Galactic sky atlas

Two layers from [Deep Star Maps 2020, NASA Scientific Visualization Studio ID 4851](https://science.nasa.gov/svs/deep-star-maps-2020/) supply the sky at infinity. The corrected galactic maps are by **Ernie Wright (USRA) for NASA’s Goddard Space Flight Center**. The underlying catalogues include ESA Hipparcos-2, Tycho-2 and Gaia DR2, with supplementary material from Yale, UCAC3 and XHIP.

* The [8K Milky Way background](https://assets.science.nasa.gov/content/dam/science/cds/svs/a000000/a004800/a004851/milkyway_2020_8k_gal.exr) contains the faint stellar field, star clouds and dust lanes. NASA omits the bright Hipparcos and Tycho foreground from this layer.
* The [16K Hipparcos and Tycho foreground](https://assets.science.nasa.gov/content/dam/science/cds/svs/a000000/a004800/a004851/hiptyc_2020_16k_gal.exr) supplies the positions and integrated colors of 1,177,424 compact sources. These are measurements of peaks in NASA’s rendered map. Close stars can merge into a single source.

Retain the credit above and follow [NASA’s images and media usage guidelines](https://www.nasa.gov/nasa-brand-center/images-and-media/). The project’s software license applies separately. No endorsement by NASA, ESA or the catalogue teams is implied.

## How the sky reaches the sensor

Only rays that escape to the external sky contribute. For a unit direction in galactic coordinates, longitude increases leftward from the center. The texture coordinates are `u = 0.5 − atan2(y,x)/(2π)` and `v = 0.5 − atan2(z,√(x²+y²))/π`. Longitude wraps and latitude stops at the poles. The sky has an illustrative orientation relative to the black hole spin.

The background uses the area covered by neighboring rays to filter a pyramid of linear-light images. For the bright sources, the shader estimates a local map from sensor pixels to the sky using those same neighbors. If its derivative matrix in star cells per pixel is J, a circular Gaussian on the detector maps to a sky ellipse with covariance

~~~text
C = σ² J Jᵀ + 0.010² I
σ = max(0.53, 0.585 × primary ray grid height / 2160)
~~~

The small floor limits amplification where the mapping nearly collapses. The detector model puts 86% of each source in the core and 14% in a wing twice as wide. The Gaussian normalization includes the inverse square root of the covariance determinant. It lets gravitational magnification change the collected light as the ray bundle changes area. The shader visits nine cells and blends into prefiltered flux when the footprint grows too wide. Very thin images, polar regions and abrupt transitions between the sky and opaque surfaces have limited resolution. See [James et al. on elliptical ray bundles](https://arxiv.org/abs/1502.03808) and [Bruneton on filtering point sources](https://arxiv.org/pdf/2010.08735) for related techniques.

The maps describe Earth’s sky with processed colors and brightness. The display applies relative gains of 0.77 to the background and 4.4 to the packed point layer, then the selected sky exposure. These choices set their visual balance. The spectral shift uses a representative 6100 K photosphere because the maps contain RGB values alone. The resulting scene has no absolute photometric calibration.

## Packed layout

All files are little-endian. Four `gaia_*.rgb9e5` tiles store the background north to south. Each tile has 1,024 rows of 8,192 linear RGB texels with no padding or header. Upload tile i at row offset 1024 × i. Each 32-bit word uses the [Khronos RGB9_E5 format](https://registry.khronos.org/OpenGL/extensions/EXT/EXT_texture_shared_exponent.txt).

~~~text
r = (word      ) & 511
g = (word >>  9) & 511
b = (word >> 18) & 511
e = (word >> 27) & 31
RGB = (r, g, b) × 2^(e−24)
~~~

The source packer follows each lit texel uphill through its eight neighbors, breaking ties by raster index. Each peak receives the summed RGB of its contributing texels. Their centroid uses weights R + 2G + B. The brightest group per 4 × 4 source cell is retained. This keeps 98.990333% of the input weight across 1,284,144 peaks before quantization. That percentage describes image samples in the map projection.

The 14,129,088-byte `hiptyc.bin` holds a sparse 4096 × 2048 grid in ascending cell order. Each 12-byte record contains a 32-bit linear cell index followed by four binary16 values. The first three store integrated RGB divided by four for display normalization. The fourth stores the integer `32 × y + x` for the centroid’s position in a 32 × 32 subdivision of the cell. Missing cells contain zero. Coordinates use subcell centers. Only level zero supplies positions. Coarser levels use the mean RGB in each footprint.

## Reproduce the assets

The application loads the packed assets offline. An optional rebuild needs a little-endian host, a C++17 compiler, curl and FFmpeg with EXR decoding and `gbrpf16le` support. The commands below use a POSIX shell and GNU coreutils. Run from this directory. The conversion uses about 2 GiB of working memory and several GiB of temporary disk space.

~~~sh
set -eu
work=$(mktemp -d)
base=https://assets.science.nasa.gov/content/dam/science/cds/svs/a000000/a004800/a004851
curl -fLsS --retry 3 -o "$work/milkyway.exr" "$base/milkyway_2020_8k_gal.exr"
curl -fLsS --retry 3 -o "$work/hiptyc.exr" "$base/hiptyc_2020_16k_gal.exr"
echo "d319113f35e45f7f66f2844f088639cc07cda74a5049299a6098d41e2ade3d28  $work/milkyway.exr" | sha256sum -c -
echo "bfe0caf12771680f8cbf07e000164cdac25086c2be1be5510c328b1e1b1cf9a5  $work/hiptyc.exr" | sha256sum -c -
for layer in milkyway hiptyc; do
  ffmpeg -v error -i "$work/$layer.exr" -frames:v 1 -pix_fmt gbrpf16le -f rawvideo "$work/$layer.raw"
done
c++ -std=c++17 -O3 pack.cpp -o "$work/pack"
c++ -std=c++17 -O3 pack-stars.cpp -o "$work/pack-stars"
"$work/pack" "$work/milkyway.raw" "$work"
"$work/pack-stars" "$work/hiptyc.raw" "$work/hiptyc.bin"
cp checksums.sha256 "$work/"
(cd "$work" && sha256sum -c checksums.sha256)
cp "$work"/gaia_[0-3].rgb9e5 "$work"/hiptyc.bin .
rm -r "$work"
~~~

On macOS, substitute `shasum -a 256` for `sha256sum`. On Windows, build each converter using `cl /std:c++17 /EHsc /O2` from a Visual Studio developer prompt. Verify the packed files against [checksums.sha256](checksums.sha256) with PowerShell `Get-FileHash -Algorithm SHA256`.
