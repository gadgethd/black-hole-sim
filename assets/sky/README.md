# Galactic sky atlas

The four `gaia_*.rgb9e5` tiles are a linear-light conversion of the **combined** star field and Milky Way in [NASA Scientific Visualization Studio, *Deep Star Maps 2020*, ID 4851](https://science.nasa.gov/svs/deep-star-maps-2020/). The source is the corrected January 2021 galactic-coordinate map by Ernie Wright (USRA) for NASA's Goddard Space Flight Center. Catalogues include ESA Hipparcos-2, Tycho-2 and Gaia DR2, with supplementary material from Yale, UCAC3 and XHIP. The packed filenames abbreviate this combined product.

NASA provides the map for scientific and informational use under its [images and media usage guidelines](https://www.nasa.gov/nasa-brand-center/images-and-media/). Please retain this credit when distributing the atlas. Any project source code license applies separately. The use of these data implies no endorsement by NASA, ESA or the catalogue teams.

## Interpretation

The texture records a view of Earth's sky with stellar colors and brightness processed by the map author. It serves as the far boundary condition for ray tracing. The choice of sky orientation and exposure is illustrative. The texture carries neither spectral data nor absolute radiometric calibration. It contains no black hole, disk, lensing or animation.

The conversion preserves the original coordinates, dimensions, channel order for RGB sampling and linear scale. It only quantizes the three half-float components into nine-bit mantissas with a shared five-bit exponent. Each of the 8192 × 4096 texels occupies one little-endian 32-bit word. There is no file header, padding or mip pyramid. Each tile contains 1,024 complete rows, or exactly 33,554,432 bytes. Upload tile `i` to row offset `1024 × i` in the full texture, in order from `gaia_0.rgb9e5` at the north pole through `gaia_3.rgb9e5` at the south pole. Concatenation in that order reproduces the packed 134,217,728-byte map.

~~~text
r = (word      ) & 511
g = (word >>  9) & 511
b = (word >> 18) & 511
e = (word >> 27) & 31
RGB = (r, g, b) × 2^(e−24)
~~~

Use OpenGL internal format `GL_RGB9_E5`, format `GL_RGB`, type `GL_UNSIGNED_INT_5_9_9_9_REV` as specified by [Khronos](https://registry.khronos.org/OpenGL/extensions/EXT/EXT_texture_shared_exponent.txt). Generate mipmaps in linear light after all four uploads. Longitude increases to the left, with the galactic center at the middle of the image. For normalized direction `d` in a galactic basis, sample `u = 0.5 − atan2(d.y,d.x)/(2π)`, `v = 0.5 − asin(d.z)/π`. Wrap longitude and clamp latitude.

## Reproduce the asset

The application ships with all four tiles and needs no converter or network access. For an optional rebuild, use a little-endian system with a C++17 compiler, curl and FFmpeg with EXR and `gbrpf16le` support. The checked conversion used FFmpeg 9.0.3 and GCC 16. FFmpeg decompresses the source to its native half-float format. Run these commands from this directory in a POSIX shell with GNU coreutils.

~~~sh
set -eu
work=$(mktemp -d)
curl -fLsS --retry 3 -o "$work/gal.exr" \
  https://assets.science.nasa.gov/content/dam/science/cds/svs/a000000/a004800/a004851/starmap_2020_8k_gal.exr
echo "d70924422d3e0159764b16a19658784befcf73b97e06e5c16614860c1514bb58  $work/gal.exr" | sha256sum -c -
ffmpeg -v error -i "$work/gal.exr" -frames:v 1 -pix_fmt gbrpf16le -f rawvideo "$work/gal.gbrpf16le"
c++ -std=c++17 -O3 pack.cpp -o "$work/pack"
"$work/pack" "$work/gal.gbrpf16le" "$work"
cp checksums.sha256 "$work/"
(cd "$work" && sha256sum -c checksums.sha256)
cp "$work"/gaia_[0-3].rgb9e5 .
rm -r "$work"
~~~

On macOS, `shasum -a 256 -c` can replace `sha256sum -c`. On Windows, a current Visual Studio developer prompt can build the same converter with `cl /std:c++17 /EHsc /O2 pack.cpp`. Pass the half-float frame path and an existing output directory to `pack.exe`. Use PowerShell `Get-FileHash gaia_*.rgb9e5 -Algorithm SHA256` to compare with [the tile hashes](checksums.sha256). The SHA-256 of the concatenation is `384fdc77cdae222aed9217d42d88318d1c6e621ba0e56befed292fbbac234319`.

The brightest channel in the source reaches 5.84375 at column 5103, row 2063, both zero-based. The median maximum channel is 0.000852585 and the 99.9th percentile is 0.219971. Summing absolute channel errors over the entire map and dividing by the sum of all source channels gives a relative packing error of 0.0848%. No input channel required clipping.
