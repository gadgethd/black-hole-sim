# Visible-light photometry

The visible-light calculation predicts the **relative surface brightness and color** of an ideal blackbody disc in the 360–830 nm band. Its temperature is the effective temperature from the [thin-disc model](radiance-research.md). A stellar-mass disc can emit most of its energy in X-rays and still produce blue-white visible light. A heavily redshifted source can become very dark in the visible band. The illustrative thermal palette uses a separate scaled temperature axis to make structure at ultraviolet and X-ray temperatures easier to see.

## What arrives at the camera

Let `g = ν_camera / ν_emitter` be the frequency ratio from the [null geodesic](geodesics-research.md). For a ray in vacuum, conservation of `Iν/ν³` gives the spectral transformation below. The extra factor of `g²` in wavelength units comes from the conversion `Iλ = Iν c/λ²`. See [Bruneton (2020), section 3.4.2](https://arxiv.org/pdf/2010.08735).

~~~text
Iν,camera(ν) = g³ Iν,emitter(ν/g)
Iλ,camera(λ) = g⁵ Iλ,emitter(g λ)

Bλ(λ,T) = (2 h c² / λ⁵) / expm1(h c / (λ k_B T))
g⁵ Bλ(g λ,T) = Bλ(λ, g T)
~~~

The [photometry code](../src/photometry.hpp) evaluates the shifted Planck spectrum at `T_obs = g T_eff`. This single change of temperature includes both the spectral shift and the intensity transformation. Applying another factor of `g⁴` would count the bolometric boost twice. Integrating the spectrum over all wavelengths gives `σ (g T_eff)⁴/π`. Integrating over the fixed visible band behaves differently. For sufficiently hot surfaces the band lies on the Rayleigh–Jeans tail, where the radiance at fixed wavelength grows approximately linearly with `g T_eff`.

The calculation uses the exact SI values of h, c and k_B. The [NIST CODATA tables](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) list the corresponding radiation constants. Wavelength is converted to meters for Planck’s law and spectral radiance is converted to W m⁻² sr⁻¹ nm⁻¹ for quadrature.

## The standard observer and the display

The spectral integral uses 471 points from 360 to 830 nm inclusive, at 1 nm spacing with half-weight endpoints. The color-matching functions approximate the CIE 1931 two-degree standard observer using the asymmetric Gaussian functions of [Wyman, Sloan & Shirley (2013), equation 4 and table 1](https://jcgt.org/published/0002/02/01/paper.pdf). Integrating each function against the observed Planck spectrum gives X, Y and Z. Y is proportional to photopic luminance.

All three components are divided by **one shared reference**, the Y value of a 6500 K blackbody. This preserves the change of brightness with temperature. The [linear sRGB transform](https://www.w3.org/TR/css-color-4/#color-conversion-code) uses the D65 white point without chromatic adaptation. A 6500 K blackbody differs slightly in color from D65. Negative channels are valid mathematical results for colors outside the display gamut. The lookup table retains them until display processing.

The table contains 8,192 logarithmically spaced temperatures from 400 K to 10¹⁰ K inclusive. Its three signed float components per entry occupy 96 KiB in an RGB32F texture. Linear filtering interpolates radiances in the logarithmic temperature coordinate. Temperatures below 400 K return zero. Even at 400 K the reference CIE integration gives about 4.3 × 10⁻²⁴ of the luminance of a 6500 K surface. The upper end saturates at the last sample.

The visible-light layer multiplies all rays from the disc by 0.65 divided by the relative Y of its reference temperature. This reference is the mean peak temperature at the same spin and mass for an Eddington fraction of 0.07. It preserves relative luminance among rays in the same exposure. The normalized `chromaticity(T)` helper is reserved for the illustrative palette. Scene exposure, optical scatter, tone mapping, gamut clipping and sRGB encoding affect the final display. The [sky atlas](../assets/sky/README.md) contains processed RGB data, so it cannot supply an exact spectrum for each star. The combined picture cannot serve as a calibrated telescope exposure. The source model omits atmospheric color hardening, absorption lines, scattering in the emitting plasma and foreground extinction.

## Validation

The [standalone test](../tests/photometry.cpp) checks Wien displacement, the frequency-shift identity, the full blackbody integral, the high-temperature optical limit, the D65 matrix, monotonicity, normalization and table interpolation. It also compares against independent reference integrations of the official [CIE 1931 standard observer, CIE 018:2019 table 6](https://doi.org/10.25039/CIE.DS.xvudnb9b). These reference computations start from frequency-space Planck radiance and apply the frequency-to-wavelength Jacobian. Only integrated results for test spectra are stored in the test.

| Reference temperature | Relative visible Y from the CIE data | Chromaticity x | Chromaticity y |
| ---: | ---: | ---: | ---: |
| 2,000 K | 0.00015094 | 0.52668 | 0.41330 |
| 2,856 K | 0.00642786 | 0.44754 | 0.40743 |
| 5,772 K | 0.600064 | 0.32655 | 0.33583 |
| 6,500 K | 1.000000 | 0.31353 | 0.32363 |
| 10,000 K | 4.315823 | 0.28063 | 0.28829 |
| 100,000 K | 184.780353 | 0.24258 | 0.23803 |

For the ten reference spectra from 2,000 K through 10¹⁰ K, the maximum relative Y error of the analytic observer fit was 0.210% and the largest Euclidean distance in xy was 0.00368. The fit is less accurate for very cold spectra dominated by the far-red tail. Its relative Y error reached 0.844% at 800 K and 25.1% at 400 K. Both sources are extremely faint on the chosen scale.

Comparing linear interpolation at all 8,191 interval midpoints with direct spectral integration, the largest relative Y discrepancy was 0.148% overall and 0.00766% above 2,000 K. These are CPU comparisons of the stored float table. They exclude hardware texture-filter precision and the subsequent rendering steps.

### Recomputing the independent references

The standard test runs offline. To reproduce the independent reference integrations as well, download the original CSV from the [CIE data page](https://cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer). The [dataset metadata](https://files.cie.co.at/Publications-datasets/CIE_xyz_1931_2deg.csv_metadata.json) identify the International Commission on Illumination as the creator and publisher, give a CC BY-SA 4.0 license for the source dataset and list its SHA-256 as `fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1`.

From the project root, pass the original file path to the standalone test.

~~~sh
c++ -std=c++17 -O2 tests/photometry.cpp -o test_photometry
./test_photometry CIE_xyz_1931_2deg.csv
~~~
