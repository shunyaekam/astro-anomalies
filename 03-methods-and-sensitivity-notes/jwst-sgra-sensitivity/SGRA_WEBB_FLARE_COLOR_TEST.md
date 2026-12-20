# Do the brightest Webb flares require a sharp color transition?

The [full-campaign validation](SGRA_WEBB_FLARE_VALIDATION.md) repeats this pilot on the authors’ photometry and tests complete flare episodes. Its brightness-matched comparison qualifies the initial April 7 result.

I independently extracted 2.1 and 4.8 µm photometry from the April 5 and April 7, 2024 JWST/NIRCam observations of Sagittarius A*. Yusef-Zadeh et al. report a change in slope between faint flickers and bright flares and interpret it as evidence for two populations of energetic electrons. These two visits include bright flares discussed in that paper. I tested whether a sharp break predicts held-out measurements better than a smooth transition. [Published interpretation, especially Table 6 and §3.3](https://arxiv.org/html/2501.04096) · [Observations in MAST](https://doi.org/10.17909/0z7e-gf46).

## Results

Each model predicts the measured 4.8 µm aperture flux from the simultaneous 2.1 µm series. The table shows root-mean-square prediction error over contiguous 50-minute held-out blocks. A separate relative lag and color relation were fit on the training data for each visit and model.

| Visit | Constant color | Sharp break | Smooth bend | Quadratic |
| --- | ---: | ---: | ---: | ---: |
| 2024-04-05 | 0.2471 | **0.1283** | 0.1331 | 0.1689 |
| 2024-04-07 | 0.4891 | 0.1115 | **0.0949** | 0.4650 |

The error unit is nominal, non-aperture-corrected 4.8 µm mJy. The relative comparisons are insensitive to multiplying that scale by a constant.

- The better curved model reduced prediction error by **48%** on April 5 and **81%** on April 7 relative to a fixed color. Restricting scoring to the brightness range represented in the training data preserves this result.
- On April 5 the sharp break had **3.6%** lower aggregate error than the smooth model and won on nine of eleven blocks. The smooth width reached the lower limit of the model. On April 7 the smooth transition had **15%** lower error and won on seven of eleven blocks. Its advantage was **6.3%** without the brightest block and **6.0%** when scoring only within the training brightness range.
- The result was directional across 75-minute blocks, changing the aperture radius by −20% or +35%, fitting without a lag, and using either of the two earliest group differences separately. Before correction of the long-channel group counts, the smooth model’s April 7 advantage was about 26%. After applying the nominal correction it was 15%. Detector calibration matters for the size of the effect.

[Figure](results/sgra_jwst/corrected/webb_color_test.png) · [All model fits and sensitivity checks](results/sgra_jwst/corrected/color_model_summary.csv) · [Held-out block errors](results/sgra_jwst/corrected/color_model_heldout_blocks.csv).

## What it tests about the light path

Suppose the source has a fixed power-law spectrum and a changing brightness \(S(t)\). A common linear propagation operator \(T\) sends both bands through the same set of lenses and delays. With a constant background \(b_i\) and band scaling \(a_i\), this predicts \(F_i(t)=b_i+a_i(TS)(t)\). Eliminating \(TS\) gives a straight line between the two observed fluxes. A gravitational frequency shift of a fixed power law preserves this result because \(g^3 I_{\nu/g}\) scales as \(g^{3-\alpha}\nu^\alpha\) for spectral index \(\alpha\), and the factor involving \(g\) is shared by both bands.

The curved relation therefore constrains the combination of a fixed power-law source and a common transfer. It leaves open changes in the emitting spectrum, changing weights for regions with different spectra, and transfer acting on a curved spectrum. A smooth curve can also arise when two physical populations overlap. The two-band color slope alone does not count electron populations. The original paper also examines flux distributions and individual flare evolution, which this test does not evaluate.

## Extraction and model comparison

The inputs are the paired F210M and F480M products from program 3559, observations 1 and 2, downloaded as byte ranges from MAST. Each observation has four segments and 1,825 integrations per detector. F210M uses aperture photometry on the calibrated integration images. A local variability map refines the target position around its known sky coordinate. F480M uses every third integration, with count rates estimated from the first three detector reads. The calibrated long-channel integration products had very sparse coverage at this exact aperture under the current archive reduction. The original authors used their own reduction and accounted explicitly for the effect of saturation on timing. [Original reduction and timing details](https://arxiv.org/html/2501.04096#S2).

For the principal long-channel measurement I subtracted the per-pixel superbias, applied the CRDS linearity polynomial, screened each read against the per-pixel saturation threshold, and applied the flat-field reference. These are selected detector corrections for relative aperture photometry. The reduction omits a full reference-pixel correction and jump-detection pass. Applying the archived group's pipeline flags directly left too few full-aperture measurements for a model comparison. The first two differences carry residual flux-dependent group differences. Fitting each separately checks sensitivity to those differences. Additive blend light, extinction, aperture losses, and any remaining detector effects limit interpretation of the absolute fluxes or apparent knee position. Full target aperture flux was available for 609 and 607 early-read integrations, respectively. [JWST linearity step](https://jwst-pipeline.readthedocs.io/en/stable/jwst/linearity/description.html).

The affine model tests fixed color. The continuous piecewise line fits two slopes and one knee. The smooth alternative connects two slopes with a softplus, using a width between 0.08 and 0.7 times the short-band 5th-to-95th percentile flux range. It adds one free parameter relative to the sharp knee. The quadratic is a simple smooth comparison without an asymptotic change in slope. The fit learns an intercept and an optional constant time offset between bands from the training data. The short-band series is interpolated at the shifted long-band times. Cross-validation leaves out a continuous 50- or 75-minute block plus a two-minute buffer at each edge. These comparisons concern out-of-block prediction in two visits. They do not establish a population-wide result or a new measurement of the lag.

## Reproduce

From the repository root, use Python 3.10 or newer with compatible versions of NumPy, SciPy, Astropy, Photutils, Requests and Matplotlib. The FITS downloads use HTTP byte ranges and keep only cutouts on disk.

~~~bash
mkdir -p /tmp/sgra_jwst_refs
for ref in superbias_0314 linearity_0049 saturation_0115 flat_0772; do
  name="jwst_nircam_$ref.fits"
  curl -fL "https://jwst-crds.stsci.edu/unchecked_get/references/jwst/$name" \
    -o "/tmp/sgra_jwst_refs/$name"
done
python scripts/sgra_jwst_download.py /tmp/sgra_jwst_cutouts --jobs 6
python scripts/sgra_jwst_download.py /tmp/sgra_jwst_cutouts --references /tmp/sgra_jwst_refs --jobs 8
python scripts/sgra_jwst_photometry.py /tmp/sgra_jwst_cutouts results/sgra_jwst/corrected
python scripts/sgra_jwst_color.py results/sgra_jwst/corrected
python scripts/sgra_jwst_plot.py results/sgra_jwst/corrected
~~~

For the uncorrected sensitivity check, use the downloader with `--early` and feed `--reduction early` to the photometry script. The light curves retain the two separate first-difference estimates as well as the sparse nominal pipeline photometry.

[April 5 light curve](results/sgra_jwst/corrected/visit_1_lightcurve.csv) · [April 7 light curve](results/sgra_jwst/corrected/visit_2_lightcurve.csv).
