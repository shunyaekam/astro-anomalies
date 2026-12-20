# Testing the sharp color break in Sagittarius A* across the full Webb campaign

**November 23 follow-up.** The publication reassessment *(companion draft note, outside this observational release)* tests the March result against the published knee, transitions learned from other nights, and simulated flares with correlated residuals and a drifting baseline.

## Summary

The published Webb analysis interprets the change of slope between 2.1 and 4.8 µm flux near 3 mJy in the short band as evidence for distinct electron populations. I tested how that shape generalizes to observations withheld from fitting. I used both the original authors’ plotted measurements and an independent photometric extraction for the three 2024 visits. There are six visits with both bands and one short-band-only visit. [Yusef-Zadeh et al. (2025), §§2–3 and Table 6](https://arxiv.org/html/2501.04096) · [MAST programs 2235 and 3559](https://doi.org/10.17909/0z7e-gf46).

The March 21, 2024 visit provides repeatable evidence for a smooth change at moderate brightness. The April 7 pilot advantage for a smooth change largely vanishes when a complete bright episode is held out and scoring is restricted to brightnesses in the training data. April 16, 2023 supplies an example where the sharp form predicts better. These data support a change of color with brightness in several visits. Their support for a particular transition shape depends on the visit and on which flares supply the bright end.

## Results from the original team's photometry

I recovered the individual 2.1 µm and 4.8 µm markers from the original vector artwork for Figure 3, using the labeled axis ticks to convert the marker centers to time and flux. The result contains **6,165 pairs** from the six two-band visits. It includes the April 16 exposures the authors retained after guiding quality checks. The recovered offset between detectors matches the timing corrections documented in the paper, within the precision of the plotting coordinates. These are the authors’ plotted measurements, with finite graphical precision. They are a check against a second reduction of the same photons. [arXiv source containing Figure 3](https://arxiv.org/src/2501.04096v1) · [Recovered light curves and scores](results/sgra_jwst/validation/published/).

| Visit | Paired points in Figure 3 | 2.1 µm points above 3 mJy | Whole episodes tested | Points in training brightness range | Smooth model error relative to sharp |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2023-04-13 | 456 | 0 | 4 | 263 / 266 | 2.1% lower |
| 2023-04-16 | 380 | 54 | 3 | 117 / 140 | 5.7% higher |
| 2023-09-22 | 429 | 27 | 2 | 189 / 198 | 3.5% higher |
| 2024-03-21 | 1,250 | 105 | 5 | 692 / 713 | 5.9% lower |
| 2024-04-05 | 1,825 | 354 | 3 | 401 / 567 | 1.1% higher |
| 2024-04-07 | 1,825 | 508 | 1 | 72 / 493 | 0.2% higher |

The relative errors in the last column are calculated only within the training brightness range. April 13 never crossed the proposed 3 mJy transition. On September 22 the affine model predicted better than either curved model for these whole-episode folds. On the remaining four visits the best curved model lowered in-range prediction error relative to an affine relation. The benefit ranged from about **6%** on April 16, 2023 to **29%** on the April 7, 2024 holdout. The counts are individual integrations and are serially correlated.

April 7 illustrates why a 50- or 75-minute split can overstate the evidence for a specific color curve. The brightest activity lies in one extended episode. Scoring all 493 samples from the held-out episode favored smoothing by **15.4%**. Only 72 samples had brightnesses within the training range. On those, the two models differed by **0.2%**. For April 5, the smooth model also improves prediction when extrapolating into held-out brightnesses, while the sharp form retains a small advantage on the in-range samples. A more permissive definition of a flare episode favors the sharp form on the April 7 in-range subset. [Complete score table](results/sgra_jwst/validation/published/published_validation.csv).

## Independent extraction check

I extracted March 21 with the same early-read and CRDS correction approach used in the [April pilot](SGRA_WEBB_FLARE_COLOR_TEST.md), adding the third undithered 2024 visit. The short detector supplied 1,250 integrations. Matching every third long-band integration supplied 417 pairs before edge trimming. The pilot’s April 5 and 7 light curves were then rescored with the same full-episode folds as the March 21 series.

| Visit | Episodes | Held-out samples in range | Smooth model error relative to sharp |
| --- | ---: | ---: | ---: |
| 2024-03-21 | 5 | 232 / 239 | 7.7% lower |
| 2024-04-05 | 3 | 134 / 190 | 2.9% higher |
| 2024-04-07 | 1 | 24 / 162 | 0.7% lower |

The March 21 smooth model won each of five episodes in the independent extraction, with in-range improvements of **5.9–8.5%**. It also won each of the same five episodes in the authors’ photometry. Changing aperture size, turning off the time-lag fit, changing the flare prominence cut, or using either early-read pair separately preserved the aggregate March result. Both reductions use the same 2024 observations, and neighboring episodes share the same instrument and mostly overlapping training sets.

I also extracted the September 22, 2023 dither visit independently, anchoring the aperture to S0-17 and using the first unsaturated long-band group pair. Matching exposure times to the publication retained the 13 exposures represented in Figure 3 out of the 17 archived. With exposure-specific additive backgrounds removed, the affine fit had in-range RMSE 0.0534 nominal mJy compared with 0.0541 for the sharp break and 0.0538 for the smooth bend. This check used whole dither cycles and held out within-exposure variations, a different score from the whole-flare statistic above. [Independent dither scores](results/sgra_jwst/validation/dither_validation.csv).

[Whole-flare figure](results/sgra_jwst/validation/flare_holdout_validation.png) · [Individual flare scores](results/sgra_jwst/validation/flare_holdout_episodes.csv) · [March light curve](results/sgra_jwst/validation/visit_3_lightcurve.csv).

## Physical interpretation

A smooth color transition does not identify a single electron population. The degeneracy can be written explicitly. For two positive fluxes \(S(t)\) and \(L(t)\) at distinct frequencies \(\nu_S\) and \(\nu_L\), a single power law with time-dependent index

$$
\alpha(t)=\frac{\log[L(t)/S(t)]}{\log(\nu_L/\nu_S)}
$$

matches the two bands exactly. The same data can also be produced by two fixed spectra with ratios \(q_1< L(t)/S(t)<q_2\) and nonnegative amplitudes \(a_1(t)=[q_2S(t)-L(t)]/(q_2-q_1)\) and \(a_2(t)=[L(t)-q_1S(t)]/(q_2-q_1)\). Smooth evolution of those amplitudes produces a smooth observed color transition. The independent evidence in the original paper from flux distributions and individual flare evolution falls outside this shape comparison.

This also states what the data test for the light-path project. A common achromatic transfer of a source with a fixed power-law shape preserves the fixed flux ratio after constant backgrounds are removed. The observed curvature rejects that restricted model on the visits where the fixed-color prediction fails. Distinguishing an evolving source spectrum from a mixture of fixed spectra would require an extra observable or prescriptions connecting the spectra and their time evolution.

## Reproduction and limits

Flares are detected on the short-band series using a 65-second Gaussian smoothing scale, peak prominence at 25% of the smoothed 5th-to-95th percentile flux span, and a minimum width of four minutes. I held out flare wings through 90% of peak prominence, added three minutes of padding, merged nearby episodes, and removed a further three-minute buffer from training. I also tested prominence fractions of 18% and 32%. The shape fits use an affine, sharp-knee or smooth-knee response and an optional per-fit relative time lag. Scoring uses only observed test integrations and classifies brightness support using the unshifted short-band value. For the 2023 vector light curves, large exposure gaps are masked with enough margin to keep trial lags from interpolating across them. The models describe a color curve and do not encode a microscopic emission mechanism.

The marker coordinates are quantized in the vector PDF. Extinction and background treatment are inherited from the original Figure 3. Comparison-star and detector quality remain especially important for the older dithered exposures. The masked aperture extraction from public MAST ramps could not produce usable paired aperture fluxes for the two 2023 April dither visits. The author-derived Figure 3 traces supply their results above. April 18, 2023 has no usable 4.8 µm observations of Sgr A*. 

~~~bash
curl -fL 'https://arxiv.org/src/2501.04096v1' -o /tmp/sgra-jwst-source.tar.gz
python scripts/sgra_jwst_published.py /tmp/sgra-jwst-source.tar.gz results/sgra_jwst/validation/published

# The April-pilot commands specify how to obtain the CRDS files.
python scripts/sgra_jwst_download.py /tmp/sgra-jwst-cutouts --visit 3 --jobs 6
python scripts/sgra_jwst_download.py /tmp/sgra-jwst-cutouts --visit 3 --jobs 3 --references /tmp/sgra_jwst_refs
python scripts/sgra_jwst_photometry.py /tmp/sgra-jwst-cutouts results/sgra_jwst/validation --visit 3
python scripts/sgra_jwst_validate.py results/sgra_jwst/corrected results/sgra_jwst/validation
python scripts/sgra_jwst_validation_plot.py results/sgra_jwst/validation
~~~

The vector step requires PyMuPDF in addition to the numerical dependencies listed in the April pilot. [April extraction commands](SGRA_WEBB_FLARE_COLOR_TEST.md#reproduce).

To reproduce the independent 2023 dither check, add the two references used for the older NIRCam subarray and run the dither extractor against the MAST filename manifest.

~~~bash
for ref in superbias_0192 saturation_0098; do
  name="jwst_nircam_$ref.fits"
  curl -fL "https://jwst-crds.stsci.edu/unchecked_get/references/jwst/$name" \
    -o "/tmp/sgra_jwst_refs/$name"
done
python scripts/sgra_jwst_dither.py data/sgra_jwst/dither_product_stems.json \
  /tmp/sgra_jwst_refs /tmp/sgra-jwst-dither results/sgra_jwst/validation --jobs 8
python scripts/sgra_jwst_validate.py results/sgra_jwst/corrected results/sgra_jwst/validation
~~~
