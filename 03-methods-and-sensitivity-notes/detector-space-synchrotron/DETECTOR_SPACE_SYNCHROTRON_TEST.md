# How much of a gamma-ray burst can ordinary synchrotron radiation explain?

**Research assessment, 24 November 2026.** A controlled test on public Fermi counts from GRB 090902B places a **5.18% one-sided lower bound** on the fraction of early source counts outside the classical, optically thin synchrotron family, conditional on the nominal detector response and background model. With adverse 5% response changes in every energy group the bound falls to **1.49%**. In a published eight-burst comparison set, seven bursts were usable and this same event gave the only positive lower bound. The result supports a master's thesis on how to test radiation mechanisms with real detectors. The astrophysical interpretation of this particular burst has substantial prior art.

![Calibration sensitivity for the original contrast, alongside the seven-burst comparison](results/gbm_spectra/gbm_witness.png)

## The question a telescope can answer

Electrons spiraling in a magnetic field radiate a broad range of photon energies. Changing the electron energy, field strength, pitch angle in the usual angle-integrated emissivity, or Doppler shift moves and rescales the single-electron spectrum. Unresolved regions and ray paths add their contributions. Allowing an arbitrary electron distribution makes it easy to question the failure of any particular fit. We can ask what *every possible positive combination* would have in common after the detector has blurred the photon energies.

For a single electron, the photon-number spectrum is proportional to Ψ(tE), where Ψ(x) is the integral of the modified Bessel function K₅⁄₃ from x to infinity and t is the inverse characteristic energy. For detector response R, divide the predicted count vector RΨ(tE) by its sum across selected channels to get probabilities p(t). Any positive sum of intrinsic spectra gives a convex combination of the p(t), with weights proportional to expected recorded source counts. Energy-independent magnification and time mixing preserve this property when each component sees the modeled response. This covers arbitrary nonnegative scale weights and ordinary incoherent, optically thin, angle-integrated ultrarelativistic synchrotron. Absorption, small-pitch-angle directional emission, and nonlinear detector effects can change the family.

Assign each channel a weight between zero and one. Let c be the largest weighted mean for any single electron after response folding. Mixing preserves this ceiling. If the true source has mean q, a fraction f of source counts from any additional component can raise the mean only to (1−f)c + f. Consequently,

$$
 f \geq \max\{0,(q-c)/(1-c)\},\qquad c<1.
$$

The quantity bounded is the expected fraction of **selected recorded source counts**. Converting it to luminosity or radiated energy would require a spectrum for the additional component. This application also differs from our earlier half-unit cooling analysis *(companion theoretical note, outside this observational release)*. It uses the single-electron radiation law directly, allows cutoffs, and makes no prediction specific to curvature or to Eric's ray-sheet operator.

## Evidence from GRB 090902B

The reference case was chosen for its previously reported narrow early spectrum and broader late spectrum. I used public Fermi GBM CSPEC counts and the event's response matrices. The early window covers complete bins from 0.002 to 11.776 seconds after trigger, and the late window covers 12.800 to 24.064 seconds. The analysis learns channel weights from NaI detector n0 and a random half of BGO detector b0. It evaluates those weights on NaI n1 and the other BGO half, folding through the corresponding detector responses. This separates counting noise under the Poisson model. The instrument, source, calibration and retrospective analysis choices are shared. [Original burst analysis](https://arxiv.org/abs/1103.0708) · [Fermi GBM archive](https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/2009/bn090902462/current/)

The early validation data contain approximately 47,625 source counts after background subtraction. Their weighted mean is 0.5820, the single-electron ceiling is 0.5486 and the one-sided 95% lower limit for the mean is 0.5720. The last two numbers yield the 5.18% lower bound. Using the before-burst or after-burst background separately gives 5.10% or 5.02%. The late window yields zero. A separate test using just the low-energy synchrotron slope ceiling also yields zero in both windows. Here the full spectral shape contributes information that this slope statistic misses. [Weights, counts and bounds](results/gbm_spectra/gbm_joint.json)

| Response uncertainty allowed | Early lower bound, original weights |
|---|---:|
| Nominal calibration | 5.18% |
| One BGO-to-NaI sensitivity ratio anywhere from 0.8 to 1.2 | 4.43% |
| Each selected energy group independently ±5% | 1.49% |
| Each selected energy group independently ±10% | 0% |

For the original weights the 95% lower bound reaches zero at ±6.56% per group. That number describes sensitivity to a specified perturbation, rather than a measurement of the instrument error. It excludes energy-scale shifts and changes to off-diagonal energy redistribution outside this perturbation model. The first post-trigger CSPEC bin has a documented instrumental caveat. A separate fixed window below omits it and retains a positive result. Different live-time histories, background drift, pulse pile-up and cross-detector event correlations remain relevant. [GBM instrument caveats](https://fermi.gsfc.nasa.gov/ssc/data/analysis/GBM_caveats.html)

I also trained weights to tolerate ±10% from the outset. At that budget the revised estimate is 1.89% outside. The original distribution-free counting interval again reaches zero. An exploratory variance-sensitive counting interval gives a 0.31% floor at its nominal one-sided 99% level. This last choice was made after seeing the benchmark. It shows that the 6.56% threshold depends on the chosen statistic and gives a candidate test to freeze for new data. It supplies no independent confirmation. [Robust contrast and both intervals](results/gbm_spectra/gbm_robust.json) · [Bounded-mean inference](https://arxiv.org/abs/2010.09686)

## Does it transfer to other bursts?

I used an existing eight-burst sample chosen by another group. For each usable burst I evaluated two rules. The first uses whole bins inside 2–12 seconds, taking the longest segment with one response when needed. The second uses the brightest eligible 4.096-second window in the first 140 seconds, selected on a separate timing detector. Half of the spectral counts train the contrast and the other half test it. The intervals use a Bonferroni allowance for all 16 planned burst-window combinations. The comparison reuses GRB 090902B. [Yu et al. sample](https://doi.org/10.1051/0004-6361/201424858) · [Fixed-window results](results/gbm_spectra/gbm_sample.json) · [Bright-window results](results/gbm_spectra/gbm_peak.json)

| Burst | Held-out net counts, fixed / bright | Nominal lower bound, fixed / bright |
|---|---:|---:|
| 090902B | 25,906 / 13,647 | 4.26% / 0% |
| 100724B | 3,587 / 4,679 | 0% / 0% |
| 100826A | 3,205 / 6,972 | 0% / 0% |
| 101123A | 102 / 5,883 | 0% / 0% |
| 120526A | 3,984 / 2,268 | 0% / 0% |
| 130427A | Excluded for severe pile-up | — |
| 130504C | 1,042 / 5,412 | 0% / 0% |
| 130606B | 10,951 / 9,955 | 0% / 0% |

The positive fixed-window result falls to 0.38% at ±5% per group and zero at ±10%. A zero here leaves the synchrotron fraction unresolved. For perspective, in a conditional injection check at the benchmark's count level, the original statistic detected 7 of 2,500 simulated 5% additions of a 250 keV blackbody, and all 2,500 simulations at a 15% addition. The pure reference template triggered zero times. This test uses one null spectrum, one alternative shape and the observed background. Estimating prevalence would require detection efficiencies across source brightness, spectrum and burst phase. [Injection and quadrature checks](results/gbm_spectra/gbm_validation.json) · [Fermi report on GRB 130427A pile-up](https://fermi.gsfc.nasa.gov/ssc/users_group/130816/FUG_Aug_16_GBM_Status.pdf)

## What could justify a paper?

The shape argument has predecessors. Yu et al. compared 1,113 fitted burst spectra to a single-electron shape and estimated a maximum synchrotron contribution. Burgess showed why using widths of empirical fits can misclassify spectra and advocated fitting physical spectra through the response. Flexible electron distributions and shape-constrained Poisson inference also precede this work. A targeted search found these close precedents and did not establish priority for our precise construction. [Yu et al. on spectral sharpness](https://doi.org/10.1051/0004-6361/201527015) · [Burgess on spectral width](https://doi.org/10.1051/0004-6361/201935140) · [Flexible electron spectra](https://arxiv.org/abs/2102.09257) · [Shape-constrained inference](https://arxiv.org/abs/1512.00905)

The plausible contribution is a reproducible **lower bound with counting uncertainty on the fraction outside an entire emission family**, learned and checked on separate counts, with explicit calibration sensitivity. The next high-value comparison is to run a frozen version on an independently calibrated instrument, or on previously unused joint observations with available responses. Suzaku WAM recorded the prompt phase of this same burst, though the team flagged the spacecraft base-plate geometry. The archive guide describes public event and light-curve products. The public trigger 1344 page supplies four-band light curves. The mission response directory lists the 09:38 UTC burst on the same date. GRB 090902B arrived at 11:05 UTC and needs its own directional response. I did not locate that response in the published directory. If a second instrument or new burst supports a substantial lower bound across its calibrated uncertainties, the astrophysical claim strengthens. If it does not, a publishable methods case would turn on demonstrated coverage and power against existing fits across realistic responses. [Suzaku team's observation](https://gcn.nasa.gov/circulars/9897) · [JAXA trigger 1344](https://data.darts.isas.jaxa.jp/pub/suzaku/wam-1.0/wam-grb/grb/trig/1344.html) · [JAXA response directory](https://data.darts.isas.jaxa.jp/pub/suzaku/wam-1.0/wam-grb/analysis/response/)

For the original Sgr A* direction, matching raw SINFONI exposure starts to the seven published infrared windows gives agreement within 0.44 seconds. That resolves which physical windows we should reproduce. The original authors' X-ray extraction settings remain unknown. In the early exposure I find 242 on-source-aperture pn counts and approximately 77 net source counts. In three energy groups, freeing the X-ray photon index relative to a canonical cooled value of 1.87 improves the profiled Poisson deviance by only 0.02–2.02 across five absorption and dust assumptions. This hardness test lets the normalization float and uses pn alone. It gives little reason to prioritize an anomaly claim from this flare. *Counts, timing and fits (`vb3_pn_fold.json`, archived separately)* · [Ponti et al.](https://doi.org/10.1093/mnras/stx596)

## Numerical and statistical checks

I bounded the continuum of critical energies, including those between and beyond grid points. Within the sampled inverse scales, monotonicity of Ψ bounds the integrals by rectangles in energy and scale. Its Bessel integral is bracketed on 90,001 nodes. At the low inverse-scale end, the monotonicity and finite limit of x^(2/3)Ψ(x) bound the power-law tail. At high inverse scale, exp(t₀E)Ψ(tE) decreases for t ≥ t₀ by the Bessel Laplace representation, giving a positive mixture of truncated exponentials. For the tabulated, piecewise-constant responses the extreme truncated templates occur at true-energy bin edges. A bisection over these intervals bounds c for the adopted detector matrices. Independent Bessel quadrature and 400 off-grid critical energies check the implementation. The enclosure is numerical and uses floating-point arithmetic. [Implementation](scripts/synchrotron_response.py) · [Bessel integral representation](https://dlmf.nist.gov/10.32#E9)

The original confidence bound combines one-sided Hoeffding limits on the bounded on- and off-source event scores with an exact conditional binomial interval for the ratio of their Poisson intensities. Splitting the error budget across these limits and minimizing over the background ratio gives the lower source score. Off counts are thinned as needed to match the exposure ratio across detectors. The extra variance-sensitive check inverts a product of bounded-event test factors with a stake set from training variances. All confidence levels are conditional on the counting, exposure, response and background models. Choices made while developing the analysis on archived data limit confirmatory interpretation.

## Reproduce

Run from `03-methods-and-sensitivity-notes/detector-space-synchrotron/` (with `PYTHONPATH=scripts`) using Python 3.12.9 with NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. The two manifests pin the 42 original files by URL and SHA-256. The random splits are seeded in the scripts.

```sh
python scripts/fetch_spectral_inputs.py results/gbm_spectra/inputs.json inputs/gbm
python scripts/fetch_spectral_inputs.py results/sgra_softening/vb3_inputs.json inputs/vb3
python scripts/gbm_joint_witness.py inputs/gbm results/gbm_spectra/gbm_joint.json
python scripts/gbm_sample_check.py inputs/gbm results/gbm_spectra/gbm_sample.json
python scripts/gbm_sample_check.py inputs/gbm results/gbm_spectra/gbm_peak.json --peak
python scripts/gbm_robust_contrast.py inputs/gbm results/gbm_spectra/gbm_robust.json
python scripts/gbm_witness_validation.py inputs/gbm results/gbm_spectra
python vb3_response_check.py inputs/vb3 results/sgra_softening/vb3_pn_fold.json
```
