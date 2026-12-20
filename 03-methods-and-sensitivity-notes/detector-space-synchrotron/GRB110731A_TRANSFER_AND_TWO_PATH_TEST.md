# Two tests of what the light can tell us

24 November 2026

GRB 110731A provided a new joint Fermi and Swift test of the proposed synchrotron limit. Both instruments admit zero as the lower bound on the fraction of selected counts requiring another mechanism. A simulation anchored to the actual Fermi response and count budget explains how easily a physically substantial component can escape detection. Separately, the simplest optical realization of Eric Henning’s stationary screen predicts a differential pulse delay for two paths and zero differential carrier shift.

## The observational test

I selected GRB 110731A for the published simultaneous coverage, before reading the count arrays. It is outside the project’s earlier eight-burst comparison. The literature already describes this event. The protocol is a locally dated analysis record, without external preregistration. The Fermi test kept the earlier fixed time window, detectors n0 and b0, seeded split, unmodified contrast-training procedure and conservative counting intervals. Swift used its own catalog full-burst extraction and independently calibrated response. The energy ranges of GBM and BAT overlap. The word “disjoint” in the frozen protocol was erroneous in reference to the bandpasses. The two observatories collect independent data. [Frozen protocol](results/grb110731a/protocol.txt) · [Original multi-instrument study](https://doi.org/10.1088/0004-637X/763/2/71) · [Earlier GRB benchmark and prior art](DETECTOR_SPACE_SYNCHROTRON_TEST.md)

| Observation | Actual interval relative to GBM trigger | Measurement | Lower bound on counts outside the family |
|---|---|---|---:|
| Fermi GBM, primary early window | +2.176 to +11.392 s | 4,007 estimated net counts in the held-out half. Nominal point estimate 4.91%. | 0% |
| Fermi GBM, complete bins inside Swift’s full-burst interval | +0.003 to +80.001 s | 5,888 estimated net held-out counts. Nominal point estimate 5.32%. | 0% |
| Swift BAT, catalog full-burst interval | −0.558 to +80.770 s | An explicit positive synchrotron mixture fits all 58 selected native channels. | 0% |

GBM’s counting threshold retains the earlier allowance of 0.05/16. The early weighted score was 0.4568, the largest allowed pure-synchrotron score was 0.4287, and the lower confidence limit on the measured score was 0.3829. The uncertainty covers the synchrotron ceiling. Both GBM lower bounds also remain zero under the 5% and 10% energy-group response perturbations. The selected bands are 12–25 and 45–900 keV in NaI and 300 keV–20 MeV in BGO, using channel centers. These intervals exclude the LAT energy range. For the long-window check, geometry and relative detector live times can change. The calculation allows positive mixtures across all contributing response pairs and bounds the observed live-time ratio within each response interval. Background scaling assumes stationarity between the source window and the two designated background windows. [GBM archive](https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/2011/bn110731465/current/) · [Results](results/grb110731a/joint.json)

BAT’s 58 channels span 16.0–148.8 keV in channel edges. Using the catalog’s slew-averaged response, a mixture of three single-electron spectra with critical energies of about 22, 23 and 100,000 keV falls within **2.47 quoted statistical standard deviations in every channel**. An independent integration of the underlying Bessel function gives 2.463 for the largest absolute residual. The simultaneous 97.5% Gaussian cutoff is 3.52, using a Bonferroni allowance that permits correlated channel errors. This is an example demonstrating feasibility. A separate least-squares mixture gives a diagonal sum of squared standardized residuals of 66.02 across 58 channels. I assign no goodness-of-fit probability because the channel covariance is unavailable and the components were fitted. The three energies have no unique interpretation as electron populations. The high critical energy supplies a hard tail over BAT’s narrow band. The nominal response already permits the example with zero added component. The Swift time conversion uses UTCFINIT and the UTC-to-TT conversion against the Fermi reference epoch. The Swift trigger reconstructs to 11:09:30.452 UTC, in agreement with the published 11:09:30.45. [BAT data products](https://swift.gsfc.nasa.gov/results/batgrbcat/GRB110731A/data_product/remake_spec/spec_T100/) · [Swift timing convention](https://swift.gsfc.nasa.gov/analysis/suppl_uguide/time_guide.html)

![Swift residuals of an explicit all-synchrotron fit, and detection-power ceilings for two simulated Fermi spectra](results/grb110731a/detection_power.png)

## How much signal could these observations miss?

I used a synthetic source made of classical, optically thin synchrotron with a 300 keV critical energy plus a 250 keV blackbody. A percentage below means a fraction of expected selected source counts. The temperatures, source mixture, and background model specify an experiment. They are not inferred properties of GRB 110731A.

At the observed early-window count scale, retraining the frozen GBM procedure on fresh counts in every simulated observation gave zero detections in 200 trials each at 5%, 15% and 50% thermal contribution. It detected a pure blackbody in all 200 trials. The single contrast learned from the *real* burst missed even the pure blackbody in 1,500 trials. Its expected score decreases as that component is added. The difference matters when moving a trained test between populations. These checks fix the reference synchrotron spectrum, alternative, response, and estimated background.

**A limit on any test using these energy counts.** After the frozen observational test, I checked whether a better algorithm could recover the simulated 15% component. I reinstated all 104 selected native NaI channels and 107 native BGO channels, with the full early-window count budget of about 8,059 net source counts. I constructed an all-synchrotron competitor by fitting nonnegative weights, then reintegrated its components independently. At nominal response its critical energies are near 125, 127, 451 and 459 keV. Its *expected counts* closely match those of the source with a 15% thermal component, including the change of detector sensitivity across the band.

For independent Poisson channels let A be the thermal-containing alternative and N this particular all-synchrotron explanation. Define D = Σ [Aᵢ log(Aᵢ/Nᵢ) − Aᵢ + Nᵢ] for their on-source count means, with identical background under each hypothesis. A decision rule turns the entire count vector into one bit. Processing data in this way cannot increase relative entropy. A rule with false-positive probability at most 0.05 under N and detection probability p ≥ 0.05 must therefore satisfy

    p log(p/0.05) + (1−p) log[(1−p)/0.95] ≤ D.

A valid test against the whole synchrotron family must control false positives for this particular competitor. Exhibiting just one close competitor is sufficient. The rule may know the background perfectly and use both halves of the data. Conditional on these means and responses, the argument applies to *any* rule restricted to this time-integrated count vector. Changing the energy band, time resolution, source spectrum, backgrounds or instrument can change the result. [Data-processing inequality and hypothesis testing](https://ocw.mit.edu/courses/6-441-information-theory-spring-2016/pages/lecture-notes/)

| True thermal fraction in the simulation | Nominal D, nats | Upper bound on detection probability at 5% false positives | Necessary count multiplier for 80% power |
|---:|---:|---:|---:|
| 5% | 0.00096 | 5.98% | 1,993× |
| 15% | 0.03784 | 12.01% | 50.4× |
| 50% | 9.10 | 100% (uninformative) | Already above this information threshold |

The multiplier scales both source and background at fixed spectral shapes and signal-to-background ratio. It is a necessary condition, not an observing-time forecast. For the 15% case I also simulated the optimal likelihood-ratio comparison between the two *fully specified* spectra. Using 40,000 fresh trials of each hypothesis and a separate threshold-calibration sample, it flagged 1,943 all-synchrotron cases (4.86%) and 3,442 mixed cases (8.61%). Allowing the all-synchrotron competitor independent ±5% response changes in the native channels drops the mathematical ceiling to 8.79%. That stress model allows more calibration freedom than a smooth physical calibration curve. The primary 12.01% ceiling assumes nominal calibration.

This illustrates a potential methods contribution. A spectral test can return an explicit competing radiation model and a bound on how often the experiment could have distinguished it. That makes a null result interpretable for specified alternatives. Relative entropy and the use of synchrotron shape constraints are established. Priority for the combination, coverage of a broader burst population and robustness to calibration models still need evaluation. This burst supplies a worked example and an independent application with a zero lower bound. A second instrument has yet to verify the earlier result for GRB 090902B itself. [Earlier synchrotron shape analysis](https://arxiv.org/abs/1507.05589) · [Critique of spectral-width tests](https://doi.org/10.1051/0004-6361/201935140)

## Two rays through Eric’s stationary screen

The supplied equation solves for a spatial profile U. Turning it into a light-propagation prediction requires an optical coupling. I used the previous explicit nondispersive thin layer, whose local propagation factor is exp[iωKU(s)], where K = ad/c sets an optical delay per unit field. Take two separately observed copies of one wave packet crossing screen coordinates 0 and π/2. The difference of phases is ωKΔU, the added group-delay difference is KΔU, and the added carrier-frequency difference is exactly zero. Static emitters, receivers and screen, separate image paths, and a common clock convention are assumed. Ordinary geometric and gravitational delays are to be accounted for separately. An ordinary path-length difference produces the same phase and group delay.

Using Eric’s forcing with β = 0.06, ΔU is +0.059852 at M₀ = 1 and −0.061075 at M₀ = 0.25. Fourier propagation of a finite Gaussian packet reproduces both delays and preserves each carrier to numerical precision. The two crossing points are illustrative. The supplied equation gives neither their identification with particular black-hole images nor K in physical units. No timing signal in seconds or astrophysical line splitting follows without those inputs. A static frequency-dependent intensity filter could also alter the centroid of a broad spectrum, a different measurement from changing the frequency of a resolved carrier. *Screen law and assumptions (companion theory note, outside this observational release)* · *Numerical check (`ray_sheet_two_paths.json`, archived separately)*

A time-dependent control gives Eric a sharper comparison. For an achromatic slowly varying delay, write Eᵢ ∝ exp[−iω(t−τᵢ(t))]. The fractional difference in the two received frequencies is −d(τᴮ−τᴬ)/dt. Translating the same screen profile verifies the sign and magnitude numerically. Differential redshift and delay drift are already linked in lensing theory. The question for Eric’s Vaidya extension is whether it predicts a specific additional delay drift, with a normalization and time dependence distinguishable from ordinary lens evolution and source motion. That prediction is missing from the supplied stationary benchmark. [Lensing precedent](https://doi.org/10.1051/0004-6361/202038248) · *Two-path calculation (`ray_sheet_two_paths.py`, archived separately)*

## Reproduce

From the diagnostic directory, use Python with NumPy, SciPy, Astropy and Matplotlib. The first command verifies the seven public input products against their pinned SHA-256 hashes. The last command recomputes the screen experiment.

~~~sh
python scripts/fetch_spectral_inputs.py results/grb110731a/inputs.json /tmp/rct-grb-joint-110731
python scripts/grb110731a_joint.py /tmp/rct-grb-joint-110731 results/grb110731a/joint.json --plot results/grb110731a/detection_power.png
python ray_sheet_two_paths.py --output results/ray_sheet_two_paths.json
~~~

[Joint analysis code](scripts/grb110731a_joint.py) · [Source manifest](results/grb110731a/inputs.json)
