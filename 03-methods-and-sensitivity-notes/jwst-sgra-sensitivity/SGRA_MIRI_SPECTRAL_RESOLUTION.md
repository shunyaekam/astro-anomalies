# How many spectral shapes can the four-color Webb flare distinguish?

## Finding

For the 2024 April 6 Sagittarius A* flare, a continuously changing spectral slope and a positive mixture of two fixed slopes can produce essentially the same four-band observations. For a 0.4 change in spectral index, I constructed a mixture that matches both outer wavelengths exactly. Its fractional difference from the continuously tilting spectrum is bounded by 0.74% and 0.75% at the two inner bands. At the brightness of this event, the entire 50-minute flare supplies about one noise standard deviation of separation even in a comparison with known flux histories and independent measurement noise. This last number is an event-specific sensitivity estimate under explicit assumptions. The spectral approximation itself is an inequality.

The original studies established spectral evolution, fitted electron injection and cooling, and later obtained an absolute mid-infrared calibration. Their time evolution, millimeter measurements and physical priors supply additional information beyond the four instantaneous band fluxes examined here. Their first paper reports a relative change in index of approximately −0.4 ± 0.1. Superpositions of power laws and spectral component analysis have a substantial prior literature. The candidate contribution here is a quantitative limit for this observed flare coupled to withheld-band predictions, rather than the general observation that spectral mixtures are curved. [von Fellenberg et al., Paper I](https://arxiv.org/html/2501.07415v1) · [Michail et al., Paper II](https://arxiv.org/abs/2511.14836) · [Chluba, Hill and Abitbol on mixed spectra](https://arxiv.org/abs/1701.00274) · [Parker et al. on spectral component analysis](https://arxiv.org/abs/1411.4054).

## A constructive resolution limit

Take log frequency x measured from one end of an interval of length L. Write a positive mixture as M(x) = a exp(p x) + b exp(q x). For g = log M, its second derivative is w(1−w)(p−q)², where w is the fractional contribution of the first spectrum at x. Hence 0 ≤ g″ ≤ Δ²/4 with Δ = |p−q|. If h is the straight line joining the two endpoints of g, the linear interpolation error satisfies

    0 ≤ h(x) − g(x) ≤ Δ² x(L−x)/8 ≤ Δ²L²/32.

Conversely, start with any single power law whose slope lies between p and q. At x = 0, normalize its flux to one. At the far endpoint its flux lies between exp(pL) and exp(qL). Choosing the convex mixing weight that gives this endpoint also preserves unit flux at the first endpoint. Its spectrum everywhere in between obeys the bound above. Repeat independently at each time. All mixture weights remain nonnegative. A fixed positive spectral factor shared by all models cancels in the fractional comparison. Arbitrary fixed foreground extinction can therefore be present. Additive backgrounds must be subtracted or modeled.

For 5.3–19.3 μm, L = 1.29240. At Δ = 0.4, the maximum interior ratio excess of the single power law over its mixture is bounded by exp(Δ²L²/32)−1 = 0.839%. The bound is 0.739% at 8.1 μm and 0.748% at 12.5 μm. The code also verifies the bound directly for 101 intermediate slopes, 401 frequencies and four index spans. The quoted Δ is the reported *evolution* used to select two possible endpoint spectra. The data do not put this same bound on the separation of all possible physical components. The analysis approximates each band by its effective wavelength. Actual spectrally resolved channels and response integrations could support a different test.

### What that means at the measured flux

I used positive excursions above the preflare median as a proxy for the noiseless variable flux. At each sampled brightness I allowed the maximum fractional gap, a conservative upper envelope for this pair of unconstrained histories. The largest corresponding differences in the two interior bands were 0.021 and 0.023 mJy. Paper I's single-epoch RMS values are 0.097 and 0.309 mJy for these bands. For the 35 four-band measurements inside 0–50 minutes, adding the squared differences in units of these errors gives the following Euclidean distances after taking the square root.

| Chosen index span | Idealized separation envelope across the flare |
| ---: | ---: |
| 0.3 | 0.55 |
| 0.4 | 0.98 |
| 0.5 | 1.54 |
| 0.8 | 3.97 |

The second extraction gives 0.98 for the 0.4 case as well. These values assume the Table A1 variances and independent Gaussian errors across epochs and bands. Positive clipping, uncertain background, and using measured brightness introduce uncertainty in the plug-in envelope. The distances describe possible discrimination for a specified pair of spectra. They are neither detection significances nor universal upper limits on physical curvature. Coherent temporal predictions, sharp spectral features, independent absolute flux priors or polarization could supply information these models leave free. [Computed sensitivity table](results/sgra_miri/spectral_resolution.csv).

## A direct test on the observations

I recovered 82 simultaneous epochs at 5.3, 8.1, 12.5 and 19.3 μm from the original authors' Figure A3 vector paths. These are detrended, observed-band flux differences, on an approximate mJy scale from the plotted axes. All 214 comparison-pixel curves are available in the same figure (107, 57, 36 and 14 per band). Figure A4 also gives a second extraction from the 2D detector. Its plotted series includes two extra early integrations. The common cube curves matched after registering on the 82 shared samples with correlations above 0.999 in every band. Both extractions use the same event and photons. No new raw-detector reduction was performed. [Figure sources](https://arxiv.org/src/2501.07415v1) · [Recovered fluxes, centered per channel](results/sgra_miri/light_curves.csv).

For each consecutive 10-minute block of the flare, I withheld all its observations and a two-minute buffer from template fitting. Within the test block I used three simultaneous bands to predict the fourth. This measures spectral prediction conditional on the other bands. One model used a single fixed spectral shape and a positive brightness. The second used the mean colors of early and late bright periods and nonnegative weights. The third used a trained common shape, with a variable power-law tilt and amplitude. Both extractions used the same block definitions. The reference configuration used the preflare median background, reference-pixel noise weights, and the 10–28 and 32–50 minute intervals to learn the two stationary shapes. Pulse windows were chosen retrospectively; this is exploratory cross-validation.

| Withheld band | One fixed shape | Two fixed shapes | One shape with variable slope |
| ---: | ---: | ---: | ---: |
| 5.3 μm | 0.195 | 0.077 | 0.071 |
| 8.1 μm | 0.204 | 0.073 | 0.057 |
| 12.5 μm | 0.444 | 0.124 | 0.103 |
| 19.3 μm | 0.941 | 0.387 | 0.401 |

Values are held-out RMSE in observed mJy. The two-template model reduces error by 59–72% across the four cube bands and 36–59% using the direct detector extraction and the same reference weighting. The two flexible models exchange wins across bands, baselines, weights and training windows. With weights estimated on the target outside the flare, the two-template improvement over a fixed shape is especially sensitive at 8.1 μm. These scores do not identify one or two electron populations. [Errors for every band, time block and setting](results/sgra_miri/positive_templates.csv) · [Summary figure](results/sgra_miri/spectral_resolution.png).

## Checks for a third spectral shape and a fixed path delay

After removing a constant background, variations from at most two fixed spectra occupy a plane in four-band flux space. I tested the size of the departure from that plane using the third singular value, after scaling each band by noise. Simulations added either complete reference-pixel traces drawn independently across channels or synchronized blocks drawn from the target before minute 0 and after minute 55. The second method retains cross-band covariance and can also include residual source variability. Reference pixels have different brightnesses and lack a shared spatial identity across channels. I repeated the test with a free linear drift in every band. In every setting with either extraction the rank-two simulations commonly produced larger departures than observed (estimated fractions 0.78–1.00, 4,000 draws per setting). The test for rank one was sensitive to noise choice, even though the point predictions favor changing color under the main settings.

To test power I injected a third pulse of five-minute Gaussian standard deviation along the measured third spectral direction. This particular direction changes the 19.3 μm band most. Using synchronized eight-integration background blocks and the cube extraction, a pulse of three scaled noise units, about 1.69 mJy in that band, was detected in 89–91% of trials at the two peak times tested. With whole reference traces, detection at the same amplitude was 7–9%. Raising it to eight units, about 4.50 mJy, gave 90–96% recovery for the reference-trace calibration. These are sensitivity examples for a specified pulse and noise distribution. They are not limits for all third components. [Rank checks](results/sgra_miri/rank_tests.csv) · [Pulse recoveries](results/sgra_miri/third_shape_recovery.csv).

For the ray-path question I allowed two fixed paths to have arbitrary fixed band responses to one scalar source history. In this phenomenological model Y(t) = A s(t) + B s(t−τ) + background. The concatenated row [Y(t),Y(t−τ)] then has at most three varying temporal coefficients: s(t), s(t−τ), s(t−2τ). A centered time-by-eight matrix therefore has rank at most three at the correct lag. This is a necessary condition, and many unrelated smooth light curves pass it. In achromatic geometric optics with a fixed power-law source the two band-response vectors can even be proportional.

I applied the test at 14 integer cadence lags from 1.43 to 20.07 minutes. For each lag, the fourth singular value was compared with a conservative 95th-percentile empirical threshold for the noise operator norm, justified by the singular-value perturbation bound. The observed value never reached half that threshold (maximum ratio 0.424). This test yields no identifiable light-path delay. Temporal variation in magnification, extended source structure, wavelength-dependent intrinsic emission delays and sub-cadence lags are outside this check. [Lag diagnostics](results/sgra_miri/delay_screen.csv).

## Scientific scope and reproduction

The practically reusable result is a wavelength-and-precision calculation that can be evaluated before interpreting a color change or planning observations. A search of the Sgr A* flare literature found the original spectral-evolution and cooling analyses, the absolute spectral calibration follow-up, and earlier spectral-component precedents. I did not locate this specific constructive bound evaluated for this flare or the particular withheld-band comparison. That search is not a priority determination. A short methods paper could make a stronger case by evaluating the bound on independent events with different frequency spans and propagating full spectral-response and noise covariance. This single event gives no evidence for a curvature-induced loss of photon energy.

Run from the repository root with Python, NumPy, SciPy, matplotlib and PyMuPDF. Rank simulations use fixed seeds; the archive safety checks extract only the named vector streams in memory.

~~~bash
curl -fL https://arxiv.org/src/2501.07415v1 -o /tmp/rct-miri-source.tgz
python scripts/sgra_miri_rank.py /tmp/rct-miri-source.tgz results/sgra_miri
python scripts/sgra_miri_templates.py /tmp/rct-miri-source.tgz results/sgra_miri/positive_templates.csv
python scripts/sgra_miri_delay.py /tmp/rct-miri-source.tgz results/sgra_miri/delay_screen.csv
python scripts/sgra_miri_resolution.py results/sgra_miri
~~~
