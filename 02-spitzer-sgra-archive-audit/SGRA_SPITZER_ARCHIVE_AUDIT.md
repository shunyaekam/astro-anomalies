# A timing mismatch in the public Spitzer reference photometry of Sagittarius A*

## Finding

The Harvard–Smithsonian campaign archive hosts a machine-readable light-curve file associated with Witzel et al. (2021). All **7,163** Spitzer reference fluxes in that file reproduce, in order and to every displayed digit, the **first native samples of each of the five corresponding visits** from Witzel et al. (2018). The older table samples every **8.398 seconds** at the median. The newer rows are labeled with **one-minute** bin centers and run across each visit. The first **3.27–3.36 hours** of reference measurements therefore appear to cover **23.39–24.06 hours**. The bin centers document the target coadds. The reference entries are unbinned samples at different times. [Campaign archive](https://lweb.cfa.harvard.edu/irac/gc/), [2021 machine-readable file](https://lweb.cfa.harvard.edu/irac/gc/2021_lc.txt), [2021 paper and Figure 2 cadence](https://arxiv.org/html/2011.09582), [2018 Table 3](https://doi.org/10.26093/cds/vizier.18630015).

| Spitzer visit | Exact reference matches | Last original reference sample (min) | Label on that row (min) |
| --- | ---: | ---: | ---: |
| 2014-06-17 | 1,401 / 1,401 | 196.02 | 1,403.50 |
| 2016-07-12 | 1,441 / 1,441 | 201.62 | 1,443.50 |
| 2016-07-18 | 1,441 / 1,441 | 201.62 | 1,443.50 |
| 2017-07-15 | 1,440 / 1,440 | 201.48 | 1,442.50 |
| 2017-07-25 | 1,440 / 1,440 | 201.48 | 1,442.50 |

For example, the 2014 June 17 reference value at minute 1.5 in the newer file is **0.000528 Jy**. It is the second measurement in the 2018 reference series, at HMJD **56825.7909130**, or **8.43 seconds** after the visit began. Averaging the corresponding reference frames over the minute used for the target gives **−0.000002143 Jy**. The output CSV retains the published values and supplies the actual sample time and synchronized coadd in separate columns. [Row-by-row evidence and reconstruction](results/sgra_archive/synchronized_light_curves.csv).

## Reconstruction and consequences

I inferred which native frames contributed to each published target average by matching contiguous, chronologically ordered groups of usually seven or eight frames. Each frame had to lie within one minute of the nominal bin center. The reconstruction allows partial bins at the edges and skips up to three consecutive frames. I used the fewest omitted samples per pointing block, then the smallest squared target error among tied paths. All 7,163 published target values can be reconstructed to within **0.86 µJy**, consistent with rounding in the two tables. Seven of ten pointing blocks have a unique minimum-omission solution under these constraints. The three remaining blocks have two each, so some bin memberships are inferred. The exact sequential reference match is independent of this reconstruction.

Synchronized coadds from the same frames restore modest positive correlations between minute-to-minute changes in the target and reference for both 2017 visits. The Pearson correlations averaged over the two pointing blocks go from **+0.013 to +0.109** on July 15 and **−0.009 to +0.091** on July 25. Binning both 2018 columns directly on the heliocentric clock gives the same 2017 result. The raw 8.4-second archive and 2-minute coadds show positive correlations in both 2017 visits. Capping the largest one percent of one-minute increments in each stream gives correlations of +0.085 and +0.087. The one-minute reference increments in the campaign file have **2.17–2.41 times** the RMS of the actual one-minute reference coadds formed on the 2018 clock. [Reconstruction summary](results/sgra_archive/reference_reconstruction_summary.csv), [cadence checks](results/sgra_archive/reference_audit.csv), [release comparison](results/sgra_archive/release_match.csv).

The 2018 paper used a reference pixel chosen to avoid Sgr A* and discussed roll, pointing and calibration effects. Its 2017 observations also used a different onboard telemetry mode. The observed coincidence with that mode leaves the cause of the shared variations open. The 2021 paper describes using native-cadence observations for much of its modeling. This audit identifies an issue in the **campaign-hosted companion reference column**. A separately hosted journal copy could not be checked because the publisher endpoint denied access. My literature search turned up no prior publication or correction documenting this exact row alignment. The impact on the 2021 paper’s astrophysical conclusions remains untested. [2018 instrument and reduction discussion](https://arxiv.org/html/1806.00479#S2.SS1), [2021 observational methods](https://arxiv.org/html/2011.09582).

## Why a search for light echoes found it

Light from one flare can travel along different paths around a black hole. A longer path could produce a delayed, fainter copy. The black hole’s intrinsic brightness has its own correlations, so an apparent repeat can also emerge from the source or the instrument. An aligned reference pixel provides a way to check for common instrumental variation. Published ray-tracing work predicts that realistic source variability can hide echoes even when they exist. [Cárdenas-Avendaño, Gammie & Lupsasca (2024)](https://arxiv.org/html/2406.04176).

I searched eight 2013–2017 visits at 4.5 µm and used two separate 2019 visits for a replication check. The 2018 table supplied **81,128** target/reference samples. Analysis used 80 continuous 128-minute windows in the main set and 12 in the 2019 set, or about 171 and 26 hours of usable windows. The 2019 tables provide target photometry. [Witzel et al. (2018) data](https://doi.org/10.26093/cds/vizier.18630015), [Boyce et al. (2022) data](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/931/7).

For a source light curve \(s(t)\), I tested a copy \(r\,s(t-\tau)\) added before measurement noise. Such a copy modulates the source power spectrum by \(1+r^2+2r\cos(2\pi f\tau)\). The search projected out changes in the smooth continuum’s amplitude, slope and noise normalization and scanned delays from 3 to 16 minutes in 0.25-minute steps. The quoted \(p\) values compare the largest score across each lag grid to 2,000 mock searches from that configuration. The simulations use fitted continua and real observing windows. The resulting probabilities are conditional on the fitted models. The robustness checks probe additional models, windows and a wider lag grid.

| Echo test | Best delay (min) | Global \(p\) within configuration |
| --- | ---: | ---: |
| Main one-minute search | 3.00 | 0.0925 |
| Thirty-second bins with white measurement noise | 3.00 | 0.0175 |
| Thirty-second bins with a wider 1.5–16 min search | 3.00 | 0.0210 |
| Thirty-second bins after cross-fitted reference subtraction | 3.00 | 0.0335 |
| Thirty-second bins with shifted windows | 3.00 | 0.2339 |
| Thirty-second bins with lognormal source simulations | 3.00 | 0.2494 |
| Thirty-second bins with reference-shaped measurement noise | 8.50 | 0.4983 |
| Independent 2019 visits | 4.25 | 0.1769 |

The three-minute candidate is sensitive to reasonable analysis choices and did not repeat at the same lag in 2019. The 2019 series are shorter, so that comparison has limited power. Regressing on the simultaneous reference alone leaves much of the 30-second candidate. The data do not establish that the timing mismatch caused it. The main echo search uses the original 2018 timestamps and photometry. [All echo results](results/sgra_archive/search_summary.csv).

I also injected known echoes into 350 simulations per lag and amplitude for the main analysis. A trial counted as recovered if the peak exceeded its global 5% threshold and lay within one minute of the injected lag. At a five-minute delay, recovery rose from **21%** for a 10% copy to **79%** for a 20% copy. At nine minutes, recovery was **52%** and **98%**, respectively. These are sensitivities for identical, time-invariant copies under the adopted source and noise model. An extended source can smear the copy out. More fundamentally, an arbitrary intrinsic power spectrum can absorb a propagation filter, so a single light curve can only constrain this model with assumptions about the source. [Injection results](results/sgra_archive/injection_recovery.csv).

## Reproduce

The tables are public. These commands run from the repository root and require Python 3.10 or newer with NumPy, SciPy and Matplotlib installed. The simulations use fixed seeds.

~~~bash
mkdir -p data/sgra_archive
curl -fL 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/863/15/table3&-out.max=unlimited' -o data/sgra_archive/witzel2018_table3.tsv
curl -fL 'https://lweb.cfa.harvard.edu/irac/gc/2021_lc.txt' -o data/sgra_archive/witzel2021_lc.txt
curl -fL 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/931/7&-out.max=unlimited' -o data/sgra_archive/boyce2022.tsv
python sgra_reference_audit.py --output results/sgra_archive/reference_audit.csv
python sgra_archive_echo.py --draws 2000 --output results/sgra_archive
python sgra_archive_plot.py results/sgra_archive
~~~

Download fingerprints for the analyzed copies are below. VizieR may regenerate service headers on retrieval.

| Snapshot | SHA-256 |
| --- | --- |
| 2018 Table 3 | fba33885bd34d1c06226dd129ea46d9f250f73afd772d5d508b939dce6dae38d |
| 2021 campaign export | ca5ea706a6d5481ecf383707ea8ee078668bedd8aeb8af6e631ce48afe255cc7 |
| 2019 Boyce tables | 120883cc5e302ff108d03ea81e3072cd7713d44de97d886a8b87aa71c4cb81ea |

[Summary figure](results/sgra_archive/archive_findings.png) · [Reference audit code](sgra_reference_audit.py) · [Echo search code](sgra_archive_echo.py)
