# Track 02 — Spitzer Sgr A\* Reference-Photometry Archive Audit

A reproducible data-integrity audit of the public Harvard–Smithsonian IRAC campaign archive file [`2021_lc.txt`](https://lweb.cfa.harvard.edu/irac/gc/2021_lc.txt) (associated with Witzel et al. 2021) compared against Witzel et al. (2018) Table 3 (`J/ApJ/863/15/table3`, DOI [`10.26093/cds/vizier.18630015`](https://doi.org/10.26093/cds/vizier.18630015)).

## Key Finding
All **7,163** reference-pixel fluxes in `2021_lc.txt` reproduce, in exact sequential order and to every displayed digit, the **first 1,401–1,441 native ~8.398 s samples** of each of the five corresponding 2014–2017 Spitzer visits—even though the rows are labeled with **1-minute bin centers** spanning **23.4–24.1 hours**.

| Spitzer Visit | Exact Sequential Matches | True Last Sample Elapsed (min) | Row Label Elapsed (min) |
| :--- | :---: | :---: | :---: |
| 2014-06-17 | 1,401 / 1,401 | 196.02 | 1,403.50 |
| 2016-07-12 | 1,441 / 1,441 | 201.62 | 1,443.50 |
| 2016-07-18 | 1,441 / 1,441 | 201.62 | 1,443.50 |
| 2017-07-15 | 1,440 / 1,440 | 201.48 | 1,442.50 |
| 2017-07-25 | 1,440 / 1,440 | 201.48 | 1,442.50 |

- **RMS inflation:** One-minute reference increments in `2021_lc.txt` have **2.17–2.41×** the RMS of the true 1-minute reference coadds computed on the 2018 HMJD clock.
- **Target–reference correlation:** Synchronizing the reference frames to the reconstructed target coadds restores modest positive minute-to-minute Pearson correlations in both 2017 visits (**+0.013 → +0.109** on July 15; **−0.009 → +0.091** on July 25).
- **Scope:** This audit applies specifically to the **campaign-hosted companion file `2021_lc.txt`**; the impact (if any) on the published astrophysics of Witzel et al. (2021) is untested.

![Spitzer Sgr A* archive audit summary](results/sgra_archive/archive_findings.png)

## Contents
- [`SGRA_SPITZER_ARCHIVE_AUDIT.md`](SGRA_SPITZER_ARCHIVE_AUDIT.md) — Full audit report, echo-search provenance, SHA-256 download fingerprints, and reproduction commands.
- [`sgra_reference_audit.py`](sgra_reference_audit.py) — Reproducible sequential-match & frame-membership reconstruction script.
- [`sgra_archive_echo.py`](sgra_archive_echo.py), [`sgra_archive_plot.py`](sgra_archive_plot.py) — Echo-search null/injection pipeline and summary plotting script.
- [`results/sgra_archive/`](results/sgra_archive/) — Compact CSV outputs including `release_match.csv`, `reference_audit.csv`, `reference_reconstruction_summary.csv`, `synchronized_light_curves.csv`, `search_summary.csv`, `injection_recovery.csv`, and `archive_findings.png`.

## Quick Reproduce
```bash
mkdir -p data/sgra_archive
curl -fL 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/863/15/table3&-out.max=unlimited' -o data/sgra_archive/witzel2018_table3.tsv
curl -fL 'https://lweb.cfa.harvard.edu/irac/gc/2021_lc.txt' -o data/sgra_archive/witzel2021_lc.txt
curl -fL 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/931/7&-out.max=unlimited' -o data/sgra_archive/boyce2022.tsv
python sgra_reference_audit.py --output results/sgra_archive/reference_audit.csv
```
