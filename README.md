# astro-anomalies

Adversarially vetted observational astrophysics anomalies, archive data-integrity audits, and reproducible sensitivity notes across **ESA *Gaia* DR4**, ***Spitzer*/IRAC (Sgr A\*)**, ***Fermi*/GBM & *Swift*/BAT**, and ***JWST* (NIRCam & MIRI)**.

Every candidate in this repository passes an explicit **hunt → multi-archive red-team → transparent kill log** workflow. Negative results, falsified candidates, calibration sensitivities, and third-party catalog attributions are published alongside surviving anomalies.

![Gaia DR4 Adversarially Vetted Discoveries](01-gaia-dr4-anomalies/figures/final_redteamed_discoveries.png)

## Repository Tracks

| Track | Scope | Highlight Result |
| :--- | :--- | :--- |
| **[`01-gaia-dr4-anomalies/`](01-gaia-dr4-anomalies/)** | ESA *Gaia* DR4 (2026-12-02) + ZTF DR22/23 + TESS + LAMOST DR7 + AllWISE + VSX + GAMS | **4 vetted surviving anomalies**: `370895959591587712` (3 eclipses in 10+ yr + 129 km/s RVS kurtosis 6.42), `5313528758879725952` (`HD 80211`, unlisted 88.45 d Be-star binary, BH vs. stripped donor), `6230424592033258752` (uncataloged `P=25.38 d` eccentric solar-twin EB), and `492374848954617856` (uncataloged gray-dust UXor dipper). Includes Research Note PDF/LaTeX, VSX packets, and a separately attributed folder of **GAMS-triaged dark-companion follow-up targets** (`arXiv:2612.15890`). |
| **[`02-spitzer-sgra-archive-audit/`](02-spitzer-sgra-archive-audit/)** | Harvard–CfA *Spitzer*/IRAC `2021_lc.txt` vs. Witzel et al. (2018) Table 3 | All **7,163** reference-pixel fluxes in `2021_lc.txt` match the **first native ~8.4 s samples** sequentially instead of 1-minute coadds, stretching 3.3 hr across 24 hr and inflating 1-min reference increment RMS by **2.17–2.41×**. Full reproducible audit script and synchronized CSVs included. |
| **[`03-methods-and-sensitivity-notes/`](03-methods-and-sensitivity-notes/)** | *Fermi*/GBM, *Swift*/BAT, *JWST* NIRCam & MIRI | Detector-space lower bound outside classical synchrotron (**5.18%** nominal / **1.49%** at ±5% on `GRB 090902B`; **0%** + KL power ceiling on `GRB 110731A`) and *JWST* Sgr A\* flare color/MIRI spectral-resolution bounds (**≤0.75%** interior difference for `Δα=0.4`, crediting Yusef-Zadeh+2025 & von Fellenberg+2025). |

## Adversarial Red-Team Kill Log (Track 01)

False positives and already-triaged targets are explicitly separated so observers do not duplicate effort or chase artifacts:

- **`Gaia DR4 4043644948253598720`** (apparent Nov 2017 bulge microlensing peak) → **KILLED**: `0.01"` match to `OGLE-2017-BLG-1495` / `KMT-2017-BLG-1541` / `MOA-2017-BLG-493`.
- **`Gaia DR4 5205829602066521472`** (`TYC 9222-01825-1`) → **DOWNGRADED**: eccentric twin-F EB (`P = 19.0445 d`) already flagged by TESS-SPOC DVT.
- **`Gaia DR4 1507664470155950464`** → **DOWNGRADED**: `P = 2547 d >` baseline (`0.77` cycles), missed DR3 `Acceleration7`, `7×` GSP-Phot `A_G` overestimate.
- **`3557553645007308800`, `2852194430161948544`, `4274206214370247936`, `838400126104355456`, `1328877935244212608`** → **ATTRIBUTED TO GAMS DR4** ([Shahaf, El-Badry, Mazeh et al. 2026, arXiv:2612.15890](https://arxiv.org/abs/2612.15890)). See [`01-gaia-dr4-anomalies/gams-triaged-dark-companions/`](01-gaia-dr4-anomalies/gams-triaged-dark-companions/) for archival cross-matches and 2027–2029 RV follow-up ephemerides for the individually unstudied targets (`838400126104355456`, `1328877935244212608`, `3557553645007308800`).

## Integrity & Reproducibility
- Checksums for all repository files: [`SHA256SUMS.txt`](SHA256SUMS.txt).
- All scripts use relative paths, fixed random seeds, and public astronomical archives (no private data or raw multi-GB FITS blobs).
- Related theoretical general-relativity notes live separately in `Redshift-Curvature-Theory` (if published).

## Attribution & Key Citations
- **ESA *Gaia* Collaboration** — Data Release 4 (2026-12-02).
- **Shahaf, S., El-Badry, K., Mazeh, T., et al. (2026)** — *GAMS DR4*, [arXiv:2612.15890](https://arxiv.org/abs/2612.15890).
- **Witzel, G., et al. (2018, 2021)** — *Spitzer*/IRAC Sgr A\* archive (`J/ApJ/863/15/table3`; CfA `2021_lc.txt`).
- **Yusef-Zadeh, F., et al. (2025)** — *JWST*/NIRCam Sgr A\* flares ([arXiv:2501.04096](https://arxiv.org/html/2501.04096)).
- **von Fellenberg, S., et al. (2025)** & **Michail, J., et al. (2025)** — *JWST*/MIRI Sgr A\* flare ([arXiv:2501.07415](https://arxiv.org/html/2501.07415v1), [arXiv:2511.14836](https://arxiv.org/abs/2511.14836)).

## Author & License
**Aryan Singh** — School of Physical Sciences, The Open University (`aryan.s.shisodiya@gmail.com`)  
Licensed under the [MIT License](LICENSE).
