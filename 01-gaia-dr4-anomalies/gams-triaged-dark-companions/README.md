# GAMS-Triaged Gaia DR4 Dark-Companion Follow-Up Targets

> **Attribution:** All three astrometric binaries in this folder are **credited to the GAMS DR4 automated catalog triage** of Shahaf, El-Badry, Mazeh et al. (December 2026, [arXiv:2612.15890](https://arxiv.org/abs/2612.15890)). They are **not** claimed as independent primary discoveries. They are documented here because they remain **individually unstudied high-priority radial-velocity (RV) follow-up targets**, paired with archival CDS VizieR cross-matches and explicit 2027–2029 observing windows.

## Target Summary

| Gaia DR4 `source_id` | Sky / Population | `P` (d) | `e` | `i` (deg) | `M1` (`M☉`) | `M2` (`M☉`) | Sig. | Archival Context & Follow-Up Window |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`838400126104355456`** | Ursa Major halo subdwarf (`[M/H] = -1.08`, `v_tan = 127 km/s`) | `384.71 ± 1.22` | `0.383 ± 0.050` | `113.6 ± 1.8` | `0.62` | `1.45` (`1.27–1.66`) | `23.8σ` | SDSS DR16 (`g=16.69`), AllWISE (`J-K=0.48`), zero GALEX/LAMOST match. **Prime Apr–Aug 2027 RV window:** max `+23.3 km/s` (`2027-04-23`) to min `-31.1 km/s` (`2027-08-08`), **`ΔRV = 54.3 km/s`**. |
| **`1328877935244212608`** | Hercules K6V (`Teff = 4304 K`, `[M/H] = +0.17`) | `904.71 ± 4.23` | `0.639 ± 0.038` | `135.2 ± 2.7` | `0.59` | `1.45` (`1.35–1.58`) | `30.5σ` | **2 archival LAMOST DR7 LRS spectra** (`V/156/dr7lrs`), SDSS DR16 (`g=18.19`), AllWISE (`J-K=0.89`), zero GALEX match. **2028–2029 RV window:** min `-9.0 km/s` (`2028-06-09`) to max `+28.9 km/s` (`2029-01-09`), **`ΔRV = 37.9 km/s`**. |
| **`3557553645007308800`** | Halo turnoff star (`[M/H] = -1.75`, `v_tan = 193 km/s`) | `1021.25 ± 2.45` | `0.548 ± 0.015` | `100.3 ± 0.3` | `0.76` | `1.37` (`1.31–1.43`) | `82.5σ` | Exceptionally clean `1.96`-cycle orbit (`gof = -0.74`, `tuwe = 0.95`, DR4 NSS rows in `../data/gaia_nss_two_body_orbit.csv` & `../data/gaia_nss_masses.csv`). Double main-sequence inner triple is excluded by the ~12 Gyr halo turnoff mass (`~0.76 M☉`), leaving a single compact remnant (`NS` or massive `WD` / double-WD). |

## Files
- [`gaia_dr4_dark_companions_verified.json`](gaia_dr4_dark_companions_verified.json) — Verified Gaia DR4 astrometric/mass/RVS parameters, archival CDS VizieR cross-matches (SDSS DR16, AllWISE, LAMOST DR7 LRS, GALEX AIS) with SHA-256 query receipts, and 2027–2029 RV extrema ephemerides for `1328877935244212608` and `838400126104355456`. *(Sanitized prior to publication: ephemeral tunnel URL removed.)*
- Rows for `3557553645007308800` (alongside `5313528758879725952`, `2852194430161948544`, `4274206214370247936`, and downgraded `1507664470155950464`) are archived in [`../data/gaia_nss_two_body_orbit.csv`](../data/gaia_nss_two_body_orbit.csv) and [`../data/gaia_nss_masses.csv`](../data/gaia_nss_masses.csv).

## Citation
If using these target lists or ephemerides, please cite:
- Shahaf, S., El-Badry, K., Mazeh, T., et al. (2026), *GAMS DR4: A Catalog of Gaia DR4 Astrometric Multiple Systems*, [arXiv:2612.15890](https://arxiv.org/abs/2612.15890).
- ESA *Gaia* Collaboration, Data Release 4 (2026-12-02).
