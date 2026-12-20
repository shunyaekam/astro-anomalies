# Track 01 — Adversarially Vetted Gaia DR4 Anomalies

Open, reproducible data, figures, AAVSO VSX submission packets, and a Research Note preprint documenting **four multi-archive verified stellar and binary anomalies** mined from **ESA *Gaia* Data Release 4** (released December 2, 2026) via an explicit **Hunt + Adversarial Red-Team** protocol, plus a clearly attributed companion folder of **GAMS-triaged dark-companion follow-up targets** ([Shahaf, El-Badry, Mazeh et al. 2026, arXiv:2612.15890](https://arxiv.org/abs/2612.15890)).

![Gaia DR4 Adversarially Vetted Discoveries](figures/final_redteamed_discoveries.png)

## Four Vetted Surviving Discoveries

| Priority | Gaia DR4 `source_id` | Alt. ID | RA, Dec (ICRS) | `G` (mag) | Summary |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **#1** | `370895959591587712` | `TIC 259103219` / `LAMOST J010400.86+393716.8` | `16.00367, +39.62133` | `13.58` | **3 eclipses in 10+ years** (Gaia + 4,520 ZTF epochs + 0 in 75.8 d TESS) ruling out all circular periods in `[0.4, 1600] d` (`P = 549.98 d` or `1649.95 d`) **+ `129 km/s` DR4 RVS range (`kurtosis = 6.42`)**. Compact eclipsing hierarchical triple or eccentric massive companion. |
| **#2** | `5313528758879725952` | `HD 80211` / `SS 201` / `TIC 391711241` | `139.15593, -50.93550` | `10.04` | **Unlisted `88.45 d` Be-star binary (`25.9σ`)** missed by `bh_two_body_orbit` and GAMS (`arXiv:2612.15890`), independently matched by RVS (`σ = 37.9` vs `33.6 km/s`) with strong AllWISE Be-disk excess (`K - W4 = +1.64`). Bright `G=10.0` **LB-1 / HR 6819** twin: 1 high-res spectrum settles `5.5 M☉` BH vs. stripped donor. |
| **#3** | `6230424592033258752` | `TIC 309517678` | `223.18589, -23.02598` | `14.01` | **Uncataloged eccentric (`e >= 0.43`) solar-twin EB**: 16/16 Gaia + ZTF + TESS eclipses locked to **`P = 25.37977 d`**, `T0 = BJD 2458601.0321`, `φ_sec = 0.227` (`|e cos ω| = 0.428`). |
| **#4** | `492374848954617856` | `UCAC4 782-008623` / `TIC 376303933` | `45.45642, +66.22142` | `14.65` | **Uncataloged non-periodic UXor dusty-disk dipper** (`W4 = 4.85`, `W1-W4 = +5.22`), ~10 ZTF dips + 27-min real-time Gaia/ZTF overlap + large-grain gray reddening in both surveys. *(Static IR YSO in Marton+16/19; variability never cataloged.)* |

## Contents
- [`paper/gaia_dr4_anomalies_rnaas.pdf`](paper/gaia_dr4_anomalies_rnaas.pdf) (+ [`.tex`](paper/gaia_dr4_anomalies_rnaas.tex)) — Concise Research Note preprint.
- [`figures/`](figures/) — 4-panel summary figure + 3 individual AAVSO VSX diagnostic plots.
- [`vsx_submissions/VSX_SUBMISSION_PACKETS.md`](vsx_submissions/VSX_SUBMISSION_PACKETS.md) — Ready-to-submit AAVSO VSX packets.
- [`data/`](data/) — Gaia DR4 DataLink epoch CSVs, ZTF DR22/23 CSVs, and DR4 NSS orbit/mass tables.
- [`gams-triaged-dark-companions/`](gams-triaged-dark-companions/) — Verified cross-matches & RV ephemerides for `838400126104355456`, `1328877935244212608`, and `3557553645007308800` (**explicitly crediting GAMS DR4, `arXiv:2612.15890`**).

## Note on GAMS DR4 Attribution
Three dark compact-object candidates (`3557553645007308800`, `2852194430161948544`, `4274206214370247936`) plus the Dec 17 follow-up pair (`838400126104355456`, `1328877935244212608`) were auto-triaged in **GAMS DR4** (Shahaf, El-Badry, Mazeh et al. 2026, `arXiv:2612.15890`). Full attribution is recorded in [`gams-triaged-dark-companions/README.md`](gams-triaged-dark-companions/README.md) and in the preprint.
