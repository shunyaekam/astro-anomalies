# Track 03 — Observational Methods & Sensitivity Notes

Two self-contained observational methods and sensitivity studies using public high-energy and infrared archives, written with explicit calibration budgets, held-out cross-validation, and conservative null-result reporting.

## 1. [`detector-space-synchrotron/`](detector-space-synchrotron/) — Detector-Space Synchrotron Family Bounds (`GRB 090902B` & `GRB 110731A`)
- **Question:** What lower bound can real detector counts place on the fraction of source counts outside *any* positive mixture of classical, optically thin, angle-integrated ultrarelativistic synchrotron spectra after folding through instrument responses?
- **Key results:**
  - **`GRB 090902B`** ([`DETECTOR_SPACE_SYNCHROTRON_TEST.md`](detector-space-synchrotron/DETECTOR_SPACE_SYNCHROTRON_TEST.md)): **5.18%** one-sided 95% lower bound on early held-out Fermi GBM source counts outside the synchrotron family at nominal response (**4.43%** at ±20% BGO/NaI cross-normalization; **1.49%** under independent ±5% per-group perturbations; **0%** at ±10%). Only positive lower bound among 7 usable bursts in the Yu et al. sample.
  - **`GRB 110731A`** ([`GRB110731A_TRANSFER_AND_TWO_PATH_TEST.md`](detector-space-synchrotron/GRB110731A_TRANSFER_AND_TWO_PATH_TEST.md)): Joint Fermi GBM + Swift BAT transfer test yields **0%** lower bound in both instruments, paired with a data-processing-inequality (KL-divergence) power ceiling showing why a simulated 15% thermal component has only **12.0%** max detection probability at 5% false positives under the early GBM count budget.
- Includes Python scripts (`scripts/`), pinned input manifests, and compact JSON/TXT/PNG outputs (`results/gbm_spectra/`, `results/grb110731a/`).

## 2. [`jwst-sgra-sensitivity/`](jwst-sgra-sensitivity/) — JWST Sgr A\* Flare Color & MIRI Resolution Sensitivity Notes
- Credits **Yusef-Zadeh et al. (2025, [arXiv:2501.04096](https://arxiv.org/html/2501.04096))** (NIRCam 2.1/4.8 µm campaign) and **von Fellenberg et al. (2025, [arXiv:2501.07415](https://arxiv.org/html/2501.07415v1))** / **Michail et al. (2025, [arXiv:2511.14836](https://arxiv.org/abs/2511.14836))** (MIRI four-band flare).
- **Key results:**
  - **NIRCam 2.1 vs. 4.8 µm** ([`SGRA_WEBB_FLARE_COLOR_TEST.md`](jwst-sgra-sensitivity/SGRA_WEBB_FLARE_COLOR_TEST.md), [`SGRA_WEBB_FLARE_VALIDATION.md`](jwst-sgra-sensitivity/SGRA_WEBB_FLARE_VALIDATION.md)): Held-out whole-episode validation across six two-band visits shows curvature relative to a fixed color on four bright visits, while support for a *sharp* vs. *smooth* transition depends on visit and brightness support (e.g., March 21, 2024 favors smooth; April 16, 2023 favors sharp; April 7, 2024 in-range overlap collapses to 0.2%).
  - **MIRI 5.3–19.3 µm** ([`SGRA_MIRI_SPECTRAL_RESOLUTION.md`](jwst-sgra-sensitivity/SGRA_MIRI_SPECTRAL_RESOLUTION.md)): Constructive inequality bounding the difference between a continuously tilting power law (`Δα = 0.4`) and a convex mixture of two fixed slopes to **≤ 0.74%–0.75%** at 8.1 and 12.5 µm (~`0.98σ` idealized separation across the 50-minute 2024 April 6 flare).
- Includes Python scripts (`scripts/`) and compact CSV/PNG outputs (`results/sgra_miri/`, `results/sgra_jwst/validation/`).
