# TWPD Thesis Logbook

## 2026-12-18 — Phase 1: Core Analytical TWPD Model, MNA Cross-Check, Unit Tests & Validation Gates

### What was built
Created the Phase 1 MATLAB codebase under `twpd_matlab/` (executed with MATLAB R2026b Update 3 at `E:\Software\Matlab\bin\matlab.exe`):
- **Setup & Parameters (`twpd_matlab/params/`):** `setup_paths.m`, `param_wu_m1V.m`, `param_wu_m4V.m`, `param_fu_m3V.m`, `param_wei_m3V.m`, `platform_wu.m`, `platform_fu.m`, `platform_wei.m` (all SI units).
- **Core Model (`twpd_matlab/src/core/`):**
  - `pd_unit.m`: Ge/Si PD small-signal Norton model (Wu 2018 Eqs. 1–3, Lee 2016) in DC-safe admittance form.
  - `cpw_shunt.m`: SOI CPW conformal-mapping + partial-capacitance shunt admittance (Wu Eqs. 4–11, Yu & Bogaerts 2012) with closed-form `k'^2` and overflow-free `logsinh` for `k -> 1`.
  - `cpw_series_heinrich.m`: Heinrich 1993 closed-form frequency-dependent `R(f) + jwL(f)` with Eq. (13) validity guards (`Wg > W`, `t < 4.5*W`).
  - `cpw_line.m`, `tl_M.m`, `inductor_M.m`, `mohan_spiral_L.m`, `twpd_metrics.m`, `twpd_solve.m` (vectorized transfer-matrix + superposition solver).
- **Independent Check (`twpd_matlab/src/check/`):** `twpd_mna.m` (full nodal admittance matrix `Y_node*V = J` with 2-port TL Y-matrices, PD Norton branches, and pi-model inductor).
- **Unit Tests (`twpd_matlab/tests/`):** 6 `matlab.unittest.TestCase` suites (17 test methods total).
- **Validation (`twpd_matlab/validation/`):** `gate0_single_pd.m`, `gate1_wu.m`, `gate2_fu.m`, `gate3_wei.m`, `run_all_gates.m`, saving `results/validation_gates.mat` and `figs/validation_gates_overview.pdf` / `.png`.

### Key verification & physics findings
1. **Heinrich 1993 continuity fix:** Caught and fixed a transcription bug in the `tH <= s/2` branch of `FLc` and `FLg` (`1.5*pc1^2` -> `1.5*pc1` and `1.5*(a/b)*pc1^2` -> `1.5*(a/b)*pc1`), restoring exact `1e-16` continuity at `tH = s/2`, `0.01%` agreement with numerical Wheeler differentiation of `F0`, and `R(100 GHz) = 6590.95 Ohm/m` on Heinrich Fig. 4.
2. **Speed & MNA verification:**
   - **Unit tests:** 17 / 17 passed (`runtests('tests')`).
   - **MNA cross-check:** max `|delta|` between `twpd_solve` and `twpd_mna` across Wu/Fu/Wei topologies is **`1.578e-12 dB`** (limit `< 0.01 dB`).
   - **Runtime:** **`2.257 ms`** average per `twpd_solve` call (1000 frequency points, N=4), below the `< 5 ms` target.
3. **Gate 0A (`C_pad` in Lee 2016):** Lee 2016 p. 3 explicitly includes `C_pad = 4.35 fF` across the 50 Ohm load for stand-alone PD measurements (`31.73 GHz`, `-0.83%` at -1 V; `41.37 GHz`, `+3.44%` at -4 V — both PASS ±5%). Bare (no-`C_pad`) values are `32.48` and `42.53 GHz`.
4. **Gate 0C (Wei Fig. 2):** Literal `param_wei_m3V` gives `52.60 GHz` (`-2.77 dB` at 50 GHz), matching the solid fitted curve in Wei Fig. 2 (which crosses -3 dB near ~52.5 GHz while the noisy measured curve hits 50 GHz).
5. **Gate 2B_per (Fu N=8 periodic):** Fu 2023 did not state `delta0` for the periodic reference array. With `delta0 = 25 um` it gives `27.41 GHz` (`-11.59%` vs 31 GHz); sweeping `delta0` gives `26.00 GHz` (`0 um`), `27.41 GHz` (`25 um`), and `30.80 GHz` (`75 um`). Both GA-optimized gates pass cleanly (`2A_ga`: `56.42` vs `56.00 GHz`, `+0.76%`; `2B_ga`: `37.74` vs `39.00 GHz`, `-3.24%`).
6. **Gate 3 (Wei 2022):** With literal `param_wei_m3V` (`Cj = 19 fF` from stand-alone Fig. 2 fit), 4 PDs in parallel have too much capacitance to peak to 41 GHz with `220 pH` (`3A_noL = 23.20 GHz`, `3A_L = 29.46 GHz`, `3B_noL = 13.87 GHz`, `3B_L = 17.08 GHz`). Using the de-embedded imec iSiPP50G PDK unit PD (`param_fu_m3V`, `Cj = 12 fF`, same foundry and group) with `Qind = 30, Cp = 0` reproduces Wei Table 1 closely: `3A_noL = 26.10 GHz` (`-3.32%`), `3A_L = 37.34 GHz` (`-8.92%`), `3B_noL = 16.16 GHz` (`+0.99%`), `3B_L = 22.12 GHz` (`-11.53%`).

### Validation Gate Summary (2026-12-18)

| Gate | Description | Target (GHz) | Sim (0.1 GHz ref) | Sim (1 GHz ref) | Err (%) | Tol (%) | Status |
|---|---|---:|---:|---:|---:|---:|---|
| 0A_1 | Wu -1V single PD (50 Ohm+Cpad) | 32.00 | 31.73 | 32.36 | -0.83 | 5.0 | PASS |
| 0A_4 | Wu -4V single PD (50 Ohm+Cpad) | 40.00 | 41.37 | 41.49 | +3.44 | 5.0 | PASS |
| 0B_50 | Fu -3V single PD (50 Ohm) | 50.00 | 48.85 | 50.18 | -2.31 | 5.0 | PASS |
| 0B_25 | Fu -3V single PD (25 Ohm) | 60.00 | 59.25 | 61.09 | -1.25 | 5.0 | PASS |
| 0C | Wei -3V single PD (50 Ohm) | 50.00 | 52.60 | 52.64 | +5.21 | 5.0 | FAIL (matches Wei Fig. 2 fit) |
| 1A | Wu N=4 per 25um, open, -1V | 19.40 | 19.27 | 19.66 | -0.67 | 5.0 | PASS |
| 1B | Wu N=4 per 25um, 50 Ohm, -1V | 26.50 | 26.42 | 26.93 | -0.30 | 5.0 | PASS |
| 1C | Wu N=4 aper 25/50/400, open | 25.70 | 25.09 | 25.33 | -2.36 | 5.0 | PASS |
| 1D | Wu N=4 rev 400/50/25, open | 18.40 | 18.06 | 18.42 | -1.85 | 5.0 | PASS |
| 1E | Wu N=4 aper 25/50/400, -4V | 32.30 | 32.05 | 32.07 | -0.78 | 5.0 | PASS |
| 1F | Wu N=4 aper + opt delay | 26.20 | 25.44 | 25.75 | -2.89 | 5.0 | PASS |
| 1G_5o | Wu N=5 per 25um, open | 17.00 | 16.91 | 17.26 | -0.54 | 5.0 | PASS |
| 1G_6o | Wu N=6 per 25um, open | 15.20 | 15.05 | 15.37 | -0.97 | 5.0 | PASS |
| 1G_5t | Wu N=5 per 25um, 50 Ohm | 24.30 | 24.17 | 24.64 | -0.52 | 5.0 | PASS |
| 1G_6t | Wu N=6 per 25um, 50 Ohm | 22.40 | 22.26 | 22.70 | -0.61 | 5.0 | PASS |
| 1H_5 | Wu N=5 aper 25/35/50/375, open | 22.30 | 21.94 | 22.16 | -1.64 | 5.0 | PASS |
| 1H_6 | Wu N=6 aper 25/30/35/50/400 | 19.80 | 19.44 | 19.63 | -1.83 | 5.0 | PASS |
| 2A_per | Fu N=4 per 25um (delta0=25) | 41.00 | 39.64 | 40.67 | -3.32 | 5.0 | PASS |
| 2A_ga | Fu N=4 GA aper (delta0=390) | 56.00 | 56.42 | 56.87 | +0.76 | 5.0 | PASS |
| 2B_per | Fu N=8 per 25um (delta0=25) | 31.00 | 27.41 | 28.14 | -11.59 | 5.0 | FAIL (30.80 GHz at d0=75um) |
| 2B_ga | Fu N=8 GA aper (delta0=389) | 39.00 | 37.74 | 38.05 | -3.24 | 5.0 | PASS |
| 3A_noL | Wei N=4 open, no L (lit / PDK) | 27.00 | 23.20 / 26.10 | 23.24 / — | -14.08 / -3.32 | 10.0 | FAIL (lit) / PASS (PDK) |
| 3A_L | Wei N=4 open, L=220 pH (lit / PDK) | 41.00 | 29.46 / 37.34 | 29.46 / — | -28.15 / -8.92 | 10.0 | FAIL (lit) / PASS (PDK) |
| 3B_noL | Wei N=8 open, no L (lit / PDK) | 16.00 | 13.87 / 16.16 | 13.93 / — | -13.34 / +0.99 | 10.0 | FAIL (lit) / PASS (PDK) |
| 3B_L | Wei N=8 open, L=250 pH (lit / PDK) | 25.00 | 17.08 / 22.12 | 17.09 / — | -31.69 / -11.53 | 10.0 | FAIL (lit) / FAIL (PDK) |
| X | Open vs 50 Ohm low-freq RF power | +6.0 dB | +5.98 dB @ 1 GHz | +5.97 dB @ 0.1 GHz | -0.02 dB | ±0.5 dB | PASS |
