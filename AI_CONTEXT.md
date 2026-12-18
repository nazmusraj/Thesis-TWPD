# AI_CONTEXT: Technical Specification for the TWPD MATLAB Thesis

> **Read this first in every AI session.** It replaces `twpd_matlab_context.md`. Everything below was checked against the PDFs in `TWPD/` (Dec 2026). The strategy and timeline are in [THESIS_PLAN.md](THESIS_PLAN.md).

## 1. Scope
- Pure-software, analytical, small-signal model of an **MMI-fed distributed array of N identical Ge/Si waveguide PDs** connected along a **CPW** on SOI. Optional output spiral inductor. Arbitrary input termination.
- Do **not** model individual Ge absorber lengths, TCAD, or FDTD.
- Language: MATLAB R2025b. Available toolboxes: RF, RF PCB, Signal, Statistics, Communications, DSP, Control, Phased. **Not available:** Global Optimization (`gamultiobj`), Optimization, Parallel Computing.

## 2. Conventions (MUST follow)
- **SI units everywhere** inside functions. Convert only at the input boundary (µm→1e-6, fF→1e-15, pH→1e-12, ps→1e-12, GHz→1e9).
- Frequency `f` is a **column vector**, default `f = linspace(0.1e9, 100e9, 1000).'`. Use `w = 2*pi*f`.
- Phasors are **peak amplitude**. Modulation depth is 100%.
- **Photocurrent components:** use the names `A_fast, tau_fast, A_slow, tau_slow`. Papers name them differently: Wu and Wei call I₁ the slow diffusion current, Fu calls I₁ the fast drift current.
- **Geometry naming:** `W` = signal width, `S` = signal–ground gap, `Wg` = ground width, `t` = metal thickness, `h2` = metal top to Si substrate (SiO₂ thickness), `h1` = total thickness. (Wei 2022's text lists them in the wrong order; its Table 1 values W/S/Wg = 2/40/50 µm mean S = gap.)
- **Spacing vector:** `dsn.delta0` = length of the CPW from the **input terminal to PD1** (Wu: 0; Fu: its Δ₁). `dsn.delta` = 1×(N−1) spacings between consecutive PDs. `dsn.deltaOut` = lead from the last PD to the output/inductor (default 0).
- **Input termination:** `dsn.Zin` (use `Inf` for open). **Load:** `dsn.Zload = 50`.
- **State vector** `[V; I]`: I is the current flowing **toward the load**.

## 3. Equations (checked)

### 3.1 Unit PD (Wu 2018 Eqs. 1–3, from Lee/Cho/Choi PTL 2016)
```
iPD(ω)   = Pin_each * r * ( A_slow/(1+jω tau_slow) + A_fast/(1+jω tau_fast) )        (2)
Zj       = 1/(1/Rj + jω Cj)
Zint     = Rint + jω Lint
Zcc      = 1/(jω Ccc)
i'PD     = iPD * [ Zj / (Zj + Rs + (Zint∥Zcc)) ] * [ Zcc / (Zint + Zcc) ]              (1)
1/YPD    = 1/( 1/(Zj + Rs) + jω Ccc ) + Zint                                           (3)
```
(Eq. 1 is a current divider: the junction current passes through Rs, then splits between Zint and Ccc.)

### 3.2 CPW shunt admittance (Wu Eqs. 4–11; see Yu & Bogaerts 2012 for the derivation)
```
xa = W/2;  xb = xa + S;  xc = xb + Wg
k0 = (xc/xb) * sqrt((xb^2 - xa^2)/(xc^2 - xa^2))                                         (7)
ki = sinh(π xc/2hi)/sinh(π xb/2hi) * sqrt( (sinh²(π xb/2hi) - sinh²(π xa/2hi)) /
                                           (sinh²(π xc/2hi) - sinh²(π xa/2hi)) ),  i=1,2  (8)
Cair  = 4ε0 K(k0')/K(k0) - 2ε0 K(k1')/K(k1)                                               (4)
CSiO2 = 2ε0 εSiO2 K(k2')/K(k2)                                                            (5)
Csub  = 2ε0 εSi [K(k1')/K(k1) - K(k2')/K(k2)]                                             (6)
Gsub  = (2/ρsub) [K(k1')/K(k1) - K(k2')/K(k2)]                                            (9)
Cssub = ε0 εSiO2 W / h2                                                                   (10)
Csub1 = Csub - Csub*Cssub/(Csub + Cssub)   (so the substrate branch → Csub at high f)     (11)
Cmetal = 2 ε0 εSiO2 t / S
Y = jω(Cair + CSiO2 + Cmetal + Csub1) + 1/( 1/(jω Cssub) + 1/(Gsub + jω Csub) )
```
- **`ellipke` trap:** MATLAB `K = ellipke(m)` takes **m = k²**. Use `K(k) = ellipke(k.^2)` and `K(k') = ellipke(kp2)`, where `kp2 = 1-k^2`.
- **Numerical safety (k → 1):** compute `kp2` in closed form, not as `1-k^2`:
  - `k0p2 = xa^2 (xc^2 - xb^2) / ( xb^2 (xc^2 - xa^2) )`
  - `kip2 = sinh²(a) (sinh²(c) - sinh²(b)) / ( sinh²(b) (sinh²(c) - sinh²(a)) )`, with a,b,c = π x/(2hi)
  - For large arguments use `log`/`exp` forms to avoid `sinh` overflow (arguments > ~700).
- Material constants: ε_SiO₂ = 3.9, ε_Si = 11.9 (Wu does not state them; this is not sensitive). ρ_sub: Wu 0.1 Ω·m; Wei (imec) 12 Ω·cm = 0.12 Ω·m; Fu not stated (use 0.12 Ω·m, same imec platform). Cross-check the shunt-element topology against Wu Fig. 3(b) and Yu 2012 Fig. 2 before trusting Gate 1.

### 3.3 CPW series impedance (Heinrich 1993)
- `Z = R(f) + jω L(f)` from Heinrich's closed-form expressions (Eqs. 1, 3, 5–11 and Appendix Eqs. 14–22). R_Si is neglected (Wu).
- Validity guards: `assert(Wg > W)` and `assert(t < 4.5*W)` (Heinrich Eq. 13).
- Metal conductivity κ is **unknown**: start with Al/AlCu κ = 3.5e7 S/m (try 2.5e7 to 5.8e7). It is a **global calibration parameter**, one value for all gates of the same platform.
- Sanity checks: R(DC) ≈ (1/κt)(1/W + 1/(2Wg)); R ∝ √f at high f; L decreases from its DC value to L_ext.

### 3.4 Transmission line
```
γ = sqrt(Z*Y);  Zc = sqrt(Z/Y)    (choose the root with Re(γ) ≥ 0, Re(Zc) > 0)
ABCD_tl(Δ) = [cosh(γΔ), Zc sinh(γΔ); sinh(γΔ)/Zc, cosh(γΔ)]
M_tl(Δ)   = inv(ABCD_tl(Δ))      (Wu Eq. 12; propagates the state from input to output)
```
⚠️ Wei 2022 Eq. (2) has a **typo** (both off-diagonals written as sinh·√(Y/Z)). Use the form above.

### 3.5 PD shunt and iteration (Wu Eqs. 13–15)
```
M_PD = [1, 0; -YPD, 1]
s_0  = [0; 0];    (particular solution, all sources ON, V0=I0=0)
for n = 1..N
    s_n = M_PD * M_tl(L_n) * s_{n-1} + [0; i'PD] * exp(-j βopt (d_n - d_1))
end
   with L_1 = delta0 (Wu: 0 → M_tl = I), L_n = delta(n-1) for n ≥ 2
βopt = ω ng / c,  ng = 4 (Wu). Default d_n equal (no optical delay) unless a gate says otherwise.

P = Π_{n=N..1} [ M_PD * M_tl(L_n) ]   (homogeneous chain; ordered right-to-left from PD1)
Output section: M_out = M_ind * M_tl(deltaOut)   (M_ind = I if no inductor)
Boundary:  [1; 1/Zload]*VL = M_out*s_N + M_out*P*[1; -1/Zin]*V0          (Wu 15 / Wei 4)
Solve the 2×2 system  [ [1;1/Zload], -M_out*P*[1;-1/Zin] ] * [VL; V0] = M_out*s_N
I_load = VL / Zload
```
- Vectorize over frequency with 2×2×Nf arrays and `pagemtimes`. **Target: < 5 ms per design evaluation.**
- **Independent check:** `twpd_mna.m` builds the same circuit by nodal analysis (each TL as a 2-port Y-matrix, PDs as Norton elements) and must agree with TMM to < 0.01 dB.

### 3.6 Output inductor (replaces Wei's HFSS S-parameters)
- π-model: series `Zs = jωL + R_L(ω)`, with `R_L = ωL/Q` (Q = 15 default; sweep 10 to 30). Shunt `Yp = jω Cp/2` at each side (Cp default 5 fF; sweep 0 to 15 fF; optionally use the Yue–Wong oxide/substrate branch).
- `ABCD_ind = [1 0; Yp 1]*[1 Zs; 0 1]*[1 0; Yp 1]`, `M_ind = inv(ABCD_ind)`.
- Geometry from L (for the paper): Mohan 1999 current-sheet formula for a square spiral: `L = μ0 n² d_avg c1/2 [ln(c2/ρ) + c3 ρ + c4 ρ²]`, c = (1.27, 2.07, 0.18, 0.13), `d_avg = (dout+din)/2`, `ρ = (dout−din)/(dout+din)`. Wei's 4-stage spiral: w_ind = 6, din = 20, dout = 40 µm, 2 turns gives 220 pH.

### 3.7 Metrics (definitions used everywhere)
- `H(f) = I_load(f) / I_load(f_min)`, `f_min = 0.1 GHz` (≈ DC). Also report results normalized at 1 GHz, because the slow diffusion tail changes the result.
- `f3dB`: **first** frequency where `20*log10|H| ≤ −3 dB` (linear interpolation). (Wu: "3 dB of RF power" = this.)
- `peaking = max(0, max_{f ≤ f3dB} 20log10|H|)` in dB.
- `gd = -d(unwrap(angle(I_load)))/dω`. `gd_var = max(gd) - min(gd)` over [f_min, f3dB].
- `eta0 = |I_load(1 GHz)| / |N · i'PD(1 GHz)|` (output efficiency; ≈1 open, ≈0.5 for 50 Ω).
- `P_RF(f) = 0.5*|I_load|^2*real(Zload)` (W → dBm). Maximum RF power: use the per-PD saturation optical power (Wu: ≈30 mW per PD at −4 V from Luo 2014; Fu: single PD saturates near 8 mW / 9 mA at −3 V).
- **Output impedance and S22:** with all sources off, `s = M_out*P*[1; -1/Zin]`, `Zdev = -s(1)/s(2)`, `S22 = (Zdev-50)/(Zdev+50)`.
- **Splitting ratio and phasors:** run the solver with only PD k active to get `I_load,k(f)`. Ratio = `|I_load,k| / |i'PD,k|`. Phasor plot of `I_load,k(f3dB)` for k = 1..N.
- **Impedances seen by PD k:** chain toward the input (with Zin) → Z_left; toward the output (with Zload, inductor) → Z_right.

## 4. Parameter sets (all checked against the papers)

| Set | Rs Ω | Cj fF | Rj kΩ | Ccc fF | Rint Ω | Lint pH | A_slow / tau_slow | A_fast / tau_fast | r A/W | Source |
|---|---|---|---|---|---|---|---|---|---|---|
| `wu_m1V` | 88 | 15.9 | 20 | 6 | 1.1 | 65 | 0.127 / 43.0 ps | 0.873 / 3.12 ps | 0.8 | Wu Fig. 2 |
| `wu_m4V` | 88 | 11.6 | 20 | 6 | 1.1 | 65 | 0.062 / 23.4 ps | 0.938 / 3.12 ps | 0.8 | Wu §IV |
| `fu_m3V` | 100 | 12 | 20 | 6 | 1.1 | 90 | 0.1 / 60 ps | 0.9 / 2.4 ps | 0.8 | Fu Fig. 2(b) inset |
| `wei_m3V` | 85 | 19 | 20 | 6 | 1.5 | 117 | 0.08 / 10 ps | 0.92 / 2 ps | 0.8 | Wei Fig. 2 inset |

| Platform | t | h2 (SiO₂) | h1 | ρ_sub | Other |
|---|---|---|---|---|---|
| Wu (IME) | 2 µm | 5 µm | 505 µm | 0.1 Ω·m | ng = 4, MMI 0.2 dB/junction, Pin = 20 mW (normalization not affected) |
| Fu (imec iSiPP50G) | 2 µm | 5 µm | 725 µm | 0.12 Ω·m (assumed) | Zin = Zout = 50 Ω |
| Wei (imec iSiPP50G) | metal layers 0.5 µm + 0.7 µm (0.5 µm apart). Use t_eff ≈ 1.2 µm and calibrate | 5 µm (assumed) | 725 µm | 0.12 Ω·m | Zin = ∞ |

## 5. Validation gates (must pass before any optimization)

| Gate | Params | Design | Target f3dB |
|---|---|---|---|
| 0A | wu_m1V / wu_m4V | single PD into 50 Ω | ≈32 / ≈40 GHz |
| 0B | fu_m3V | single PD into 50 Ω / into 25 Ω | 50 / 60 GHz |
| 0C | wei_m3V | single PD into 50 Ω | 50 GHz |
| 1A | wu_m1V | N=4, W/S/Wg = 2/40/50, delta0=0, delta=[25 25 25], Zin=Inf | 19.4 GHz |
| 1B | wu_m1V | same, Zin = 50 Ω | 26.5 GHz |
| 1C | wu_m1V | delta = [25 50 400], Zin=Inf | 25.7 GHz |
| 1D | wu_m1V | delta = [400 50 25], Zin=Inf | 18.4 GHz |
| 1E | wu_m4V | delta = [25 50 400], Zin=Inf | 32.3 GHz |
| 1F | wu_m1V | delta = [25 50 400], optical d = [0 25 50 400] µm | 26.2 GHz |
| 1G | wu_m1V | N=5/6 periodic 25 µm: open / 50 Ω | 17.0, 15.2 / 24.3, 22.4 GHz |
| 1H | wu_m1V | N=5 [25 35 50 375] / N=6 [25 30 35 50 400], open | ≈22.3 / ≈19.8 GHz |
| 2A | fu_m3V | N=4, 2/50/40 (W/S/Wg), all 25 µm (delta0 = 25 assumed; also test 0), Zin=50 → GA design delta0=390, delta=[156 27 37] | 41 → 56 GHz |
| 2B | fu_m3V | N=8, periodic 25 µm → delta0=389, delta=[234 61 32 26 25 33 25] | 31 → 39 GHz |
| 3A | wei_m3V | N=4, 2/40/50, delta=25 µm, Zin=Inf, no L → L=220 pH | 27 → 41 GHz |
| 3B | wei_m3V | N=8, same, no L → L=250 pH | 16 → 25 GHz |
| X | any | open vs 50 Ω input, low-frequency power | +6 dB (±0.5) |

Tolerance: ±5% (Gate 3: ±10%). Also compute the RMS dB error against the digitized curves in `validation/data/`. Calibrate only κ, t_eff, ρ_sub (one set per platform), and document it.

## 6. Code structure
```text
twpd_matlab/
├── params/        param_wu_m1V.m, param_wu_m4V.m, param_fu_m3V.m, param_wei_m3V.m, platform_*.m  (return structs, SI)
├── src/core/      pd_unit.m, cpw_shunt.m, cpw_series_heinrich.m, cpw_line.m, tl_M.m,
│                  inductor_M.m, twpd_solve.m, twpd_metrics.m
├── src/check/     twpd_mna.m
├── src/opt/       nsga2.m (own; validated on ZDT1), moo_objectives.m, run_moo.m, run_ga_single.m
├── src/analysis/  split_ratio.m, phasor_contrib.m, seen_impedance.m, run_ablation.m,
│                  run_scaling.m, run_mc.m, link_evm_ofdm.m, link_pam4.m
├── validation/    gate0_single_pd.m … gate3_wei.m, run_all_gates.m, data/*.csv (digitized)
├── tests/         matlab.unittest tests (runtests)
├── results/       .mat outputs (with git hash + date)
└── figs/          exportgraphics vector PDF, 600 dpi PNG
```
- `twpd_solve(f, pd, plat, dsn, opts)` returns a struct `out` with fields `.Iload .VL .H .f3dB .peak .gd .gdvar .eta0 .Zdev .S22 .PRF`.
- `dsn` fields: `N, delta0, delta, deltaOut, W, S, Wg, Zin, Zload, Lind, Qind, Cp, d_opt`.

## 7. Optimization spec
- Variables (N=4 → 10, N=8 → 14): delta0 ∈ [0,400] µm; delta_k ∈ [20,400] µm; W ∈ [2,30], S ∈ [10,100], Wg ∈ [20,100] µm; log10(Rin) ∈ [1.7, 4]; Lind ∈ [0,400] pH. Also run variants with Zin fixed to Inf and fixed to 50 Ω.
- Objectives (minimize): `[-f3dB, -eta0]`. Constraints: `peak ≤ 1.5 dB`, `gdvar ≤ 5 ps`, optional `max|S22| ≤ -10 dB` for f ≤ f3dB. Use constraint-domination (Deb).
- NSGA-II: pop 100–200, gens 200–300, SBX η_c = 15, polynomial mutation η_m = 20, p_c = 0.9, p_m = 1/n_var; 5 seeds. Report hypervolume (reference point [0 GHz, 0.3]).
- Infeasible geometry (Heinrich guards) → penalty, not an error.

## 8. Monte Carlo spec
- 1000 trials per design. Gaussian σ = 5% on Cj, Rs, Lind, κ; Gaussian σ = 0.1 µm on W and S; Q ~ U[10,30]; Δ ± 0.5 µm.
- Yield = P(f3dB ≥ 0.9·nominal AND peak ≤ 2 dB). Tornado: one-at-a-time ±1σ.

## 9. Rules for AI assistants
1. No invented numbers. Every result must come from running the code. Validation numbers come only from the PDFs.
2. After any change to `src/core`, run `validation/run_all_gates.m` and report the table.
3. Write a unit test for every new function. Keep functions vectorized and side-effect free.
4. Save every result with its parameters, git hash and date. Figures are generated by scripts only (no manual edits).
5. Explain each implemented equation in plain language in the function header (for the student's learning).
