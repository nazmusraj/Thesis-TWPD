# Thesis Master Plan: High-Power, High-Speed Silicon Traveling-Wave Photodetector (TWPD)

**Student:** Final-year EEE, BUET | **Duration:** 12 weeks (about 21 Dec 2026 to 14 Mar 2027)
**Tools:** MATLAB R2025b (installed at `D:\MATLAB`) plus free software | **Targets:** BUET thesis, one conference paper, one Q1 journal submission

> Companion files in this folder:
> - [AI_CONTEXT.md](AI_CONTEXT.md): checked equations, parameters, conventions and code rules. **Give this file to any AI before asking for code.** It replaces `twpd_matlab_context.md`.
> - [LEARNING_GUIDE.md](LEARNING_GUIDE.md): the basic theory you need, what to read, self-tests and practice viva questions.

---

## 0. The plan on one page

| Item | Decision |
|---|---|
| **Topic** | Distributed Ge/Si traveling-wave photodetector (TWPD) on silicon photonics, for high-power, high-speed microwave-photonic and radio-over-fiber (5G/6G) links |
| **Base model (taken from Q1 papers)** | Wu *et al.*, IEEE JLT 2018, an analytical circuit and transfer-matrix model that was published as a theory-only JLT paper. It is extended with Fu *et al.*, JLT 2023 (GA-optimized aperiodic spacing) and Wei *et al.*, Optics Express 2022 (inductive peaking) |
| **Research gap** | Two known ways to recover bandwidth, **aperiodic PD spacing** and an **output peaking inductor**, have only ever been used **one at a time**. Each was optimized for **bandwidth only**. The bandwidth vs RF-output-power trade-off, response flatness and fabrication tolerance have not been studied systematically |
| **Our idea** | Combine both methods in one "hybrid" TWPD, and choose the input termination as a design variable too. Optimize bandwidth **and** RF output power together (multi-objective GA, i.e. a Pareto front), then explain the physics and check robustness and link-level benefit |
| **Main deliverables** | (1) A validated, open MATLAB TWPD simulator that reproduces 3 published papers; (2) Pareto-optimal hybrid designs that beat each published baseline; (3) design rules with a physical explanation; (4) a Monte Carlo yield study; (5) thesis, conference paper and journal manuscript |
| **Best-fit journal** | IEEE/Optica *Journal of Lightwave Technology* (Q1). It already published the theory-only Wu 2018 paper, so simulation-only work is accepted there. Backups are listed in Section 11 |

---

## 1. Is TWPD a good choice? (Honest answer)

**Mostly yes, but one part of your reasoning needs correcting.**

- ✅ **The broader area is hot.** High-speed Ge-on-Si photodetectors are central to AI/datacenter optics (200 to 400 Gb/s per lane), coherent links and 5G/6G radio-over-fiber. Look at the recent papers in your folder: Optica 2026 (100 GHz Ge PD), Lischke *Nat. Photon.* 2021 (265 GHz), and an MDPI review from 2025.
- ⚠️ **"Many citations" is not true for TWPD itself.** Silicon TWPDs are a **niche**. Nearly all of the work comes from one group (Hui Yu, Zhejiang University), and the papers have *tens* of citations, not hundreds. Sell the thesis as **"high-power, high-speed photodetector for microwave photonics / 6G"** (a hot frame) and present the TWPD as **the solution**.
- ✅ **The niche helps you.** There is less competition, the published model is *analytical* (no TCAD or FDTD needed), and it runs in milliseconds in MATLAB. That makes optimization, Monte Carlo and system studies possible in 3 months. Most other "hot" PD topics (2D materials, perovskites, UTC-PDs) need fabrication, TCAD or DFT, which you cannot do in 3 months with MATLAB.
- ✅ **There is a precedent for publication.** Wu 2018 was a *pure simulation* paper in JLT (Q1). Fu 2023 and Wei 2022 then confirmed that the same model matches fabricated devices. A good simulation-only contribution built on this model is therefore credible to reviewers.

**Verdict:** keep TWPD. It suits your constraints (MATLAB, 3 months, no fab, Q1 target) very well.

About the papers in your folder: `micromachines-15-01249.pdf` (a general PD materials review) is **not needed**. You could cite it once in the introduction at most.

---

## 2. Research question

### 2.1 In simple words (use this in your viva)

> **"A silicon photodetector array can give either high speed or high output power, but it is hard to get both. Previous researchers fixed this using one trick at a time. Can we combine their tricks (uneven spacing of the detectors and a small inductor at the output), and optimize for speed and power together, to get a detector that is better than all previous designs? Will it still work when fabrication is not perfect?"**

### 2.2 Sub-questions (one per thesis chapter)

| # | Simple question | What answers it |
|---|---|---|
| **RQ1** | Can a simple circuit model in MATLAB correctly predict real TWPDs? | Reproduce Wu 2018, Fu 2023 and Wei 2022 (validation gates) |
| **RQ2** | If we use uneven spacing **and** an inductor **and** a well-chosen input termination together, how much bandwidth can we get while keeping the extra output power? | Hybrid architecture plus ablation study |
| **RQ3** | What is the best possible trade-off between speed and power, and *why* does the optimizer choose those designs? | Multi-objective optimization (Pareto front) plus physics analysis (current splitting, impedances, phasors) |
| **RQ4** | Do the optimized designs survive fabrication variations and help in a real link? | Monte Carlo yield; link-level metric (EVM or eye/BER) |

### 2.3 Formal version (for the paper or proposal)

> *How does jointly optimizing aperiodic photodiode spacing, coplanar-waveguide geometry, input termination impedance and output inductive peaking, using multi-objective evolutionary optimization, extend the bandwidth versus RF-output-efficiency Pareto front of distributed Ge/Si traveling-wave photodetectors beyond the periodic, aperiodic-only (Wu 2018 / Fu 2023) and peaking-only (Wei 2022) designs? What physical mechanisms and fabrication tolerances govern the optimal designs?*

### 2.4 Hypotheses (things we expect, which the results will confirm or reject)

- **H1:** Aperiodic spacing and inductive peaking work through **different mechanisms**, so their benefits roughly **add up**. Aperiodic spacing creates an asymmetric current split, which weakens the destructive interference of the reflected backward wave. The inductor resonates with the total array capacitance at the output.
- **H2:** An open input, or a *high-value* resistor at the input, combined with the hybrid design reaches about the bandwidth of the 50 Ω-terminated design while delivering about **4× (+6 dB)** RF power at low frequency.
- **H3:** The maximum-bandwidth designs are **fragile** (strong peaking, sensitive to C<sub>j</sub> and L). A "balanced" Pareto design gives the best yield.

---

## 3. How we came up with the idea (paper by paper)

Practise telling this story. It shows that every step comes from the literature.

```mermaid
flowchart TD
    A["Problem: a single Ge PD is either fast (small) or handles high power (large) - Williams & Esman JLT 1999; Fu JLT 2023 intro"] --> B["Solution: split the light over N PDs on one transmission line = TWPD - Giboney 1992; Hietala 1995; Lin 1997"]
    B --> C["New problem: 50 Ω at the input wastes half the current (-6 dB RF power) - Murthy 2003; Wu 2018"]
    C --> D["Wu JLT 2018 (theory): open input + aperiodic spacing - BW 19.4 to 25.7 GHz, 4x power"]
    D --> E["Fu Opt. Lett. 2019: experimental proof"]
    D --> F["Fu JLT 2023: GA-optimized aperiodic spacing + CPW - BUT 50 Ω terminated (power lost); BW 41 to 56 GHz"]
    D --> G["Wei Opt. Express 2022: open input + spiral inductor - BUT periodic spacing; BW 27 to 41 GHz"]
    F --> H["GAP: tricks used separately; bandwidth-only objective; - no Pareto trade-off, no tolerance study, ripple ignored"]
    G --> H
    H --> I["OUR WORK: hybrid aperiodic + inductor + termination, - multi-objective GA, physics explanation, Monte Carlo, link test"]
```

| Paper | What we learn from it | What we take into our thesis |
|---|---|---|
| **Wu 2018, JLT** (`wu2018.pdf`) | PD equivalent circuit (Norton form), CPW-on-SOI circuit, N-stage transfer matrix plus superposition. Open input + aperiodic spacing recovers BW. Optical delay lines matter little for small spacing | **The core model** (Eqs. 1 to 15) and validation Gate 1 |
| **Heinrich 1993, IEEE TMTT** (`heinrich1993.pdf`) | Closed-form R(f) and L(f) of CPW including skin effect | Series impedance of the CPW |
| **Yu & Bogaerts 2012, JLT** (`yu2012.pdf`) | Where the CPW-on-SOI shunt circuit (C<sub>air</sub>, C<sub>SiO2</sub>, C<sub>sub</sub>, G<sub>sub</sub>, C<sub>ssub</sub>, C<sub>sub1</sub>) comes from | Derivation and checking of Wu Eqs. 4 to 11 (this paper is more important than the old context file said) |
| **Fu 2023, JLT** (`High_Power_..._Optimized.pdf`) | GA on W, W<sub>g</sub>, S, Δ<sub>n</sub> (50 Ω terminated). The optimizer puts a long line (about 390 µm) before the first PD. Explanation by current splitting. Suggests a "1-stage TWPD" loading unit | Gate 2, GA baseline, and the physics-analysis method (their Fig. 4) |
| **Wei 2022, Opt. Express** (`oe-30-26-46094.pdf`) | Output spiral inductor (220/250 pH) on an open-input periodic TWPD. Measured ripples are caused by reflections | Gate 3 and the inductor model. Ripple motivates our flatness constraint |
| **Wang 2026, Optica** (`optica-13-1-67.pdf`) | The state of the art for a single Ge PD: 100 GHz, 1.05 A/W, 280 Gb/s PAM-4 | Introduction and comparison table. "Future unit-cell" scaling study |
| **Haydhah 2025, Photonics review** (`photonics-12-00820-v3.pdf`) | Background on high-power PDs, RF power formula P = ½ R<sub>L</sub> I², noise equations (shot, dark, thermal) | Background chapter and noise model for the link study |
| **Jiang 2025, Nanomaterials** (`nanomaterials-...pdf`) | At high optical power, carrier drift velocity drops (6.33 to 3.24 ×10⁶ cm/s for 0.5 to 4 mW), so BW drops | Optional "power-dependent unit PD" extension. It shows why splitting the power across N PDs helps |

---

## 4. Paper library

### 4.1 Papers you already have
Keep all of them except `micromachines-15-01249.pdf` (optional, introduction only).

### 4.2 Papers to ADD (download them through the BUET IEEE Xplore or Optica access)

**Priority A: required for the model, validation and novelty claims**
1. **J. M. Lee, S. H. Cho, W. Y. Choi**, "An equivalent circuit model for a Ge waveguide photodetector on Si," *IEEE Photon. Technol. Lett.* 28(21), 2435–2438 (2016). *This is where the PD circuit and the −1 V/−4 V parameters come from.*
2. **Z. Fu, H. Yu, *et al.***, "High-power traveling-wave photodetector based on an aperiodically loaded open-circuit electrode," *Opt. Lett.* 44(22), 5582 (2019). *Experimental proof of Wu 2018.*
3. **S. Murthy *et al.***, "Backward-wave cancellation in distributed traveling-wave photodetectors," *J. Lightwave Technol.* 21(12), 3071–3077 (2003). *The other known fix for the open input, which we must distinguish ourselves from.*
4. **L. Y. Lin, M. C. Wu *et al.***, "High-power high-speed photodetectors—design, analysis, and experimental demonstration," *IEEE Trans. Microw. Theory Tech.* 45(8), 1320–1331 (1997). *Origin of the transfer-matrix plus superposition method and of the loaded-line impedance.*
5. **K. Deb *et al.***, "A fast and elitist multiobjective genetic algorithm: NSGA-II," *IEEE Trans. Evol. Comput.* 6(2), 182–197 (2002). *The optimization method.*
6. **M. Gould *et al.***, "Bandwidth enhancement of waveguide-coupled photodetectors with inductive gain peaking," *Opt. Express* 20(7), 7101 (2012), and **A. Novack *et al.***, "Germanium photodetector with 60 GHz bandwidth using inductive gain peaking," *Opt. Express* 21(23), 28387 (2013). *Theory behind inductive peaking.*

**Priority B: background, baselines and the comparison table**
7. K. S. Giboney, M. J. W. Rodwell, J. E. Bowers, "Traveling-wave photodetectors," *IEEE PTL* 4(12), 1363 (1992), and "Traveling-wave photodetector theory," *IEEE TMTT* 45(8), 1310 (1997).
8. V. M. Hietala *et al.*, "Traveling-wave photodetectors for high-power, large-bandwidth applications," *IEEE TMTT* 43(9), 2291 (1995).
9. C.-M. Chang *et al.*, "High-power dual-fed traveling wave photodetector circuits in silicon photonics," *Opt. Express* 23(17), 22857 (2015).
10. X. Luo *et al.*, "Silicon-based traveling-wave photodetector array (Si-TWPDA) with parallel optical feeding," *Opt. Express* 22(17), 20020 (2014).
11. L. Bogaert *et al.*, "Silicon photonics traveling wave photodiode with integrated star coupler for high-linearity mm-wave applications," *Opt. Express* 26(26), 34763 (2018).
12. K. J. Williams, R. D. Esman, "Design considerations for high-current photodetectors," *JLT* 17(8), 1443 (1999).
13. C. H. Cox *et al.*, "Limits on the performance of RF-over-fiber links and their impact on device design," *IEEE TMTT* 54(2), 906 (2006). *Link-gain and noise-figure formulas.*
14. E. Chen, S. Y. Chou, "Characteristics of coplanar transmission lines on multilayer substrates," *IEEE TMTT* 45(6), 939 (1997). *Partial capacitance method.*
15. S. S. Mohan *et al.*, "Simple accurate expressions for planar spiral inductances," *IEEE JSSC* 34(10), 1419 (1999), and C. P. Yue, S. S. Wong, "On-chip spiral inductors with patterned ground shields for Si-based RF ICs," *IEEE JSSC* 33(5), 743 (1998). *These replace HFSS: they convert L into a physical spiral geometry and give a π-model with parasitics.*
16. S. Lischke *et al.*, "Ultra-fast germanium photodiode with 3-dB bandwidth of 265 GHz," *Nat. Photon.* 15, 925 (2021).
17. G. Chen *et al.*, "High-speed photodetectors on silicon photonics platform for optical interconnect," *Laser Photonics Rev.* 16, 2200117 (2022). *A good review for the introduction.*

**Priority C: optional**
18. D. Zhou *et al.*, "Germanium photodetector with distributed absorption regions," *Opt. Express* 28(14), 19797 (2020) (lumped DAPD competitor).
19. Y. Shi *et al.*, "103 GHz germanium-on-silicon photodiode enabled by an optimized U-shaped electrode," *Photonics Res.* 12 (2024).
20. H. Cao *et al.*, "High-power Ge/Si waveguide photodetector," *ACS Photonics* 11, 1761 (2024).

> **Week-1 novelty audit (required):** On Google Scholar, open **"Cited by"** for Wu 2018, Fu 2019, Fu 2023 and Wei 2022. Read every 2023–2026 paper that mentions TWPD, "distributed photodetector" or "photodiode array". Also search: `"traveling-wave photodetector" aperiodic inductor`, `"distributed photodetector" "inductive peaking"`, `TWPD "multi-objective"`, `TWPD "Pareto"`. Record each hit in `literature_matrix.xlsx` (columns: paper, architecture, termination, spacing, peaking, optimization objective, BW, RF power, simulation or experiment). **If someone has already combined aperiodic spacing with an inductor**, switch to the fallback novelty in Section 5.3.

---

## 5. Novelty and contributions

### 5.1 Contribution tiers

| Tier | Contribution | Needed for |
|---|---|---|
| **T1 (must)** | **C1** A unified, validated MATLAB model covering 3 architectures (Wu/Fu/Wei) with one code base, cross-checked by an independent nodal (MNA) solver | Thesis |
| **T1 (must)** | **C2** A hybrid TWPD (aperiodic spacing + output inductor + termination as a variable), optimized by NSGA-II for **f<sub>3dB</sub> vs RF output efficiency**, with a flatness constraint. Pareto fronts for N = 4 and 8, compared against all 4 baselines | Thesis + conference |
| **T1 (must)** | **C3** Ablation (aperiodic only / inductor only / both) plus physics analysis: current-splitting ratio, impedance seen by each PD, and a **phasor diagram of each PD's contribution** at f<sub>3dB</sub> | Thesis + conference |
| **T2 (for Q1)** | **C4** Monte Carlo fabrication tolerance (C<sub>j</sub>, R<sub>s</sub>, W, S, L, Q, metal conductivity), giving yield per Pareto design. Optionally a *robust* Pareto front | Journal |
| **T2 (for Q1)** | **C5** Scaling study: BW and maximum RF power vs N (4 to 16) for every architecture, plus a projection with next-generation (≈100 GHz) unit PDs | Journal |
| **T2 (for Q1)** | **C6** Link-level test: 5G-NR-like 64-QAM OFDM EVM at 28/39 GHz (analog radio-over-fiber), **or** 112 Gb/s PAM-4 eye/BER | Journal |
| **T3 (optional)** | Power-dependent unit-PD model (Jiang 2025), which qualitatively reproduces Fu 2023 Fig. 8(f). EM check of the spiral using MATLAB RF PCB Toolbox or Sonnet Lite | Extra strength |

### 5.2 Why reviewers should accept it (and how to answer the obvious objections)
- *"It's only simulation."* The model is **validated against 3 independent publications and their measurements**, and the same group showed that it matches fabricated chips. Precedent: Wu 2018 in JLT.
- *"Just combining two known ideas."* We show that they are **complementary, with a physical explanation**, map the **complete trade-off** (no previous work did this), quantify **robustness**, and give **design rules**. That is more than a simple combination.
- *"Why multi-objective?"* Bandwidth alone can be raised by putting 50 Ω at the input, but that throws away 6 dB of RF power. A single-objective optimizer cannot show this trade-off. A Pareto front can.

### 5.3 Fallback novelty (if the audit finds overlap)
1. **Robustness-aware (yield-optimized) design** of TWPDs (C4 promoted to the main contribution).
2. **"1-stage TWPD" loading unit** suggested but not explored in Fu 2023 (a PD with an optimized lead line to the termination gives >80 GHz). Use it as the cell of a multi-stage array.
3. **Distributed per-stage peaking inductors** (aperiodic inductive loading instead of a single output inductor).
4. **Group-delay-flat TWPD for datacom** (flatness as the main objective, with PAM-4 BER as the metric).

---

## 6. Methodology overview

```mermaid
flowchart LR
    P1["Papers: Wu, Fu, Wei, - Heinrich, Yu, Lee"] --> M["MATLAB model - PD + CPW + TMM + inductor"]
    D["Digitized published curves - (WebPlotDigitizer)"] --> V
    M --> V{"Validation gates 0-3 - + MNA cross-check"}
    V -- pass --> H["Hybrid TWPD - design space"]
    V -- fail --> C["Calibrate unknowns - (metal σ, t, ρsub)"] --> V
    H --> O["NSGA-II - f3dB vs efficiency - + flatness constraint"]
    O --> A["Physics: splitting ratio, - impedances, phasors, ablation"]
    O --> R["Monte Carlo yield"]
    O --> S["Link test: EVM / PAM-4"]
    A --> W["Conference paper -> Journal -> Thesis"]
    R --> W
    S --> W
```

---

## 7. Week-by-week plan (12 weeks)

Each week has **Build** (code), **Learn** (theory) and **Deliver** (proof of progress) items. Keep a dated log in `logbook.md`.

### Phase 0: Foundations (Week 1)
**Week 1 (21 to 27 Dec): Setup, theory, novelty audit**
- Build: create the folder structure (see [AI_CONTEXT.md](AI_CONTEXT.md) §6) and a Git repo. Install **WebPlotDigitizer** (free). Digitize Wu Fig. 7(a), Fu Fig. 2(b) and 3(c,d), Wei Fig. 2 and 4 into `validation/data/*.csv`.
- Learn: LEARNING_GUIDE Modules 1 to 3 (photodetector basics, PD equivalent circuit, transmission lines and ABCD matrices).
- Do the novelty audit (Section 4.2), download the Priority-A papers, and fill in `literature_matrix.xlsx`.
- Check the toolboxes. **Global Optimization Toolbox (`gamultiobj`) and Optimization Toolbox are NOT installed.** Try adding them through Add-On Explorer, since BUET's campus license usually covers them. If that is not possible, use our own NSGA-II (≈150 lines) or Python `pymoo`.
- Deliver: a 1-page proposal for your supervisor (research question + gap + plan), the literature matrix, and digitized data.

### Phase 1: Build and validate the model (Weeks 2 to 4)
**Week 2: Unit PD and CPW**
- Build `pd_unit.m` (Wu Eqs. 1 to 3), `cpw_shunt.m` (Eqs. 4 to 11, Yu 2012), `cpw_series_heinrich.m` (Heinrich), `cpw_line.m` (γ, Z<sub>c</sub>).
- **Gate 0** (single PD): Wu −1 V gives about 32 GHz and −4 V about 40 GHz. Fu PD gives 50 GHz into 50 Ω and 60 GHz into 25 Ω (50 Ω ∥ 50 Ω termination). Wei PD gives 50 GHz.
- CPW sanity checks: R(f) ∝ √f at high f. Z<sub>c</sub> and ε<sub>eff</sub> of the unloaded line are physically reasonable. Compare the trend with RF Toolbox `txlineCPW` (single-layer approximation). Reproduce Wu Fig. 5(c) (loaded Z<sub>c</sub> vs W, s).
- Learn: Module 4 (CPW, conformal mapping, skin effect).

**Week 3: Transfer-matrix solver and Gate 1 (Wu 2018)**
- Build `twpd_solve.m` (Wu Eqs. 12 to 15, vectorized with `pagemtimes`) and `twpd_mna.m` (an independent nodal solver that must agree to <0.01 dB).
- **Gate 1A to 1F**: 19.4 / 26.5 / 25.7 / 18.4 / 32.3 / 26.2 GHz, and Table I (N = 5, 6). Reproduce Fig. 5(a,b) contours and Fig. 8 (Δ<sub>2</sub>–Δ<sub>3</sub> map).
- Learn: Module 5 (TWPD physics: forward/backward waves, reflection, loaded line, Bragg frequency).

**Week 4: Gates 2 and 3, Milestone M1**
- **Gate 2** (Fu 2023): periodic 41/31 GHz vs GA 56/39 GHz for 4/8 stages. Re-run *their* single-objective GA with our code and check that it finds similar Δ patterns. Reproduce Fig. 5 (Δ<sub>3</sub>–Δ<sub>4</sub> contour).
- **Gate 3** (Wei 2022): 27 to 41 GHz (N = 4, L = 220 pH) and 16 to 25 GHz (N = 8, L = 250 pH), using a lumped inductor π-model.
- If a gate misses its tolerance, calibrate **only the unknown parameters** (metal conductivity σ, effective thickness t, substrate ρ) by least squares on the digitized curves, and report it honestly.
- Write the first draft of thesis Chapter 3 (Model) and Chapter 4 (Validation).
- **Milestone M1 (end of Week 4): the validated model.** Show your supervisor the validation figure (overlay of our curves and published curves for all gates).

### Phase 2: Novelty engine (Weeks 5 to 7)
**Week 5: Hybrid architecture, sweeps and ablation**
- Add to the design vector: input lead Δ<sub>0</sub>, spacings Δ<sub>1..N−1</sub>, W, S, W<sub>g</sub>, R<sub>in</sub> (50 Ω to open), L<sub>ind</sub> (0 to 400 pH, finite Q).
- 2-D sweeps: L<sub>ind</sub> × (aperiodicity strength), and R<sub>in</sub> × L<sub>ind</sub>. These give the first evidence for H1.
- Implement and test NSGA-II on benchmark ZDT1 (to prove the optimizer works).
- Learn: Module 7 (GA, NSGA-II, Pareto dominance, hypervolume).

**Week 6: Multi-objective optimization runs**
- Objectives: maximize f<sub>3dB</sub>; maximize low-frequency RF output efficiency η<sub>0</sub>. Constraints: peaking ≤ 1.5 dB and group-delay variation ≤ 5 ps over the passband (optional: |S<sub>22</sub>| ≤ −10 dB).
- Runs: N = 4 and 8, with population 100 to 200, 200 to 300 generations, 5 random seeds each (to show repeatability).
- Evaluate the 4 baselines with the *same* code and plot them on the Pareto plot.
- Deliver: the **key figure** (Pareto fronts plus baseline points).

**Week 7: Physics insight and scaling, Milestone M2**
- Current-splitting ratio per PD vs f (as in Fu Fig. 4a). Impedance looking toward the input and the output at each PD. **A phasor diagram of each PD's contribution to I<sub>load</sub> at f<sub>3dB</sub>** (our new visualization).
- Ablation table: periodic / aperiodic only / inductor only / hybrid, each with an open input, R<sub>in</sub>-optimized and 50 Ω.
- N-scaling (N = 4, 6, 8, 12, 16): BW and maximum RF power for each architecture (as in Fu Fig. 10).
- **Milestone M2: the core result.** Start the conference paper (4 pages).

### Phase 3: Strengthen for a Q1 journal (Weeks 8 to 9)
**Week 8: Robustness**
- Monte Carlo with 1000 trials per selected design (max-BW, balanced, max-power). Use Gaussian σ = 5% on C<sub>j</sub>, R<sub>s</sub>, L<sub>ind</sub>, metal σ; ±0.2 µm on W and S; Q uniform in 10 to 30.
- Output: BW histograms, yield (BW ≥ 90% of nominal **and** peaking ≤ 2 dB), and a sensitivity (tornado) chart.
- Optional: a robust NSGA-II with the objective "5th-percentile BW".

**Week 9: Link-level and extensions**
- Choose **one** main link test:
  - **(A, recommended, fits the microwave-photonics story)**: a 64-QAM OFDM signal (e.g., 400 MHz to 2 GHz bandwidth) on 28/39/60 GHz carriers, passed through H(f), with shot + thermal noise. Report EVM for each design. Also plot P<sub>RF,max</sub>(f) using per-PD saturation (as Wu and Fu did).
  - **(B)**: 112 Gb/s PAM-4 (56 GBd) through H(f) with noise and an FFE equalizer, giving eye diagrams and BER. (*200 Gb/s PAM-4 is unrealistic for 40 to 60 GHz TWPDs. Do not claim it.*)
- Optional: power-dependent unit PD (Jiang 2025) and a 100 GHz-class unit-cell projection.
- **Submit the conference paper** if a deadline fits (see Section 11).

### Phase 4: Write, submit, defend (Weeks 10 to 12)
**Week 10:** Full journal manuscript (Section 12 outline). Finalize all figures at 600 dpi as vector PDFs.
**Week 11:** Thesis chapters (Section 13). Supervisor review. Revise.
**Week 12:** Final thesis, presentation slides, practice viva (LEARNING_GUIDE §Viva). **Submit the journal paper.** Release code and data on GitHub plus Zenodo (DOI).

**Buffer:** Weeks 11 and 12 have slack. If M1 slips by more than a week, drop T3 items and C6, and keep T1 + C4.

---

## 8. Validation gates (summary; details in AI_CONTEXT §5)

| Gate | Reference | Case | Published value | Our tolerance |
|---|---|---|---|---|
| 0A | Wu text | Single PD, −1 V / −4 V | 32 / 40 GHz | ±5% |
| 0B | Fu Fig. 3(c) | Single PD into 50 Ω / into 25 Ω | 50 / 60 GHz | ±5% |
| 1A | Wu Fig. 7 | N=4 periodic Δ=25 µm, open, −1 V | 19.4 GHz | ±5% |
| 1B | Wu Fig. 7 | same, Z<sub>in</sub>=50 Ω | 26.5 GHz | ±5% |
| 1C | Wu Fig. 7 | aperiodic 25/50/400, open, −1 V | 25.7 GHz | ±5% |
| 1D | Wu Fig. 7 | reversed 400/50/25, open | 18.4 GHz | ±5% |
| 1E | Wu text | 25/50/400, open, −4 V | 32.3 GHz | ±5% |
| 1F | Wu text | 25/50/400 with delays d=0/25/50/400 µm | 26.2 GHz | ±5% |
| 1G | Wu Table I | N=5, 6 periodic open / 50 Ω | 17.0, 15.2 / 24.3, 22.4 GHz | ±5% |
| 2A | Fu Fig. 3(c) | N=4 periodic → GA (50 Ω in) | 41 → 56 GHz | ±5% |
| 2B | Fu Fig. 3(d) | N=8 periodic → GA | 31 → 39 GHz | ±5% |
| 3A | Wei Table 1 | N=4 open periodic, no L → 220 pH | 27 → 41 GHz | ±10% (lumped inductor instead of HFSS) |
| 3B | Wei Table 1 | N=8, no L → 250 pH | 16 → 25 GHz | ±10% |
| X | all | +6 dB low-frequency power of open vs 50 Ω input | ≈ +6 dB | ±0.5 dB |

Also report the **RMS dB error** between our curve and the digitized curve up to 1.2 × f<sub>3dB</sub>.

---

## 9. Optimization design

**Decision vector** (N = 4: 10 variables; N = 8: 14 variables)

| Variable | Range | Note |
|---|---|---|
| Δ<sub>0</sub> (input lead to PD1) | 0 to 400 µm | Fu's GA chose ≈390 µm. Wu has Δ<sub>0</sub>=0 |
| Δ<sub>1..N−1</sub> | 20 to 400 µm | 20 µm minimum is set by the PD footprint |
| W, S, W<sub>g</sub> | W 2 to 30, S 10 to 100, W<sub>g</sub> 20 to 100 µm | Enforce W<sub>g</sub> > W and t < 4.5W (Heinrich validity) |
| log<sub>10</sub>(R<sub>in</sub>/Ω) | 1.7 to 4 | 50 Ω to 10 kΩ (≈ open). Also run the "open only" case separately |
| L<sub>ind</sub> | 0 to 400 pH | R<sub>ind</sub>=ωL/Q with Q=15. Parasitic shunt C<sub>p</sub> from the Yue–Wong model |

**Objectives:** (1) max f<sub>3dB</sub>; (2) max η<sub>0</sub> = |I<sub>load</sub>(f<sub>ref</sub>)| / (N·i<sub>PD</sub>(f<sub>ref</sub>)), with f<sub>ref</sub> = 1 GHz. η<sub>0</sub> ≈ 1 for an open input and ≈ 0.5 for 50 Ω.
**Constraints:** peaking ≤ 1.5 dB; group-delay variation ≤ 5 ps up to f<sub>3dB</sub>; optionally |S<sub>22</sub>| ≤ −10 dB.
**Baselines (same code):** B1 periodic + 50 Ω; B2 Wu (open, aperiodic); B3 Fu (50 Ω, GA aperiodic); B4 Wei (open, periodic, inductor).
**Reporting:** Pareto plot, hypervolume, the 3 representative designs (max-BW, knee/balanced, max-power) with full geometry tables.

---

## 10. Planned figures and tables (journal paper)

1. Schematic of the hybrid TWPD with the equivalent circuit (draw.io or Inkscape, free).
2. Validation overlay: Gates 0 to 3 (ours vs published), as a 2×2 panel.
3. Ablation frequency responses: periodic / aperiodic / inductor / hybrid.
4. **Pareto fronts (N=4, N=8) with baselines B1 to B4** (the key figure).
5. Geometry of the 3 representative designs plus their |H(f)|, phase and group delay.
6. Current-splitting ratio and impedances seen by each PD.
7. Phasor diagram of each PD's contributions at f<sub>3dB</sub>.
8. N-scaling: BW and P<sub>RF,max</sub> vs N.
9. Monte Carlo histograms, yield and tornado chart.
10. Link test: EVM vs carrier frequency, or PAM-4 eyes/BER.
- Table I: model parameters. Table II: gate results. Table III: optimized designs. Table IV: comparison with the literature (BW, RF power, termination, method).

---

## 11. Publication strategy

**Order of work:** (1) conference paper after M2 (Week 7 to 9) → (2) journal paper submitted in Week 12 → (3) thesis.
Journal review takes about 2 to 6 months, so **"submitted" by graduation and "accepted" afterwards** is the realistic goal.

| Target | Type / rank (check the current SJR/JCR) | Fit | Note |
|---|---|---|---|
| **J. Lightwave Technology** (IEEE/Optica) | Q1 | ★★★ | Published Wu 2018 and Fu 2023. First choice |
| **Optics Express** (Optica) | Q1/Q2 depending on the index | ★★★ | Published Wei 2022. Open access with an APC; check for a waiver |
| **Optics & Laser Technology** (Elsevier) | Q1 | ★★ | Accepts simulation and design work; no fee on the subscription route |
| **IEEE Trans. Microwave Theory & Techniques** | Q1 | ★★ | Fits if you emphasize the microwave-circuit side |
| IEEE Access / IEEE Photonics Journal | Q1–Q2 / Q2 | ★★ | Faster, with an OA fee. A good backup |
| Optical and Quantum Electronics / Optics Communications | Q2 | ★ | Safety net |
| **Conferences:** IEEE Photonics Conference (IPC), Intl. Topical Meeting on Microwave Photonics (MWP), CLEO, OECC, ACP, and IEEE Xplore-indexed conferences of IEEE Bangladesh Section | — | ★★ | **Check the 2027 deadlines in Week 1** and pick the one that fits Week 8 to 10 |

**Title ideas**
- "Pareto-Optimal Co-Design of Aperiodic Loading and Inductive Peaking for High-Power, High-Speed Silicon Traveling-Wave Photodetectors"
- "Breaking the Bandwidth–Output-Power Trade-off of Unterminated Ge/Si Traveling-Wave Photodetectors via Multi-Objective Optimization"

**Ethics:** your supervisor is a co-author. Cite every equation source. Redraw figures rather than copying them. Disclose AI assistance as the journal requires. Do not tune "unknown" parameters per gate (one calibration set only).

---

## 12. Journal paper outline (JLT style, 8 to 10 pages)
1. **Introduction:** high-power PD need (MWP/RoF/6G) → TWPD → 50 Ω problem → Wu/Fu/Wei fixes → gap → our contributions (bulleted).
2. **Device and Model:** architecture; PD circuit; CPW circuit; TMM + inductor; metrics (f<sub>3dB</sub>, η<sub>0</sub>, peaking, group delay, S<sub>22</sub>, P<sub>RF</sub>).
3. **Validation:** Gates 0 to 3 table and figure; MNA cross-check.
4. **Hybrid Architecture and Multi-Objective Optimization:** variables, objectives, NSGA-II settings, Pareto results, baselines.
5. **Physical Mechanism:** ablation, splitting ratio, phasors, design rules.
6. **Scalability and Robustness:** N-scaling, Monte Carlo yield.
7. **Link-Level Performance:** EVM or PAM-4.
8. **Conclusion.** Data and code availability (GitHub/Zenodo).

## 13. Thesis outline (BUET)
1. Introduction (motivation, objectives, research questions, contributions, organization)
2. Background and Literature Review (PD physics, Ge-on-Si PD, high-power limits, TL theory, TWPD history, peaking, optimization)
3. Analytical Modeling of the Silicon TWPD
4. Model Validation
5. Hybrid TWPD: Multi-Objective Optimization and Physical Insight
6. Robustness, Scalability and Link-Level Evaluation
7. Conclusion and Future Work (fabrication via MPW, dual-fed TWPD, T-coils, 100 GHz unit cells)
Appendices: parameter tables, MATLAB code listing/repository, derivations.

---

## 14. Software

| Need | Tool | Status |
|---|---|---|
| Core model, plots | MATLAB R2025b | ✅ installed |
| S-parameter utilities, CPW cross-check | RF Toolbox (`sparameters`, `abcd2s`, `txlineCPW`) | ✅ installed |
| Spiral inductor EM check (optional) | RF PCB Toolbox (`spiralInductor`) or Sonnet Lite (free) | ✅ installed / free |
| Statistics, Monte Carlo | Statistics and Machine Learning Toolbox (`lhsdesign`, `normrnd`) | ✅ installed |
| PAM-4/QAM/OFDM, EVM, equalizer | Communications Toolbox | ✅ installed |
| Multi-objective GA | Global Optimization Toolbox (`gamultiobj`) | ❌ missing → try Add-On Explorer; else own NSGA-II or Python `pymoo` (free) |
| Parallel speed-up | Parallel Computing Toolbox | ❌ missing (not essential; the model is fast) |
| Digitizing published plots | WebPlotDigitizer | free |
| Independent circuit check (optional) | Qucs-S / ngspice | free |
| Writing | Overleaf (IEEE/Optica templates), Zotero for references | free |
| Figures | MATLAB `exportgraphics`, Inkscape, draw.io | free |

---

## 15. Risks and mitigations

| Risk | Probability | Mitigation |
|---|---|---|
| A gate does not match (unknown metal σ, t, ρ<sub>sub</sub>) | Medium | Single global calibration by least squares, reported transparently. A ±5 to 10% match is acceptable when trends are correct |
| Novelty overlap found | Low–medium | Fallback novelties (§5.3); robustness + Pareto are still new |
| No `gamultiobj` | Certain now | Own NSGA-II (validated on ZDT1) or `pymoo` |
| Optimizer finds unphysical "spiky" designs | Medium | Peaking and group-delay constraints, plus Monte Carlo |
| Time overrun | Medium | Tiers: T1 is enough for the thesis; T2 for the journal; drop T3 first |
| Journal rejection | Medium | Prepare the backup journal list; address reviewer comments fast |

---

## 16. How to work with AI efficiently
1. **Start every new AI session** with: *"Read `AI_CONTEXT.md` and `THESIS_PLAN.md`. We are in Week X, task Y."*
2. **Ask for one function at a time**, with a unit test, for example: *"Implement `pd_unit.m` per AI_CONTEXT §3.1 and write `tests/test_pd_unit.m` that checks Gate 0A."*
3. **Never accept a number without a gate.** Ask the AI to run the validation script after every change.
4. **Keep `logbook.md`** (date, what changed, gate results). Paste its last entries into a new session.
5. Ask the AI to **explain** each equation in plain language as you implement it. This is your viva preparation (see LEARNING_GUIDE).
6. Long tasks: you can use `/goal` for multi-hour autonomous work (e.g., "make all gates pass"), and `/plan` before a big refactor.

---

## 17. What I changed from the earlier Gemini context (`twpd_matlab_context.md`) and why
1. **Δ convention clarified.** Wu uses N−1 spacings with PD1 at the input end. Fu uses N spacings where **Δ<sub>1</sub> is the lead from the 50 Ω input to PD1** (390 µm). The code now has a separate input lead Δ<sub>0</sub>.
2. **S<sub>11</sub> → S<sub>22</sub>.** With an open or terminated *input*, the meaningful reflection is at the **output (load) port**, as Wu Fig. 7(c) plotted. The objective was changed to a constraint on |S<sub>22</sub>|.
3. **200–224 Gb/s PAM-4 removed** as a main claim. 40 to 60 GHz TWPDs cannot support it realistically, and TWPDs are mainly analog/MWP devices. Use 64-QAM OFDM EVM (MWP) or 112 Gb/s PAM-4 instead.
4. **Wei 2022 metal stack.** Two metal layers, t<sub>1</sub>=0.5 µm and t<sub>2</sub>=0.7 µm, substrate 12 Ω·cm and 725 µm, so *not* t = 2 µm. Wei's Eq. (2) has a typo in the off-diagonal terms: use Wu Eq. (12).
5. **The I<sub>1</sub>/I<sub>2</sub> naming flips between papers.** Wu/Wei: I<sub>1</sub> = slow diffusion. Fu: I<sub>1</sub> = fast drift. The code uses `A_slow, tau_slow, A_fast, tau_fast` to avoid mistakes.
6. **Yu 2012 is essential, not secondary.** It defines G<sub>sub</sub>, C<sub>ssub</sub> and C<sub>sub1</sub> in Wu Eqs. 9 to 11.
7. **The 3% tolerance was relaxed to 5% (10% for Wei).** Published values come from fitted parameters and an HFSS inductor that we model in lumped form. 3% would be unrealistically strict.
8. **Toolbox reality:** `gamultiobj` is not installed (see §14).
9. A numerically safe k′ formula was added for the elliptic integrals (AI_CONTEXT §3.2). Near k → 1, direct `1-k^2` loses precision.
