# Learning Guide: The Physics and Engineering Behind Our TWPD Thesis

> Purpose: by the end of the thesis you should be able to explain **every equation, every figure and every design choice** in simple words. Work through one or two modules per week, alongside the build tasks in [THESIS_PLAN.md](THESIS_PLAN.md) §7. Each module has: **Idea** (plain words), **Key equations**, **Read**, and **Check yourself**.

---

## Module 1: How a photodetector works (Week 1)

**Idea.** Light enters a semiconductor. Each photon with energy above the bandgap creates an electron–hole pair. A reverse-biased PIN junction has a strong electric field in the intrinsic (i) region, which sweeps the electrons and holes to the contacts. This flow of carriers is the **photocurrent**.

**Key equations**
- Photon energy: E = hc/λ. At 1550 nm, E ≈ 0.8 eV.
- Responsivity: R = η q λ / (h c) ≈ η × 1.25 A/W at 1550 nm. So R = 0.8 A/W means the quantum efficiency η ≈ 64%.
- Speed (bandwidth) has two limits:
  - **Transit time:** carriers need time to cross the i-region of width d, so f<sub>T</sub> ≈ 0.45 v<sub>sat</sub>/d.
  - **RC:** the junction capacitance C<sub>j</sub> charges through the resistances, so f<sub>RC</sub> = 1/(2πRC).
  - Total: 1/f<sub>3dB</sub>² ≈ 1/f<sub>T</sub>² + 1/f<sub>RC</sub>² (equation in the Optica 2026 paper).
- RF output power into a load R<sub>L</sub>: P<sub>RF</sub> = ½ I<sub>ac</sub>² R<sub>L</sub> (Photonics 2025 review, Eq. 8). If the current doubles, power becomes 4×, which is **+6 dB**. Remember this; it is the reason the open input matters.

**The core trade-off.** A **small** detector is fast (small C, short transit) but **saturates** at high optical power (space-charge screening, heating). A **large** detector handles power but is **slow**. The TWPD exists to get around this trade-off.

**Why germanium?** Silicon is transparent at 1310/1550 nm. Germanium absorbs there (direct gap ≈ 0.8 eV) and can be grown on silicon in CMOS foundries. That makes the "Ge-on-Si waveguide PD" the standard detector in silicon photonics.

**Read:** Chrostowski & Hochberg, *Silicon Photonics Design* (detector chapter); Saleh & Teich, *Fundamentals of Photonics* (semiconductor photon detectors chapter); the Photonics 2025 review §2.1–2.4; the Optica 2026 paper §2.

**Check yourself**
1. Why does a PD with a 0.8 A/W responsivity have η ≈ 64%?
2. Give two reasons why a small PD saturates at high power.
3. Why does doubling the current give +6 dB and not +3 dB of RF power?

---

## Module 2: The PD equivalent circuit (Week 1 to 2)

**Idea.** For a circuit designer, the PD is a **current source** with some resistors, capacitors and inductors around it (Lee/Cho/Choi 2016, used by Wu, Fu and Wei).

| Element | Physical origin |
|---|---|
| C<sub>j</sub>, R<sub>j</sub> | Junction capacitance and leakage resistance of the PIN |
| R<sub>s</sub> | Series resistance of the doped silicon under the Ge |
| R<sub>int</sub>, L<sub>int</sub> | Resistance and inductance of the metal interconnect |
| C<sub>c-c</sub> | Capacitance between the contact vias |
| I<sub>fast</sub> (drift) | Carriers created in the high-field region move quickly (time constant ≈ 2 to 3 ps) |
| I<sub>slow</sub> (diffusion) | Carriers created in low-field regions diffuse slowly (≈ 10 to 60 ps). This causes the early "droop" in the response |

The source term is i<sub>PD</sub>(ω) = P·r·[A<sub>slow</sub>/(1+jωτ<sub>slow</sub>) + A<sub>fast</sub>/(1+jωτ<sub>fast</sub>)], a sum of two single-pole low-pass filters.

**Norton's theorem** (Wu Eqs. 1 to 3) turns the whole PD into one current source i′<sub>PD</sub> in parallel with one admittance Y<sub>PD</sub>. This is the shape the transfer-matrix method needs.

**Read:** Wu 2018 §II (Fig. 2, Eqs. 1 to 3); Lee 2016 PTL (to add).

**Check yourself**
1. Why does a measured PD response fall a little at low frequency (a few GHz) before the main roll-off?
2. Derive Wu Eq. (1) yourself as a current divider. (Do this on paper; it is a common viva question.)
3. What happens to f<sub>3dB</sub> of a single PD if the load changes from 50 Ω to 25 Ω? (Gate 0B: 50 → 60 GHz.) Why?

---

## Module 3: Transmission lines and ABCD matrices (Week 1 to 2)

**Idea.** At tens of GHz, a 400 µm metal line is no longer "just a wire". Signals travel on it as **waves**, with a characteristic impedance Z<sub>c</sub> and a propagation constant γ = α + jβ. When a wave reaches an impedance that differs from Z<sub>c</sub>, part of it **reflects**.

**Key equations**
- Per unit length the line has series Z = R + jωL and shunt Y = G + jωC. Then γ = √(ZY) and Z<sub>c</sub> = √(Z/Y).
- Reflection coefficient: Γ = (Z<sub>L</sub> − Z<sub>c</sub>)/(Z<sub>L</sub> + Z<sub>c</sub>). An open end has Γ = +1 (total reflection, same sign).
- Input impedance of a line of length ℓ: Z<sub>in</sub> = Z<sub>c</sub>(Z<sub>L</sub> + Z<sub>c</sub> tanh γℓ)/(Z<sub>c</sub> + Z<sub>L</sub> tanh γℓ). A line that is a quarter-wavelength long turns a short into an open and an open into a short.
- **ABCD matrix:** [V₁; I₁] = [A B; C D][V₂; I₂]. For a line: A = D = cosh γℓ, B = Z<sub>c</sub> sinh γℓ, C = sinh γℓ / Z<sub>c</sub>. **Cascading elements = multiplying their matrices.** A shunt admittance Y has the matrix [1 0; Y 1].
- S-parameters: S<sub>22</sub> is how much of a wave sent *into the output port* comes back. Group delay is τ<sub>g</sub> = −dφ/dω. Its variation (ripple) distorts signals.

**Read:** Pozar, *Microwave Engineering*, Ch. 2 (transmission-line theory) and Ch. 4 (ABCD, S-parameters).

**Check yourself**
1. Why does Wu use the **inverse** of the ABCD matrix in Eq. (12)?
2. Compute Γ for an open end, a short, and a 50 Ω load on a 50 Ω line.
3. Why is a 25 µm line "electrically short" at 30 GHz but a 400 µm line not? (Hint: compare with the wavelength, λ ≈ c/(f·n), which is millimetres.)

---

## Module 4: Coplanar waveguide (CPW) on silicon-on-insulator (Week 2)

**Idea.** A CPW is a signal strip (width W) between two ground strips (width W<sub>g</sub>), separated by gaps S, all on top of SiO₂ on a lossy Si substrate. To get C per unit length we use:
- **Conformal mapping:** a mathematical transformation that turns the CPW cross-section into a simple parallel-plate capacitor. The result is a ratio of **complete elliptic integrals**, K(k′)/K(k), where k depends only on the geometry (Wu Eqs. 7 and 8).
- **Partial capacitance:** split the layered stack (air / SiO₂ / Si) into separate single-layer problems and add their capacitances (Wu Eqs. 4 to 6).
- The **lossy Si substrate** adds a conductance G<sub>sub</sub> and extra capacitances (Wu Eqs. 9 to 11; derivation in Yu & Bogaerts 2012).
- **Skin effect:** at high frequency, current crowds into a surface layer of depth δ = 1/√(π f μ σ). For aluminium at 50 GHz, δ ≈ 0.38 µm, which is much thinner than the 2 µm metal. So R rises roughly as √f and the internal inductance falls. Heinrich 1993 gives closed-form R(f) and L(f).

**Read:** Wu 2018 §II (Fig. 3); Yu & Bogaerts 2012 §II; Heinrich 1993 §II–III; Simons, *Coplanar Waveguide Circuits, Components, and Systems*, Ch. 2.

**Check yourself**
1. In Wu Fig. 5, why does a narrow signal line (small W) and a wide gap (large S) give more bandwidth? (Hint: the PDs add capacitance, which pulls the impedance below 50 Ω. A narrow W and wide S raise the line impedance back toward 50 Ω.)
2. What is the MATLAB `ellipke` trap, and how do you avoid it?
3. Why can R<sub>Si</sub> be neglected (Wu §II)?

---

## Module 5: Traveling-wave photodetector physics (Week 3, the heart of the thesis)

**Idea in 5 steps**
1. **Split the light.** An MMI tree divides strong input light equally over N PDs, so each PD sees only P/N and stays out of saturation. This gives high total power.
2. **Collect the currents on a transmission line.** Each PD injects its current into the CPW. The PDs' capacitance is spread along the line (a "loaded line", or artificial transmission line), so it does not add up into one big RC.
3. **Each PD's current splits in two.** About half goes **forward** toward the load and half goes **backward** toward the input. The split ratio depends on the impedances seen on each side (Fu 2023 Fig. 4).
4. **The input-termination dilemma.**
   - With **50 Ω at the input**, the backward half is absorbed. There are no reflections, so the bandwidth is good, but **half the current is wasted**, which costs **−6 dB** of RF power.
   - With an **open input**, the backward half reflects and comes back to the load, so all the current is used (**+6 dB**). But the reflected part arrives **later**, because it travels an extra distance of twice the PD-to-input length. At high frequency this delay becomes a large phase difference, the reflected and direct currents **partly cancel**, and the **bandwidth drops** (19.4 vs 26.5 GHz in Wu).
5. **The fixes.**
   - **Aperiodic spacing (Wu 2018, Fu 2023):** make the spacings uneven, close together near the input and wide near the output, or with a long lead before the first PD. The local loaded impedance then differs on the two sides of each PD, and the impedance looking toward the input peaks at its quarter-wave frequency. More current goes **forward directly**, less is reflected, and there is less cancellation. Reversing the order hurts the bandwidth (25.7 → 18.4 GHz) because the reflected paths become longer.
   - **Inductive peaking (Wei 2022):** a small spiral inductor at the output resonates with the total capacitance, at roughly f ≈ 1/(2π√(LC)). This produces a gain bump that lifts the high-frequency roll-off.
   - **Our idea:** these two fixes act through **different mechanisms** (current-split asymmetry vs. capacitance resonance), so combining them, and also choosing the input resistor, should do better than either one alone. Because "better" has two meanings (speed and power), we optimize for both.

**Useful formulas**
- Loaded-line impedance (Wu Eq. 16): Z<sub>load</sub> ≈ √( Z / (Y + jωC<sub>PD</sub>/Δ) ). Wider spacing Δ dilutes the PD capacitance and raises the impedance.
- Bragg frequency of a periodic loaded line: f<sub>Bragg</sub> = c/(π n<sub>RF</sub> Δ). Periodic structures show a strong ripple near it. Aperiodic spacing breaks this condition.
- Velocity matching: optical delays should satisfy (d<sub>n+1</sub>−d<sub>n</sub>)/v<sub>g</sub> = Δ<sub>n</sub>/v<sub>e</sub>. For Δ much smaller than the RF wavelength this barely matters (Wu Fig. 6; Wei Fig. 5: only for Δ ≳ 85 µm).

**The transfer-matrix + superposition method (Wu Eqs. 12 to 15) in words**
- Walk along the device from the input to the output, multiplying the matrix of each line section and each PD shunt, and **adding each PD's current** as you pass it. This gives the "particular" solution.
- The unknown input voltage V₀ adds a second, "homogeneous" solution.
- Two boundary conditions, one at each end (Z<sub>in</sub> and Z<sub>load</sub>), give two equations for two unknowns (V<sub>load</sub>, V₀). Solve them.

**Read:** Wu 2018 (all); Fu 2023 §II; Wei 2022 §2; Lin 1997 TMTT; Murthy 2003; Giboney 1997.

**Check yourself**
1. Explain to a friend, without equations, why an open input gives more power but less bandwidth.
2. Why does Fu's GA put about 390 µm of line *before* the first PD?
3. Why are optical delay lines unnecessary for 25 µm spacing?
4. What is the Bragg frequency for Δ = 400 µm, and why does it not limit Wu's aperiodic design?

---

## Module 6: Inductive peaking (Week 5)

**Idea.** A capacitor's impedance falls with frequency (1/jωC), which shunts the signal away at high f. An inductor's impedance rises (jωL). Put in the right place, the inductor **cancels part of the capacitive effect** near the resonance f<sub>0</sub> = 1/(2π√(LC)). This gives a controlled gain bump that extends the bandwidth.
- Too little L: no effect. Too much L: a large peak (ringing, group-delay distortion, a peaking-constraint violation). **Flatness matters as much as bandwidth.** This is why we constrain peaking to ≤ 1.5 dB.
- Real on-chip inductors have loss (finite Q, R = ωL/Q) and parasitic capacitance. We model this with a π-model (Yue & Wong 1998). The Mohan 1999 formula converts L into a spiral size.

**Read:** Gould 2012 and Novack 2013 (Opt. Express); Wei 2022; Razavi, *Design of Integrated Circuits for Optical Communications* (broadband/peaking chapter).

**Check yourself**
1. Why does an 8-stage TWPD need a larger inductor than a 4-stage one (250 vs 220 pH)?
2. What does a low Q do to the peaking benefit?

---

## Module 7: Optimization: GA, NSGA-II and Pareto fronts (Week 5 to 6)

**Idea.**
- A **genetic algorithm** keeps a population of candidate designs. It **selects** the better ones, **crosses** them (mixes their parameters) and **mutates** them (small random changes), and repeats over generations. Fu 2023 used it with a single goal: bandwidth.
- **Two goals that fight each other** (bandwidth vs. output power) have no single best design. Instead there is a set of **Pareto-optimal** designs: you cannot improve one goal without making the other worse. That set is the **Pareto front**.
- **NSGA-II** (Deb 2002) finds the front using three ideas: *non-dominated sorting* (rank the designs by front), *crowding distance* (keep the front evenly spread) and *elitism* (never lose the best designs).
- **Hypervolume** is the area dominated by the front, a single number for comparing fronts. The **knee point** is the "best compromise" design.
- **Constraint handling:** a feasible design always beats an infeasible one. Among infeasible designs, the smaller violation wins.

**Read:** Deb 2002 (IEEE TEVC); Deb, *Multi-Objective Optimization Using Evolutionary Algorithms*; Fu 2023 §II (GA flowchart).

**Check yourself**
1. Design A has (50 GHz, η = 0.6) and design B has (45 GHz, η = 0.9). Does either dominate the other?
2. Why do we run 5 random seeds?
3. Why would a single-objective GA on bandwidth always choose a 50 Ω input?

---

## Module 8: Fabrication tolerance and Monte Carlo (Week 8)

**Idea.** Real chips differ from the design. C<sub>j</sub> varies ±5 to 10% across a wafer, metal widths by ±0.1 to 0.2 µm, inductors by ±10%. A **Monte Carlo** study simulates thousands of random "fabricated" copies to estimate the **yield**, the fraction that still meets the specification. Designs with sharp resonant peaking are usually fragile. A **tornado chart** shows which parameter matters most.

**Check yourself:** Why might the maximum-bandwidth Pareto design have a lower yield than the knee design?

---

## Module 9: Link-level metrics (Week 9)

- **Noise:** shot noise ⟨i²⟩ = 2qIB, dark-current noise 2qI<sub>D</sub>B, thermal noise 4kTB/R<sub>L</sub> (Photonics 2025 review, Eqs. 9 to 12). SNR = signal power / total noise power.
- **Analog radio-over-fiber (our main application):** RF output power, link gain and noise figure (Cox 2006). Higher photocurrent improves link gain, NF and dynamic range. This is why high-power PDs matter.
- **EVM (error vector magnitude):** the average distance between received and ideal QAM constellation points, as a % of the signal. A non-flat |H(f)| or group delay over the signal band increases EVM.
- **PAM-4:** 4 amplitude levels carry 2 bits/symbol. 112 Gb/s = 56 GBd needs roughly ≥ 0.5 to 0.75 × 56 GHz of bandwidth plus equalization (FFE). Eye height and BER are the metrics.

**Check yourself:** Why is group-delay ripple more harmful for a 2 GHz-wide OFDM signal than for a single tone?

---

## Module 10: Research skills

- **Reading a paper (3 passes):** (1) title, abstract, figures, conclusion; (2) the method in detail, re-deriving the equations; (3) critique: what is assumed, what is missing (that is where the gaps are).
- **Digitizing figures:** use WebPlotDigitizer and save CSVs with the figure number in the file name.
- **Writing:** every claim needs a number or a citation. Figures must be readable in grayscale with labelled axes and units.
- **Reproducibility:** results are produced by scripts, saved with parameters and a git hash, and the code is released on GitHub/Zenodo.

---

## Glossary
| Term | Meaning |
|---|---|
| TWPD | Traveling-wave (distributed) photodetector: N PDs on one transmission line |
| MMI | Multimode interference coupler, used as a 1×2 optical splitter |
| CPW / GSG | Coplanar waveguide / ground-signal-ground electrode |
| Termination | Resistor at the line's input end (50 Ω or open) |
| Aperiodic loading | Unequal PD spacings |
| Inductive peaking | Using an inductor to cancel capacitance and extend bandwidth |
| f<sub>3dB</sub> | Frequency where RF output power drops to half (−3 dB) of its low-frequency value |
| η<sub>0</sub> | Fraction of the total photocurrent delivered to the load at low frequency |
| Pareto front | The set of best trade-off designs |
| Yield | The fraction of fabricated devices meeting the specification |
| MWP / RoF | Microwave photonics / radio-over-fiber |

---

## Viva practice: questions and short answers
1. **What problem does your thesis solve?** It gets high speed *and* high RF output power from a silicon photodetector array at the same time.
2. **Why not just use one big PD?** A big PD has high capacitance and long transit time, so it is slow. A small PD saturates. Splitting over N PDs avoids both problems.
3. **What does the 50 Ω input termination cost?** Half of the current, i.e. 6 dB of RF power.
4. **Then why not always leave the input open?** The backward current reflects, arrives late and partly cancels the forward current at high frequency, so the bandwidth drops.
5. **How does aperiodic spacing help?** It makes the impedances on the two sides of each PD unequal, so more current goes forward directly and less reflected current is available to cancel.
6. **How does the inductor help?** It resonates with the array capacitance and lifts the high-frequency response.
7. **What is new in your work?** We combine both fixes plus the termination choice, optimize for speed and power together (a Pareto front), explain why it works, and test robustness and link performance.
8. **How do you know your model is right?** It reproduces three published papers (Wu, Fu, Wei) within 5 to 10%, and an independent nodal solver agrees with it.
9. **Why multi-objective instead of single-objective?** Bandwidth alone always favours throwing away power (a 50 Ω input). Only a Pareto front shows the real trade-off.
10. **Biggest limitation?** It is a small-signal linear model. Saturation is handled through per-PD limits, and the inductor is lumped (no full-wave EM). There is no fabrication. All of these are future work.
11. **Why MATLAB and not HFSS/TCAD?** The analytical model is validated against measurements, runs in milliseconds and enables optimization and Monte Carlo over thousands of designs, which full-wave EM cannot do in reasonable time.
12. **What would you do with a fabrication run?** Tape out the knee design and the baselines on an MPW (imec/AMF), and measure S21 and saturation as Fu and Wei did.
