# Preregistration record — polygon test (the law of the manuscript on the polygon of the prior work)

This file is the English translation of the private preregistration record of the polygon test. The record is append-only: a written line is not changed afterwards, and every section starts with its recording time.

> **Notes on this translation (package v1.1.0).**
> 1. First commit of the record in the private repository: **2026-12-08 13:28:19 +0300**. The whole record entered the repository in this one commit, after the runs with the flap had been made (their production times, 10:58–13:17 on the same day, are stored inside each `run_*.json`). The section times below are the times written into the file when each section was appended; they are not commit times. Each law table quotes the production time of its law file, and each law file comes from the flat structure only (`drivers/polygon_law.py`).
> 2. One line of the original header (internal working information, not part of the record) is omitted. Nothing else is left out.
> 3. File references point to the package (`src/`, `drivers/`, `data/polygon/results/`). A reference marked † is a working file of the study that is not shipped. The vertices of the polygon, cited in the original from the working report, are in `src/polygon_geometry.py`.
> 4. The sha256[:16] prefixes and the script hashes are those of the private originals at recording time. The package files carry translated keys and strings, so their hashes differ; the numbers are the same (checked by script).
> 5. Labels: PR-n = section n of the record; O1a, O2b, … = the predictions; K / E = keep the basis / enrich (the original uses Turkish initials for the sections, the predictions and "enrich"); the form labels L0, L1, L2, M, Y are those of the data files. "Section 6.5", "Eq. (tauT)" and "Eq. (channels)" refer to the manuscript at recording time (LaTeX labels).

First recorded: **2026-12-08 10:57:18** (local time). Up to this moment only the FLAT structure A had been solved (`data/polygon/results/A_k3_s1_d*.json`, `data/polygon/results/law_full_s1.json`); no changed structure (with a flap, extended, with the hole filled, subset) had been built or solved (the result folder contained no `run_*` or `inplane_*` file).

## PR-0. Protocol (for all cases, fixed before the computation)

1. **Structure.** Polygon A of the prior work (Mörlein & Manteuffel, Fig. 3(a); vertices in `src/polygon_geometry.py`). Flap edge E4 (P4→P5, 1.2472λ). Structure scale s = 1 is the structure of the prior work; s ≠ 1 is a similar enlargement of the same polygon (size sweep).
2. **Excitations.** The six plane waves of the manuscript, in the edge frame (E1: θ = 0, E ∥ edge; E2: θ = 0, E ⊥ edge; E3 / E4: θ = 30°, φ = 0, E ∥ edge / H ∥ edge; E5 / E6: θ = 45°, φ = 60°, θ / φ polarization). Three delta-gap ports (single RWG edge, 0.03λ; centre and current direction in the edge frame): Pa (0.25, 0.294)·s, current normal to the edge; Pb (0.25, 0.60)·s, current parallel to the edge; Pc (−0.72, −0.30)·s, far.
3. **Mesh family.** Structured graded band at the flap edge, h_e = 0.01 / 0.005 / 0.0025λ (level 21 / 1 / 22), growth 1.5; 40 cells/λ along the edge; the remaining region unstructured (0.03λ at the edges, at most 0.085λ inside). The flap cells are refined together with h_e: uniform for Δ ≤ 0.03λ, number of cells max(2, round(Δ/h_e)); the graded rule of the manuscript for Δ ≥ 0.035λ. On the partial flap the mesh along the edge is refined to 0.003λ at the flap ends.
4. **Measure.** Mode-free floor τ = ‖(T_B − Π_+T_BΠ_+)α‖ / ‖T_Bα‖; ε(N) with the P^{ABA} formula of the prior work in the first N modes of A; N_a = the smallest N for which the truncation error of A itself is ≤ 1e-4, N_b = min(2N_a, N_max). Port: τ_port = ‖Π_−F‖ / ‖F‖ (F: radiation pattern of the 1 V delta-gap feed).
   Mesh value: for Δ = 0.02, 0.05, 0.1λ three levels (21 / 1 / 22) and Richardson (if monotonic and the observed order is 0.3…3; otherwise first order 2τ_22 − τ_1, flagged). For the other Δ values, the partial flap and the scale sweep two levels (1 / 22) and the first-order extrapolation 2τ_22 − τ_1. The raw level values are always reported as well.
5. **Law.** Manuscript Eq. (tauT), with the protocol of the manuscript: edge coefficients from the flat-structure solution with h_e = 0.0025λ, I(d)/(2√d) at the cell boundaries, window 0.020 ≤ d ≤ 0.135λ, second-degree fit; K-matrix factors ρ_n explicit; denominator ‖f_A′‖² (in-plane extension 2βΔ at the flap edge; ratio from level 1). The law is taken from the finest level, without Richardson.
   For the full-edge flap the **primary form is L0**: the full-edge law of the manuscript, no tip model. Secondary forms: **L2** = the tip model of manuscript Section 6.5 at both ends (ℓ = L_e; profiles and aJ = 0.5708, aQ = −0.8943 from the calibration of the manuscript, no re-tuning); **L1** = an intermediate form of this study: tip profile only at the P4 end and half of the level shift (not in the manuscript; reason in PR-2).
   For the partial flap the **primary form is M**: the tip model of manuscript Section 6.5 (same constants). Secondary: **Y** = plain restriction.
6. **Comparison criterion.** Ratio R = τ_measured / τ_law. Validation band of the manuscript (square plates, full edge, normal flap; number file of the manuscript, lines 334–342): Δ = 0.02λ: 0.994–1.000 (|R − 1| ≤ 0.7%); 0.05λ: 0.983–0.998 (≤ 1.8%); 0.1λ: 0.947–0.990 (≤ 5.3%); floor below the law (R ≤ 1). Partial flap (with the tip model; Δ = 0.02 and 0.05λ, ℓ = 0.25 / 0.5 / 0.75λ): ≤ 10% (0.908–1.027); plain restriction: ≤ 28%.

## PR-1. In-plane control (Task 2)

Cases: D1 = A + in-plane strip along E4, Δ = 0.02 / 0.05 / 0.1λ (Ω_B is NOT a subset of Ω_A; condition (31) of the prior work does not hold, but the structure lies in the same plane); D2 = A with the hole filled (Ω_B ⊋ Ω_A); D3 = structure B of the prior work (Ω_B ⊂ Ω_A; independent mesh; the prior work's own case); D4 = reverse direction: the basis is formed by the modes of B of the prior work, the scatterer is A.
- **O1a (exact):** mode-free floor τ ≤ 1e-12 in the four cases and six excitations (Proposition 1 and mirror symmetry; expected level is round-off, ≈ 1e-16…1e-15). In D1 and D2 the port-fed τ_port is also ≤ 1e-12.
- **O1b (no plateau):** in D1 (three Δ), D2 and D3 ε(N) keeps decreasing with the number of modes: ε(N_b)/ε(N_a) ≤ 0.2 for all six excitations (in-plane extension on the 1λ plate of the manuscript: 0.02–0.084).
- **O1c (D4, no quantitative prediction):** the floor is zero; ε(N) decreases monotonically, but the number of computable modes of the small structure (|λ_n| ≤ 1e8) is limited, so ε(N_max) can remain large. This is a truncation error, not a floor; distinguishing measure: ε(N_max) ≫ τ while the mode-free τ ≤ 1e-12.

## PR-2. Out-of-plane flap: plateau and law (Task 3)

- **O2a (plateau; criterion of the manuscript):** in all flap cases and six excitations |ε(N_b)/ε(N_a) − 1| ≤ 5% and |ε(N_b)/τ − 1| ≤ 1e-3 (manuscript: 1.9–2.0% and 1.8e-4–3.0e-4).
- **O2b (law, full edge, PRIMARY):** R = τ_Richardson / τ_L0 within the band of the manuscript: |R − 1| ≤ 0.7% at Δ = 0.02λ, ≤ 1.8% at 0.05λ, ≤ 5.3% at 0.1λ, for all six excitations (18 values); in addition R ≤ 1. If a single value falls outside the band, "the band did not hold for this structure" is written.
- **Open doubt before the computation (comment):** this polygon departs from the validation set of the manuscript at one point: the interior angle at the P4 end is 157.2°, i.e. the plate edge continues almost straight beyond the flap end. This resembles a partial-flap end; in the manuscript a partial-flap end lowers the current moment and raises the charge moment. L0 does not contain this. My expectation: the true value lies between L0 and L2 (best estimate L1); deviation towards R < 1 for the excitations of the E ∥ edge type (E1, E3, E5) and towards R > 1 for those of the charge type (E2, E4); size at most the L2/L0 difference (last line of the table below). I therefore see a real chance that O2b fails at Δ = 0.1λ, perhaps at 0.05λ.
- **O2c (secondary):** |τ_Richardson / τ_L1 − 1| within the band of the manuscript. **O2d (secondary):** τ_Richardson lies between L0 and L2 (1% margin at both ends).
- **O2e (channels):** measured odd output share ‖Π_−T_BΠ_+α‖/‖T_Bα‖ ↔ law channel 1, measured even output share ‖Π_+T_BΠ_−α‖/‖T_Bα‖ ↔ law channel 2, each in the same band. In E2 channel 2 is exactly zero (symmetry; round-off level expected). No band for the Π_−T_BΠ_− share; O(τ²) expected.
- **O2f (partial flap, PRIMARY M):** ℓ = 0.25 / 0.5 / 0.75λ (in the middle of E4), Δ = 0.02 and 0.05λ: |R − 1| ≤ 10%. Δ > 0.05λ is outside the partial-flap validation range of the manuscript; the numbers are reported without a band. The law tables will be added to this file as a separate section BEFORE the partial-flap solutions (same script, unchanged).

## PR-3. Port-fed radiation (Task 4)

The feed field has no mirror-odd part; therefore in port-fed radiation only channel 1 (Π_−T_BΠ_+) acts, and the law contains only the terms n = 1, 3: τ_port = ‖f_1‖ / (‖f_A′‖² + ‖f_1‖²)^{1/2}.
- **O3a:** R_port = τ_port,Richardson / τ_port,L0 within the plane-wave band (Δ = 0.02 / 0.05 / 0.1λ: 0.7% / 1.8% / 5.3%), at the three ports. The P4 doubt applies here as well.
- **O3b (identity):** reuse error of the input conductance (radiated power) 1 − ‖Π_+F‖²/‖F‖² = τ_port² (to round-off). For the imaginary part of the complex Y_in this formalism predicts no error (far-field patterns do not carry the reactive energy); reported, no prediction.
- **O3c (plateau):** |ε_port(N_max)/τ_port − 1| ≤ 1% in the cases with τ_port ≥ 2e-3. No plateau is expected at N_a: the truncation error of A's own port pattern at N_a is 0.5–1% (flat-structure data).
- **O3d (receiving mode; port counterpart of channel 2):** mirror-odd incidence share of the short-circuit current of the port under a plane wave ↔ law (reciprocity): in the cases where the predicted share is ≥ 0.5%, for Δ ≤ 0.05λ, difference ≤ 10%. In E2 the share is exactly zero.

## PR-4. Tolerance decision (Task 5)

Rule: if the primary law < ε_tol, "keep the basis" (K), otherwise "enrich" (E). ε_tol = 1% and 3%. Truth: the mesh value of PR-0 item 4. Sweep: Δ ∈ {0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05, 0.06, 0.07, 0.08, 0.1}λ × structure size w ≡ scale s ∈ {0.75, 1, 1.5} (full-edge flap) and in addition flap length ℓ ∈ {0.25, 0.5, 0.75}λ (s = 1) × six plane waves; the ports are counted separately. False acceptance = the law says K, the truth is ≥ ε_tol; false rejection = the law says E, the truth is < ε_tol.
- **O4:** false acceptances 0 in the full-edge cases (the floor lies below the law); false rejections only where the truth lies just below the threshold (truth ∈ [0.947 ε_tol, ε_tol)). The P4 doubt can give false acceptances for the charge-type excitations (E2, E4); they are counted and reported.
The decision tables (K / E) of each structure are recorded below together with its law table; the tables for s ≠ 1 and for the partial flap will be added before their own solutions.

## PR-5. Second basis (Task 6)

Definition: current basis {u_n} on A; the patterns g_n = S_A u_n are orthogonalized in order (Q_N); reuse f_N = Q_N [Q_N^H T_B Q_N^*] Q_N^T α (for CM it reduces to the P^{ABA} formula of the prior work). Bases: (i) characteristic modes; (ii) right singular vectors of Z_A; (iii) eigenvectors of R_A = Re Z_A (radiation modes). Numerically dependent patterns are dropped (remaining norm ≤ 1e-10 ‖S_A‖).
- **O5:** at full (numerical) rank the error equals the mode-free τ in all three bases: |ε_full/τ − 1| ≤ 1e-3 (Δ = 0.02 / 0.05 / 0.1λ, six excitations). In the in-plane control (Δ = 0.05λ) the error at full rank is at least 10 times below the floor of the flap with the same Δ. The convergence rate (how many vectors are needed) depends on the basis; no prediction.

## PR-6. Cost (Task 7; an expectation, not a prediction)

Reuse does not remove the filling and the factorization of Z_B; the additional setup is N forward-backward substitutions, and per excitation the work is one substitution plus a pattern computation. Expected break-even point M* ≈ N excitations / geometry. The wall-clock time is to be measured on the workstation of the study (Mac Studio).

## PR-T1. Law tables: full-edge flap, s = 1 (the structure of the prior work)

Recorded: **2026-12-08 10:57:18** (local time). Source: `data/polygon/results/law_full_s1.json` (written 2026-12-08 10:43:41; sha256[:16] = `44984ddd3664283b`); scripts `drivers/polygon_law.py` `c7977e5fdd464854`, `src/polygon_engine.py` `adf0a45a5abb86a0`, `src/polygon_geometry.py` `298f1927409edffc`.
Scale of the structure s = 1; flap y′ ∈ [-0.3296, 0.9176] (full edge); edge length L_e = 1.2472 λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window 0.0203, 0.0330, 0.0520, 0.0804, 0.1231; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case.

**Primary prediction (L0): mode-free floor τ (%), six plane waves**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|
| 0.015 | 0.615 | 0.318 | 0.604 | 0.274 | 0.468 | 0.382 |
| 0.02 | 0.960 | 0.493 | 0.942 | 0.421 | 0.728 | 0.593 |
| 0.025 | 1.359 | 0.694 | 1.331 | 0.589 | 1.027 | 0.835 |
| 0.03 | 1.806 | 0.919 | 1.766 | 0.777 | 1.362 | 1.106 |
| 0.035 | 2.299 | 1.167 | 2.244 | 0.985 | 1.731 | 1.404 |
| 0.04 | 2.835 | 1.436 | 2.761 | 1.212 | 2.131 | 1.727 |
| 0.05 | 4.029 | 2.038 | 3.907 | 1.724 | 3.019 | 2.444 |
| 0.06 | 5.371 | 2.720 | 5.185 | 2.314 | 4.018 | 3.249 |
| 0.07 | 6.851 | 3.477 | 6.583 | 2.983 | 5.120 | 4.138 |
| 0.08 | 8.458 | 4.307 | 8.088 | 3.733 | 6.317 | 5.104 |
| 0.1 | 12.013 | 6.167 | 11.375 | 5.469 | 8.977 | 7.253 |

**Primary prediction (L0): floor of the port-fed radiation τ_port (%)**

| Δ/λ | Pa | Pb | Pc |
|---|---|---|---|
| 0.015 | 0.416 | 0.311 | 0.133 |
| 0.02 | 0.645 | 0.483 | 0.205 |
| 0.025 | 0.908 | 0.681 | 0.288 |
| 0.03 | 1.203 | 0.903 | 0.379 |
| 0.035 | 1.528 | 1.148 | 0.479 |
| 0.04 | 1.881 | 1.414 | 0.587 |
| 0.05 | 2.672 | 2.008 | 0.825 |
| 0.06 | 3.570 | 2.681 | 1.091 |
| 0.07 | 4.571 | 3.430 | 1.383 |
| 0.08 | 5.671 | 4.253 | 1.699 |
| 0.1 | 8.150 | 6.105 | 2.399 |

**Secondary form L1: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.958 | 0.495 | 0.938 | 0.423 | 0.723 | 0.590 | 0.647 | 0.483 | 0.205 |
| 0.05 | 3.994 | 2.070 | 3.850 | 1.751 | 2.936 | 2.404 | 2.710 | 2.011 | 0.819 |
| 0.1 | 11.752 | 6.432 | 10.952 | 5.705 | 8.422 | 7.021 | 8.498 | 6.152 | 2.387 |

**Secondary form L2: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.955 | 0.498 | 0.935 | 0.425 | 0.721 | 0.590 | 0.650 | 0.482 | 0.205 |
| 0.05 | 3.954 | 2.118 | 3.800 | 1.798 | 2.913 | 2.405 | 2.754 | 1.992 | 0.830 |
| 0.1 | 11.430 | 6.813 | 10.561 | 6.123 | 8.351 | 7.070 | 8.909 | 6.065 | 2.514 |

**Channel split (L0; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %; main Δ**

| Δ/λ | channel | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.651 | 0.493 | 0.709 | 0.229 | 0.505 | 0.476 |
| 0.02 | 2 | 0.705 | 0.000 | 0.620 | 0.353 | 0.525 | 0.354 |
| 0.05 | 1 | 2.967 | 2.038 | 3.085 | 0.973 | 2.206 | 2.017 |
| 0.05 | 2 | 2.725 | 0.000 | 2.397 | 1.423 | 2.061 | 1.381 |
| 0.1 | 1 | 9.594 | 6.167 | 9.418 | 3.529 | 6.918 | 6.185 |
| 0.1 | 2 | 7.229 | 0.000 | 6.378 | 4.178 | 5.720 | 3.788 |

**Receiving mode (L0): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %; main Δ**

| Δ/λ | port | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | Pa | 0.577 | 0.000 | 0.579 | 0.632 | 0.282 | 0.311 |
| 0.02 | Pb | 0.356 | 0.000 | 0.341 | 1.256 | 0.436 | 0.309 |
| 0.02 | Pc | 0.644 | 0.000 | 0.367 | 0.149 | 0.235 | 0.130 |
| 0.05 | Pa | 2.241 | 0.000 | 2.245 | 2.668 | 1.219 | 1.240 |
| 0.05 | Pb | 1.553 | 0.000 | 1.498 | 5.239 | 1.879 | 1.231 |
| 0.05 | Pc | 2.513 | 0.000 | 1.438 | 0.597 | 0.944 | 0.464 |
| 0.1 | Pa | 6.023 | 0.000 | 5.893 | 8.554 | 4.020 | 3.521 |
| 0.1 | Pb | 5.082 | 0.000 | 4.967 | 16.865 | 6.162 | 3.526 |
| 0.1 | Pc | 6.678 | 0.000 | 3.925 | 1.717 | 2.718 | 0.994 |

**Tolerance decision (rule: law < ε_tol → "keep the basis" (K), otherwise "enrich" (E)); primary form L0**

| ε_tol | excitation | 0.015 | 0.02 | 0.025 | 0.03 | 0.035 | 0.04 | 0.05 | 0.06 | 0.07 | 0.08 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1% | E1 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E2 | K | K | K | K | E | E | E | E | E | E | E |
| 1% | E3 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E4 | K | K | K | K | K | E | E | E | E | E | E |
| 1% | E5 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E6 | K | K | K | E | E | E | E | E | E | E | E |
| 1% | Pa | K | K | K | E | E | E | E | E | E | E | E |
| 1% | Pb | K | K | K | K | E | E | E | E | E | E | E |
| 1% | Pc | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E1 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E2 | K | K | K | K | K | K | K | K | E | E | E |
| 3% | E3 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E4 | K | K | K | K | K | K | K | K | K | E | E |
| 3% | E5 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E6 | K | K | K | K | K | K | K | E | E | E | E |
| 3% | Pa | K | K | K | K | K | K | K | E | E | E | E |
| 3% | Pb | K | K | K | K | K | K | K | K | E | E | E |
| 3% | Pc | K | K | K | K | K | K | K | K | K | K | K |

Plane-wave decisions, number of K among 66 cases: ε_tol = 1%: 18; ε_tol = 3%: 42.
Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most 0.42 %; change if the denominator ratio is taken from level 22: at most 0.012 %.
Difference of the secondary forms from the primary form: L1/L0 − 1: -6.2 … +4.3 % (at Δ = 0.1λ: -2.2 +4.3 -3.7 +4.3 -6.2 -3.2); L2/L0 − 1: -7.2 … +12.0 % (at Δ = 0.1λ: -4.9 +10.5 -7.2 +12.0 -7.0 -2.5).

## PR-T2. Law tables: partial flap ℓ = 0.5λ (in the middle of E4), s = 1

Recorded: **2026-12-08 11:18:10** (local time). Source: `data/polygon/results/law_ell0.5_s1.json` (written 2026-12-08 10:55:20; sha256[:16] = `7e95a189717ec851`); scripts `drivers/polygon_law.py` `c7977e5fdd464854`, `src/polygon_engine.py` `adf0a45a5abb86a0`, `src/polygon_geometry.py` `298f1927409edffc`.
Scale of the structure s = 1; flap y′ ∈ [0.0440, 0.5440] (partial flap, ℓ = 0.5 λ); edge length L_e = 1.2472 λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window 0.0203, 0.0330, 0.0520, 0.0804, 0.1231; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case.

**Primary prediction (M): mode-free floor τ (%), six plane waves**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|
| 0.015 | 0.412 | 0.176 | 0.429 | 0.213 | 0.366 | 0.283 |
| 0.02 | 0.636 | 0.276 | 0.661 | 0.328 | 0.569 | 0.439 |
| 0.025 | 0.889 | 0.394 | 0.922 | 0.460 | 0.801 | 0.618 |
| 0.03 | 1.168 | 0.528 | 1.208 | 0.607 | 1.061 | 0.818 |
| 0.035 | 1.467 | 0.679 | 1.513 | 0.771 | 1.346 | 1.038 |
| 0.04 | 1.785 | 0.847 | 1.835 | 0.951 | 1.655 | 1.277 |
| 0.05 | 2.466 | 1.236 | 2.519 | 1.359 | 2.343 | 1.811 |
| 0.06 | 3.189 | 1.702 | 3.233 | 1.842 | 3.123 | 2.425 |
| 0.07 | 3.945 | 2.247 | 3.966 | 2.400 | 4.001 | 3.122 |
| 0.08 | 4.717 | 2.878 | 4.701 | 3.043 | 4.985 | 3.911 |
| 0.1 | 6.271 | 4.427 | 6.127 | 4.610 | 7.337 | 5.813 |

**Primary prediction (M): floor of the port-fed radiation τ_port (%)**

| Δ/λ | Pa | Pb | Pc |
|---|---|---|---|
| 0.015 | 0.458 | 0.257 | 0.128 |
| 0.02 | 0.722 | 0.400 | 0.202 |
| 0.025 | 1.033 | 0.566 | 0.288 |
| 0.03 | 1.392 | 0.753 | 0.386 |
| 0.035 | 1.799 | 0.963 | 0.498 |
| 0.04 | 2.255 | 1.195 | 0.623 |
| 0.05 | 3.322 | 1.726 | 0.912 |
| 0.06 | 4.617 | 2.355 | 1.260 |
| 0.07 | 6.150 | 3.088 | 1.669 |
| 0.08 | 7.944 | 3.935 | 2.145 |
| 0.1 | 12.398 | 6.019 | 3.319 |

**Secondary form Y: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.655 | 0.267 | 0.684 | 0.316 | 0.578 | 0.441 | 0.689 | 0.391 | 0.192 |
| 0.05 | 2.714 | 1.102 | 2.819 | 1.205 | 2.439 | 1.806 | 2.858 | 1.578 | 0.779 |
| 0.1 | 8.012 | 3.331 | 8.177 | 3.468 | 7.345 | 5.309 | 8.752 | 4.614 | 2.299 |

**Channel split (M; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %; main Δ**

| Δ/λ | channel | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.394 | 0.276 | 0.494 | 0.158 | 0.370 | 0.403 |
| 0.02 | 2 | 0.500 | 0.000 | 0.439 | 0.287 | 0.432 | 0.176 |
| 0.05 | 1 | 1.689 | 1.236 | 1.962 | 0.510 | 1.616 | 1.692 |
| 0.05 | 2 | 1.797 | 0.000 | 1.580 | 1.260 | 1.697 | 0.648 |
| 0.1 | 1 | 4.812 | 4.427 | 5.003 | 1.475 | 5.231 | 5.547 |
| 0.1 | 2 | 4.021 | 0.000 | 3.536 | 4.367 | 5.146 | 1.739 |

**Receiving mode (M): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %; main Δ**

| Δ/λ | port | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | Pa | 0.318 | 0.000 | 0.315 | 0.567 | 0.699 | 0.064 |
| 0.02 | Pb | 0.261 | 0.000 | 0.250 | 1.469 | 0.302 | 0.073 |
| 0.02 | Pc | 0.201 | 0.000 | 0.115 | 0.179 | 0.202 | 0.044 |
| 0.05 | Pa | 1.195 | 0.000 | 1.186 | 2.619 | 3.286 | 0.211 |
| 0.05 | Pb | 0.941 | 0.000 | 0.904 | 6.615 | 1.204 | 0.346 |
| 0.05 | Pc | 0.743 | 0.000 | 0.424 | 0.794 | 0.902 | 0.123 |
| 0.1 | Pa | 2.815 | 0.000 | 2.833 | 10.117 | 13.017 | 1.765 |
| 0.1 | Pb | 2.105 | 0.000 | 2.043 | 24.390 | 3.438 | 1.377 |
| 0.1 | Pc | 1.684 | 0.000 | 0.959 | 2.758 | 3.204 | 0.577 |

**Tolerance decision (rule: law < ε_tol → "keep the basis" (K), otherwise "enrich" (E)); primary form M**

| ε_tol | excitation | 0.015 | 0.02 | 0.025 | 0.03 | 0.035 | 0.04 | 0.05 | 0.06 | 0.07 | 0.08 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1% | E1 | K | K | K | E | E | E | E | E | E | E | E |
| 1% | E2 | K | K | K | K | K | K | E | E | E | E | E |
| 1% | E3 | K | K | K | E | E | E | E | E | E | E | E |
| 1% | E4 | K | K | K | K | K | K | E | E | E | E | E |
| 1% | E5 | K | K | K | E | E | E | E | E | E | E | E |
| 1% | E6 | K | K | K | K | E | E | E | E | E | E | E |
| 1% | Pa | K | K | E | E | E | E | E | E | E | E | E |
| 1% | Pb | K | K | K | K | K | E | E | E | E | E | E |
| 1% | Pc | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E1 | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E2 | K | K | K | K | K | K | K | K | K | K | E |
| 3% | E3 | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E4 | K | K | K | K | K | K | K | K | K | E | E |
| 3% | E5 | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E6 | K | K | K | K | K | K | K | K | E | E | E |
| 3% | Pa | K | K | K | K | K | K | E | E | E | E | E |
| 3% | Pb | K | K | K | K | K | K | K | K | E | E | E |
| 3% | Pc | K | K | K | K | K | K | K | K | K | K | E |

Plane-wave decisions, number of K among 66 cases: ε_tol = 1%: 25; ε_tol = 3%: 48.
Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most 0.39 %; change if the denominator ratio is taken from level 22: at most 0.008 %.
Plain restriction (Y) / tip model (M) − 1: -24.8 … +33.5 %.

## PR-T3. Law tables: full-edge flap, s = 0.75 (size sweep)

Recorded: **2026-12-08 11:18:11** (local time). Source: `data/polygon/results/law_full_s0.75.json` (written 2026-12-08 11:02:20; sha256[:16] = `cd472ebc8f499abe`); scripts `drivers/polygon_law.py` `c7977e5fdd464854`, `src/polygon_engine.py` `adf0a45a5abb86a0`, `src/polygon_geometry.py` `298f1927409edffc`.
Scale of the structure s = 0.75; flap y′ ∈ [-0.2472, 0.6882] (full edge); edge length L_e = 0.9354 λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window 0.0203, 0.0330, 0.0520, 0.0804, 0.1231; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case.

**Primary prediction (L0): mode-free floor τ (%), six plane waves**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|
| 0.015 | 0.734 | 0.511 | 0.746 | 0.372 | 0.584 | 0.514 |
| 0.02 | 1.144 | 0.786 | 1.162 | 0.579 | 0.910 | 0.795 |
| 0.025 | 1.615 | 1.099 | 1.640 | 0.821 | 1.285 | 1.117 |
| 0.03 | 2.143 | 1.446 | 2.176 | 1.094 | 1.706 | 1.475 |
| 0.035 | 2.723 | 1.823 | 2.763 | 1.400 | 2.169 | 1.866 |
| 0.04 | 3.351 | 2.229 | 3.399 | 1.736 | 2.672 | 2.288 |
| 0.05 | 4.741 | 3.121 | 4.807 | 2.502 | 3.792 | 3.220 |
| 0.06 | 6.295 | 4.110 | 6.378 | 3.391 | 5.053 | 4.258 |
| 0.07 | 7.997 | 5.188 | 8.098 | 4.404 | 6.447 | 5.394 |
| 0.08 | 9.832 | 6.345 | 9.951 | 5.540 | 7.965 | 6.621 |
| 0.1 | 13.853 | 8.868 | 14.002 | 8.173 | 11.342 | 9.324 |

**Primary prediction (L0): floor of the port-fed radiation τ_port (%)**

| Δ/λ | Pa | Pb | Pc |
|---|---|---|---|
| 0.015 | 0.538 | 0.465 | 0.216 |
| 0.02 | 0.834 | 0.720 | 0.333 |
| 0.025 | 1.174 | 1.011 | 0.466 |
| 0.03 | 1.556 | 1.335 | 0.613 |
| 0.035 | 1.977 | 1.691 | 0.773 |
| 0.04 | 2.436 | 2.074 | 0.945 |
| 0.05 | 3.463 | 2.922 | 1.323 |
| 0.06 | 4.630 | 3.868 | 1.741 |
| 0.07 | 5.933 | 4.902 | 2.196 |
| 0.08 | 7.367 | 6.016 | 2.685 |
| 0.1 | 10.602 | 8.455 | 3.752 |

**Secondary form L1: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 1.140 | 0.790 | 1.159 | 0.582 | 0.906 | 0.793 | 0.838 | 0.719 | 0.335 |
| 0.05 | 4.673 | 3.177 | 4.762 | 2.553 | 3.727 | 3.190 | 3.538 | 2.914 | 1.353 |
| 0.1 | 13.288 | 9.326 | 13.626 | 8.675 | 10.940 | 9.240 | 11.250 | 8.392 | 4.000 |

**Secondary form L2: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 1.135 | 0.796 | 1.157 | 0.587 | 0.903 | 0.794 | 0.844 | 0.713 | 0.335 |
| 0.05 | 4.588 | 3.281 | 4.713 | 2.636 | 3.695 | 3.207 | 3.635 | 2.823 | 1.363 |
| 0.1 | 12.599 | 10.118 | 13.200 | 9.393 | 10.984 | 9.531 | 12.055 | 7.836 | 4.136 |

**Channel split (L0; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %; main Δ**

| Δ/λ | channel | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.767 | 0.786 | 0.882 | 0.406 | 0.609 | 0.698 |
| 0.02 | 2 | 0.849 | 0.000 | 0.757 | 0.413 | 0.676 | 0.381 |
| 0.05 | 1 | 3.449 | 3.121 | 3.822 | 1.856 | 2.705 | 2.859 |
| 0.05 | 2 | 3.253 | 0.000 | 2.914 | 1.677 | 2.657 | 1.481 |
| 0.1 | 1 | 10.932 | 8.868 | 11.700 | 6.474 | 8.624 | 8.381 |
| 0.1 | 2 | 8.508 | 0.000 | 7.691 | 4.989 | 7.367 | 4.084 |

**Receiving mode (L0): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %; main Δ**

| Δ/λ | port | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | Pa | 0.312 | 0.000 | 0.463 | 0.532 | 3.624 | 0.375 |
| 0.02 | Pb | 0.399 | 0.000 | 0.510 | 1.323 | 0.915 | 0.947 |
| 0.02 | Pc | 0.359 | 0.000 | 0.243 | 0.159 | 0.652 | 0.131 |
| 0.05 | Pa | 1.167 | 0.000 | 1.767 | 2.254 | 16.507 | 1.477 |
| 0.05 | Pb | 1.667 | 0.000 | 2.153 | 5.430 | 3.707 | 3.766 |
| 0.05 | Pc | 1.396 | 0.000 | 0.947 | 0.644 | 2.546 | 0.522 |
| 0.1 | Pa | 2.883 | 0.000 | 4.558 | 7.234 | 68.017 | 4.095 |
| 0.1 | Pb | 5.037 | 0.000 | 6.701 | 16.277 | 10.845 | 10.757 |
| 0.1 | Pc | 3.750 | 0.000 | 2.575 | 1.894 | 6.949 | 1.567 |

**Tolerance decision (rule: law < ε_tol → "keep the basis" (K), otherwise "enrich" (E)); primary form L0**

| ε_tol | excitation | 0.015 | 0.02 | 0.025 | 0.03 | 0.035 | 0.04 | 0.05 | 0.06 | 0.07 | 0.08 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1% | E1 | K | E | E | E | E | E | E | E | E | E | E |
| 1% | E2 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E3 | K | E | E | E | E | E | E | E | E | E | E |
| 1% | E4 | K | K | K | E | E | E | E | E | E | E | E |
| 1% | E5 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E6 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | Pa | K | K | E | E | E | E | E | E | E | E | E |
| 1% | Pb | K | K | E | E | E | E | E | E | E | E | E |
| 1% | Pc | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E1 | K | K | K | K | K | E | E | E | E | E | E |
| 3% | E2 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E3 | K | K | K | K | K | E | E | E | E | E | E |
| 3% | E4 | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E5 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E6 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | Pa | K | K | K | K | K | K | E | E | E | E | E |
| 3% | Pb | K | K | K | K | K | K | K | E | E | E | E |
| 3% | Pc | K | K | K | K | K | K | K | K | K | K | E |

Plane-wave decisions, number of K among 66 cases: ε_tol = 1%: 11; ε_tol = 3%: 35.
Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most 0.44 %; change if the denominator ratio is taken from level 22: at most 0.031 %.
Difference of the secondary forms from the primary form: L1/L0 − 1: -4.1 … +6.1 % (at Δ = 0.1λ: -4.1 +5.2 -2.7 +6.1 -3.5 -0.9); L2/L0 − 1: -9.1 … +14.9 % (at Δ = 0.1λ: -9.1 +14.1 -5.7 +14.9 -3.2 +2.2).

## PR-T4: partial flap ℓ = 0.25λ (middle of the edge), s = 1 — law table (BEFORE the solution)

Recorded: **2026-12-08 11:55:26** (local time). Source: `data/polygon/results/law_ell0.25_s1.json` (written 2026-12-08 11:25:15; sha256[:16] = `b70cbda1d58e0fe4`); scripts `drivers/polygon_law.py` `c7977e5fdd464854`, `src/polygon_engine.py` `adf0a45a5abb86a0`, `src/polygon_geometry.py` `298f1927409edffc`.
Scale of the structure s = 1; flap y′ ∈ [0.1690, 0.4190] (partial flap, ℓ = 0.25 λ); edge length L_e = 1.2472 λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window 0.0203, 0.0330, 0.0520, 0.0804, 0.1231; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case.

**Primary prediction (M): mode-free floor τ (%), six plane waves**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|
| 0.015 | 0.234 | 0.100 | 0.250 | 0.138 | 0.295 | 0.210 |
| 0.02 | 0.355 | 0.160 | 0.379 | 0.217 | 0.459 | 0.326 |
| 0.025 | 0.488 | 0.233 | 0.519 | 0.309 | 0.648 | 0.462 |
| 0.03 | 0.628 | 0.318 | 0.668 | 0.417 | 0.860 | 0.615 |
| 0.035 | 0.772 | 0.419 | 0.821 | 0.541 | 1.096 | 0.788 |
| 0.04 | 0.920 | 0.534 | 0.977 | 0.681 | 1.356 | 0.980 |
| 0.05 | 1.218 | 0.813 | 1.292 | 1.012 | 1.957 | 1.429 |
| 0.06 | 1.509 | 1.170 | 1.597 | 1.427 | 2.686 | 1.984 |
| 0.07 | 1.788 | 1.613 | 1.893 | 1.932 | 3.567 | 2.661 |
| 0.08 | 2.051 | 2.153 | 2.175 | 2.538 | 4.630 | 3.483 |
| 0.1 | 2.532 | 3.586 | 2.724 | 4.117 | 7.451 | 5.675 |

**Primary prediction (M): floor of the port-fed radiation τ_port (%)**

| Δ/λ | Pa | Pb | Pc |
|---|---|---|---|
| 0.015 | 0.326 | 0.210 | 0.100 |
| 0.02 | 0.525 | 0.328 | 0.159 |
| 0.025 | 0.767 | 0.467 | 0.231 |
| 0.03 | 1.056 | 0.626 | 0.315 |
| 0.035 | 1.394 | 0.807 | 0.414 |
| 0.04 | 1.785 | 1.011 | 0.527 |
| 0.05 | 2.738 | 1.497 | 0.799 |
| 0.06 | 3.968 | 2.107 | 1.147 |
| 0.07 | 5.496 | 2.858 | 1.575 |
| 0.08 | 7.367 | 3.772 | 2.095 |
| 0.1 | 12.335 | 6.202 | 3.463 |

**Secondary form Y: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.386 | 0.146 | 0.412 | 0.195 | 0.471 | 0.326 | 0.471 | 0.319 | 0.145 |
| 0.05 | 1.588 | 0.597 | 1.693 | 0.729 | 1.984 | 1.333 | 1.945 | 1.278 | 0.583 |
| 0.1 | 4.648 | 1.794 | 4.906 | 2.018 | 5.986 | 3.918 | 5.916 | 3.683 | 1.701 |

**Channel split (M; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %; main Δ**

| Δ/λ | channel | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.215 | 0.160 | 0.285 | 0.118 | 0.274 | 0.310 |
| 0.02 | 2 | 0.283 | 0.000 | 0.249 | 0.182 | 0.368 | 0.101 |
| 0.05 | 1 | 0.833 | 0.813 | 1.028 | 0.430 | 1.205 | 1.389 |
| 0.05 | 2 | 0.889 | 0.000 | 0.782 | 0.916 | 1.542 | 0.332 |
| 0.1 | 1 | 2.092 | 3.586 | 2.418 | 1.223 | 4.820 | 5.572 |
| 0.1 | 2 | 1.426 | 0.000 | 1.254 | 3.932 | 5.682 | 1.076 |

**Receiving mode (M): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %; main Δ**

| Δ/λ | port | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | Pa | 0.198 | 0.000 | 0.202 | 0.339 | 0.574 | 0.008 |
| 0.02 | Pb | 0.199 | 0.000 | 0.190 | 0.939 | 0.446 | 0.128 |
| 0.02 | Pc | 0.158 | 0.000 | 0.090 | 0.112 | 0.190 | 0.023 |
| 0.05 | Pa | 0.638 | 0.000 | 0.652 | 1.787 | 2.982 | 0.197 |
| 0.05 | Pb | 0.626 | 0.000 | 0.600 | 4.817 | 1.818 | 0.480 |
| 0.05 | Pc | 0.496 | 0.000 | 0.283 | 0.571 | 0.901 | 0.006 |
| 0.1 | Pa | 1.074 | 0.000 | 1.103 | 8.458 | 14.078 | 2.236 |
| 0.1 | Pb | 1.008 | 0.000 | 0.969 | 21.342 | 5.766 | 1.813 |
| 0.1 | Pc | 0.787 | 0.000 | 0.448 | 2.454 | 3.608 | 0.718 |

**Tolerance decision (rule: law < ε_tol → "keep the basis" (K), otherwise "enrich" (E)); primary form M**

| ε_tol | excitation | 0.015 | 0.02 | 0.025 | 0.03 | 0.035 | 0.04 | 0.05 | 0.06 | 0.07 | 0.08 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1% | E1 | K | K | K | K | K | K | E | E | E | E | E |
| 1% | E2 | K | K | K | K | K | K | K | E | E | E | E |
| 1% | E3 | K | K | K | K | K | K | E | E | E | E | E |
| 1% | E4 | K | K | K | K | K | K | E | E | E | E | E |
| 1% | E5 | K | K | K | K | E | E | E | E | E | E | E |
| 1% | E6 | K | K | K | K | K | K | E | E | E | E | E |
| 1% | Pa | K | K | K | E | E | E | E | E | E | E | E |
| 1% | Pb | K | K | K | K | K | E | E | E | E | E | E |
| 1% | Pc | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E1 | K | K | K | K | K | K | K | K | K | K | K |
| 3% | E2 | K | K | K | K | K | K | K | K | K | K | E |
| 3% | E3 | K | K | K | K | K | K | K | K | K | K | K |
| 3% | E4 | K | K | K | K | K | K | K | K | K | K | E |
| 3% | E5 | K | K | K | K | K | K | K | K | E | E | E |
| 3% | E6 | K | K | K | K | K | K | K | K | K | E | E |
| 3% | Pa | K | K | K | K | K | K | K | E | E | E | E |
| 3% | Pb | K | K | K | K | K | K | K | K | K | E | E |
| 3% | Pc | K | K | K | K | K | K | K | K | K | K | E |

Plane-wave decisions, number of K among 66 cases: ε_tol = 1%: 35; ε_tol = 3%: 59.
Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most 0.40 %; change if the denominator ratio is taken from level 22: at most 0.004 %.
Plain restriction (Y) / tip model (M) − 1: -51.0 … +83.6 %.

---

## PR-D1 — Grid reduction (deviation record; 2026-12-08 11:59:30)

This note was written before ANY of the s ≠ 1 and partial-flap solutions had been seen (measurements seen up to then: only the s = 1 full-edge flap and the in-plane control).
Reason: the machine is shared with other jobs (load average 20–80); the full grid of PR-4 would have extended the time by several hours.

- s = 0.75 (full edge) and ℓ = 0.5λ (s = 1): the full grid of PR-4 (11 Δ), levels 1 and 22. No change.
- s = 1.5 (full edge): Δ ∈ {0.02, 0.03, 0.05, 0.07, 0.1}λ, levels 1 and 22. The law table will be added separately before the solution.
- ℓ = 0.25λ and 0.75λ (s = 1): Δ ∈ {0.02, 0.05, 0.1}λ, levels 1 and 22 (law tables PR-T4 and PR-T5, the latter to be added, for 11 Δ).
- The mesh-value rule is unchanged (two levels: first-order extrapolation 2τ_22 − τ_1).
- All additional law forms built after the s = 1 full-edge results (Lq, L0′a/b/c, bL2, bLq) are NOT preregistered; they enter the report with the label "post hoc".

## PR-T5 — Partial flap ℓ = 0.75λ (s = 1): law table (before the structure with the flap was solved)

Recorded: **2026-12-08 12:12:04** (local time). Source: `data/polygon/results/law_ell0.75_s1.json` (written 2026-12-08 11:47:40; sha256[:16] = `597a80fd5d8eb789`); scripts `drivers/polygon_law.py` `c7977e5fdd464854`, `src/polygon_engine.py` `adf0a45a5abb86a0`, `src/polygon_geometry.py` `298f1927409edffc`.
Scale of the structure s = 1; flap y′ ∈ [-0.0810, 0.6690] (partial flap, ℓ = 0.75 λ); edge length L_e = 1.2472 λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window 0.0203, 0.0330, 0.0520, 0.0804, 0.1231; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case.

**Primary prediction (M): mode-free floor τ (%), six plane waves**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|
| 0.015 | 0.503 | 0.235 | 0.508 | 0.240 | 0.381 | 0.300 |
| 0.02 | 0.782 | 0.366 | 0.787 | 0.367 | 0.591 | 0.464 |
| 0.025 | 1.102 | 0.518 | 1.105 | 0.512 | 0.831 | 0.651 |
| 0.03 | 1.458 | 0.691 | 1.456 | 0.674 | 1.099 | 0.859 |
| 0.035 | 1.846 | 0.883 | 1.836 | 0.852 | 1.392 | 1.087 |
| 0.04 | 2.263 | 1.094 | 2.241 | 1.046 | 1.709 | 1.332 |
| 0.05 | 3.177 | 1.575 | 3.118 | 1.484 | 2.410 | 1.875 |
| 0.06 | 4.179 | 2.136 | 4.062 | 1.993 | 3.198 | 2.485 |
| 0.07 | 5.256 | 2.779 | 5.056 | 2.576 | 4.074 | 3.161 |
| 0.08 | 6.393 | 3.505 | 6.081 | 3.239 | 5.041 | 3.906 |
| 0.1 | 8.796 | 5.227 | 8.165 | 4.822 | 7.281 | 5.622 |

**Primary prediction (M): floor of the port-fed radiation τ_port (%)**

| Δ/λ | Pa | Pb | Pc |
|---|---|---|---|
| 0.015 | 0.466 | 0.302 | 0.123 |
| 0.02 | 0.729 | 0.469 | 0.192 |
| 0.025 | 1.035 | 0.662 | 0.272 |
| 0.03 | 1.384 | 0.878 | 0.362 |
| 0.035 | 1.776 | 1.118 | 0.463 |
| 0.04 | 2.210 | 1.379 | 0.574 |
| 0.05 | 3.206 | 1.968 | 0.828 |
| 0.06 | 4.386 | 2.645 | 1.127 |
| 0.07 | 5.754 | 3.412 | 1.472 |
| 0.08 | 7.323 | 4.270 | 1.865 |
| 0.1 | 11.102 | 6.278 | 2.810 |

**Secondary form Y: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.792 | 0.361 | 0.801 | 0.362 | 0.601 | 0.469 | 0.713 | 0.468 | 0.188 |
| 0.05 | 3.313 | 1.489 | 3.316 | 1.419 | 2.511 | 1.920 | 2.969 | 1.937 | 0.765 |
| 0.1 | 9.871 | 4.503 | 9.636 | 4.261 | 7.486 | 5.640 | 9.134 | 5.862 | 2.271 |

**Channel split (M; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %; main Δ**

| Δ/λ | channel | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.515 | 0.366 | 0.593 | 0.171 | 0.418 | 0.397 |
| 0.02 | 2 | 0.589 | 0.000 | 0.518 | 0.325 | 0.417 | 0.241 |
| 0.05 | 1 | 2.291 | 1.575 | 2.445 | 0.597 | 1.809 | 1.640 |
| 0.05 | 2 | 2.201 | 0.000 | 1.935 | 1.359 | 1.592 | 0.909 |
| 0.1 | 1 | 6.974 | 5.227 | 6.664 | 2.083 | 5.719 | 5.072 |
| 0.1 | 2 | 5.360 | 0.000 | 4.719 | 4.348 | 4.507 | 2.425 |

**Receiving mode (M): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %; main Δ**

| Δ/λ | port | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | Pa | 0.166 | 0.000 | 0.164 | 0.685 | 0.508 | 0.187 |
| 0.02 | Pb | 0.195 | 0.000 | 0.187 | 1.661 | 0.280 | 0.123 |
| 0.02 | Pc | 0.038 | 0.000 | 0.022 | 0.201 | 0.094 | 0.093 |
| 0.05 | Pa | 0.709 | 0.000 | 0.701 | 3.031 | 2.333 | 0.641 |
| 0.05 | Pb | 0.747 | 0.000 | 0.719 | 7.229 | 1.132 | 0.421 |
| 0.05 | Pc | 0.195 | 0.000 | 0.111 | 0.850 | 0.465 | 0.348 |
| 0.1 | Pa | 2.014 | 0.000 | 2.016 | 10.863 | 8.793 | 1.574 |
| 0.1 | Pb | 1.961 | 0.000 | 1.908 | 25.740 | 3.241 | 0.878 |
| 0.1 | Pc | 0.653 | 0.000 | 0.373 | 2.720 | 1.902 | 0.991 |

**Tolerance decision (rule: law < ε_tol → "keep the basis" (K), otherwise "enrich" (E)); primary form M**

| ε_tol | excitation | 0.015 | 0.02 | 0.025 | 0.03 | 0.035 | 0.04 | 0.05 | 0.06 | 0.07 | 0.08 | 0.1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1% | E1 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E2 | K | K | K | K | K | E | E | E | E | E | E |
| 1% | E3 | K | K | E | E | E | E | E | E | E | E | E |
| 1% | E4 | K | K | K | K | K | E | E | E | E | E | E |
| 1% | E5 | K | K | K | E | E | E | E | E | E | E | E |
| 1% | E6 | K | K | K | K | E | E | E | E | E | E | E |
| 1% | Pa | K | K | E | E | E | E | E | E | E | E | E |
| 1% | Pb | K | K | K | K | E | E | E | E | E | E | E |
| 1% | Pc | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E1 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E2 | K | K | K | K | K | K | K | K | K | E | E |
| 3% | E3 | K | K | K | K | K | K | E | E | E | E | E |
| 3% | E4 | K | K | K | K | K | K | K | K | K | E | E |
| 3% | E5 | K | K | K | K | K | K | K | E | E | E | E |
| 3% | E6 | K | K | K | K | K | K | K | K | E | E | E |
| 3% | Pa | K | K | K | K | K | K | E | E | E | E | E |
| 3% | Pb | K | K | K | K | K | K | K | K | E | E | E |
| 3% | Pc | K | K | K | K | K | K | K | K | K | K | K |

Plane-wave decisions, number of K among 66 cases: ε_tol = 1%: 21; ε_tol = 3%: 45.
Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most 0.40 %; change if the denominator ratio is taken from level 22: at most 0.013 %.
Plain restriction (Y) / tip model (M) − 1: -13.8 … +18.0 %.

## PR-E1 — ADDITIONAL preregistration (NOT a preregistered primary prediction): out-of-sample prediction of the post hoc form L0′b for s = 0.75

Recorded: **2026-12-08 12:12:04** (local time). Source: `law_Ap_full_s0.75.json`† (sha256[:16] = `3d3be203eb433b93`); script `b2_law_Ap.py`† `f0658adf37edd89c`. Law level 22.

**L0′b prediction: mode-free floor τ (%) and port floor τ_port (%)**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.015 | 0.734 | 0.514 | 0.747 | 0.375 | 0.585 | 0.514 | 0.537 | 0.450 | 0.218 |
| 0.02 | 1.146 | 0.793 | 1.167 | 0.588 | 0.914 | 0.797 | 0.834 | 0.692 | 0.337 |
| 0.025 | 1.624 | 1.114 | 1.654 | 0.838 | 1.295 | 1.123 | 1.176 | 0.991 | 0.473 |
| 0.03 | 2.159 | 1.469 | 2.198 | 1.123 | 1.723 | 1.487 | 1.557 | 1.309 | 0.624 |
| 0.035 | 2.753 | 1.858 | 2.803 | 1.445 | 2.201 | 1.890 | 1.976 | 1.656 | 0.790 |
| 0.04 | 3.396 | 2.279 | 3.458 | 1.804 | 2.721 | 2.326 | 2.431 | 2.030 | 0.969 |
| 0.05 | 4.824 | 3.216 | 4.914 | 2.634 | 3.883 | 3.297 | 3.449 | 2.844 | 1.368 |
| 0.06 | 6.391 | 4.242 | 6.508 | 3.607 | 5.163 | 4.365 | 4.575 | 3.719 | 1.813 |
| 0.07 | 8.088 | 5.347 | 8.224 | 4.726 | 6.562 | 5.525 | 5.801 | 4.630 | 2.287 |
| 0.08 | 10.011 | 6.695 | 10.194 | 6.091 | 8.184 | 6.893 | 7.252 | 5.682 | 2.895 |
| 0.1 | 14.090 | 9.855 | 14.426 | 9.461 | 11.851 | 10.046 | 10.583 | 8.048 | 4.424 |

Status and limits (meaning of this additional record):
- At the time of this record there is NO solution of the structure with the flap for s = 0.75 (no `run_full_s0.75_*` file; the chain is still at the ℓ = 0.5λ level-22 solutions).
- The PRIMARY prediction for s = 0.75 is unchanged: the L0 table of PR-T3. The verdict (O2b) is given only against it.
- L0′b was built AFTER the s = 1 full-edge results had been seen, and as a correction it FAILED in an independent plate test (worse than L0 on the plate; `plate_Ap_test_L1x1.json`†). The purpose here is not a claim of a correction but a test, with numbers written in advance, of whether the PATTERN of the deviation observed at s = 1 repeats at another scale.
- Expectation written in advance (falsifiable; repetition of the observation at s = 1):
  (i) for L0 (primary): R = measurement / L0 stays two-sided; R > 1 in E2 and E4, R < 1 in E1, E3, E5, E6; the largest |R − 1| at Δ = 0.02 / 0.05 / 0.1λ again exceeds the band of the manuscript (0.7 / 1.8 / 5.3%).
  (ii) for L0′b: in the six plane waves R′ = measurement / L0′b is one-sided and stays within 0.985–1.015 at Δ = 0.02λ, 0.95–1.005 at Δ = 0.05λ and 0.91–0.98 at Δ = 0.1λ.
  (iii) If (i) holds and (ii) fails: the L0′b picture at s = 1 is a coincidence of that scale. If (i) fails (L0 enters the band of the manuscript at s = 0.75): the deviation at s = 1 is a scale-dependent effect (edge length / corner distance), and this is reported separately.

## PR-T6 — Full-edge flap, s = 1.5: law table (before the structure with the flap was solved; grid of 5 Δ as in PR-D1)

Recorded: **2026-12-08 12:48:05** (local time). Source: `data/polygon/results/law_full_s1.5.json` (written 2026-12-08 12:14:19; sha256[:16] = `4bac509038417182`); scripts `drivers/polygon_law.py` `c7977e5fdd464854`, `src/polygon_engine.py` `adf0a45a5abb86a0`, `src/polygon_geometry.py` `298f1927409edffc`.
Scale of the structure s = 1.5; flap y′ ∈ [-0.4944, 1.3763] (full edge); edge length L_e = 1.8708 λ. Law: solution of the flat structure on level 22 (h_e = 0.0025λ), cell-boundary depths in the window 0.0203, 0.0330, 0.0520, 0.0804, 0.1231; ratio of the denominator A′ from level 1. At the time of this record, the structure with the flap had NOT been solved for this case.

**Primary prediction (L0): mode-free floor τ (%), six plane waves**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|
| 0.02 | 0.746 | 0.336 | 0.803 | 0.437 | 0.557 | 0.452 |
| 0.03 | 1.402 | 0.618 | 1.506 | 0.799 | 1.040 | 0.839 |
| 0.05 | 3.123 | 1.337 | 3.331 | 1.735 | 2.299 | 1.836 |
| 0.07 | 5.299 | 2.228 | 5.611 | 2.934 | 3.890 | 3.082 |
| 0.1 | 9.258 | 3.837 | 9.683 | 5.196 | 6.796 | 5.338 |

**Primary prediction (L0): floor of the port-fed radiation τ_port (%)**

| Δ/λ | Pa | Pb | Pc |
|---|---|---|---|
| 0.02 | 0.607 | 0.410 | 0.131 |
| 0.03 | 1.132 | 0.759 | 0.242 |
| 0.05 | 2.508 | 1.659 | 0.528 |
| 0.07 | 4.276 | 2.789 | 0.887 |
| 0.1 | 7.576 | 4.860 | 1.544 |

**Secondary form L1: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.744 | 0.337 | 0.801 | 0.437 | 0.555 | 0.451 | 0.609 | 0.411 | 0.131 |
| 0.05 | 3.097 | 1.349 | 3.303 | 1.749 | 2.278 | 1.822 | 2.528 | 1.673 | 0.532 |
| 0.1 | 9.047 | 3.930 | 9.467 | 5.315 | 6.630 | 5.232 | 7.749 | 4.971 | 1.580 |

**Secondary form L2: τ (%) and τ_port (%), main Δ**

| Δ/λ | E1 | E2 | E3 | E4 | E5 | E6 | Pa | Pb | Pc |
|---|---|---|---|---|---|---|---|---|---|
| 0.02 | 0.743 | 0.338 | 0.800 | 0.439 | 0.554 | 0.450 | 0.610 | 0.413 | 0.131 |
| 0.05 | 3.075 | 1.360 | 3.280 | 1.769 | 2.258 | 1.808 | 2.545 | 1.709 | 0.535 |
| 0.1 | 8.858 | 4.029 | 9.269 | 5.465 | 6.482 | 5.125 | 7.908 | 5.255 | 1.611 |

**Channel split (L0; manuscript Eq. (channels)): odd output ‖f_1‖/‖f_B‖ (channel 1) and even output ‖f_2‖/‖f_B‖ (channel 2), %; main Δ**

| Δ/λ | channel | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | 1 | 0.499 | 0.336 | 0.610 | 0.311 | 0.385 | 0.336 |
| 0.02 | 2 | 0.555 | 0.000 | 0.523 | 0.306 | 0.402 | 0.302 |
| 0.05 | 1 | 2.274 | 1.337 | 2.650 | 1.221 | 1.677 | 1.405 |
| 0.05 | 2 | 2.140 | 0.000 | 2.019 | 1.233 | 1.573 | 1.183 |
| 0.1 | 1 | 7.320 | 3.837 | 8.061 | 3.744 | 5.242 | 4.215 |
| 0.1 | 2 | 5.668 | 0.000 | 5.365 | 3.602 | 4.325 | 3.275 |

**Receiving mode (L0): mirror-odd incidence share of the short-circuit current of a port under a plane wave |I_sc(α) − I_sc(Mα)| / (2|I_sc(α)|), %; main Δ**

| Δ/λ | port | E1 | E2 | E3 | E4 | E5 | E6 |
|---|---|---|---|---|---|---|---|
| 0.02 | Pa | 0.074 | 0.000 | 0.149 | 0.436 | 0.313 | 0.234 |
| 0.02 | Pb | 0.367 | 0.000 | 0.415 | 1.106 | 0.430 | 0.249 |
| 0.02 | Pc | 0.203 | 0.000 | 0.315 | 0.091 | 0.184 | 0.057 |
| 0.05 | Pa | 0.268 | 0.000 | 0.538 | 1.810 | 1.298 | 0.962 |
| 0.05 | Pb | 1.458 | 0.000 | 1.677 | 4.564 | 1.796 | 0.944 |
| 0.05 | Pc | 0.798 | 0.000 | 1.255 | 0.367 | 0.744 | 0.198 |
| 0.1 | Pa | 0.637 | 0.000 | 1.274 | 5.608 | 3.997 | 2.935 |
| 0.1 | Pb | 4.090 | 0.000 | 4.897 | 14.273 | 5.542 | 2.424 |
| 0.1 | Pc | 2.198 | 0.000 | 3.545 | 1.081 | 2.152 | 0.392 |

**Tolerance decision (rule: law < ε_tol → "keep the basis" (K), otherwise "enrich" (E)); primary form L0**

| ε_tol | excitation | 0.02 | 0.03 | 0.05 | 0.07 | 0.1 |
|---|---|---|---|---|---|---|
| 1% | E1 | K | E | E | E | E |
| 1% | E2 | K | K | E | E | E |
| 1% | E3 | K | E | E | E | E |
| 1% | E4 | K | K | E | E | E |
| 1% | E5 | K | E | E | E | E |
| 1% | E6 | K | K | E | E | E |
| 1% | Pa | K | E | E | E | E |
| 1% | Pb | K | K | E | E | E |
| 1% | Pc | K | K | K | K | E |
| 3% | E1 | K | K | E | E | E |
| 3% | E2 | K | K | K | K | E |
| 3% | E3 | K | K | E | E | E |
| 3% | E4 | K | K | K | K | E |
| 3% | E5 | K | K | K | E | E |
| 3% | E6 | K | K | K | E | E |
| 3% | Pa | K | K | K | E | E |
| 3% | Pb | K | K | K | K | E |
| 3% | Pc | K | K | K | K | K |

Plane-wave decisions, number of K among 30 cases: ε_tol = 1%: 9; ε_tol = 3%: 18.
Mesh sensitivity of the law itself (for information): level 1 / level 22 − 1 at most 0.35 %; change if the denominator ratio is taken from level 22: at most 0.011 %.
Difference of the secondary forms from the primary form: L1/L0 − 1: -2.4 … +2.4 % (at Δ = 0.1λ: -2.3 +2.4 -2.2 +2.3 -2.4 -2.0); L2/L0 − 1: -4.6 … +5.2 % (at Δ = 0.1λ: -4.3 +5.0 -4.3 +5.2 -4.6 -4.0).

Additional note (together with PR-T6, BEFORE the s = 1.5 solutions; at that time there is no `run_full_s1.5_*` file):
- The primary verdict is again O2b (L0, band of the manuscript 0.7% / 1.8% / 5.3%).
- Seen up to then: largest |R − 1| = 1.3% / 2.8% / 5.4% at s = 0.75, 1.9% / 3.5% / 8.1% at s = 1 (R > 1 in E2, E4 in both). Expectation (extrapolation of the trend, falsifiable): at s = 1.5 again R > 1 in E2 and E4, and the largest |R − 1| NOT smaller than at s = 1 (≥ 1.9% / 3.5% / 8.1%). If this fails: the deviation does not grow monotonically with size, and it is reported as such.
- L0′b was not computed for s = 1.5 (time); at this size only the preregistered L0, L1, L2 are compared.
