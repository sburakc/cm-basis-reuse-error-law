# Preregistration record — strengthening studies (G1 to G8)

This file is the English translation of the private preregistration record of the strengthening studies. The prediction of each study is written here BEFORE the run or the comparison and committed separately.

> **Notes on this translation (package v1.1.0).**
> 1. First commit of the record in the private repository: **2026-12-04 21:23:04 +0300**. The sections were committed one by one. The time in square brackets after each heading is the time at which that heading and its lines entered the repository in their present form (git blame of the private file). The times written inside the headings are those of the original text; several of them are later than the commit time, so the commit time is the reliable upper bound for the moment a prediction existed.
> 2. File references point to the package (`src/`, `drivers/`, `data/…/results/`). A reference marked † is a working file of the study that is not shipped (trial scripts, logs, intermediate results). The paper of Andersson (1993) is cited, not shipped.
> 3. Labels kept from the original: G1 … G8 (studies), SA2, SA3, SA-T (semi-analytic floors; YA2, YA3, YA-T in the original; in the data files the SA-T values carry the key `LAW`), CF and CF+ (closed forms; KB, KB+ in the original), P0 … P2 (predictor variants), E1 … E6 (excitations). Level names in code font (`leading`, `second`, `static`, `full`) are the keys of the data files.

## G1 (2-D): leading term + corrections, closed form (4.12.2026 21:25; the MoM floors `data/theory2d/results/t1_*.json` were NOT opened before this record) [first committed 2026-12-04 21:23:04]

**Framework (derived, code `src/kmatrix_2d.py`).** Edge waves ψ_n = J_{n/2}(kρ) s_n(φ), s_n = sin(nφ/2) (TM), cos(nφ/2) (TE).
n odd = parity of the pattern space of A, n even = opposite parity. The flap is described by a K-matrix between the edge waves:
ψ_n → ψ_n + Σ_m κ_mn Y_m, T = jκ (I − jκ)^{-1}, b = T a, pattern F(φ) = Σ_m b_m e^{jmπ/4} s_m(φ) (on the half plane); on the strip the output pattern
f_m(φ) = a_m^A(φ)/2 (reciprocity; a_m^A = edge coefficient from the solution of A).

- Static K-matrix: κ_mn = −π P_mn (ε/(2D_p))^{(m+n)/2} / (Γ(n/2+1) Γ(m/2)), ε = kΔ, D_p = (1−p)^{1−p}(1+p)^{1+p};
  P_mn = multipole coefficients of the inverse series of the Schwarz–Christoffel map (ζ = t + e1/t + e2/t² + …, W = t²); TE: κ^N = −κ^D.
  Check: T_21 a_1 gives the leading term (Q(p)), T_22 a_2 the second term (q₂); κ_11 = βε, β = (1−p²)/(2D_p).
- Levels: `leading` (only T_21a_1, denominator ‖F_A‖), `second` (+ T_22 a_2; eq. Lambda of the manuscript), `static` (all κ_mn, m,n ≤ 8, resolvent (I − jκ)^{-1},
  orthogonal residual of the component leaking into the odd modes, denominator ‖F_B‖ by the optical theorem), `full` = `static` + Helmholtz correction of κ_21 = κ_12 relative (kΔ)² in TM
  (closed form d2; p = 1/2: ratio = −0.457 (kΔ)² + log, −0.0795 at Δ = 0.1λ).
- The Helmholtz correction was NOT derived for TE; the TE prediction is `static`.

**Predictions:** `data/studies/results/g1_prereg_2d.json` (w = 1, 2, 4λ; p = 0.5, 0.25, …; θ = 0, 30, 60°; Δ = 0.001 … 0.2λ; every level).

**Thresholds (if one fails, "failed" is written; no threshold is moved):**
1. TM, p = 1/2, w = 2λ, θ ∈ {0, 30, 60}°: level `full` |τ_pred/τ_MoM − 1| ≤ 3% (Δ ≤ 0.1λ), ≤ 1% (Δ ≤ 0.05λ).
2. TE, same set: level `static` ≤ 5% (Δ ≤ 0.1λ), ≤ 2% (Δ ≤ 0.02λ).
3. Other p (those in the data), Δ = 0.05λ: TM `full` ≤ 2%, TE `static` ≤ 3%.
4. Δ = 0.2λ for information only (no threshold).
5. Distinguishing test: the error of the level `second` (the present two-term law of the manuscript) at Δ = 0.1λ must be at least 2 times larger than that of `full` (TM); otherwise the correction does not contribute.
6. Uncertainty of the MoM floor itself: the difference of the two mesh levels in `t1_*.json` (if present) is not added to the threshold; it is written separately.

## G1 (2-D) additional preregistration: TE Helmholtz term (4.12.2026 21:50) [first committed 2026-12-04 21:28:11]

First comparison (only the rows p = 1/2, w = 2λ were seen): the TM `full` threshold HELD (≤ 1.9% at 0.1λ, ≤ 0.5% at 0.05λ);
TE `static` held at 0.02λ (0.3%) but did NOT hold at 0.1λ (−6.2%, threshold 5%; the deviation does not depend on the angle). Then the TE Helmholtz term
was derived (`g1_helm_lower.py`†): in TE the particular solution −¼Re(W̄F) violates the Neumann condition only on the lower face of the plate, with the constant πe₂/2;
correction −(e₂/2) W Log(ζ+1+p) + g₁. The same route applied to TM reproduced the first TM formula to 6 digits (two independent routes) and
gave **d₂^TE = −d₂^TM**. So κ_21 = κ⁰_21 (1 − ratio) in TE, (1 + ratio) in TM; no fitted number.

Since the term was derived after the TE rows for p = 1/2, w = 2λ had been seen, those rows count as "post hoc". Prediction for the rows NOT YET SEEN
(`data/studies/results/g1_prereg_2d.json` was regenerated; its first version is `data/studies/results/g1_prereg_2d_first.json`):
7. p ∈ {0.25, 1/3, 0.42, 2/3, 0.75, −0.5}, w = 2λ and p = 1/2, w ∈ {1, 4}λ; Δ = 0.01, 0.05λ: TM and TE `full` ≤ 2%; Δ = 0.1λ (other p): ≤ 5%.
8. p = 1/2, w = 2λ TE `full` (post hoc): ≤ 3% (Δ ≤ 0.1λ) expected.

## G1 (2-D) result note (4.12.2026 22:05) [first committed 2026-12-04 21:46:41]

The additional preregistration 7–8 HELD: on the unseen p and w rows `full` at most 1.3% (Δ ≤ 0.05λ); at p = 1/2, w = 2λ TM ≤ 1.95%, TE ≤ 1.8% (Δ = 0.1λ).
For the other p the MoM data at Δ = 0.1λ are not in `t1_*.json`; that row could not be tested.

## G1 (3-D): corrected semi-analytic floor "SA-T" (4.12.2026 22:10; before the comparison script was written) [first committed 2026-12-04 21:46:41]

**Known data (honesty note):** the τ values of the runs with the flap and the ratios τ/SA2, τ/SA3 (`data/plate3d/results/run_*.json`, `sa3_posthoc_*.json`†)
remain from the earlier pilot and were seen in this session. The terms added by SA-T were taken unchanged from the 2-D theory (the same code functions, no free number)
and were not tuned by looking at the 3-D data.

**Formula (code `src/law_3d.py`):** for each k_y component along the edge the transverse problem splits into the scalar problems E_y (TM type) and H_y (TE type),
transverse wave number k_t = k√(1 − r_y²). The three terms of SA (Δ^{3/2}: U1; Δ²: odd part of the incident field; Δ^{5/2}: U3) are split in the far field into the TM/TE
components and multiplied per direction by ρ_2n = T_2n/(jκ⁰_2n); T = jκ(I − jκ)^{-1}, 3×3 κ, Helmholtz factor on κ_21 = κ_12 (TM 1 + ratio, TE 1 − ratio),
ε_t = kΔ√(1 − r_y²). Channel 2 by reciprocity (the same factors in the incidence direction). Denominator ‖F_B‖² = ‖F_A'‖² + 2Re⟨F_A, F2⟩ + ‖F2‖² + ‖F1‖²,
A' = flat plate with the bend edge extended by 2βΔ (β = (1 − p²)/(2D_p); geometric meaning of κ_11 = βε).
In 2-D the same truncation (3×3 + Helmholtz) gave ≤ 1.9% at Δ ≤ 0.05λ and ≤ 3.6% at 0.1λ against MoM (`data/studies/results/g1_truncation_2d.json`).

**Measured value:** P1 (1λ × 1λ), 90°: mesh extrapolation τ_ext = 2τ_level2 − τ_level1 (rule of the earlier report). For 45° and P2, P3 only level 1 exists;
the factor (τ_ext/τ_level1) of P1 90° at the same Δ is applied (approximate; written separately). Prediction from the level-2 flat plate (P2, P3: level 1).

**Thresholds:**
1. P1, 90°, six excitations, Δ ∈ {0.02, 0.035, 0.05, 0.07, 0.1}λ: |τ_ext/τ_SA-T − 1| ≤ 5%; ≤ 3% at Δ ≤ 0.05λ.
2. The error must drop with respect to SA2: at 0.1λ the largest deviation is 24% for SA2 (E4), ≤ 5% for SA-T.
3. Two-point slope of E4 (0.02 → 0.1λ): the slope of SA-T differs from the measured one (1.617) by at most ±0.03; by ±0.04 for all six excitations.
4. Pattern difference of channel 1 (‖e_odd − F1‖/‖e_odd‖, level 2, Δ = 0.05λ): ≤ 8% (SA2: 12–25%, SA3: 10–13%).
5. Denominator: predicted ‖F_B‖²/‖F_A‖² differs from the measured one by at most ±1% (Δ ≤ 0.1λ).
6. 45° (level 1 + factor), Δ ≤ 0.1λ: ≤ 6%.
7. P2 (2λ × 1λ) and P3 (1λ × 2λ), 90°, Δ = 0.02, 0.05, 0.1λ (level 1 + factor): ≤ 6%.
8. Δ = 0.2λ for information only.
The variant without Helmholtz (`LAW_nohelm`) is written separately (to separate the contribution of the term; no threshold).

## G6 (2-D TE, finite width): closed-form double-diffraction correction (4.12.2026 22:35; before the MoM comparison) [first committed 2026-12-04 21:46:41]

**Known:** from the earlier report ‖F_A‖/PO = 0.919 (w = 2λ, 60°), 0.762 (w = 1λ, 60°) and C/C^(1) = 0.967 (w = 4λ, 60°) were known; the formula was checked by hand for w = 2λ, 60° (0.921).
No data at all for w = 8λ (new).

**Formula (derived, GTD, hard edge, e^{jωt}; `g6_te_width.py`†):**
‖F_A‖² = πkw sin φ₀ − (π/√(2πkw)) Re{ j e^{−jπ/4} [ e^{−jkw(1−cos φ₀)}/sin²(φ₀/2) + e^{−jkw(1+cos φ₀)}/cos²(φ₀/2) ] }, φ₀ = π/2 + θ.
In the optical theorem single diffraction gives exactly the physical-optics norm (the uniform term is purely imaginary); the first correction is double diffraction.
a₁/a₁^hp = 1 − 2e^{−jπ/4} e^{−jkw(1−cos φ₀)}/(√(2πkw) sin φ₀) (the single-interaction constant of the manuscript). Non-uniform form: requires kw(1 + cos φ₀) ≳ π/2.

**Prediction:** `data/studies/results/g6_pred.json` (w = 1, 2, 4, 8λ; θ = 0, 30, 60°; Δ = 10⁻³λ, 90° flap): P0 (half plane + PO), P1 (single interaction + PO), P2 (single interaction + corrected norm).
**Thresholds:** (a) norm: closed form/MoM − 1 ≤ 1.5%, w ∈ {2, 4, 8}λ, three angles; (b) floor: P2 − MoM ≤ 3%, same set; (c) the deviation of P1 at 60° decreases with w and drops at least 2 times in P2 (w = 2, 4, 8);
(d) w = 1λ, 60°: kw(1 + cos φ₀) = 0.84 < π/2, outside the validity of the non-uniform formula; information only.

## G3 preregistration: local flap, end effect (2026-12-04 21:54) [first committed 2026-12-04 22:00:39]

**Data already seen (honesty note):** the runs with the flap for ℓ = 0.5λ, Δ = 0.02/0.05/0.1λ and the SA2-local ratios are known from the earlier stage (`log_local_d1.txt`†: τ/SA2 = 0.91…1.02 @0.02λ, 0.87…1.16 @0.05λ). There is no run with the flap at all for ℓ = 0.25λ and 0.75λ.

**Step 1 (parameter-free):** SA-T-local = SA-T of G1 with the edge functionals restricted to the flap cells; the denominator correction scaled by (ℓ/L_y). Predictions `data/studies/results/g3_pred_c0.json` (in this commit; ℓ = 0.25, 0.5, 0.75, 1.0; Δ = 0.02, 0.05, 0.1).

**Step 2 (end model; physical prediction, before the run):** at both ends of the flap there is a quasi-static end region on the scale of Δ.
- TM type (current J_y parallel to the edge): the current drops to zero at the flap end → the effective flap length **shortens**: ℓ_J = ℓ − 2c_JΔ, c_J > 0, below O(1) (expected 0.2–0.5).
- TE type (current normal to the edge, flap charge): the charge fringes at the end → the effective length **grows**: ℓ_Q = ℓ + 2c_QΔ, c_Q > 0 (expected 0.2–0.6).
- c_J and c_Q are measured **not from τ** but from the row moments of a single solution with the flap (ℓ = 0.5λ, Δ = 0.02λ, level 1): c_J = (Σ_j M1_j h_j / M1_mid − ℓ)/(2Δ) (E1), c_Q with the same definition from the row moment jω p_z (E2); "mid" = mean of the four rows at the centre. The same numbers are also measured from the Δ = 0.05λ solution: if the end model is right, the c's do not depend on Δ (**threshold: difference of c at the two Δ ≤ 30%**).
- Then the prediction with c (`g3_pred_tip.json`†) is committed BEFORE the runs for ℓ = 0.25 and 0.75λ.

**Thresholds (ℓ ≥ 0.25λ, Δ ≤ 0.05λ, six excitations; comparison at the same mesh level + the known mesh factor of the full flap):**
1. SA-T-local with the end model: |τ_meas/τ_pred − 1| ≤ 10% in every case (target); also at the unseen ℓ = 0.25 and 0.75λ.
2. The largest deviation of the parameter-free (c = 0) SA-T-local grows as ℓ decreases (≈ ∝ Δ/ℓ): at ℓ = 0.25λ 1.5–2.5 times that at ℓ = 0.5λ.
3. If this fails: the reason + the best alternative are written in the report; no threshold is moved.
- Additional honesty note: before this preregistration was written, the ratio parameter-free SA-T-local / measurement for ℓ = 0.5λ had also been seen (meas/pred: 0.91…1.02 @0.02λ; 0.88…1.09 @0.05λ; 0.80…1.18 @0.1λ; TM type below, TE type above). Therefore the ℓ = 0.5λ rows count as "post hoc", only ℓ = 0.25 and 0.75λ as "unseen".

### G3 additional preregistration: mesh refined in the y direction (2026-12-04 22:15) [first committed 2026-12-04 22:09:07]
The calibration profiles (ℓ = 0.5, 1; level 1) showed: in the row at the flap end the TM moment is 0.4–0.5 of the mid value, but the y cell (0.025λ) is larger than Δ = 0.02λ; the end region is not resolved
by the mesh, and the "shortening" is at least half a cell (mesh defect). Therefore the values of c_J at the two Δ (−0.56, −0.35) did not hold the threshold (≤ 30%), and the end model is NOT built on this mesh.
New route: a mesh whose y cell drops to 0.003λ at the flap ends (x mesh of level 1; `g3_local.py` pred2/run2†). The parameter-free SA-T-local predictions were produced from the flat plate of this mesh
(`data/studies/results/g3_fine_pred_ell*_D*.json`, this commit). **Prediction:** (i) on the refined mesh the meas/pred ratio of the TM type (E1, E3) at ℓ = 0.5λ, Δ = 0.02λ rises from 0.91 to ≥ 0.94 (mesh share ≈ half a cell
× 2 / ℓ = 5%); (ii) for ℓ ≥ 0.25λ, Δ ≤ 0.05λ, in the six excitations |meas × mesh factor / pred − 1| ≤ 10% WITHOUT the end model; (iii) the remaining deviation scales as ≈ Δ/ℓ. If this fails, the end coefficient is measured from the profile of this mesh
(ℓ = 0.5) and tested for ℓ = 0.25, 0.75.

### G3 third preregistration: end model (2026-12-04 22:40; before the model prediction was computed) [first committed 2026-12-04 22:16:10]
Result of the refined mesh (additional preregistration): (i) FAILED (TM ratio 0.914 → 0.924; mesh share ≈ 1%, not the predicted 5%); (ii) FAILED (ℓ = 0.25λ: 0.74 … 1.27); (iii) held qualitatively.
The row moments (`g3_profile_fine.json`†) showed two separate effects: (a) a region of width ≈ 2Δ at the end: the TM moment drops to 0.2 of the mid value, the TE moment rises to 2.4–3.4 times;
(b) the mid level of the flap also changes, the change scales as ≈ (Δ/ℓ)^{3/2} (quasi-static line-source kernel d^{−5/2}: effect of the missing neighbouring part (Δ/d)^{3/2}).
**Model (calibrated from ONE case only: ℓ = 0.5λ, Δ = 0.05λ, refined mesh):** row weight w(y) = P(d/Δ) · [1 − a (2Δ/ℓ)^{3/2}], d = distance to the nearest flap end;
P_J, P_Q: the E1 (M1) and E2 (jωp_z) profiles of the calibration case (mid = 1); a_J, a_Q: from the ratio of the mid level of the same case to the full flap (ℓ = 1λ).
**Test (five cases: ℓ = 0.25 and 0.75λ at two Δ, ℓ = 0.5λ at Δ = 0.02λ; honesty: the measurements and the parameter-free ratios of these cases were ALREADY seen, the model parameters were not taken from them):**
threshold: |τ_meas/τ_model − 1| ≤ 10% in the six excitations, same mesh; the ratio of the full flap on the same mesh (0.96–0.97) is reported separately as a common factor. If this fails, the largest deviation and its reason are written.

## G4(a) preregistration: flap mesh at Δ = 0.01λ (2026-12-04 22:50) [first committed 2026-12-04 22:16:54]
2/4/8/16 uniform cells along the flap, level 1 (edge cell 0.005λ) and level 2 (0.0025λ). **Prediction:** τ converges monotonically with the number of flap cells; the change 8 → 16 ≤ 1%, 4 → 8 ≤ 2% (level 2).
The extrapolated value (flap mesh → ∞, then level 1 → 2 linear) is within ±3% of the SA-T prediction (`data/studies/results/g1_prereg_3d_L1x1_d2.json`, `g90_D0.01`). The sentence "mesh-sensitive at 0.01λ" of the manuscript changes into a number.

## G5 preregistration: enriched basis, buffer scale (2026-12-04 23:00; `g5_buffer.py`†) [first committed 2026-12-04 22:21:04]
Known (supplement Task A, 1λ × 1λ, Δ = 0.02 and 0.05λ): buffer 0.041λ → 0.058τ / 0.091τ; 0.104λ → 4·10⁻³τ; without buffer E4 1.77τ. The 2λ plate and Δ = 0.1λ were never run.
**Predictions (N = N_b, worst of the six excitations):**
1. Independence of the plate size: on 2λ × 2λ with the same buffer (0.041λ) ε/τ does not exceed 1.5 times the value on 1λ (Δ = 0.02, 0.05λ) and is ≤ 0.15.
2. Δ = 0.1λ (1λ plate): the 0.104λ buffer gives ε ≤ 0.05τ; the 0.041λ buffer ≤ 0.3τ.
3. Enrichment without a buffer gives ε > 0.5τ for at least one excitation at every Δ and on both plates. Predicted reason: the flap changes the plate current within ≈ 2Δ of the bend edge (region of the conformal
   map), and the modes of A cannot carry this change: ≥ 80% of the energy of the part of the exact plate current that remains after the best fit by the N_b modes of A lies within a depth of 3Δ from the edge.
4. The required buffer (ε ≤ 0.1τ) grows with Δ, but slower than linearly: d_0.1(0.1λ)/d_0.1(0.02λ) lies between 1 and 5.

## G4(d) preregistration: published RCS, 1λ and 2λ square plate (2026-12-04 23:10; `g4d_rcs.py`†, `g4d_andersson_read.py`†) [first committed 2026-12-04 22:21:50]
**My own pixel reading (computed; Andersson (1993), p. 111, scan at 300 dpi, linear fit to the ruler lines, residual 0.009 / 0.09 units):**
Fig. 11(c) (1λ), N = 16: singular basis (two curves on top of each other) 11.49–11.50, linear basis 10.97; N = 12 … 16 singular: 11.54, 11.52, 11.51, 11.50, 11.49 (still decreasing).
Fig. 11(d) (2λ), N = 16: singular basis 194.6–194.7 (common centre of two markers), linear basis 184.4–184.6; N = 12 … 16 singular: 196.9, 196.1, 195.5, 195.0, 194.6 (still decreasing, step 0.8 → 0.4).
Difference from the earlier "11.47 ± 0.02" (from the report version) 0.02–0.03; my reading uncertainty ± 0.04 (1λ), ± 0.6 (2λ; the two markers cannot be separated).
**Prediction (before the run):** the extrapolated value of the mesh family refined at all four edges (h_e = 0.02 … 0.0025λ)
- 1λ: 11.46 ± 0.03 (the same as the NGSolve extrapolated value 11.457–11.465; independent mesh and solver) and within 0.02 dB of the Andersson N = 16 singular value;
- 2λ: between the N = 16 values of the two bases of Andersson (184.4 < σ/λ² < 194.7) and within 1% of the N → ∞ trend of the singular basis (≈ 193–194): 191.5–194.5.

## G4(c) + G2 preregistration: three mesh levels on the 2λ × 2λ plate, Richardson and size scale (2026-12-04 23:25; `g4c_level.py`†, `g1_prereg_3d.py 2 2 1 90`†, `g2_size.py`†) [first committed 2026-12-04 22:27:12]
Mesh family: bend-edge cell h_e = 0.01 / 0.005 / 0.0025λ (the flap mesh is refined with it), y cell fixed at 0.025λ. Reason: G4(a) showed that the sensitivity comes from the flap/edge cell.
**Predictions (before the runs):**
1. Check on 1λ: the τ difference between the mesh (h_e = 0.0025, y 0.025) and the pilot level 2 (h_e = 0.0025, y 0.0125) ≤ 0.7% (the y cell is unimportant).
2. 2λ × 2λ, Δ = 0.02, 0.05, 0.1λ: τ increases monotonically over the three levels; observed convergence order 0.5–1.5; the Richardson value differs from the finest level by ≤ 2.5% and from level 1 by ≤ 5%.
3. SA-T (2λ × 2λ; flat plate only, level 1; produced without looking at the MoM numbers): |ratio − 1| ≤ 3% (Δ ≤ 0.05λ), ≤ 6% (0.1λ) against the Richardson value, six excitations.
4. G2, size scale: for the effective exponent q = −d ln τ / d ln L (1λ → 2λ square, Δ = 0.02λ) the six values predicted by SA-T agree with the measured ones within ±0.05 (the measured ones are known in advance:
   0.53 0.42 0.52 0.86 0.71 0.60; the 2λ values of SA-T have not been produced yet). The 1.5λ × 1.5λ plate was never run: the SA-T prediction is committed first, threshold |ratio − 1| ≤ 3% (Δ ≤ 0.05λ).
5. Closed form CF+ (half plane + single interaction of the opposite edge + denominator correction): its deviation from SA2 decreases with L: ≤ 5.5% on 1λ (computed), ≤ 4% on 2λ, the deviation at most half that of CF (1λ: 22%).

## G4(b) preregistration: convergence of the TOTAL far field with an independent solver and mesh (2026-12-04 23:35; `g4b_ng.py`†) [first committed 2026-12-04 22:28:02]
Weakness: in the earlier independent mesh family (U1 → U2) the total-field difference d_F did not decrease (3·10⁻³ … 9·10⁻³), because the other three edges of the plate were fixed at 0.03λ.
New family: Netgen unstructured mesh, the FOUR edges of the plate + the flap h = 0.02 / 0.01 / 0.005λ; Δ = 0.02, 0.05, 0.1λ; NGSolve (bonus 2). Reference: the structured family of the pilot engine (`g4c`, 1λ, h_e = 0.0025).
**Predictions (E1 and E4; all six are reported):**
1. Within the NGSolve family: d_F(h, 0.005) decreases at least 1.5 times when h is halved (0.02 → 0.01), at the three Δ.
2. Between the solvers: d_F(NG h, pilot finest) decreases monotonically with h and is ≤ 4·10⁻³ at h = 0.005λ.
3. τ: the difference between NG h = 0.005λ and the Richardson value of the pilot family ≤ 2.5% (three Δ, six excitations).

### G4(c) addendum (2026-12-04 23:20; BEFORE the 2λ runs, AFTER the 1λ check) [first committed 2026-12-04 23:11:37]
In the 1λ check (`data/studies/results/g4c_L1x1.json`) at Δ = 0.02λ the number of flap cells came out as 4 / 4 / 5 on the three levels (the flap mesh is not refined with h_e) and τ is not monotonic (1.0184, 1.0164, 1.0390 ·10⁻²).
This is a defect of the family; the correction is recorded before the runs: **for Δ = 0.02λ the family (h_e; flap cells) = (0.01; 2), (0.005; 4), (0.0025; 8)**, flap uniform (cell = h_e). At Δ = 0.05 and 0.1λ
the family is unchanged (flap 4/6/8 and 6/8/11 cells). Observed (known) on 1λ for Δ = 0.05, 0.1λ: growth ratio 2.0, Richardson +0.9% / +0.4% above the finest.
On 2λ × 2λ the runs of level 1 and h_e = 0.0025 exist in supplement Task B (plain NGSolve setup; their τ values were seen while this addendum was written: level 1 / SA-T ≈ 0.94–0.97, Δ = 0.1λ). New runs:
the level h_e = 0.01 (three Δ) and, at Δ = 0.02λ, (0.01; 2) and (0.0025; 8). The thresholds of predictions 2 and 3 do not change; for Δ = 0.02λ prediction 2 is applied to the new family.

### G4(b) addendum (2026-12-05 08:40; AFTER the NGSolve family had finished, BEFORE the pilot four-edge family) [first committed 2026-12-05 08:29:41]
Result (computed, `data/studies/results/g4b_analysis.json`): prediction 1 HELD (within the NG family d_F 6·10⁻³ → 1.7·10⁻³, ratio 3.3: first order). Prediction 2 FAILED: d_F(NG h, structured pilot finest) GROWS with h
(3·10⁻³ → 5·10⁻³ → 6.5·10⁻³ … 8·10⁻³). Prediction 3: τ(NG 0.005) / Richardson = 1.000–1.007 (0.02), 0.980–0.990 (0.05), 0.989–0.996 (0.1): HELD.
**Diagnosis (to be tested):** the reference had been chosen wrongly. The structured pilot family refines only the bend edge; the other three edges are fixed at 0.03 / 0.025λ. G4(d) showed on the flat plate that the RCS
changes by 1.3% (field amplitude ≈ 6·10⁻³) when the four edges are refined. The NG family refines all edges and tends to another (the right) limit; the difference is the mesh share of the pilot family at the three edges.
**Distinguishing test (`g4b_pilot4.py`†):** the RWG engine of the pilot, structured mesh refined with h at the FOUR edges and the flap (h = 0.02, 0.01, 0.005, 0.0025λ). Predictions (three Δ, six excitations):
(a) within the family d_F(h, 0.0025) decreases at least 1.5 times at every halving;
(b) d_F(NG h = 0.005, pilot4 h = 0.0025) ≤ 3·10⁻³ (it was 6.5–8·10⁻³ against the structured one-edge family);
(c) the difference between the first-order extrapolated fields (2F_fine − F_coarse) of the two families ≤ 2·10⁻³;
(d) τ: difference between NG 0.005 and pilot4 0.0025 ≤ 2%.
If the diagnosis is wrong, (b) fails and the difference comes from the solver (quadrature / test scheme); in that case a two-solver test on the same mesh is made.
Note: the G4(b) run at Δ = 0.1λ, h = 0.005λ used 13.7 GB (estimate 8 GB; the 12 GB limit was exceeded; the run was alone).

### G8 preregistration: window dependence of the edge-coefficient fit (2026-12-05 17:20; BEFORE the run; task C of the study lead) [first committed 2026-12-05 11:43:25]
Known (seen before the run, G7): the existing fit is already a polynomial of SECOND degree in d for g(d) = I(d)/(2√d) (constant = n = 1, slope = n = 3, d² = n = 5), i.e. it has "three terms".
With this fit on the finest level (h_e = 0.0025λ) the law on 1λ, Δ = 0.1λ changes by ≈ 3–4% between the windows 0.006–0.052λ (cells 2–6) ↔ 0.02–0.135λ; the same physical window (≈ 0.0125–0.105λ) differs by ≈ 1.5% on level 1
(cells 2–6) and on the finest level (cells 4–8). These are NOT criteria; they are known input.
To be run (only refits from the existing flat-plate solutions; `g8_window.py`†): four windows W1 = 0.006–0.052, W2 = 0.012–0.125, W3 = 0.02–0.135, W4 = 0.006–0.135λ; fit degree 1 (n = 1, 3),
2 (n = 1, 3, 5), 3 (n = 1, 3, 5, 7); level 1 and the finest level; 1λ and 2λ plate; Δ = 0.02, 0.05, 0.1λ. A fit with fewer points than degree + 2 is not counted (it is written).
**Criterion 1 (of the study lead):** on the finest level, at Δ = 0.1λ, if the spread of the law between the four windows (max/min − 1, largest of the six excitations) is ≤ 1% for a fit degree, that degree counts as "independent of the window".
Expectation: it FAILS at degree 2 (the known 3–4%); it may hold at degree 3 (uncertain). The threshold of 1% is not moved.
**Criterion 2 (distinguishing diagnosis; cells nearest to the edge):** the outer end of the window is fixed at 0.135λ, the inner end is the cell boundary m_min = 2, 3, 4, 5. If the diagnosis "the sensitivity comes not from physics but from the
discretization error of the cells nearest to the edge" is right: at degree 2 the law stays within ≤ 1% for m_min ≥ 3 (or ≥ 4), and this plateau reaches the same value (≤ 1%) on TWO mesh levels; if it is wrong, the law keeps shifting monotonically with m_min
or the plateaus of the two levels separate. The second case is the one in which the opposite view would be right.
**Depending on the result (decision of the study lead):** if criterion 1 or 2 holds, the law is defined by that rule, Table 3 is regenerated and the window spread is given. If neither holds, the numbers are given as they are, the window range for Δ = 0.1λ
is written into the text and the main claim rests on Δ ≤ 0.05λ.
