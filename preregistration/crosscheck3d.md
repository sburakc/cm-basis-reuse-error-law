# Preregistration record — check of gate 2 (Task A: independent solver; Task B: local flap)

This file is the English translation of the private preregistration record of the cross-check of the pilot (second solver, local flap). This file was written before ANY computation with the second solver (NGSolve) and before ANY computation with a local flap.
The writing time is the file time (`stat` of the record); every later addition is appended at the END of this file under a dated "ADDENDUM" heading, and the thresholds above are not changed.
Known when this file was written: only the pilot's own results (pilot report†, `data/plate3d/results/*.json`) [read from the source].

> **Notes on this translation (package v1.1.0).**
> 1. First commit of the record in the private repository: **2026-12-03 23:56:41 +0300**. The whole record, including the two addenda dated 23:31:13 and 23:35:34, entered the repository in this one commit; the file time cited above is not kept by the repository. The preregistered SA2-local numbers (`data/crosscheck3d/results/prereg_sa_local.json`) were committed in the same commit.
> 2. One line of the original header (internal working information, not part of the record) is omitted; its sentence on what had not been computed is kept above.
> 3. File references point to the package (`src/`, `data/…/results/`). A reference marked † is a working file of the study that is not shipped.
> 4. Labels kept from the original: A1 … A6 (criteria of Task A), B1 … B4 (criteria of Task B), AA / BA (same mesh / independent mesh), U1, U2, V1 … V3 (mesh levels), SA2 (semi-analytic amplitude; YA2 in the original), E1 … E6 (excitations).

## 0. Common definitions (the same as in the pilot) [first committed 2026-12-03 23:56:41]

- Time e^{jωt}, λ = 1, k = 2π, η = 1. Incident wave E = ê exp(+jk r̂_i·r) (r̂_i direction of incidence). Far field E = F e^{−jkr}/r, F = (F_θ, F_φ) complex.
  If the second solver works with e^{−iωt}, its result is converted to this notation by taking the conjugate.
- Structure: A = 1λ × 1λ PEC plate (z = 0); B = A + 90° flap on the +z side along the edge x = +λ/2, height Δ.
- Excitations: **E1** (θ_i = 0°, E ∥ edge; representative) and **E4** (θ_i = 30°, φ_i = 0°, θ polarization, H ∥ edge; the one that exceeded the exponent window in the pilot). The other four (E2, E3, E5, E6) come for free from the same solution; they are reported for information and are not binding.
- Sphere quadrature: Gauss–Legendre in cos θ (28) × uniform in φ (56) nodes, weight w_q (the same nodes as the stored far fields of the pilot).
- **d_F** (relative L2 difference) = [Σ_q w_q |F₂(q) − F₁(q)|²]^{1/2} / [Σ_q w_q |F₁(q)|²]^{1/2}; |·| the norm of the complex two-component vector; F₁ = pilot (RWG engine).
- **L_dB** (error level) = 20 log₁₀ ( max_q |F₂ − F₁| / max_q |F₁| ).
- **D_dB** (pattern difference) = max_q |10 log₁₀(|F₂|²/|F₁|²)|, only in the directions with |F₁|² ≥ 10⁻² max|F₁|² (down to 20 dB below the peak).
- **τ** (mode-free parity residual; definition of the pilot): τ = ‖F_B(α) − Π₊ F_B(α₊)‖ / ‖F_B(α)‖. α₊: even part of the incident wave with respect to the mirror z → −z (mirrored incidence: r̂_i → (r_x, r_y, −r_z), ê → (e_x, e_y, −e_z); the response to α₊ is the mean of the two solutions). Π₊: projection onto mirror-even patterns (F_θ(θ) → [F_θ(θ) − F_θ(π−θ)]/2, F_φ(θ) → [F_φ(θ) + F_φ(π−θ)]/2). Each solver computes τ from its OWN two solutions.
- **Local exponent:** s_a = ln[τ(0.02)/τ(0.01)]/ln 2, s_b = ln[τ(0.05)/τ(0.02)]/ln 2.5.

## 1. Task A — independent second solver [first committed 2026-12-03 23:56:41]

**Solver 2:** `ngsolve.bem` (NGSolve 6.2.2608; C++; its own singular quadrature, its own implementation of the basis functions HDivSurface). EFIE Galerkin, dense matrix, direct solution. No function of the pilot engine `src/rwg3d.py` is called (matrix, excitation vector, far field by separate code). If NGSolve cannot build the EFIE on an open surface, fallback: bempp-cl or another open-source EFIE; in that case the thresholds stay the same and the change is written as an ADDENDUM.

**Quadrature setting rule:** the integration order of NGSolve is chosen only by its own internal convergence (far field d_F ≤ 2e-4 between two successive settings on the flat plate A). The comparison with the pilot results is not used in the choice. If the internal convergence does not get down to this level, the level reached is reported; the thresholds are still applied as they are.

**Cases:** Δ/λ = 0.01, 0.02, 0.05; excitation E1, E4 (3 × 2 = 6 cases).

**Mesh families:**
- **AA (same mesh):** the mesh of the pilot is transferred node by node to NGSolve (lowest-order HDivSurface = RWG). Level 1: for Δ = 0.02, 0.05 the stored far field of the pilot is used; Δ = 0.01 level 1 does not exist in the pilot and is run into this folder with the UNCHANGED engine of the pilot. Level 2: the stored far field of the pilot exists for the three Δ; NGSolve is run on the level-2 mesh if the memory stays ≤ 12 GB (if not, "could not be run" is written, and the verdict rests on level 1).
- **BA (independent mesh):** unstructured, isotropic triangular mesh generated with Netgen (OCC), graded towards the bend edge and the flap; the mesh generator of the pilot is not used. Two levels: U1: flap and bend cell h_f = min(Δ/2, 0.01λ); U2: h_f = min(Δ/4, 0.005λ). The other edges and the interior at the level-1 scale of the pilot (≈ 0.03λ, ≤ 0.085λ). If the dense matrix does not fit into 12 GB, U2 is replaced by the finest h_f that fits, and the value used is written. Comparison reference: the finest stored solution of the pilot (level 2).

**Binding criteria (all of them for each of the 6 cases):**

| Code | Criterion | Threshold |
|---|---|---|
| **A1** | Same mesh (level 1), complex far field: d_F(NGSolve, pilot) | ≤ 2e-3 |
| **A1b** | Same mesh (level 1), error level L_dB | ≤ −46 dB |
| **A2** | Same mesh (level 1), τ: abs(τ_NG/τ_RWG − 1) | ≤ 0.02 |
| **A3** | Same mesh (level 1), local exponent: abs(s_NG − s_RWG), s_a and s_b, E1 and E4 | ≤ 0.03 |
| **A4** | Independent mesh, decrease with mesh refinement: d_F(U2, pilot level 2) < d_F(U1, pilot level 2) | must hold |
| **A4b** | Independent mesh, finest: d_F(U2, pilot level 2) | ≤ 1e-2 |
| **A5** | Independent mesh, τ: abs(τ_NG(U2)/τ_RWG(level 2) − 1) | ≤ 0.05 |
| **A5b** | Independent mesh, own mesh convergence of NGSolve: abs(τ_NG(U2)/τ_NG(U1) − 1) | ≤ 0.10 |
| **A6** | Independent mesh (U2), local exponent: abs(s_NG(U2) − s_RWG(level 2)), s_a and s_b, E1 and E4 | ≤ 0.05 |

If the same mesh can be run on level 2, A1, A1b, A2, A3 are also given for level 2 with the same thresholds (binding; "mesh convergence on two levels").

**Verdict of Task A:** if all of A1–A6 hold, PASSED. If one fails, that criterion is written as FAILED and the reason is separated: (i) difference on the same mesh → solver difference (quadrature / implementation); (ii) agreement on the same mesh, difference on the independent mesh → mesh / resolution of the edge singularity; the separation is made with the two levels of NGSolve itself and the level 1 → 2 shift of the pilot.

**For information (not binding), to be reported:** D_dB (pattern difference); the other four excitations; the power balance of NGSolve itself (optical theorem: ratio of σ_ext = (4π/k) Im[ê·F(forward)] to ∫|F|² dΩ); since the window excess of E4 in the pilot came from the point Δ = 0.1λ, an additional run at Δ = 0.1λ on the same mesh (level 1) and the two-point slope 0.02 → 0.1λ (pilot: E1 1.557, E4 1.637); if time allows, τ with HDivSurface order = 1 on the level-1 mesh (whether it shifts in the direction of the first-order extrapolation of the pilot).

**My expectation (comment, not binding):** on the same mesh the two solvers solve the same discrete problem; the difference comes only from the quadrature, I expect d_F ≈ 1e-4 … 1e-3. On the independent mesh the difference is at the level of the mesh error (backscatter shift of the pilot from level 1 → 2 ≤ 0.9%, τ shift ≤ 2.2%); I expect τ in U1 3% … 8% below pilot level 2, in U2 0% … 3% below (in the pilot τ converges from below, to first order in the flap cell).

**Published RCS:** a single number is sought for the 1λ square PEC plate; the source is opened and read. Comparison quantity: backscatter at normal incidence σ/λ² = 4π|F|²/λ². Criterion (not binding, since the accuracy of the source itself is unknown): difference ≤ 0.5 dB. If none is found, this is written explicitly.

## 2. Task B — local flap (existing RWG engine, level 1) [first committed 2026-12-03 23:56:41]

**Structure:** the same 1λ × 1λ plate; 90° flap only in the middle of the edge x = +λ/2, abs(y) ≤ ℓ/2, ℓ = 0.5λ (the middle 20 of the 40 cells along the edge in the level-1 mesh). Δ/λ = 0.02, 0.05, 0.1. Six excitations (E1–E6).

**Prediction formula (SA2-local; the SA2 of the pilot, the integral restricted to the flap interval):**
- M1(y) = [2π Q(p) Δ^{3/2} 𝒥(y) + 4 q₂(p) Δ² H_x^{inc}(y)] · 1{abs(y) ≤ ℓ/2},
  jω p_z(y) = [2π Q(p) Δ^{3/2} jω𝒬(y) + jω 4 q₂(p) Δ² ε E_z^{inc}(y)] · 1{abs(y) ≤ ℓ/2}; p = 1/2.
- Channel 1: N(r̂) = e^{jk r̂_x a} ∫_{−ℓ/2}^{ℓ/2} dy e^{jk r̂_y y} { jk M1 (r̂ × x̂) + jω p_z ẑ }, F₁ = −(jkη/4π) N_⊥.
- Channel 2 (reciprocity): F₂(r̂, ê) = ê_i · F₁(r̂_i; incident = (r̂, ê)), with the same y restriction.
- **τ_SA2,local = (‖F₁‖² + ‖F₂‖²)^{1/2} / ‖F_A‖.**
- 𝒥(y), 𝒬(y): from the level-1 MoM solution of the full plate A without a flap, by the preregistered extraction rule of the pilot (m = 2..6 cells, intercept of the linear fit); NOT CHANGED. Implementation: the function `sa_pred` of `src/experiment_3d.py` of the pilot, with the rows of the edge functional restricted to the flap cells. No free parameter; no computation with a local flap enters.
- The numbers are written to `data/crosscheck3d/results/prereg_sa_local.json` BEFORE the first run with a local flap (file time).

**Criteria:**

| Code | Criterion | Threshold | Type |
|---|---|---|---|
| **B1** | Δ = 0.02λ and 0.05λ, six excitations: τ_MoM/τ_SA2,local | ∈ [0.8, 1.2] | binding |
| **B2** | Independence of the number of modes (O1 of the pilot; modes of A, N_a = 35, N_b = 70), three Δ × six excitations: abs(ε(N_b)/ε(N_a) − 1) and abs(ε(N_b)/τ − 1) | ≤ 0.10 | binding |
| **B3** | Δ = 0.1λ, six excitations: τ_MoM/τ_SA2,local | ∈ [0.7, 1.3] | weak |
| **B4** | Ratio local / full flap ρ_ℓ = τ_local/τ_full (MoM, level 1), against the SA2 ratio | ±10% | weak |

**My expectation (comment, not binding):** on the full flap the flap ends lie at the corners of the plate, where 𝒥 is small; on the local flap the ends lie in the region where 𝒥 is largest. The end (3-D corner) correction can be of the size O(Δ/ℓ) = 4%, 10%, 20% (Δ = 0.02, 0.05, 0.1λ); I do not know its sign. Therefore the ratio can spread more widely than on the full flap (0.94 … 0.99). The independence of the modes is expected from parity.

**Mesh warning (in advance):** on level 1 the cell along the edge is 0.025λ, with no grading towards the flap ends; the singularity of the side edges of the flap is resolved coarsely. If a deviation is seen, an additional run for the separation (not binding): the same local flap, solved in NGSolve with a mesh refined in the y direction at the flap ends, and the change of τ is reported.

**Verdict of Task B:** if B1 and B2 hold, PASSED; B3, B4 are reported separately.

---

## ADDENDUM 1 — 2026-12-03 23:31:13 — additional separation measures (POST HOC; NOT binding; the thresholds above did not change) [first committed 2026-12-03 23:56:41]

Known when this addendum was written [computed]: same mesh levels 1 and 2 (A1–A3 held); U1 at three Δ; U2 only at Δ = 0.02λ. U2 at Δ = 0.02λ brought τ closer to pilot level 2 (−1.6% / −0.8%, E1 / E4), but the total far-field difference did not decrease: d_F(U1) = 3.0e-3 / 7.4e-3, d_F(U2) = 2.6e-3 / 8.5e-3. **A4 FAILED in this case for E4** (the U2 runs at Δ = 0.01 and 0.05 are in progress; they will be written by the same rule). By the rule of the preregistration the reason will be separated.

**Hypothesis (H):** the U family refines only the bend edge and the flap; the total far-field difference, however, comes from the discretization of the other three edges of the plate and of the interior (U: 0.03λ; pilot level 2: 0.0125λ at the y edges, 0.03λ at the opposite edge). So the "decrease" criterion of A4 could not be tested with the design of the U family (a design error of the preregistration, mine). Counter-hypothesis (H'): the NGSolve solution on the unstructured mesh has a solver error that does not decrease with the mesh.

**Tests that separate H from H' (to be computed AFTER this addendum):**

1. **Residual-field measure d_e** = ‖e₂ − e₁‖/‖e₁‖, e = F_B(α) − Π₊F_B(α₊) (numerator of τ; complex, two components, on the sphere). On the same mesh and on the independent mesh (U1, U2 ↔ pilot level 2). Before this addendum was written only ONE value had been seen (same mesh level 2, Δ = 0.02λ: 6e-5 … 1.6e-4). Expectation (H): d_e(U2) < d_e(U1), of the size of abs(τ ratio − 1) or a little above (the error of the plate body enters the residual field multiplicatively, ≲ 1%).
2. **Body error on the flat plate (from existing data, no new run):** d_F(NGSolve DL_h ↔ DL_0.005), d_F(pilot A level 1, 2 ↔ NGSolve DL_0.005), d_F(NGSolve DL_h ↔ pilot A level 2). Expectation (H): also on the plate without a flap the d_F between independent meshes is ≈ 3e-3 … 9e-3 (the same level as U ↔ pilot level 2).
3. **V family (new run; Δ = 0.02λ; ALL plate edges are refined as well):** V1: h_f = 0.01λ, h_k = 0.02λ (1674 triangles); V2: h_f = 0.005λ, h_k = 0.01λ (4406 triangles); V3: h_f = 0.005λ, h_k = 0.005λ (6386 triangles). Meshes generated, no solution.
   - Prediction (if H is right): (a) the total far field converges within NGSolve itself: d_F(V2 ↔ V3) ≤ 0.6 · d_F(V1 ↔ V3), E1 and E4; (b) d_F(V3 ↔ pilot level 2) settles on a floor, and this floor is the same as d_F(DL_0.005 ↔ pilot A level 2) on the plate without a flap (ratio 0.7 … 1.3); (c) τ(V3)/τ_RWG(level 2) − 1 is not very different from the value in U2 (−1.6% / −0.8%) (abs difference ≤ 1.5%), because τ is set by the resolution around the flap.
   - If H' is right: (a) fails, or the ratio in (b) departs clearly from 1.

## ADDENDUM 2 — 2026-12-03 23:35:34 — Δ = 0.1λ on the independent mesh (POST HOC; NOT binding) [first committed 2026-12-03 23:56:41]

The window excess of E4 in the pilot (two-point slope 0.02 → 0.1λ: 1.637) was reproduced with NGSolve on the same mesh (1.6371; computed before ADDENDUM 1). To see it also on the independent mesh, Δ = 0.1λ is added to the U1 family (`U1_D0.1.npz`†, h_f = 0.01λ; the same h_f as U1 at Δ = 0.02λ). Prediction (before the run): in the U1 family the two-point slope 0.02 → 0.1λ stays OUTSIDE the window 1.5 ± 0.1 for E4 (> 1.60) and differs from the level-1 value of the pilot (1.637) by abs ≤ 0.03; for E1 inside the window (pilot 1.557, abs difference ≤ 0.03). Since in U1 τ converges from below (−5.7% / −3.5% at Δ = 0.02λ) and this gap shrinks as Δ grows, I expect the slope to come out slightly LARGER than in the pilot (≈ +0.01 … +0.03).
