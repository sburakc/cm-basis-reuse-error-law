# Preregistration record — supplement studies (Task A: cost / accuracy comparison; Task B: 2λ × 2λ plate in 3-D)

This file is the English translation of the private preregistration record of the two supplement studies. Written on 2026-12-04, before ANY computation in this folder (only reading had been done; first line of the progress log of the study†).
This file is committed separately before the first run. The thresholds do not change afterwards; a criterion that fails is reported as it is. Everything added later is appended under an "ADDENDUM" heading with its time, in a separate commit.

> **Notes on this translation (package v1.1.0).**
> 1. First commit of the record in the private repository: **2026-12-04 11:41:56 +0300**. The time in square brackets after each heading is the time at which that heading and its lines entered the repository in their present form (git blame of the private file).
> 2. One line of the original header (internal working information, not part of the record) is omitted. Nothing else is left out.
> 3. File references point to the package (`src/`, `data/…/results/`). A reference marked † is a working file of the study that is not shipped (reports, logs, trial and gate scripts, tables and figures of the working folder).
> 4. Labels kept from the original: AK1 … AK5 (criteria of Task A), BK1 … BK5 (criteria of Task B), L1 / L2 (mesh levels of Task B), SA2 (semi-analytic amplitude; YA2 in the original), E1 … E6 (excitations).

Notation (the same as in the pilot): e^{jωt}, λ = 1, k = 2π, η = 1; all lengths in units of λ, no specific frequency.
Excitations (3-D; the six of the pilot): E1 (θ_i = 0°, E ∥ edge), E2 (0°, E ⟂ edge), E3 (30°, 0°, φ polarization), E4 (30°, 0°, θ polarization), E5 (45°, 60°, θ), E6 (45°, 60°, φ). **E1 and E4 are binding**; the other four come from the same solution and are given for information.
2-D (TM, E_z): θ_i = 0°, 30°, 60° (the three of the pilot); 0° and 30° are binding.

KNOWN up to now (not counted as predictions): the 1λ × 1λ and 2λ × 1λ results of the pilot (pilot report†), the NGSolve results on the same mesh (report of the cross-check†), the 2-D strip results (reports of that study†). The ε(N) curve of route (i) on the 3-D 1λ plate is stored in the pilot (`data/plate3d/results/run_L1x1_d1_g90_D*.json`, `eps_N`); here it is recomputed and does not count as a new finding.
NOT KNOWN up to now: the error with B's own modes (route ii), the error of the enriched bases, all cost measurements, every result of the 2λ × 2λ plate.

---

## Task A — cost / accuracy comparison [first committed 2026-12-04 11:41:56]

### A.0 Structures, engines [first committed 2026-12-04 11:41:56]

- **3-D:** A = 1λ × 1λ PEC plate, level-1 mesh of the pilot (2102 RWG). B = A + 90° full flap along the edge x = +λ/2, Δ/λ = 0.02 and 0.05 (2578 and 2816 RWG; nested mesh). Engine: `src/rwg3d.py` + `src/experiment_3d.py` of the pilot (unchanged). Far-field norm: sphere, 28 × 56 nodes, two polarizations.
- **2-D:** A = strip w = 2λ (TM, pulse Galerkin, h = λ/400, M = 80; `cm2d.py`†, unchanged). B = A + 90° flap at the end x = +λ, Δ/λ = 0.02 and 0.05 (808 and 820 unknowns). Far-field norm: 720 nodes in φ. Scope: TM only.
- The reference is always the **full MoM solution on the same mesh** F_B. So the error measure does not contain the discretization error (the mesh error is separate; pilot §9.4).
- Error measure: e = ‖F_method − F_B‖ / ‖F_B‖ (far field, L2).

### A.1 Routes [first committed 2026-12-04 11:41:56]

- **(0) [information] no update:** the solution of A instead of B; e₀ = ‖F_A − F_B‖/‖F_B‖.
- **(i) reuse:** the first N characteristic modes of A + P^{ABA} = (U^{BA})ᵀ (Z^B)⁻¹ U^{BA} (the formula of the prior work). Error ε_i(N); its floor τ.
- **(ii) B's own modes:** the CMs of B from scratch (far-field route: SVD of Ŝ_B + LU of Z_B + eigendecomposition); ε_ii(N) = ‖Σ_{n≤N} g_n a_n/(1 + jλ_n) − F_B‖/‖F_B‖, modes in increasing abs(λ).
- **(iii) full MoM:** fill + LU + back substitution. Error 0 by definition (reference).
- **(iv-a) enriched, in the pattern space (same formula):** basis = the first N mode patterns of A + r of the far-field patterns of the local RWG functions (all degrees of freedom of B that are not in A: inside the flap + bend edge). The local patterns from the SVD of (I − Π_N) Ŝ_local, the r left vectors with the largest singular values. Excitation coefficients: a_N = I_CMᵀ V_A; a_local = Wᵀ (V_B[local] − U_{local,N} a_N). Error ε_a(N, r). r_full = numerical rank (singular value > 1e-12 × largest).
- **(iv-b) enriched, in the current space (reduced Galerkin):** basis = the first N mode currents of A (zero on the flap) + local RWG functions (unit vectors): the new degrees of freedom of B + the RWGs on the plate up to a depth b from the bend edge (buffer). Reduced system Wᵀ Z_B W. In 3-D the buffer is m_b cell columns from the bend edge: m_b ∈ {0, 1, 2, 3, 4, 6, 8} (depth ≈ 0, 0.005, 0.0125, 0.024, 0.041, 0.10, 0.25 λ; exact numbers are reported from the mesh). In 2-D b/λ ∈ {0, 0.0025, 0.01, 0.02, 0.05, 0.1, 0.25}.
- N: 10, 20, …, 70 in 3-D (pilot: N_a = 35, N_b = 70, N_max = 74); 2 … N_all in 2-D (pilot: 21 modes can be built in double precision; the range N = 10 … 70 does NOT exist in 2-D, and this is written as it is).

### A.2 Cost measures [first committed 2026-12-04 11:41:56]

- **Fill:** number of newly computed matrix entries (symmetric, singular): from scratch N_B(N_B + 1)/2; incremental (with the matrix of A at hand) n_y N_A + n_y(n_y + 1)/2, n_y = N_B − N_A. Wall-clock time: both are measured (3-D: triangle-pair integrals of the pilot engine, 4 processes; 2-D: `assemble_X` + `assemble_S`).
- **Eigenvalue:** for (i) the CM of A once (separate row: "A, once"); for (ii) the CM of B (measured). Order: SVD O(M N²) + LU (2/3)N³ + r_S back substitutions + r_S³.
- **Solution:** LU (2/3)N_B³; route (i): N back substitutions (2 N N_B²); [information] incremental LU with the Schur complement (with the LU of A at hand): n_y back substitutions + (2/3)n_y³.
- **Per excitation (online):** (i) and (ii): a = I_CMᵀ V (N × N_A) + N² (+ pattern sum); (iii): 2N_B² (+ far field); (iv-b): (N + n_local)². Both the order and the measured time.
- **Storage:** (i) N² (+ common N patterns), (ii) N patterns + N eigenvalues, (iii) N_B².
- Measurement rule: `time.perf_counter`; BLAS threads 4 (VECLIB_MAXIMUM_THREADS = 4); steps shorter than 5 s: median of 5 repetitions, longer ones a single measurement; the load average of the machine is recorded. The wall-clock time can vary by ±20% on a shared machine; the verdict rests on the order and on the ratios.

### A.3 Predictions and criteria [first committed 2026-12-04 11:41:56]

- **AK1 (binding; re-test of the known).** Route (i) on the plateau: abs(ε_i(N)/τ − 1) ≤ 0.05 for N ≥ N_a. 3-D: N ∈ {40, 50, 60, 70}, E1 and E4, two Δ. 2-D: N ∈ {N_p + 2, …, N_A}, θ_i = 0°, 30°, two Δ (N_p, N_A with the definition of the pilot).
- **AK2 (binding).** Route (ii) removes the floor: in 3-D ε_ii(70) ≤ 0.1 τ; in 2-D ε_ii(N_all,B) ≤ 0.1 τ. Binding excitations, two Δ.
  Non-binding expectation: ε_ii(N) can show a shoulder at the level of τ around N_a, because the mirror-odd radiating (flap) modes of B enter the ordering late, with large abs(λ). Whether there is a shoulder and at which N it ends is reported as it is.
- **AK3 (binding).** Route (iv-a), r = r_full and N = N_a (3-D: 35; 2-D: N_p + 2): ε_a ≤ 0.1 τ. The smallest r needed for ε_a ≤ 0.1 τ is reported as well.
  Non-binding expectation: as many patterns as the degrees of freedom of the two line sources of the theory (M1, p_z) along the edge suffice: r ≤ 24 in 3-D (edge 1λ); r ≤ 3 in 2-D.
- **AK4 (binding yes / no; the outcome is open).** Route (iv-b), N = N_a: does an option with buffer depth b ≤ 0.1λ give ε_b ≤ 0.1 τ? (All binding excitations, two Δ.) The smallest of those that do is reported.
  Non-binding expectation: the option without a buffer (b = 0) does not get down to 0.1 τ, because the flap also changes the plate current near the bend, and the low modes of A cannot build it. This expectation can turn out wrong; both outcomes are reported.
- **AK5 (information; no threshold, prediction written).** (a) Route (i) is NOT CHEAP offline compared with the full solution (iii): the same fill + the same LU + N additional back substitutions. Its gain is online and in storage: the work per excitation is ≈ (N_B/N)² times smaller. (b) Route (ii) is more expensive than (iii) (additional eigendecomposition). (c) Route (iv-b) is at least 5 times cheaper in the solution step than the full solution from scratch. If (a) or (b) contradicts the measurement, it is written explicitly.
- Sanity checks (gates, not predictions): (1) for route (i) the ε_i(N) values of this run must agree with the stored `eps_N` values of the pilot to a relative 1e-6; (2) in the modes of A itself, the form of route (ii) must give the known truncation error of A; (3) (iv-a) must reduce to ε_i(N) at r = 0, and (iv-b) to 0 (≤ 1e-9) in the limit "all RWGs local"; (4) the solution of the Schur route and of the direct LU must agree to a relative 1e-9.

Output: one table (`taskA_table.md`†) + one figure (`taskA_error_cost.png`†): error – cost and error – N.

---

## Task B — second size in 3-D: 2λ × 2λ plate + 90° full flap [first committed 2026-12-04 11:41:56]

### B.0 Structure, solver, mesh [first committed 2026-12-04 11:41:56]

- A = 2λ × 2λ PEC plate (z = 0). B = A + 90° flap in the +z direction along the whole edge x = +λ (2λ), Δ/λ = 0.02 and 0.05. Δ = 0.1λ is run only if the largest memory of the 0.05λ run is ≤ 8 GB (information).
- Matrix: NGSolve `ngsolve.bem` (EFIE; operators of `src/ngsolve_efie.py`; `CalcSubMatrix`). The matrix is converted to the RWG basis and the notation of the pilot (diagonal scale + order + conjugate); the modes, P^{ABA}, τ and SA2 are computed with the functions of `src/experiment_3d.py` of the pilot (definitions identical). In the nested structure only the new blocks are computed (incremental); this route is first compared with the full setup on 1λ × 1λ.
- Mode basis: the CMs of A from the far-field route (`cm_compute` of the pilot), with the correction R = Re(Sᴴ S). N_a = the smallest N for which the truncation error of A itself (worst of the six excitations) is ≤ 1e-4; N_max = number of modes with abs(λ) ≤ 1e8; N_b = min(2N_a, N_max).
- Mesh (generator of the pilot, `src/meshes_3d.py`): **L1** = pilot level 1 (h_e = 0.005λ, 40 cells/λ along the edge, far edge 0.03λ, largest 0.085λ). **L2** = level 1 with the bend region twice as fine (h_e = 0.0025λ: the first cell of the plate at the bend edge and the end cells of the flap; 40 cells/λ along the edge, the same). Reason: in pilot §9.4 the cell along the edge changes τ by ≤ 0.15%, the flap / bend cell by 2%; the full level 2 of the pilot would need ≈ 17 000 unknowns on 2λ × 2λ. The effect of L2 staying coarse along the edge is measured on 1λ × 1λ against the pilot level 2 (information).
- Quadrature: NGSolve bonus 4 (production setting of the earlier task). In L2 the aspect ratio of the bend cells is 10: the quadrature sensitivity is measured on 1λ × 1λ L2 with bonus 6 (information).
- Memory ≤ 12 GB (measured per process with `ru_maxrss`; no simultaneous heavy run). If 2λ × 2λ does not fit, the reason is written and the largest size that fits (1.5λ) is run.
- SA2 (semi-analytic amplitude): the preregistered rule of the pilot (m = 2 … 6 cells, intercept of the linear fit), only from the L1 solution of the FLAT plate A. **For 2λ × 2λ the SA2 numbers and ρ_SA2 = τ_SA2(2λ × 2λ)/τ_SA2(1λ × 1λ) are written to the file `data/supplement/results/prereg_sa_2x2.json` BEFORE any 2λ × 2λ run with the flap, and committed separately.**

### B.1 Predictions and criteria (binding: E1 and E4) [first committed 2026-12-04 11:41:56]

- **BK1 (floor independent of the number of modes).** abs(ε(N_b)/ε(N_a) − 1) ≤ 0.05; Δ = 0.02 and 0.05λ; L1. Testability condition (as in the pilot): N_max ≥ 1.5 N_a; if it does not hold, "not testable" is written. Information: abs(ε(N_b)/τ − 1).
- **BK2 (local exponent).** s = ln[τ(0.05)/τ(0.02)]/ln 2.5 ∈ [1.4, 1.6]; finest mesh (L2) binding, L1 information. If 0.1λ is run, s(0.05 → 0.1) and the three-point slope are given for information with the same window (in the pilot E4 had exceeded it with 1.64 in the fit 0.02 – 0.1λ).
- **BK3 (SA2 amplitude).** τ_MoM/τ_SA2 ∈ [0.90, 1.10]; Δ = 0.02λ; on both L1 and L2 (SA2 from the L1 flat plate). Information: the same ratio at Δ = 0.05λ.
- **BK4 (L scale).** ρ = τ(2λ × 2λ)/τ(1λ × 1λ), same mesh level and same solver (1λ × 1λ L1: `ng_pilot_B_d1_D*_o0_b4.json`† of the cross-check; L2 is run here).
  - BK4-a (binding): abs(ρ_meas/ρ_SA2 − 1) ≤ 0.10; Δ = 0.02λ; L1.
  - BK4-b (weak; open question): (kL)^{−1/2} scale, abs(ρ/0.7071 − 1) ≤ 0.10, for both E1 and E4. In the pilot it had not held for E4 on the 2λ × 1λ plate (0.56). The effective exponent q = −ln ρ/ln 2 is reported excitation by excitation; whichever scale comes out is written as it is.
  - Rough expectation BEFORE the SA2 computation (non-binding; product of the 2λ × 1λ and 1λ × 2λ ratios of the pilot): ρ(E1) ≈ 0.69, ρ(E4) ≈ 0.56.
- **BK5 (mesh convergence).** abs(τ(L2)/τ(L1) − 1) ≤ 0.05; Δ = 0.02 and 0.05λ. Known shift on the 1λ plate: +2.2% (0.02λ), +0.8% (0.05λ); a similar one is expected. The shift is reported in every case.
- Sanity checks (gates; not predictions): (1) the converted NGSolve matrix must give the NGSolve τ values of the cross-check (E1 1.0165e-2, E4 6.1255e-3) on 1λ × 1λ L1, Δ = 0.02λ to a relative 1e-4; (2) incremental setup = full setup (relative τ difference ≤ 1e-8); (3) on 1λ × 1λ L1 the SA2 computed from the NGSolve matrix must give the preregistered SA2 of the pilot (E1 1.0635e-2, E4 6.2189e-3) to a relative 1e-3; (4) τ of the flat plate itself ≤ 1e-10; (5) power balance in every solution: relative difference of Re(Vᴴ I) and ‖F‖² ≤ 1e-5; (6) relative difference Re Z − Sᴴ S ≤ 1e-4.

Output: `data/supplement/results/taskB_*.json`, table `taskB_table.md`†, figure `taskB_2x2.png`†.

---

## Verdict rule [first committed 2026-12-04 11:41:56]

For each task: if all binding criteria hold, PASSED; if one fails, FAILED (which, how many, why). The weak and information criteria are listed separately. If one of the gate checks fails, the corresponding result counts as "invalid" and the reason is sought; the correction is written into this file as an ADDENDUM, with its time.

---

## ADDENDUM 1 (2026-12-04 12:10; git commit time 12:10:48) — gate 2 of Task B failed in the first run, and the correction [first committed 2026-12-04 12:16:46]

- First gate run (`taskB_gate.py`†, 12:00–12:03, 1λ × 1λ L1, Δ = 0.02λ; `taskB_gate.json`†): gates 1, 3, 4, 5, 6 held; **gate 2 failed**: the relative τ difference incremental ↔ full setup at most 2.0e-8 (threshold 1e-8).
- Reason (measured, `taskB_gate2.py`† → `taskB_gate2.json`†): the NGSolve matrix is not symmetric (‖Z − Zᵀ‖/‖Z‖ = 1.5e-7; 7.6e-10 in the A–new block). The first incremental setup took the upper-right block as the transpose of the lower-left block; in the full setup both blocks come from NGSolve and `Z_correct` of the pilot takes their mean. The other blocks (A–A, new–A, new–new) agree in the two setups at the 1e-17 level.
- Correction: in the incremental setup the upper-right block is also computed by NGSolve (`build_B_ng(..., two_sided=True)`†, default). Re-measurement: τ difference incremental ↔ full 2.5e-14 (threshold 1e-8: held); block differences ≤ 8e-18.
- The threshold did not change. All 2λ × 2λ runs are made with the two-sided incremental setup. The one-sided numbers of the first run (τ difference ≤ 2.0e-8) are not used in any criterion.
- When this ADDENDUM was written, no 2λ × 2λ structure with the flap had been built.

---

## ADDENDUM 2 — 2026-12-04 12:31 — Task B: lean memory route (threshold and criterion NOT CHANGED) [first committed 2026-12-04 12:31:16]

Reason: the first 2λ × 2λ run with the flap (L1, Δ = 0.02λ, 7807 RWG; `log_taskB_L2x2_d1_D0.02.txt`†) used at most 10.29 GB per process. By the same route L1 Δ = 0.05λ would need ≈ 11.6 GB and L2 (at most 9241 RWG) ≈ 14 GB; the 12 GB limit would be exceeded. The excess comes not from the computation but from temporary copies (raw matrix + corrected matrix + complex basis of R + norm temporaries).

What changed (implementation only; the definitions are the same): (1) R = Re(SᴴS) is built in real arithmetic as (Re S)ᵀ(Re S) + (Im S)ᵀ(Im S); (2) Z = R + jX is written in place of the raw matrix (X = (Im Zp + Im Zpᵀ)/2, the same formula); (3) with the raw matrix, the power balance (the independent half of gate 5), dReZ and the asymmetry are measured BEFORE the conversion; (4) in the incremental setup the A block is read from the cache file (the same bytes). The modes, P^{ABA}, τ and SA2 are again computed with the functions of `src/experiment_3d.py` of the pilot.

Equivalence test (written before its result was seen; `taskB_plain_test.py`†, 1λ × 1λ L1, Δ = 0.02 and 0.05λ): ‖Z_lean − Z_first‖/‖Z‖ ≤ 1e-12 and relative difference of τ (six excitations) ≤ 1e-10. In addition 2λ × 2λ L1 Δ = 0.02λ is run AGAIN by the lean route; τ and ε(N) must agree with the first run to a relative 1e-9. If this fails, the lean route is not used; for 2λ × 2λ L2 the rule of the preregistration applies (if it does not fit, the reason is written and the largest size that fits is run).

The results of the first run (τ = 7.0374e-3 / 3.3720e-3, E1 / E4) are valid and are kept (`first_route/`†); the re-run does not change them, it only repeats them. The rule for Δ = 0.1λ (if the memory of the 0.05λ run is ≤ 8 GB) applies unchanged; the memory is the measured value of the lean route.

**ADDENDUM 2, additional note — 2026-12-04 12:37.** 2λ × 2λ L1 Δ = 0.02λ was re-run by the lean route: τ, ε(N_a), ε(N_b) and all ε(N) agree with the first run to a relative ≤ 4.7e-14 (threshold 1e-9: held); largest memory 10.29 → 8.46 GB. The reason for the remaining excess was measured: the macOS memory allocator keeps released large blocks in its cache (when a 1.2 GB array is released the resident memory does not drop; with `MallocLargeCache=0` it does). The later runs are made with the environment variable `MallocLargeCache=0` (`taskB_chain.sh`†); this only switches off the cache of the allocator and does not change the arithmetic. For a consistent table L1 Δ = 0.02λ is run once more with the same setting (the result must not change; if it changes, this is written). The rule "0.1λ if the memory of the 0.05λ run is ≤ 8 GB" is applied to the value measured with this setting.

---

## ADDENDUM 3 — 2026-12-04 12:49 — Task A, 2-D gate 1 exceeded at a single point (record; threshold unchanged) [first committed 2026-12-04 13:27:03]

In the 2-D run of Task A (`taskA_2d_D0.05.json`†) gate 1 (ε_i(N) = stored value of the pilot, relative 1e-6) was exceeded only at N = 21, Δ = 0.05λ, with 1.2e-6 (N ≤ 20: ≤ 4.0e-7; N ≤ 11: ≤ 3.1e-10; Δ = 0.02λ, N = 21: 9.1e-7). Possible reason (comment; not measured separately): the 21st mode is the mode with abs(λ) > 1e8 that is built at the round-off level; the pilot computes the error on the 720-node pattern grid, this task on Fourier coefficients, and the round-off difference between them grows in this mode. Measured: the excess is in this mode only, the difference is ≤ 3.1e-10 for N ≤ 11. By the verdict rule the value ε_i(21) in 2-D counts as **invalid**. This value is not used in any criterion: AK1 (2-D) is at N ∈ {9, 10, 11}, AK2 is the ε_ii value of route (ii), AK3 and AK4 are at N = N_p + 2 = 9. No correction was made; it is written as it is in report §1.2. (This note was added after the Task A results had been committed, so that the record is complete.)
