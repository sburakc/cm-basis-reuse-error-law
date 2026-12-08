# Error law for reusing a characteristic-mode basis on a modified scatterer: code and data

This repository holds the code and the data behind a manuscript on the error of a reused characteristic-mode basis (see
`CITATION.cff`). It contains the solvers, the code of the law, the stored results and the scripts which produce every figure, every
numerical table and every number quoted in the manuscript and its supplementary material. Version 1.1.0 adds the test of the law on a
published polygon and the records of the criteria that were fixed before the runs.

The manuscript studies the reuse of the characteristic-mode (CM) basis of a reference scatterer A on a modified scatterer B. A is a
perfectly conducting strip (2-D) or plate (3-D). B is A with a flap of length Δ at one edge, at the angle γ = πp. The error of the
reused basis settles on a floor which does not depend on the number of modes. The law gives this floor in closed form from the
K-matrix between the edge waves of a half-plane. For a strip of width w its leading term is C (kΔ)^{3/2} (kw)^{-1/2}. The law has no
fitted constant. In 3-D the law takes the edge coefficients from one solution of A; the polygon test applies it, unchanged, to a planar
polygon with a hole taken from the literature.

Units and conventions: wavelength λ = 1 (k = 2π), η = 1, time convention e^{jωt}. All lengths in the code and in the data are in
wavelengths.

## Contents

```
src/              solvers and the law
  em2d.py           2-D method of moments (MoM) for PEC polygonal lines, TM and TE; characteristic modes; far-field matrices
  closed_form_2d.py closed form of the 2-D law: Q(p), q1(p), q2(p), C_TM, C_TE, floor_closed()
  kmatrix_2d.py     edge-wave K-matrix of the flap (static part by the conformal map, Helmholtz correction), T-matrix form of the law
  rwg3d.py          3-D PEC solver: RWG basis, EFIE Galerkin (numpy)
  meshes_3d.py      meshes of the plate, the plate with a flap and the in-plane extension; mesh levels
  experiment_3d.py  3-D experiment: bodies A and B, CM, the error of the reused basis, the mode-free floor, the semi-analytic (SA) law
  theory_3d.py      3-D law from the 2-D theory (plate with a flap folded along an edge)
  law_3d.py         corrected 3-D law "SA-T" (K-matrix factors applied per far-field direction)
  sa_third_term_3d.py  third term of the 3-D law (Δ^{5/2}), a post-hoc check
  reuse_paths.py    cost and accuracy of the reuse routes (shared by 2-D and 3-D)
  ngsolve_efie.py   independent second 3-D solver: EFIE Galerkin with NGSolve (ngsolve.bem)
  netgen_mesh.py    independent unstructured mesh with Netgen (for the second solver)
  polygon_geometry.py  the published polygon (vertices), edge frame, mesh with a structured band at the flap edge (gmsh outside the band)
  polygon_engine.py the 3-D solver and law of this package applied to the polygon; delta-gap ports
drivers/          scripts which produce the main results (they write to results/)
  floor_2d.py       2-D MoM floor (TM or TE), strip edge coefficients            -> results/t1_tm.json, t1_te.json
  law_2d_predict.py 2-D law from the strip alone (preregistered predictions)       -> results/g1_prereg_2d.json
  law_2d_compare.py comparison of the 2-D law with the MoM floor                   -> results/g1_comparison_2d.json
  run_3d.py         3-D runs of the plate with a flap                                -> results/run_*.json
  law_3d_levels.py  3-D law on three mesh levels (flat-plate solutions only)         -> results/g7_law_*.json
  run_ngsolve.py    3-D runs of the second solver on Netgen meshes                    -> results/ng_*.json
  polygon_*.py      polygon test (13 scripts, see "Polygon test" below)             -> results/polygon/
figures/          fig01 ... fig16 (one script per figure), style.py (common style); output in figures/out/
tables/           make_tables.py: the numbers quoted in the manuscript (out/numbers.tex) and the table bodies (out/tab_*.tex)
data/             the stored results (265 JSON files, 5.9 MB), read by the figure and table scripts
preregistration/  English translations of the records of the criteria fixed before the runs (see "Preregistration records")
quick_test.py     a short check of the 2-D law against the 2-D MoM, and of the numbers of the polygon test
```

## Installation

Tested with Python 3.13.13 on macOS (arm64) and the versions in `requirements.txt`: numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2,
mpmath 1.3.0, gmsh 4.15.2, and ngsolve / netgen-mesher 6.2.2608. Other platforms and versions were not tested.

```
python3.13 -m venv .venv
source .venv/bin/activate              # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

NGSolve and Netgen are needed only for the second 3-D solver (`src/ngsolve_efie.py`, `src/netgen_mesh.py`,
`drivers/run_ngsolve.py`). gmsh is needed only by the polygon drivers that build a mesh (`polygon_flat.py`, `polygon_law.py`,
`polygon_run.py`, `polygon_second_basis.py`, `polygon_cost.py`, `polygon_law_cost.py`). The figures, the tables and the quick test
need numpy, scipy, matplotlib and mpmath only.

## Quick test

```
python quick_test.py            # both parts
python quick_test.py 2d         # part 1 only
python quick_test.py polygon    # part 2 only
```

Part 1 takes TM polarization, a strip of width w = 2λ, a flap at p = 0.5 (γ = 90°) with Δ = 0.02λ and 0.05λ, and normal incidence.
It computes the MoM floor of the reused strip basis, the closed-form law and the semi-analytic law, and compares the MoM floor and the
law with the values stored in `data/studies/results/g1_comparison_2d.json`. It passes when the relative differences are below 10⁻⁶.
The printed values are:

| Δ/λ | MoM floor | closed form, leading term | closed form, 2 terms | law, second order | law, full | law/MoM − 1 |
|---|---|---|---|---|---|---|
| 0.02 | 7.2315e-03 | 6.5141e-03 | 7.2885e-03 | 7.2844e-03 | 7.2405e-03 | +0.12 % |
| 0.05 | 3.0080e-02 | 2.5749e-02 | 3.1013e-02 | 3.0990e-02 | 3.0235e-02 | +0.52 % |

Part 2 runs no solver. From `data/polygon/results/` and the vertices in `src/polygon_geometry.py` it recomputes 22 numbers of the
polygon test as they are printed in the manuscript: the size of the polygon, the decisions of the law (781 of 792), the remaining
decisions (floor within −11% … +5% of the tolerance), the partial flap (9.1%), the additional current bases (4.2×10⁻⁹), the cost of the
law (1/360 … 1/140 of one full solution), the effect of the denominator ratio (2.5%), and the three sizes and nine ranges of Table 1.
It passes when every recomputed number equals the printed one. On an Apple M5 Max both parts together take about 1.5 s; the relative
differences of part 1 were 0, and part 2 gave 22 of 22.

## Figures and tables

Each script reads the stored data in `data/` and writes its output to `figures/out/` or `tables/out/`. Run them from the repository root:

```
python figures/fig12_law2d.py          # -> figures/out/fig12_law2d.pdf and .png
python tables/make_tables.py           # -> tables/out/numbers.tex and tables/out/tab_*.tex
```

`figures/out/format_check.json` records, for each figure, its size, the text sizes and the checks for text that overflows or
overlaps (`fig16_polygon.py` writes its own `fig16_polygon_check.json`). `tables/out/numbers.tex` defines one LaTeX macro for every
number quoted in the manuscript; the comment after each macro names the JSON file and the key it comes from. Ten macros of the polygon
test are written as fixed values with their source in the comment; `quick_test.py polygon` recomputes them from the data. Four table
bodies (`tab_law2d`, `tab_law3d`, `tab_buffer`, `tab_cost_main`) use the environment name `\TableEnv`, so that the same body can be set as `table`
or `table*`; define it before the input, for example `\newcommand{\TableEnv}{table}`. While the fonts are embedded in the PDF files,
warnings such as `'created' timestamp seems very low` may be printed; they come from the font files bundled with matplotlib and do not
change the output.

Figures and tables of the manuscript (S = supplementary material):

| Manuscript | Script | Data read |
|---|---|---|
| Fig. 1 | `figures/fig01_geometry.py` | none (schematic of the geometry) |
| Fig. 2 | `figures/fig12_law2d.py` | `studies/results/g1_comparison_2d.json` |
| Fig. 3 | `figures/fig13_law3d.py` | `studies/results/g1_comparison_3d.json`, `g7_law_L1x1.json` |
| Fig. 4 | `figures/fig16_polygon.py` | `polygon/results/analysis_full_s1.json`, `eps_curves.json`, `law_full_s1.json` |
| Table 1 | written by hand | ranges recomputed by `quick_test.py polygon` from `polygon/results/summary_table.json` |
| Fig. S1 | `figures/fig02_epsN_2d.py` | `results/mp_summary.json` |
| Fig. S2 | `figures/fig07_epsN_3d.py` | `plate3d/results/run_L1x1_d1_g0_D0.05.json`, `run_L1x1_d1_g90_D0.05.json`, `supplement/results/taskB_L2x2_d1_D0.05.json` |
| Fig. S3 | `figures/fig15_buffer.py` | `studies/results/g5_L*_d1_D*.json` |
| Fig. S4 | `figures/fig03_floor_TM.py` | `theory2d/results/t1_tm_comparison.json` |
| Fig. S5 | `figures/fig04_Qp.py` | `theory2d/results/figure_theory_numbers.json` |
| Fig. S6 | `figures/fig05_floor_TE.py` | `theory2d/results/t1_te_comparison.json`, `te_pred.json` |
| Fig. S7 | `figures/fig06_curved.py` | `theory2d/results/t3_curve.json` |
| Fig. S8 | `figures/fig08_floor_3d.py` | `plate3d/results/run_L1x1_d1_g90_D*.json` and others (13 files) |
| Fig. S9 | `figures/fig09_codes.py` | `crosscheck3d/results/evaluation.json` |
| Fig. S10 | `figures/fig10_local_flap.py` | `crosscheck3d/results/evaluation.json` |
| Fig. S11 | `figures/fig11_cost.py` | `supplement/results/taskA_3d_D0.02.json` |
| Fig. S12 | `figures/fig14_totalfield.py` | `studies/results/g4b_analysis2.json` |
| Tables S1–S17 | `tables/make_tables.py` | `tab_law2d`, `tab_law3d`, `tab_buffer`, `tab_floor2d`, `tab_tm`, `tab_te`, `tab_norm`, `tab_meshA`, `tab_meshB`, `tab_law3d_ric`, `tab_qeff`, `tab_plateau`, `tab_3damp`, `tab_3dexp`, `tab_code`, `tab_cost`, `tab_cost_main` |
| Table S18 | written by hand | list of the criteria fixed before the runs; records and data in `preregistration/README.md` |

Data paths in the table are relative to `data/`. The table script reads the data files and checks the stored values against each
other (`assert` statements) before it writes a number.

## Regenerating the results

The drivers recompute the main results from the solvers. Their outputs go to `results/` (and Netgen meshes to `mesh/`); the stored
copies in `data/` are not overwritten.

```
python drivers/floor_2d.py TM                       # 2-D MoM floor, TM (TE: python drivers/floor_2d.py TE)
python drivers/law_2d_predict.py                    # 2-D law from the strip alone
python drivers/law_2d_compare.py                    # law against the MoM floor (needs the two previous outputs)
python drivers/run_3d.py 1 1 1 90 0.02 0.05 0.1     # 3-D: plate 1λ x 1λ, mesh level 1, flap at 90 degrees, three flap lengths
python drivers/law_3d_levels.py 1 1 21,1,22         # 3-D law on three mesh levels
python src/netgen_mesh.py <name> <Delta> <h_f>      # Netgen mesh for the second solver
python drivers/run_ngsolve.py <bonus> <order> <name>   # second solver on that mesh
```

On an Apple M5 Max the four 2-D commands take about 12 s (`floor_2d.py TM`), 10 s (`floor_2d.py TE`), 43 s (`law_2d_predict.py`)
and less than 1 s (`law_2d_compare.py`). Run in this order, they reproduce `data/studies/results/g1_prereg_2d.json` and
`g1_comparison_2d.json` exactly: the same keys and the same numbers (2720 and 1980 numbers, no difference).

The 3-D drivers solve dense MoM systems and take much longer. `src/experiment_3d.py` keeps a cache of the plate solutions in the
folder named by the environment variable `CM3D_CACHE` (default: `cm3d_cache` in the temporary folder of the system). The environment
variable `RUN_PREFIX` sets the prefix of the output names of `drivers/run_3d.py` (default `run`). The argument lists are given in the
docstring of each driver.

Some stored files are summaries which were assembled from the driver outputs during the study (for example the files with
`summary`, `analysis` or `evaluation` in their names outside `data/polygon/`); the scripts that assembled them are not part of this
repository. The keys of the JSON files use the names of the code that writes or reads them, and `tables/make_tables.py` names, for
every number of the manuscript, the file and the key it comes from.

## Polygon test

The law is applied without change to the reference structure A of a published characteristic-mode study (L. Mörlein and
D. Manteuffel, IEEE Trans. Antennas Propag. 74 (2026) 4491–4502, doi:10.1109/TAP.2026.3656171): a planar polygon with a hole,
largest extent 2.03λ (vertices read from the vector drawing of that paper, `src/polygon_geometry.py`). The flap stands on
the edge E4 (P4 → P5, 1.25λ). The test covers the full edge at three sizes (scale 0.75, 1 and 1.5 of the published polygon), a flap
along a part of the edge (ℓ = 0.25, 0.5 and 0.75λ), six plane waves and three delta-gap ports, changes in the plane of A (extension,
filled hole, the published subset B, and the reverse direction with the modes of B reused on A), the same floor in three further current bases, the decision "keep the basis /
enrich" at two tolerances, and the cost of the law. The criteria were fixed before the runs (`preregistration/polygon.md`).

| Script | Task | Output (`results/polygon/`) |
|---|---|---|
| `drivers/polygon_flat.py level [scale] [y_a y_b]` | flat structure A: checks and CM summary | `A_<label>.json` |
| `drivers/polygon_law.py full\|ell [scale]` | preregistered law from the flat structure only | `law_<label>.json` (+ `.npz`) |
| `drivers/polygon_law_subset.py full\|ell scale D1,...` | the same law for a shorter list of Δ | `law_<label>.json` |
| `drivers/polygon_run.py flap level ell gamma D1,... [scale]` | full solutions with the flap (measurement) | `run_<label>.json` (+ `.npz`) |
| `drivers/polygon_run.py inplane level` | changes in the plane of A | `inplane_d<level>.json` |
| `drivers/polygon_analyse.py <label>` | measurement against law, mesh value of three levels | `analysis_<label>.json` |
| `drivers/polygon_summary_table.py <labels>` | one table of all cases | `summary_table.json` |
| `drivers/polygon_decision.py <labels>` | decision of the law against the full solution | `decision_summary.json` |
| `drivers/polygon_inplane_summary.py` | summary of the in-plane changes | `inplane_summary.json` |
| `drivers/polygon_second_basis.py level` (+ `_summary.py level`) | the floor in three further current bases | `b1_d<level>.json`, `b1_summary_d<level>.json` |
| `drivers/polygon_cost.py level [Ds]`, `polygon_law_cost.py level [Ds]` | wall-clock cost of the routes and of the law | `cost_d<level>.json`, `cost_law_d<level>.json` |
| `drivers/polygon_prereg_tables.py <label> <title>` | law tables in the form of the record | `prereg_tables.md` |
| `figures/fig16_polygon.py [L0\|Lq]` | Fig. 4 | `figures/out/fig16_polygon.pdf`, `.png` |

Labels: `full_s1` = flap on the full edge, scale 1; `ell0.5_s1` = flap of length 0.5λ along the edge; `d21`, `d1`, `d22` = mesh
levels with the edge cell h_e = 0.01, 0.005 and 0.0025λ. The summary drivers read a fresh result in `results/polygon/` first and fall
back to the stored file in `data/polygon/results/`, so they run without the solver. `polygon_second_basis_summary.py` needs the `.npz`
curves of `polygon_second_basis.py`, which are not stored. `eps_curves.json` (Fig. 4) holds the ε(N) curves of five cases taken from the `.npz` output of
`polygon_run.py` (the `.npz` files are not stored). Environment variables: `POLYGON_CACHE` (cache of the plate integrals; default `polygon_cache` in the temporary folder),
`POLYGON_NPROC` (number of worker processes, default 10). The stored runs use the levels 1 and 22 for every case, and in addition
level 21 for the full edge at scale 1 and Δ = 0.02, 0.05 and 0.1λ.

On an Apple M5 Max the analysis, summary, decision and table drivers together take about 1 s from the stored files and reproduce the
stored `analysis_*.json`, `summary_table.json`, `decision_summary.json` and `inplane_summary.json` exactly, and `fig16_polygon.py`
reproduces the figure of the manuscript. The smallest solver case, `python drivers/polygon_flat.py 21` (flat structure at level 21,
3122 RWG unknowns), takes 85 s with about 5 GB of memory and reproduces the stored `A_k3_s1_d21.json` in every number except the
recorded run times. The 91 stored runs with the flap were produced within a span of about 2.3 h on the same
machine (their production times are stored in each `run_*.json`).

## Preregistration records

`preregistration/` holds the English translations of the four records in which the criteria were written before the runs:
`crosscheck3d.md` (second solver and local flap), `supplement.md` (cost comparison, 2λ × 2λ plate), `studies.md` (strengthening
studies G1 … G8) and `polygon.md` (polygon test). `preregistration/README.md` gives, for each record and for each prediction file in
`data/`, the time of its first commit in the working repository, and maps every row of Table S18 to its record and data.

## Data

| Folder (`data/`) | Contents |
|---|---|
| `results/` | 2-D pilot: CM error against the number of modes, floor summary, verdicts of the first tests |
| `theory2d/results/` | 2-D floor law: TM and TE comparisons with the MoM floor, flap-angle and width scans, curved strip, solver tests |
| `plate3d/results/` | 3-D runs (plates of 1λ x 1λ, 1λ x 2λ and 2λ x 1λ; flap angles, flap lengths, mesh levels), the preregistered predictions, a test of the solver against the Mie series of a sphere |
| `crosscheck3d/results/` | second 3-D solver (NGSolve, Netgen meshes) against the first, local flap |
| `studies/results/` | the law against the MoM floor in 2-D and 3-D, truncation, mesh consistency, total field and radar cross section, buffer strip, preregistered predictions |
| `supplement/results/` | cost and accuracy of the reuse routes (`taskA`), runs on the plate of 2λ x 2λ (`taskB`) |
| `polygon/results/` | polygon test: flat structures, preregistered law, 91 runs with the flap, in-plane changes, analyses, decisions, further bases, cost |

File names keep the labels of the study: `t1`/`t3` 2-D floor law and curved strip, `g1` law against MoM, `g4` total field,
`g5` buffer strip, `g7` mesh consistency of the 3-D law, `taskA` cost of the reuse routes, `taskB` plate of 2λ x 2λ, `prereg` and
`pred` predictions committed before the runs. In the 3-D file names, `L1x1` gives the plate size in wavelengths, `d1` the mesh level,
`g90` the flap angle in degrees and `D0.05` the flap length Δ/λ.

## Versions

- v1.1.0 (2026-12-08): polygon test of the published structure, preregistration records, numbers of the current manuscript.
  The figure and table numbers above follow the current manuscript. Names that were mistranslated in v1.0.0 were corrected: the
  triangle areas of a mesh are `mesh.area` (v1.0.0: `mesh.field`), the area key of the second-solver results is `area`, and
  `icosphere()` takes `area_equalize`. The numbers in the data are unchanged.
- v1.0.0 (2026-12-05): first release.

## Licence

The code is licensed under the MIT licence (`LICENSE`). The data in `data/` are licensed under the Creative Commons Attribution 4.0
International licence (`LICENSE-DATA.md`).

## Citation

Please cite this repository (see `CITATION.cff`). The concept DOI 10.5281/zenodo.24860980 always resolves to the latest version.
