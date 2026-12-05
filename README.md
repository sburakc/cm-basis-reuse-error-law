# A closed-form error law for reusing a characteristic-mode basis on a modified scatterer: code and data

This repository holds the code and the data behind the article "A closed-form error law for reusing a characteristic-mode basis on a
modified scatterer" (see `CITATION.cff`). It contains the solvers, the code of the law, the stored results and the scripts which
produce every figure, every numerical table and every number quoted in the article. Table S14 of the supplementary
material is a list of criteria and is written by hand.

The article studies the reuse of the characteristic-mode (CM) basis of a reference scatterer A on a modified scatterer B. A is a
perfectly conducting strip (2-D) or square plate (3-D). B is A with a flap of length Δ at one edge, at the angle γ = πp. The error of
the reused basis settles on a floor which does not depend on the number of modes. The law gives this floor in closed form from the
K-matrix between the edge waves of a half-plane. For a strip of width w its leading term is C (kΔ)^{3/2} (kw)^{-1/2}. The law has no
fitted constant.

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
drivers/          scripts which produce the main results (they write to results/)
  floor_2d.py       2-D MoM floor (TM or TE), strip edge coefficients            -> results/t1_tm.json, t1_te.json
  law_2d_predict.py 2-D law from the strip alone (preregistered predictions)       -> results/g1_prereg_2d.json
  law_2d_compare.py comparison of the 2-D law with the MoM floor                   -> results/g1_comparison_2d.json
  run_3d.py         3-D runs of the plate with a flap                                -> results/run_*.json
  law_3d_levels.py  3-D law on three mesh levels (flat-plate solutions only)         -> results/g7_law_*.json
  run_ngsolve.py    3-D runs of the second solver on Netgen meshes                    -> results/ng_*.json
figures/          fig01 ... fig15 (one script per figure), style.py (common style); output in figures/out/
tables/           make_tables.py: the numbers quoted in the article (out/numbers.tex) and the table bodies (out/tab_*.tex)
data/             the stored results (128 JSON files, 3.8 MB), read by the figure and table scripts
quick_test.py     a short check of the 2-D law against the 2-D MoM
```

## Installation

Tested with Python 3.13.13 on macOS (arm64) and the versions in `requirements.txt`: numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2,
mpmath 1.3.0, and ngsolve / netgen-mesher 6.2.2608. Other platforms and versions were not tested.

```
python3.13 -m venv .venv
source .venv/bin/activate              # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

NGSolve and Netgen are needed only for the second 3-D solver (`src/ngsolve_efie.py`, `src/netgen_mesh.py`,
`drivers/run_ngsolve.py`). The figures, the tables and the quick test need numpy, scipy, matplotlib and mpmath only.

## Quick test

```
python quick_test.py
```

The test takes TM polarization, a strip of width w = 2λ, a flap at p = 0.5 (γ = 90°) with Δ = 0.02λ and 0.05λ, and normal
incidence. It computes the MoM floor of the reused strip basis, the closed-form law and the semi-analytic law, and compares the MoM
floor and the law with the values stored in `data/studies/results/g1_comparison_2d.json`. The last line reads `PASS` when the
relative differences are below 10⁻⁶. On an Apple M5 Max it takes less than one second, and the differences were 0. The printed
values are:

| Δ/λ | MoM floor | closed form, leading term | closed form, 2 terms | law, second order | law, full | law/MoM − 1 |
|---|---|---|---|---|---|---|
| 0.02 | 7.2315e-03 | 6.5141e-03 | 7.2885e-03 | 7.2844e-03 | 7.2405e-03 | +0.12 % |
| 0.05 | 3.0080e-02 | 2.5749e-02 | 3.1013e-02 | 3.0990e-02 | 3.0235e-02 | +0.52 % |

## Figures and tables

Each script reads the stored data in `data/` and writes its output to `figures/out/` or `tables/out/`. Run them from the repository root:

```
python figures/fig02_epsN_2d.py        # -> figures/out/fig02_epsN_2d.pdf and .png
python tables/make_tables.py           # -> tables/out/numbers.tex and tables/out/tab_*.tex
```

All fifteen figure scripts together with the table script take about 6 s. `figures/out/format_check.json` records, for each
figure, its size, the text sizes and the checks for text that overflows or overlaps. `tables/out/numbers.tex` defines one LaTeX
macro for every number quoted in the article. The comment after each macro names the JSON file and the key it comes from.
While the fonts are embedded in the PDF files, warnings such as `'created' timestamp seems very low` may be printed; they come from the
font files bundled with matplotlib and do not change the output.

Figures and tables of the article (numbering of the submitted manuscript; S = supplementary material):

| Article | Script | Data read |
|---|---|---|
| Fig. 1 | `figures/fig01_geometry.py` | none (schematic of the geometry) |
| Fig. 2 | `figures/fig02_epsN_2d.py` | `results/mp_summary.json` |
| Fig. 3 | `figures/fig12_law2d.py` | `studies/results/g1_comparison_2d.json` |
| Fig. 4 | `figures/fig14_totalfield.py` | `studies/results/g4b_analysis2.json` |
| Fig. 5 | `figures/fig07_epsN_3d.py` | `plate3d/results/run_L1x1_d1_g0_D0.05.json`, `run_L1x1_d1_g90_D0.05.json`, `supplement/results/taskB_L2x2_d1_D0.05.json` |
| Fig. 6 | `figures/fig13_law3d.py` | `studies/results/g1_comparison_3d.json`, `g7_law_L1x1.json` |
| Fig. 7 | `figures/fig15_buffer.py` | `studies/results/g5_L*_d1_D*.json` |
| Fig. S1 | `figures/fig03_floor_TM.py` | `theory2d/results/t1_tm_comparison.json` |
| Fig. S2 | `figures/fig04_Qp.py` | `theory2d/results/figure_theory_numbers.json` |
| Fig. S3 | `figures/fig05_floor_TE.py` | `theory2d/results/t1_te_comparison.json`, `te_pred.json` |
| Fig. S4 | `figures/fig06_curved.py` | `theory2d/results/t3_curve.json` |
| Fig. S5 | `figures/fig08_floor_3d.py` | `plate3d/results/run_L1x1_d1_g90_D*.json` and others (13 files) |
| Fig. S6 | `figures/fig09_codes.py` | `crosscheck3d/results/evaluation.json` |
| Fig. S7 | `figures/fig10_local_flap.py` | `crosscheck3d/results/evaluation.json` |
| Fig. S8 | `figures/fig11_cost.py` | `supplement/results/taskA_3d_D0.02.json` |
| Tables 1–4 | `tables/make_tables.py` | `tab_law2d`, `tab_law3d`, `tab_buffer`, `tab_cost_main` |
| Tables S1–S13 | `tables/make_tables.py` | `tab_floor2d`, `tab_tm`, `tab_te`, `tab_norm`, `tab_meshA`, `tab_meshB`, `tab_law3d_ric`, `tab_qeff`, `tab_plateau`, `tab_3damp`, `tab_3dexp`, `tab_code`, `tab_cost` |

Data paths in the table are relative to `data/`. The table script reads all 128 data files and checks the stored values against each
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
`summary`, `analysis` or `evaluation` in their names); the scripts that assembled them are not part of this repository. The keys
of the JSON files use the names of the code that writes or reads them, and `tables/make_tables.py` names, for every number of the
article, the file and the key it comes from.

## Data

| Folder (`data/`) | Contents |
|---|---|
| `results/` | 2-D pilot: CM error against the number of modes, floor summary, verdicts of the first tests |
| `theory2d/results/` | 2-D floor law: TM and TE comparisons with the MoM floor, flap-angle and width scans, curved strip, solver tests |
| `plate3d/results/` | 3-D runs (plates of 1λ x 1λ, 1λ x 2λ and 2λ x 1λ; flap angles, flap lengths, mesh levels), the SA prediction, a test of the solver against the Mie series of a sphere |
| `crosscheck3d/results/` | second 3-D solver (NGSolve, Netgen meshes) against the first, local flap |
| `studies/results/` | the law against the MoM floor in 2-D and 3-D, truncation, mesh consistency, total field and radar cross section, buffer strip |
| `supplement/results/` | cost and accuracy of the reuse routes (`taskA`), runs on the plate of 2λ x 2λ (`taskB`) |

File names keep the labels of the study: `t1`/`t3` 2-D floor law and curved strip, `g1` law against MoM, `g4` total field,
`g5` buffer strip, `g7` mesh consistency of the 3-D law, `taskA` cost of the reuse routes, `taskB` plate of 2λ x 2λ. In the 3-D
file names, `L1x1` gives the plate size in wavelengths, `d1` the mesh level, `g90` the flap angle in degrees and `D0.05` the flap
length Δ/λ.

## Licence

The code is licensed under the MIT licence (`LICENSE`). The data in `data/` are licensed under the Creative Commons Attribution 4.0
International licence (`LICENSE-DATA.md`).

## Citation

Please cite the article (see `CITATION.cff`).
