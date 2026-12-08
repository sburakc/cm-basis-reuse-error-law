# Preregistration records

The acceptance criteria of the computations were written down before the corresponding runs and kept as they were written
(Supplementary Material, section "Criteria fixed before the runs", Table S18). This folder holds the English translations of the four
written records. The prediction files that the records commit before a run are json files in `data/`.

## Records

| File | Study | First commit (private working repository, +0300) | How the record entered the repository |
|---|---|---|---|
| `crosscheck3d.md` | check of the 3-D pilot: second solver (NGSolve), local flap | 2026-12-03 23:56:41 | one commit, including the two addenda (23:31:13, 23:35:34) |
| `supplement.md` | Task A: cost / accuracy comparison; Task B: 2λ × 2λ plate | 2026-12-04 11:41:56 | main record in the first commit; addenda 1–3 in later commits (12:10:48 to 13:27:03) |
| `studies.md` | strengthening studies G1 … G8 | 2026-12-04 21:23:04 | section by section; the commit time of each section is given in square brackets after its heading |
| `polygon.md` | the law on the published polygon | 2026-12-08 13:28:19 | one commit, after the runs with the flap (10:58–13:17 on the same day) |

**What the dates show.** A commit time is an upper bound for the time at which a text existed. The times written inside the records
(section times, "written" fields) are the authors' timestamps; the repository does not check them. In `polygon.md`, every section time
precedes the production time of the first run that the section covers (the production times are stored in `data/polygon/results/run_*.json`),
but the record itself was committed after the runs. In `studies.md`, several times written in the headings are later than the commit of the
same section; the bracketed commit times are the verifiable ones.

**Translation.** The translations are complete; the only line left out is one internal header line of the originals
(working information, not part of the record). A script compared every number of each original with its translation: `polygon.md` 2510 / 2508, `studies.md`
844 / 844, `supplement.md` 420 / 422, `crosscheck3d.md` 262 / 262 (original / translation). The differences are the private paper number
in the original titles, a citation that replaces a file path, a date moved from the omitted line and a section reference replaced by the
source file of the polygon vertices. File references point to the package; a reference marked † is a working file that is not shipped.

## Prediction files (json)

| File | Record | First commit | Last change |
|---|---|---|---|
| `data/theory2d/results/te_pred.json` | 2-D theory: TE prediction (written record in the working log of that study†, not translated) | 2026-12-03 14:20:34 | same |
| `data/plate3d/results/prereg.json` | 3-D pilot: predictions O1 … O4 and thresholds ("written" 17:34:44) | 2026-12-03 18:55:33 | same |
| `data/plate3d/results/prereg_cf.json` | 3-D pilot: closed form CF ("date" 17:32:44) | 2026-12-03 18:55:33 | same |
| `data/plate3d/results/prereg_sa.json` | 3-D pilot: semi-analytic SA2 values | 2026-12-03 18:55:33 | same |
| `data/crosscheck3d/results/prereg_sa_local.json` | `crosscheck3d.md`, Task B | 2026-12-03 23:56:41 | same |
| `data/supplement/results/prereg_sa_2x2.json` | `supplement.md`, Task B | 2026-12-04 12:16:45 | same |
| `data/studies/results/g1_prereg_2d_first.json`, `g1_prereg_2d.json` | `studies.md`, G1 (2-D) | 2026-12-04 21:23:04 | 2026-12-04 21:28:11 |
| `data/studies/results/g1_prereg_3d_L1x1_d1.json` | `studies.md`, G1 (3-D) | 2026-12-04 21:46:41 | 2026-12-04 22:00:39 |
| `data/studies/results/g1_prereg_3d_L1x1_d2.json`, `_L2x1_d1`, `_L1x2_d1` | `studies.md`, G1 (3-D), G4(a) | 2026-12-04 22:00:39 | same |
| `data/studies/results/g1_prereg_3d_L2x2_d1.json`, `_L1.5x1.5_d1` | `studies.md`, G4(c) + G2 | 2026-12-04 23:10:42 | same |
| `data/studies/results/g6_pred.json` | `studies.md`, G6 | 2026-12-04 21:46:41 | same |
| `data/studies/results/g3_pred_c0.json` | `studies.md`, G3 | 2026-12-04 22:00:39 | same |
| `data/studies/results/g3_fine_pred_ell*_D*.json` (6) | `studies.md`, G3 (refined mesh) | 2026-12-04 22:09:07 | same |
| `data/studies/results/g3_model_pred.json` | `studies.md`, G3 (end model, third preregistration); committed together with the runs it predicts | 2026-12-04 22:16:10 | same |

The polygon record keeps its preregistered law values inside the result files of `data/polygon/results/` (`law_*.json`); its section
times and the sha256 prefixes of these files are listed in `polygon.md`.

## Table S18 and the records

| Row of Table S18 | Record | Data |
|---|---|---|
| Law in two dimensions | `studies.md` G1 (2-D), additional preregistration (TE Helmholtz term), result note | `data/studies/results/g1_prereg_2d*.json`, `g1_comparison_2d.json` |
| Law in three dimensions, level 2 | `studies.md` G1 (3-D), "SA-T" | `g1_prereg_3d_*.json`, `g1_comparison_3d.json` |
| Local flap | `studies.md` G3 (three preregistrations); `crosscheck3d.md` Task B | `g3_pred_c0.json`, `g3_fine_pred_*.json`, `g3_model.json`, `g3_model_pred.json`, `g3_comparison.json`; `data/crosscheck3d/results/prereg_sa_local.json`, `local_*.json` |
| Flap of 0.01λ | `studies.md` G4(a) | `g4a_flap_mesh.json`, `g4a_summary.json` |
| Total field, two codes | `studies.md` G4(b) and its addendum; `crosscheck3d.md` Task A, addendum 1 | `g4b_analysis.json`, `g4b_analysis2.json`; `data/crosscheck3d/results/ng_*.json`, `evaluation.json` |
| Three-mesh family | `studies.md` G4(c) + G2 and the G4(c) addendum | `g4c_L1x1.json`, `g4c_analysis_L1x1.json`, `g4c_analysis_L2x2.json` |
| Radar cross section | `studies.md` G4(d) | `g4d_rcs_*.json` |
| Plate size | `studies.md` G4(c) + G2, items 4 and 5 | `g2_*.json`, `g1_prereg_3d_L1.5x1.5_d1.json`, `g1_prereg_3d_L2x2_d1.json` |
| Fit window of the law | `studies.md` G8 | `g8_law_L1x1_D001.json`, `g8_local.json`, `g8_window_summary.json` |
| Published polygon | `polygon.md` | `data/polygon/results/` |
| Buffer strip | `studies.md` G5 | `g5_*.json` |

Data paths without a folder are in `data/studies/results/`. In the row "Law in two dimensions", Table S18 gives the largest TE deviation of
the static K-matrix at 0.1λ over the three angles of incidence (6.3%); the result note of `studies.md` quotes the value −6.2% (the three
values in `g1_comparison_2d.json` are −6.1%, −6.2% and −6.3%).
