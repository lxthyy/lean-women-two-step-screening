# Reproducibility package — JAHA manuscript v1.21.7 (package v1.02)

This directory is **self-contained**: all inputs are in `数据/` and `输入/`.
No NHANES XPT download, no absolute paths, no temporary RCS/C-index files.
(The v1.01 notes that mentioned XPT requirements are in `_旧版说明/` and are superseded.)

## Environment (verified on the build machine)

- Python **3.13.13**
  ```
  pip install -r requirements.txt
  # pandas==2.3.3 numpy==2.4.4 lifelines==0.30.3 matplotlib==3.10.9 Pillow==11.3.0
  ```
- R **4.6.0**
  ```r
  install.packages(c("survey", "survival"))   # splines is base
  # verified: survey 4.5, survival 3.8.6, splines 4.6.0
  ```
- `Rscript` must be on `PATH`, or set the `RSCRIPT` environment variable to its full
  path. `run_all.py` also looks in common R install locations on Windows/macOS/Linux.

## Data and samples

| File | Contents |
|---|---|
| `数据/ogtt_dataset_v1.00.csv` | 10,686 adults aged ≥20 y without diagnosed diabetes who completed a 75-g OGTT; FPG, HbA1c, 2hPG, mortality, covariates |
| `数据/derived_inputs.csv` | 12 extracted NHANES columns: `WTSOG2YR`, `INDFMPIR`, `BMXWAIST`, `LBXTR`, `LBDHDD`, `BPQ020`, `MCQ160B–F` |
| `输入/svy_full.csv` | age/sex sample: n=10,675, 884 deaths |
| `输入/svy_main.csv` | main model: n=9,863, 816 deaths |
| `输入/svy_pir_drop.csv` | PIR<0.06 set missing (sensitivity): n=9,752, 810 deaths |
| `输入/svy_washout.csv` | washout (24-month): n=9,711, 664 deaths |
| `输入/rcs_input.csv` | **n=9,752** (same PIR-drop sample), built by `13_build_rcs_input.py`; used by the RCS and C-index scripts |
| `输入/rcs_curve.csv` | 53-point RCS curve, written by `31_rcs_export.R` |

**Note on samples:** the main Cox model uses n=9,863. The RCS and C-index analyses
were run on the n=9,752 PIR-drop sensitivity sample (as in the original analysis);
this is why `rcs_input.csv` has 9,752 rows.

## Run

```bash
python run_all.py
```

`run_all.py` runs the full chain and checks the expected key numbers; figures are
written to `作图/输出/` (so the submitted figure files are not overwritten).

Manual order (if you prefer):

```bash
python 10_export_svy_input.py
Rscript 11_svy_mortality.R
Rscript 12_direct_contrast.R
python 20_ckm_independent.py
python 22_ckm_independent_calibrated.py
python 13_build_rcs_input.py
python 新增分析/30_tyg.py
Rscript 新增分析/31_rcs_export.R
Rscript 新增分析/32_cindex_bootstrap.R
python 作图/20_fig1_cascade_dumbbell.py
python 作图/21_fig2_km_ckm_forest.py
python 作图/22_figS2_rcs.py
python 作图/23_graphical_abstract.py
```

## Expected outputs

| Step | Output | Expected |
|---|---|---|
| 10 | main model / PIR-drop / washout samples | n=9,863 (816 deaths) / 9,752 (810) / 9,711 (664) |
| 11 | age+sex model | occult 1.644 (1.258–2.150) |
| 11 | main model | occult **1.592 (1.179–2.150)**; detected 1.497 (1.158–1.934) |
| 11 | +BMI/SBP; +kidney; washout; PIR drop | 1.552 (1.133–2.125); 1.374 (1.028–1.835); 1.659 (1.187–2.320); 1.533 (1.159–2.029) |
| 12 | direct occult vs detected | **HR 1.064 (95% CI 0.750–1.511), P=0.728** (n=9,863, 816 deaths) |
| 20 / 22 | CKM stage counts (occult) | **6 / 35 / 256 / 13 / 72**; ≥2 = 341 |
| 20 / 22 | weighted CKM ≥2 | occult **87.1%**; no diabetes **54.5%** |
| 13 | RCS/C-index input | n=9,752, 810 deaths |
| 30 | TyG weighted means; HR per unit | 8.502 / 8.872 / 9.230; **1.338 (1.183–1.513)** (n=10,636) |
| 31 | RCS | 200 mg/dL 1.21 (0.86–1.72); 280 mg/dL 1.35 (0.89–2.05) |
| 32 | C-index | **0.8735** (bootstrap 95% CI 0.8639–0.8836), B=200, seed 20261210 |
| figures | Figure 1, Figure 2, Figure S2, graphical abstract | written to `作图/输出/` |

## Key definitions / notes

- Weight: **`WTSOG2YR/6`**. The `w` column in the frozen dataset is `WTSAF2YR/6` and is not used.
- occult = 2hPG ≥200 mg/dL **and** FPG <126 mg/dL **and** HbA1c <6.5%.
- Follow-up censored at 120 months; 4 deaths at exactly 120 months are censored.
- Poverty-income ratio 0.00–0.05 retained (n=112); a sensitivity analysis sets PIR<0.06 to missing.
- Serum creatinine 2005–2006 corrected with the CDC Deming equation before eGFR.
- `30_tyg.py` uses a weighted Cox model (lifelines; model-based CI). The main Cox models in
  `11_svy_mortality.R` use design-based Taylor variance (R survey).
- RCS and C-index inputs use the n=9,752 PIR-drop sample.

## Changes in v1.02 (relative to the v1.01 files carried in the submission package)

1. `新增分析/30_tyg.py`: uses `数据/derived_inputs.csv` + `ogtt_dataset_v1.00.csv`; no XPT.
2. `作图/21_fig2_km_ckm_forest.py`: uses packaged data and `results_svy_v1.01.json`; no XPT or `复现总包`.
3. `13_build_rcs_input.py` added; `31_rcs_export.R`, `32_cindex_bootstrap.R`, `作图/22_figS2_rcs.py` use relative paths.
4. All figure scripts write to `作图/输出/` (not `1_Figures/` or `2_Additional_files/`).
5. `run_all.py`, `requirements.txt`, `R_sessionInfo.txt`, this README; old notes moved to `_旧版说明/`.
6. Verified from a clean copy (with `输入/` deleted, `run_all.py`): all numbers above reproduce.
   Redrawn PNG files for Figure 1, Figure 2, Figure S2 and the graphical abstract are byte-identical
   to the submitted PNGs (Figure 1 and GA TIFFs too); Figure 2's TIFF is provided in the submission
   and is not regenerated by the script.
