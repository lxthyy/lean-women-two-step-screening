# Reproducibility package — Cardiovascular-kidney-metabolic stage and mortality in undiagnosed diabetes missed by first-line screening

This package reproduces the analyses of:

> *Cardiovascular-kidney-metabolic stage and mortality in undiagnosed diabetes missed by first-line screening: a nationwide cohort study*

It contains the frozen analysis dataset, all analysis scripts, derived results, the freeze manifests, and the NHANES modules required to rerun 10 of 12 pipeline steps offline.

## Current submission package (JAHA v1.21.7) — start here

**`Reproducibility_复现_v1.02/`** is the self-contained reproduction package for the current manuscript submission (JAHA v1.21.7). It needs only Python 3.13 and R 4.6, reads only files inside the folder (no NHANES XPT download, no absolute paths), and regenerates every reported number and the submitted figure PNGs:

```bash
cd Reproducibility_复现_v1.02
pip install -r requirements.txt
python run_all.py      # 13 steps, checks key numbers; figures -> 作图/输出/
```

Verified from a clean copy (with `输入/` removed): all 13 steps PASS. The directories below (`第三次冻结_v1.00/`, `CD投稿包复现_v1.17/`, …) are retained as historical and validation material; the sections below describe that earlier full-package layout.

## Package map

```
复现总包_v1.00/
├── README.md                    <- start here (this file)
├── README_中文.md                Chinese version of this file
├── run_all.py                   <- then run this
├── requirements.txt
│
├── 冻结复现包_v1.00/             (1) First freeze — old weighting, 179.9 M, historical
├── CKM重分类_v1.00/              (2) Second freeze — CKM stages / 2hPG reclassification
├── JNO分析_v1.00/                (2) Second freeze — yield, NNS, sex x BMI interaction
├── 第三次冻结_v1.00/             (3) CURRENT AUTHORITATIVE — 200.79 M  <- read numbers here
├── 重建验证_v1.00/               (4) Rebuild from raw XPT (validation of the cohort)
├── 独立盲算_v1.00/               (5) Independent re-implementation (cross-check of (3))
│
├── 99_外部数据/                  Raw CDC files, about 90 MB — normally not opened by hand
├── 00_复现总包_哈希清单_v1.00.txt SHA-256 + size of every file
└── 原始数据下载说明.md           Raw-data download instructions (Chinese)
```

**(1) (2) (3) are the same analysis run three times under successive weightings; only (3) is current.** (4) and (5) are checks on (3), not alternative results.

**Authoritative result file:** `第三次冻结_v1.00/00_第三次冻结清单_TR_v1.01.md`.

## Quick start

```bash
pip install -r requirements.txt
python run_all.py --fast     # 3 core steps, no bootstrap
python run_all.py            # 10 steps; 2 steps skipped automatically (full package: 12)
```

If a dependency is missing, `run_all.py` prints the missing package and the install command instead of a raw traceback.

## Expected output

The first-freeze result must hash to:

```
F53A5A397C060F913415952700FDF9000F112FD2731A7D7D4C124F502C0F2F43
```

`run_all.py` prints `MATCH` at the end when the rerun reproduces the frozen result.

## What runs and what is skipped

| Step | Status |
|---|---|
| First freeze (`dc_numbers`) | runs |
| Second freeze (CKM / JNO / strata) | **not run** — SAF historical, not used in the paper |
| Third freeze: CKM | runs |
| Third freeze: mortality HR | runs |
| Rebuild cohort | **skipped** — needs the full NHANES master cache (~100 MB) |
| Rebuild mortality | runs |
| Rebuild UACR | runs |
| NHANES III validation (step5) | **skipped** — needs NHANES III (`lab.dat`, ~305 MB) |
| 40–74 subgroup | runs |
| NNS bootstrap CI | runs |
| Five-way blind check | runs |
| Joint invisible (OR/AND) | runs |
| Authoritative verify (101 checks) | runs |

The two skipped steps print an explicit `SKIP (requires full package)` message and do not abort the run.

## Contents

| Directory / file | English description | Weighting |
|---|---|---|
| `冻结复现包_v1.00\` | First freeze: dataset, external inputs, scripts, results, validation report, first and second freeze manifests | `WTSAF2YR/6`, 179.9 M |
| `CKM重分类_v1.00\` | CKM stages 0–4 and 2hPG reclassification (**historical SAF, not used in paper**) | SAF |
| `JNO分析_v1.00\` | Yield/NNS, interaction, treatment, strata, thresholds (**historical SAF, not used in paper**) | SAF |
| `独立盲算_v1.00\` | Blind recomputation and raw-XPT comparisons | SAF / general |
| `第三次冻结_v1.00\` | **Current authoritative freeze**: F1–F5, six rules, interaction, treatment, NNT, race, CKM, mortality, NNS CI, joint invisible (OR/AND), authoritative verify (101 checks) | `WTSOG2YR/6`, 200.79 M |
| `重建验证_v1.00\` | Rebuild cohort/mortality/UACR from raw XPT; NHANES III step5 | validation |
| `99_外部数据\nhanes_主缓存_286XPT\` | 60 raw NHANES module files (OGTT, BMX, BIOPRO, CBC, TRIGLY, HDL, MCQ, BPQ, DPQ, ALB_CR; 6 cycles each) | CDC raw |
| `99_外部数据\NHANES_MORT\` | Six MORT 2019 linked-mortality files | CDC raw |
| `00_复现总包_哈希清单_v1.00.txt` | SHA-256 and size for every file | checksum |
| `原始数据下载说明.md` | Raw-data download instructions (Chinese) | documentation |
| `README_中文.md` | Chinese README | documentation |

Chinese directory names are retained intentionally; all scripts reference them. Use the table above as the English mapping.

## Weighting

- First/second freeze: `WTSAF2YR/6` (fasting subsample weight, 6 cycles), weighted population 179.9 M.
- Third freeze (current): `WTSOG2YR/6` (OGTT subsample weight), weighted population 200.79 M, 4 participants without OGTT weight excluded.
- The third freeze is the submission-facing set. First/second are historical comparators.

## Raw data

The package includes the NHANES modules needed for 10/12 steps. It does **not** include the full master cache or NHANES III. Download instructions, CDC URLs and file lists are in `原始数据下载说明.md` (Chinese); checksums of all raw files are in `00_复现总包_哈希清单_v1.00.txt`.

## Dependencies

`pandas`, `numpy`, `statsmodels`, `lifelines`; `matplotlib` only for the figure script. See `requirements.txt`.

## Checksums

`00_复现总包_哈希清单_v1.00.txt` lists SHA-256, byte size and relative path for every file in the full package. **Its first line states how many files the uploaded copy contains and what the difference is** — refer to that line rather than to any count quoted in prose, because this package is revised and any count written here would go stale. The version and SHA-256 of the uploaded zip are recorded in the submission record, not inside the package.

**Bootstrap consistency.** Every confidence interval in this package comes from a single stratified cluster bootstrap: primary sampling units resampled within `SDMVSTRA` strata (90 strata, 184 PSUs) using `rng.integers`, 600 replicates, seed 20261206. With the same seed, different resampling idioms — `rng.choice` instead of `rng.integers`, or unsorted stratum iteration — shift interval endpoints by up to about 0.5 percentage points. The exact convention, the historical deviation, and the affected files are documented in `第三次冻结_v1.00/00_Bootstrap一致性说明_v1.00.md`. A reimplementation that differs by 0.5 pp or less has not found an error.

The manuscript figures are **not** included in this package (they are uploaded with the submission). `第三次冻结_v1.00/make_figures_v1.02.py` regenerates Figures 1–3 from the frozen JSON files listed below.

Three frozen result files — `six_rules_v1.00.json`, `decomposition_v1.00.json` and `table1_descriptives_v1.00.json` — are verified by checksum on every run but are **not recomputed** by `run_all.py`. To rebuild them, run `第三次冻结_v1.00/six_rules_v1.00.py` and `第三次冻结_v1.00/decomposition_and_table1_v1.00.py`; the regenerated files must then match the checksums above.


## Cardiovascular Diabetology submission (v1.17)

`CD投稿包复现_v1.17/` contains the analysis code that generates every number, table and figure in the submitted manuscript *"Missed by fasting glucose and HbA1c: high 10-year mortality and advanced cardiovascular-kidney-metabolic stage in a nationwide cohort"* (Cardiovascular Diabetology, 2026).

| Path | Content |
|---|---|
| `10_export_svy_input.py` | Exports the four analysis samples with the OGTT subsample weight (`WTSOG2YR/6`) and the 2005–06 CDC Deming creatinine correction |
| `11_svy_mortality.R` | All survey-weighted Cox models reported in Table 2 |
| `20_ckm_independent.py`, `22_ckm_independent_calibrated.py` | Two independent implementations of AHA CKM staging |
| `新增分析/30_tyg.py`, `31_rcs_export.R`, `32_cindex_bootstrap.R` | Triglyceride-glucose index, restricted cubic spline, Harrell C-index with bootstrap CI |
| `作图/20–23` | Figure 1, Figure 2, Figure S2 and the graphical abstract |
| `数据/`, `输入/` | Frozen analysis dataset (10 686 rows) and the exported sample files |
| `results_svy_v1.01.json`, `results_new_analyses_v1.00.json` | All model outputs |
| `数字溯源对照_v1.00.md` | Every number in the manuscript mapped to the script and result field that produces it |

Run order and key definitions are in `CD投稿包复现_v1.17/README_CD复现.md`.

## Contact

Xin Li, MD, Department of Laboratory Medicine, Taihe Hospital, Hubei University of Medicine, Shiyan, Hubei, China. lixin@taihehospital.com
