# Cardiovascular Diabetology 投稿复现包（v1.17）

本目录是稿件 *Missed by fasting glucose and HbA1c*（投 Cardiovascular Diabetology）的全部分析代码与派生数据。
所有结果与稿件正文、表 1–2、图 1–2、Additional files 1–5 逐位一致。

## 运行顺序

```bash
# 1) 导出三套分析样本（WTSOG2YR/6 权重，2005-06 肌酐 CDC Deming 校正）
python 10_export_svy_input.py

# 2) 全部 Cox 模型（design-based Taylor 方差）
Rscript 11_svy_mortality.R

# 3) CKM 分期两套独立实现
python 20_ckm_independent.py
python 22_ckm_independent_calibrated.py

# 4) 新增分析：TyG / RCS / C-index
python 新增分析/30_tyg.py
Rscript 新增分析/31_rcs_export.R
Rscript 新增分析/32_cindex_bootstrap.R

# 5) 图 1、图 2、Additional file 5、图形摘要
python 作图/20_fig1_cascade_dumbbell.py
python 作图/21_fig2_km_ckm_forest.py
python 作图/22_figS2_rcs.py
python 作图/23_graphical_abstract.py
```

## 目录

| 路径 | 内容 |
|---|---|
| `10_export_svy_input.py` | 从冻结数据导出 `输入/svy_full|main|washout|pir_drop.csv` |
| `11_svy_mortality.R` | 年龄性别、主模型、+BMI/SBP、+肾功能、24 月洗脱、PIR 敏感性 |
| `20_ckm_independent.py`、`22_ckm_independent_calibrated.py` | CKM 分期两套独立实现（逐期人数一致） |
| `新增分析/30_tyg.py` | TyG 指数与 TyG 每单位 HR |
| `新增分析/31_rcs_export.R` | 2hPG 限制性立方样条（Additional file 5） |
| `新增分析/32_cindex_bootstrap.R` | Harrell C-index + bootstrap CI |
| `作图/20–23` | Figure 1、Figure 2、Figure S2、图形摘要 |
| `数据/ogtt_dataset_v1.00.csv` | 冻结分析数据（10 686 行，53 列） |
| `数据/derived_inputs.csv` | PIR / WTSOG2YR / 腰围 / TG / HDL / 心血管病史 |
| `输入/*.csv` | 上一步导出的四套样本（可直接跑 R） |
| `results_svy_v1.01.json` | 表 1–2 与正文全部模型输出 |
| `results_new_analyses_v1.00.json` | TyG / RCS / C-index 输出 |
| `数字溯源对照_v1.00.md` | 稿件每个数字对应的脚本与结果字段 |
| `SHA256清单.txt` | 本目录所有文件哈希 |

## 关键口径

- 权重：`WTSOG2YR/6`（冻结数据自带的 `w` 列是 `WTSAF2YR/6`，**不可用**，脚本内无条件重算）。
- 方差：design-based Taylor（`survey::svycoxph`，strata/PSU）。
- 2005–2006 血清肌酐：CDC Deming 校正后再算 eGFR（standard = −0.016 + 0.978 × released）。
- PIR 0.00–0.05 保留（n=112）；敏感性分析将 <0.06 置缺失。
- 随访截止 120 个月；恰在第 120 个月死亡的 4 例按删失处理。
- CKM 分期按 AHA 2023；分期所用糖尿病仅由 FPG 或 HbA1c 定义，2hPG 只用于定义隐匿组。

## 环境

Python 3.13（pandas、numpy、matplotlib、scipy）；R 4.6.0（`survey`、`survival`）。
