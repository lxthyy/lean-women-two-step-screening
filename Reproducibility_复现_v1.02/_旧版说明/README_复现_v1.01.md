# 复现包说明（v1.01，随 CD 投稿包）

## 一、这套包能复现什么

| 输出 | 脚本 | 已验证结果 |
|---|---|---|
| 主模型 HR | `10_export_svy_input.py` → `11_svy_mortality.R` | **1.592 (1.179–2.150)**，n=9863，816 死亡 |
| 年龄性别模型 | 同上 | **1.644 (1.258–2.150)** |
| +BMI/SBP | 同上 | **1.552 (1.133–2.125)** |
| +肾功能 | 同上 | **1.374 (1.028–1.835)** |
| CKM 分期分布 | `20_ckm_independent.py` / `22_ckm_independent_calibrated.py` | 隐匿组 **6/35/256/13/72** |
| TyG 分组均值与 HR | **`新增分析/30_tyg.py`** | 8.502 / 8.872 / 9.230；HR **1.338 (1.183–1.513)** |
| RCS 曲线（Additional file 5） | **`新增分析/31_rcs_export.R`** | 200 mg/dL 1.21 (0.86–1.72)；280 mg/dL 1.35 (0.89–2.05) |
| C-index 与 CI | **`新增分析/32_cindex_bootstrap.R`** | **0.8735（bootstrap 95% CI 0.8639–0.8836）**，B=200 |
| Figure 1 | **`作图/20_fig1_cascade_dumbbell.py`** | 时间轴级联 + 哑铃（50.0/71.0、25.3/70.4、34.6/54.2） |
| Figure 2 | **`作图/21_fig2_km_ckm_forest.py`** | KM+风险表、CKM 堆叠、森林（1.59/1.55/1.37/1.66/1.53） |
| Additional file 5 图 | **`作图/22_figS2_rcs.py`** | RCS 曲线 PDF/SVG/PNG |
| Graphical Abstract | **`作图/23_graphical_abstract.py`** | 919×300（渲染 2757×900 @300 dpi） |

## 二、运行前需要什么

1. **Python 3.13**，`pandas numpy matplotlib lifelines python-docx pillow`
2. **R 4.6**，`survey survival splines`
3. **NHANES 原始 XPT**（公开，CDC 下载）：`OGTT_D…I.XPT`，以及 `TRIGLY_*`、`HDL_*`、`BMX_*`、`MCQ_*`、`BPQ_*` 等
   - 脚本默认去 `REPRO_ROOT/99_外部数据/nhanes_主缓存_286XPT`
   - **可用环境变量覆盖**：`set REPRO_ROOT=<你的路径>`
4. 本包已含 `数据/ogtt_dataset_v1.00.csv` 与 `数据/derived_inputs.csv`，**数字复现不依赖重新下载**

## 三、执行顺序

```bash
# 1) 导出分析输入（需 XPT）
python 10_export_svy_input.py
# 2) 生存分析（需 R）
Rscript 11_svy_mortality.R
# 3) CKM 分期（两版：原始与 2005–06 肌酐校正）
python 20_ckm_independent.py
python 22_ckm_independent_calibrated.py
# 4) 新增分析
python 新增分析/30_tyg.py
Rscript 新增分析/31_rcs_export.R
Rscript 新增分析/32_cindex_bootstrap.R
# 5) 作图
python 作图/20_fig1_cascade_dumbbell.py
python 作图/21_fig2_km_ckm_forest.py
python 作图/22_figS2_rcs.py
python 作图/23_graphical_abstract.py
```

## 四、已知限制

1. **作图脚本依赖 XPT 缓存**（要重算体重与 TyG），无缓存时只能用包内 CSV 复现数字、不能重绘。
2. 2005–2006 肌酐必须用 CDC Deming 校正：`−0.016 + 0.978×value`，脚本已内置。
3. 冻结 CSV 的 `w` 列是 SAF 权重，**不是 OGTT 权重**；所有脚本都用 `WTSOG2YR/6` 重算，勿直接使用 `w`。
4. C-index 的 bootstrap 用了固定种子 `20261210`，重跑结果一致。

## 五、新增分析的预期值（开箱即对）

新增分析/results_new_analyses_v1.00.json 已落盘，可直接对照，无需现场跑：

| 量 | 预期值 |
|---|---|
| TyG 加权均值（none / occult / visible） | **8.502 / 8.872 / 9.230** |
| TyG ≥8.8 比例 | 29.2% / 53.8% / 72.1% |
| TyG 每单位 HR | **1.338 (1.183–1.513)** |
| RCS 200 mg/dL | **1.21 (0.86–1.72)** |
| RCS 280 mg/dL | **1.35 (0.89–2.05)** |
| C-index（FPG+HbA1c） | 0.8726 |
| C-index（+2hPG） | **0.8735（bootstrap 95% CI 0.8639–0.8836，B=200，seed 20261210）** |

## 六、三个脚本的实测输出（本机复跑）

`
none    n=9697  TyG 8.502  ≥8.8 29.2%
occult  n= 382  TyG 8.872  ≥8.8 53.8%
visible n= 603  TyG 9.230  ≥8.8 72.1%
TyG 每升 1 单位：HR 1.338 (1.183-1.513)

RCS 200 mg/dL: HR 1.21 (0.86-1.72)
RCS 280 mg/dL: HR 1.35 (0.89-2.05)

C-index 0.8735 (bootstrap 95% CI 0.8639-0.8836), B=200
`
