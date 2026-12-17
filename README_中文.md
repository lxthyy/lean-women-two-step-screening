# 复现总包 · 未诊断糖尿病的 CKM 分期与 10 年死亡（JAHA 投稿）

> 目的：把第一次、第二次冻结数据与两套复现代码整理成一个**可移动、开箱即用**的目录。
> 当前投稿口径以 **`第三次冻结_v1.00`** 为准（`WTSOG2YR/6`，200.79 M）；第一、二次为历史对照。

## 【现行】自包含复现包 v1.02（JAHA v1.21.7 投稿对应）

**`Reproducibility_复现_v1.02/`** 是当前投稿对应的自包含复现包：只依赖 Python 3.13 与 R 4.6，所有输入都在包内（不需下载 NHANES XPT、无绝对路径），一条命令重建正文与图的全部数字：

```bash
cd Reproducibility_复现_v1.02
pip install -r requirements.txt
python run_all.py      # 13 步；图输出到 作图/输出/
```

已按"删掉 `输入/` 的洁净副本"复测：13 步全部 PASS。下文为早期 `复现总包_v1.00` 的目录说明，保留作历史与交叉验证。

## 〇、目录地图（先看这张图）

```
复现总包_v1.00/
├── README.md                    ← 先读这个（英文）
├── README_中文.md                ← 本文件
├── run_all.py                   ← 再跑这个
├── requirements.txt
│
├── 冻结复现包_v1.00/             ① 第一次冻结（旧口径 179.9 M，仅作对照）
├── CKM重分类_v1.00/              ② 第二次冻结（CKM 分期）
├── JNO分析_v1.00/                ② 第二次冻结（产率 / NNS / 交互）
├── 第三次冻结_v1.00/             ③ 【现行权威】200.79 M ← 找数字看这里
├── 重建验证_v1.00/               ④ 从原始 XPT 重建（验证队列）
├── 独立盲算_v1.00/               ⑤ 另一套独立实现（交叉验证 ③）
│
├── 99_外部数据/                  原始 CDC 文件，约 90 MB，一般不手动打开
├── 00_复现总包_哈希清单_v1.00.txt  每个文件的 SHA-256 与大小
└── 原始数据下载说明.md            原始数据下载方式
```

**① ② ③ 是同一套分析换了三次权重后的三次冻结，只有 ③ 是现行的。**
**④ 与 ⑤ 是对 ③ 的检验，不是并列的另一套结果。**

**权威结果文件**：`第三次冻结_v1.00\00_第三次冻结清单_TR_v1.01.md`。

## 一、目录

| 目录 | 内容 | 口径 |
|---|---|---|
| `冻结复现包_v1.00\` | 第一次冻结：数据、外部输入、`dc_numbers` 脚本、结果、验证报告、未闭合项；含**第一次清单**（`00_SHA256_冻结数据.txt`）与**第二次清单**（`00_第二次冻结清单_最终版_已作废.md`） | `WTSAF2YR/6`，179.9 M |
| `CKM重分类_v1.00\` | 第二次分析：CKM 0–4 分期与 2hPG 重分类 | SAF |
| `JNO分析_v1.00\` | 第二次分析：A1 产率/NNS、B1 交互、治疗、分层、阈值 | SAF |
| `独立盲算_v1.00\` | 盲算脚本：F1–F5、五维核验、OGTT 原始比对 | SAF/通用 |
| `第三次冻结_v1.00\` | **当前权威**：F1–F5、六规则、交互、治疗、NNT、种族、CKM、死亡 HR、NNS CI | `WTSOG2YR/6`，200.79 M |
| `重建验证_v1.00\` | 从原始 XPT 重建队列/死亡/UACR + NHANES III step5 的脚本与结果 | 验证 |
| `99_外部数据\nhanes_主缓存_286XPT\` | 原始 XPT：DEMO/GLU/GHB/BMX/BIOPRO/CBC/TRIGLY/HDL/MCQ/BPQ/DPQ/DIQ/ALB_CR/OGTT 的 D–I 六周期 | CDC 原始 |
| `99_外部数据\NHANES_MORT\` | 六周期 MORT 2019 死亡链接文件 | CDC 原始 |
| `99_外部数据\NHANES_III\` | NHANES III 原始 `lab.dat`/`exam.dat`/`adult.dat`/`nh3_mort.dat` | CDC 原始 |

## 二、环境

- Python 3.13
- `pandas`、`numpy`、`statsmodels`、`lifelines`
- 安装：`pip install -r requirements.txt`

## 三、复跑（在总包根执行）

```
python run_all.py --fast     # 3 步：第一次冻结 + 第三次 CKM + 第三次 死亡 HR
python run_all.py            # 完整包 12 步，无 SKIP；投稿轻量包 10 跑 + 2 SKIP
```

> 第二次冻结的 `CKM重分类`、`JNO分析`、`分层/阈值` 三个脚本**已从流程移除**（SAF 旧口径，仅作历史对照），不要单独运行——它们会覆盖包内 JSON，产生与正文不一致的值。

预期：

- 第一次 `dc_numbers_v1.00.json` 的 SHA-256 必须回到
  `F53A5A397C060F913415952700FDF9000F112FD2731A7D7D4C124F502C0F2F43`；
- 第三次冻结 6 个 JSON（`third_freeze`、`third_freeze_ckm`、`third_freeze_mortality`、`wtsog_boot_ci`、`joint_invisible`、`six_rules`）的 SHA-256 全部 MATCH，`run_all` 末尾会逐条打印；
- `third_freeze_verify_v1.00.py` 输出 101/101 PASS；
- 所有脚本只读数据，不修改 `冻结复现包_v1.00\数据`。

投稿轻量包运行范围：`--fast` 3 步可跑；完整模式 **10 步可跑 + 2 步自动 SKIP（总 12）**。轻量包内含 6 份 OGTT（`WTSOG2YR`）、6 份 MORT、9 个模块（BMX/BIOPRO/CBC/TRIGLY/HDL/MCQ/BPQ/DPQ/ALB_CR 各 6 周期，共 60 份原始文件，解压约 86.1 MB），压缩后约 9.37 MB；完整包哈希清单**首行**写明总条数、zip 收录条数与差额，请以那一行为准，不要引用正文里的任何条数（本包会修订，写死的数字必然过期）。**版本与 SHA-256 见投稿记录，不写入包内以免自指。** `rebuild_cohort`（需 DEMO 等主缓存约 100 MB）与 `step5`（需 NHANES III 约 305 MB）自动 SKIP，不会硬失败；`rebuild_uacr` 已包含 `ALB_CR`，可跑。

40–74 亚组（稿件 P44）单独入口：`python 重建验证_v1.00\wtsog_40_74_v1.00.py`；bootstrap 600 次，种子 **20261206**，输出性别差 **−19.3 pp（−25.6 至 −12.2）**。该步已包含在 `run_all.py` 的完整模式中。

三个冻结结果文件——`six_rules_v1.00.json`、`decomposition_v1.00.json`、`table1_descriptives_v1.00.json`——**每次运行都会校验哈希，但不由 `run_all.py` 重算**。要重建它们，请单独运行 `第三次冻结_v1.00\six_rules_v1.00.py` 与 `第三次冻结_v1.00\decomposition_and_table1_v1.00.py`，重生成的文件必须与上述哈希一致。

## 四、两次冻结的区别

| 项 | 第一次（SAF） | 第三次（OGTT，当前） |
|---|---:|---:|
| 权重 | `WTSAF2YR/6` | `WTSOG2YR/6` |
| 加权人口 | 179.85 M | **200.79 M** |
| 有效 n | 10,686 | 10,682（4 人无 OGTT 权重） |
| 隐形糖尿病 | 4.90 M / 39.2% | **5.44 M / 39.4%** |
| 全部糖尿病 | 12.47 M | **13.82 M** |

第二次分析目录使用的是 SAF 口径，属于历史；**投稿只用第三次**。

**Bootstrap 一致性**：包内所有置信区间来自同一套分层整群 bootstrap（SDMVSTRA 90 层、184 个 PSU 内重抽 PSU，
ng.integers，600 次，种子 20261206）。同一 seed 下，
ng.choice 或层遍历未排序都会让区间端点偏移约 0.5 个百分点。完整口径、历史偏差与受影响文件见 第三次冻结_v1.00\00_Bootstrap一致性说明_v1.00.md；自行复现差 ≤0.5 pp 属蒙特卡洛差异，不是算错。

## 五、数据来源与未闭合

- NHANES 2005–2016（CDC），OGTT_D–I 与核心模块均为公开 XPT。
- 2hPG 与原始 OGTT XPT 逐人比对：10,686/10,686 完全相等。
- **已通**：从原始 XPT 重建队列（60,936 → 34,180 → 33,527 → 29,275 → **10,686**；五变量逐人差 0）、死亡变量（10,679/10,686 匹配；mortstat/permth/ucod/t10/ev 差 0）与 UACR（10,625/10,625 匹配；差 0）。
  - UACR 口径：**2009–2016 直接用 NCHS 变量 `URDACT`；2005–2008 无 `URDACT`，用 `URXUMA/URXUCR×100` 计算**。不能统一写成“UACR=URDACT”。
- **全链已通**：NHANES III 的 `lab/exam/adult` 已补入；step5 从原始文件重跑，输出 JSON 与冻结 `step5_nhanes3_validation.json` **哈希一致（`4987FD57C8AB0F4A`）**；53.9/73.9 可复现。
- `step3_ckm_occult.py` 是历史生成脚本，路径未适配，不作为复现入口；CKM 复现用 `CKM重分类_v1.00` 与 `第三次冻结_v1.00\third_freeze_ckm_v1.00.py`。

## 六、注意事项

- 第一、二次为**历史对照**，不要用于投稿数字。
- 第三次清单：`第三次冻结_v1.00\00_第三次冻结清单_TR_v1.01.md`。
- 五次盲算报告：`第三次冻结_v1.00\五次盲算_TR_v1.00.md`。
## Cardiovascular Diabetology 投稿复现包（v1.17）

`CD投稿包复现_v1.17/` 是投 Cardiovascular Diabetology 稿件《Missed by fasting glucose and HbA1c》的全部分析代码与派生数据，复现正文、表 1–2、图 1–2、Additional files 1–5 的每个数字。

- `10_export_svy_input.py`：导出四套样本（`WTSOG2YR/6` 权重；2005–06 肌酐 CDC Deming 校正）
- `11_svy_mortality.R`：表 2 全部 Cox 模型（design-based Taylor 方差）
- `20/22_ckm_independent*.py`：CKM 分期两套独立实现
- `新增分析/30–32`：TyG、RCS、Harrell C-index（bootstrap CI）
- `作图/20–23`：图 1、图 2、图 S2、图形摘要
- `数据/`、`输入/`：冻结数据（10 686 行）与四套导出样本
- `results_svy_v1.01.json`、`results_new_analyses_v1.00.json`：全部模型输出
- `数字溯源对照_v1.00.md`：稿件每个数字对应的脚本与结果字段

运行顺序见 `CD投稿包复现_v1.17/README_CD复现.md`。
