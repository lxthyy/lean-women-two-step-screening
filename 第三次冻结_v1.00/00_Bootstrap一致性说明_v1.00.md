# Bootstrap 实现一致性说明（v1.00，2026-12-06）

> 为什么单独立一份说明：**同一 seed 下，不同的抽样写法会给出相差 0.4–0.6 个百分点的 CI**。
> 审稿人若自行复现，很可能得到与包内不同、但同样合法的区间。
> 本文件把口径写死，避免把"蒙特卡洛差异"误读为"算错"。

---

## 一、canonical 口径（包内所有 CI 都用这一套）

```python
# 1) 分层：SDMVSTRA（90 层）内，按 SDMVPSU 分块（184 个 PSU）
blocks = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    blocks.setdefault(st, []).append(g.index.values)
strata = {st: blocks[st] for st in sorted(blocks)}   # 显式排序，固定遍历顺序

# 2) 重抽：层内有放回抽 PSU，600 次，固定种子
rng = np.random.default_rng(20261206)
for _ in range(600):
    idx = []
    for st in strata:
        bl = strata[st]
        chosen = rng.integers(0, len(bl), len(bl))   # ← 必须是 integers
        for c in chosen:
            idx.extend(bl[c])
```

**三条硬约束**：

| # | 约束 | 违反后果 |
|---|---|---|
| 1 | 层 = `SDMVSTRA`（90 个，已含周期），块 = `(SDMVSTRA, SDMVPSU)` | 按 `SDMVSTRA` 与按 `stratum` 结果相同（两者等价）；但按周期池化会错误合并层 |
| 2 | PSU 抽取用 `rng.integers(0, n, n)` | 用 `rng.choice(n, n, replace=True)` 会走不同的随机流 |
| 3 | 层的遍历顺序必须**排序固定** | 若按数据行顺序插入字典，同一种子会把随机数配到不同的层上 |

---

## 二、历史偏差与量级

早期版本的 `joint_invisible_v1.00.py` 用了：

```python
for layer, psus in layer_psus.items():        # ← 按数据行顺序，未排序
    chosen = rng.choice(m, size=m, replace=True)   # ← choice 而非 integers
```

**同时违反第 2、3 条。**已修正。

**量级**：以"瘦女性捕获率"为例，两种写法在 600 次后的 95% CI 分别为

| 写法 | 95% CI | 点估 |
|---|---|---|
| **canonical（现行）** | **17.2–34.3** | 25.3% |
| 旧写法（choice + 未排序） | 16.8–34.9 | 25.3% |

**点估完全相同，只有区间端点差 0.4–0.6 pp。**这是 600 次重抽的蒙特卡洛误差，不是抽样单位错误。

---

## 三、受影响的文件与现状

| 文件 | 是否含 CI | 现行实现 |
|---|---|---|
| `third_freeze_v1.00.json` | 否（点估） | — |
| `wtsog_boot_ci_v1.00.json` | 是（NNS CI） | canonical（始终如此） |
| `joint_invisible_v1.00.json` | 是（性别差 CI） | canonical（**已修正**） |
| `capture_ci_v1.00.json` | 是（四格捕获率 CI） | canonical（**已修正**） |
| `six_rules_v1.00.json` | 否 | — |
| `decomposition_v1.00.json` | 否 | — |
| `table1_descriptives_v1.00.json` | 否 | — |
| `threshold_curve_v1.00.json` | 否 | — |
| `重建验证_v1.00/wtsog_40_74_v1.00.py` 的输出 | 是（40–74 性别差 CI） | canonical |
| `独立盲算_v1.00/blind_recompute_v1.00.py` | 是 | canonical |

**正文引用的每一个 CI 都来自 canonical 路径。**旧写法只影响过一个从未进入正文的中间值。

---

## 四、各脚本的种子（便于逐一对表）

| 脚本 | 种子 | 用途 |
|---|---|---|
| `wtsog_boot_ci_v1.00.py` | 20261206 | NNS CI |
| `joint_invisible_v1.00.py` | 20261206 | 联合不可见 CI |
| `capture_ci_v1.00.py` | 20261206 | 捕获率 CI |
| `重建验证_v1.00/wtsog_40_74_v1.00.py` | 20261206 | 40–74 性别差 CI |
| `独立盲算_v1.00/blind_recompute_v1.00.py` | 20261205 | 独立复核（不同种子，故意） |
| `冻结复现包_v1.00/.../dc_numbers_v1.00_relpath.py` | 20261103 | 第一次冻结（历史口径） |

**审稿人注意事项**：`blind_recompute` 用 20261205 是**故意**的——独立复核不应复用主分析的随机流。

---

## 五、如何验证本包确实同源

```bash
# 1. 三个脚本应没有任何 rng.choice
grep -rn "rng.choice" --include=*.py .

# 2. 重跑后哈希必须与清单一致
python run_all.py --fast      # 11 条 MATCH

# 3. 完整重算（需原始 XPT）
python 第三次冻结_v1.00/wtsog_boot_ci_v1.00.py
python 第三次冻结_v1.00/capture_ci_v1.00.py
python 第三次冻结_v1.00/joint_invisible_v1.00.py
```

三条重跑后，对应 JSON 的 SHA-256 必须回到清单中的值。

---

## 六、一句话结论

> **包内所有置信区间来自同一套分层整群 bootstrap（`SDMVSTRA` 90 层、`SDMVPSU` 184 个 PSU、`rng.integers`、600 次、种子 20261206）。**
> 若你自行实现得到相差 0.5 pp 以内的区间，那是蒙特卡洛差异，不是设计差异；
> 若相差更大，请检查层的遍历顺序是否排序、是否用了 `rng.choice`。
