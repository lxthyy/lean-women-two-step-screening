# -*- coding: utf-8 -*-
r"""
strata_threshold_v1.00.py
两个分析：
1) 年龄 × BMI × 性别 的 NNT 分层表（每格：人口、隐形病例、每千次、NNT）
2) 性别特异性 FPG/HbA1c 阈值模拟（女性达到男性捕获率需要多低的阈值/多少额外阳性）

只读冻结 CSV；不改冻结数据、不改稿。
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
OUT = os.path.join(HERE, "strata_threshold_v1.00.json")

d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["occult"] = d.O & ~d.F & ~d.A
d["any"] = d.F | d.A | d.O
d["female"] = d.RIAGENDR == 2
d["age"] = d.RIDAGEYR
d["bmi"] = d.BMXBMI

# ---- 1. 年龄 × BMI × 性别 分层 ----
AGES = [("20-34", 20, 34), ("35-44", 35, 44), ("45-54", 45, 54),
        ("55-64", 55, 64), ("65-70", 65, 70), ("71+", 71, 120)]
BMIS = [("BMI<25", 0, 25), ("BMI 25-29.9", 25, 30), ("BMI>=30", 30, 100)]
rows = []
for sex, sm in [("women", d.female), ("men", ~d.female)]:
    for alab, lo, hi in AGES:
        for blab, blo, bhi in BMIS:
            m = sm & (d.age >= lo) & (d.age <= hi) & (d.bmi >= blo) & (d.bmi < bhi)
            s = d[m]
            if len(s) < 20:
                continue
            tested = s.w.sum()
            extra = s.loc[s.occult, "w"].sum()
            rows.append({
                "sex": sex, "age": alab, "bmi": blab, "n": int(len(s)),
                "pop_m": round(float(tested / 1e6), 2),
                "occult_n": int(s.occult.sum()),
                "occult_m": round(float(extra / 1e6), 2),
                "per_1000": round(float(extra / tested * 1000), 1) if tested else None,
                "nnt": round(float(tested / extra), 1) if extra else None,
            })

# ---- 2. 阈值模拟 ----
cases = d[d["any"]].copy()


def cap(sub, col, thr):
    return float(sub.w[sub[col] >= thr].sum() / sub.w.sum()) if sub.w.sum() else None


def pos_rate(sub, col, thr):
    return float(sub.w[sub[col] >= thr].sum() / sub.w.sum()) if sub.w.sum() else None


men = cases[~cases.female]
women = cases[cases.female]

fpg_grid = list(range(90, 127, 2))
a1c_grid = [round(x, 1) for x in np.arange(5.0, 6.51, 0.1)]

curves = {"fpg": {"women": [], "men": []}, "a1c": {"women": [], "men": []}}
for sex, sub in [("women", women), ("men", men)]:
    for thr in fpg_grid:
        curves["fpg"][sex].append({"thr": thr, "capture": round(cap(sub, "LBXGLU", thr) * 100, 1)})
    for thr in a1c_grid:
        curves["a1c"][sex].append({"thr": thr, "capture": round(cap(sub, "a1c", thr) * 100, 1)})

men_fpg126 = cap(men, "LBXGLU", 126)
men_a1c65 = cap(men, "a1c", 6.5)
men_combo = float(men.w[(men.LBXGLU >= 126) | (men.a1c >= 6.5)].sum() / men.w.sum())


def find_women_thr(col, target, grid):
    # 从高到低找第一个 capture >= target 的阈值（越低越敏感）
    hits = [t for t in sorted(grid) if cap(women, col, t) >= target]
    return max(hits) if hits else None


women_fpg_eq = find_women_thr("LBXGLU", men_fpg126, fpg_grid)
women_a1c_eq = find_women_thr("a1c", men_a1c65, a1c_grid)

# 组合阈值：找女性达到男性当前组合捕获率、且人群阳性率最低的组合
best = None
for f in fpg_grid:
    for a in a1c_grid:
        c = float(women.w[(women.LBXGLU >= f) | (women.a1c >= a)].sum() / women.w.sum())
        if c >= men_combo:
            p = float(d[d.female].w[(d[d.female].LBXGLU >= f) | (d[d.female].a1c >= a)].sum()
                      / d[d.female].w.sum())
            if best is None or p < best["positive_pct"]:
                best = {"fpg": f, "a1c": a, "capture_pct": round(c * 100, 1),
                        "positive_pct": round(p * 100, 1)}

wcur = d[d.female]
mcur = d[~d.female]
women_cur_pos = float(wcur.w[(wcur.LBXGLU >= 126) | (wcur.a1c >= 6.5)].sum() / wcur.w.sum())
men_cur_pos = float(mcur.w[(mcur.LBXGLU >= 126) | (mcur.a1c >= 6.5)].sum() / mcur.w.sum())

out = {
    "meta": {"n": int(len(d)), "any_n": int(d["any"].sum())},
    "strata": rows,
    "threshold_curves": curves,
    "equal_capture": {
        "men_fpg126_capture_pct": round(men_fpg126 * 100, 1),
        "women_fpg_thr_to_match": women_fpg_eq,
        "women_fpg_capture_at_that_thr_pct": round(cap(women, "LBXGLU", women_fpg_eq) * 100, 1) if women_fpg_eq else None,
        "men_a1c65_capture_pct": round(men_a1c65 * 100, 1),
        "women_a1c_thr_to_match": women_a1c_eq,
        "women_a1c_capture_at_that_thr_pct": round(cap(women, "a1c", women_a1c_eq) * 100, 1) if women_a1c_eq else None,
        "men_combo_capture_pct": round(men_combo * 100, 1),
        "women_combo_best": best,
        "women_current_positive_pct": round(women_cur_pos * 100, 1),
        "men_current_positive_pct": round(men_cur_pos * 100, 1),
        "women_fpg126_positive_pct": round(pos_rate(d[d.female], "LBXGLU", 126) * 100, 1),
        "women_a1c65_positive_pct": round(pos_rate(d[d.female], "a1c", 6.5) * 100, 1),
        "women_fpg_thr_positive_pct": round(pos_rate(d[d.female], "LBXGLU", women_fpg_eq) * 100, 1) if women_fpg_eq else None,
        "women_a1c_thr_positive_pct": round(pos_rate(d[d.female], "a1c", women_a1c_eq) * 100, 1) if women_a1c_eq else None,
    },
}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("\nwritten", OUT)
