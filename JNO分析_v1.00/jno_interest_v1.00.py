# -*- coding: utf-8 -*-
r"""
jno_interest_v1.00.py
目的：围绕 JAMA Network Open 的兴趣点，补 A1/A2/B1 及治疗指征、种族分层。
只读冻结 CSV；不改冻结数据、不改稿。
输出：jno_interest_v1.00.json
"""
import json
import os

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.genmod.families import Binomial as BinomFamily

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
OUT = os.path.join(HERE, "jno_interest_v1.00.json")
rng = np.random.default_rng(42)

d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["dm_visible"] = d.F | d.A
d["any"] = d.F | d.A | d.O
d["occult"] = d.O & ~d.dm_visible
d["female"] = d.RIAGENDR == 2
d["lean"] = d.BMXBMI < 25
d["age"] = d.RIDAGEYR
d["bmi"] = d.BMXBMI
d["capture"] = (d.F | d.A).astype(int)


def rule_mask(name):
    a, b = d.age, d.bmi
    if name == "age>=35 or BMI>=25":
        return (a >= 35) | (b >= 25)
    if name == "age 35-70 & BMI>=25":
        return (a >= 35) & (a <= 70) & (b >= 25)
    if name == "age 40-74":
        return (a >= 40) & (a <= 74)
    if name == "age>=45 or BMI>=25":
        return (a >= 45) | (b >= 25)
    if name == "age>=45":
        return a >= 45
    if name == "BMI>=30":
        return b >= 30
    if name == "universal":
        return pd.Series(True, index=d.index)
    raise ValueError(name)


RULES = ["age>=35 or BMI>=25", "age 35-70 & BMI>=25", "age 40-74",
         "age>=45 or BMI>=25", "age>=45", "BMI>=30", "universal"]


def pathway_metrics(df):
    any_w = df.loc[df["any"], "w"].sum()
    out = {}
    for r in RULES:
        m = rule_mask(r).reindex(df.index).fillna(False)
        tested = df.loc[m, "w"].sum()
        extra = df.loc[m & df["occult"], "w"].sum()
        missed = df.loc[~m & df["occult"], "w"].sum()
        out[r] = {
            "tested_pct": round(float(tested / df.w.sum() * 100), 1),
            "tested_millions": round(float(tested / 1e6), 2),
            "extra_millions": round(float(extra / 1e6), 2),
            "per_1000": round(float(extra / tested * 1000), 1) if tested else None,
            "nns": round(float(tested / extra), 1) if extra else None,
            "missed_pct": round(float(missed / any_w * 100), 1) if any_w else None,
        }
    return out


# ---- A1: 规则产率 + NNS ----
base = pathway_metrics(d)

# ---- bootstrap（按 stratum 内 PSU 重抽）----
strata = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    strata.setdefault(st, []).append(g.index.values)

BOOT = 600
boot_nns = {r: [] for r in RULES}
boot_cap = {"lean_women": [], "lean_men": [], "nonlean_women": [], "nonlean_men": []}
cases = d[d["any"]].copy()

for _ in range(BOOT):
    idx = []
    for st, blocks in strata.items():
        pick = rng.integers(0, len(blocks), len(blocks))
        for j in pick:
            idx.append(blocks[j])
    idx = np.concatenate(idx)
    s = d.loc[idx].copy()
    # 重算规则 mask 需要基于 s 的列；rule_mask 绑定 d，改用内联
    def rm(name, x=s):
        a, b = x.age, x.bmi
        if name == "age>=35 or BMI>=25":
            return (a >= 35) | (b >= 25)
        if name == "age 35-70 & BMI>=25":
            return (a >= 35) & (a <= 70) & (b >= 25)
        if name == "age 40-74":
            return (a >= 40) & (a <= 74)
        if name == "age>=45 or BMI>=25":
            return (a >= 45) | (b >= 25)
        if name == "age>=45":
            return a >= 45
        if name == "BMI>=30":
            return b >= 30
        return pd.Series(True, index=x.index)
    for r in RULES:
        m = rm(r)
        tested = s.loc[m, "w"].sum()
        extra = s.loc[m & s["occult"], "w"].sum()
        boot_nns[r].append(tested / extra if extra else np.nan)
    sc = s[s["any"]]
    for key, mask in [("lean_women", sc.female & sc.lean), ("lean_men", ~sc.female & sc.lean),
                      ("nonlean_women", sc.female & ~sc.lean), ("nonlean_men", ~sc.female & ~sc.lean)]:
        sub = sc[mask]
        boot_cap[key].append(sub.w[sub.capture == 1].sum() / sub.w.sum() if sub.w.sum() else np.nan)


def ci(v):
    v = np.array(v, dtype=float)
    v = v[np.isfinite(v)]
    return [round(float(np.percentile(v, 2.5)), 1), round(float(np.percentile(v, 97.5)), 1)] if len(v) else None


for r in RULES:
    base[r]["nns_ci"] = ci(boot_nns[r])

# ---- A2: sex × BMI × age 分层 capture ----
strat = []
for sex, sm in [("women", d.female), ("men", ~d.female)]:
    for bmi_lab, bm in [("BMI<25", d.lean), ("BMI 25-30", (d.bmi >= 25) & (d.bmi < 30)), ("BMI>=30", d.bmi >= 30)]:
        for age_lab, am in [("20-44", d.age < 45), ("45-64", (d.age >= 45) & (d.age < 65)), ("65+", d.age >= 65)]:
            s = d[sm & bm & am]
            c = s[s["any"]]
            if len(c) < 10:
                continue
            strat.append({"sex": sex, "bmi": bmi_lab, "age": age_lab,
                          "n": int(len(s)), "cases": int(len(c)),
                          "capture": round(float(c.w[c.capture == 1].sum() / c.w.sum() * 100), 1)})

# ---- B1: sex × BMI 交互 ----
def wprop(sub):
    c = sub[sub["any"]]
    return float(c.w[c.capture == 1].sum() / c.w.sum()) if c.w.sum() else np.nan

p_lw = wprop(d[d.female & d.lean])
p_lm = wprop(d[~d.female & d.lean])
p_nw = wprop(d[d.female & ~d.lean])
p_nm = wprop(d[~d.female & ~d.lean])
rd_int = (p_lw - p_lm) - (p_nw - p_nm)
boot_rd = []
for _ in range(BOOT):
    idx = []
    for st, blocks in strata.items():
        pick = rng.integers(0, len(blocks), len(blocks))
        for j in pick:
            idx.append(blocks[j])
    s = d.loc[np.concatenate(idx)]
    boot_rd.append((wprop(s[s.female & s.lean]) - wprop(s[~s.female & s.lean]))
                   - (wprop(s[s.female & ~s.lean]) - wprop(s[~s.female & ~s.lean])))

cases["lean_i"] = cases.lean.astype(int)
cases["female_i"] = cases.female.astype(int)
try:
    glm = smf.glm("capture ~ female_i*lean_i", data=cases, family=BinomFamily(),
                  freq_weights=(cases.w * 1000).round()).fit()
    mult = {"interaction_rr": round(float(np.exp(glm.params["female_i:lean_i"])), 2),
            "p": round(float(glm.pvalues["female_i:lean_i"]), 3)}
except Exception as e:
    mult = {"error": str(e)[:120]}

# ---- 治疗指征（occult）----
drug_cols = ["statin", "acei", "arb", "sglt2", "glp1"]
occ = d[d["occult"]].copy()
for c in drug_cols:
    occ[c] = occ[c].fillna(0)
occ["any_drug"] = (occ[drug_cols].sum(axis=1) > 0).astype(int)
occ["htn"] = (occ.sbp >= 130).astype(int)
occ["ckd"] = ((occ.egfr < 60) | (occ.uacr >= 30)).astype(int)
occ["any_indication"] = ((occ.any_drug == 1) | (occ.htn == 1) | (occ.ckd == 1)).astype(int)

treat = {"n": int(len(occ)), "millions": round(float(occ.w.sum()) / 1e6, 2),
         "any_drug_pct": round(float(occ.w[occ.any_drug == 1].sum() / occ.w.sum() * 100), 1),
         "htn_pct": round(float(occ.w[occ.htn == 1].sum() / occ.w.sum() * 100), 1),
         "ckd_pct": round(float(occ.w[occ.ckd == 1].sum() / occ.w.sum() * 100), 1),
         "any_indication_pct": round(float(occ.w[occ.any_indication == 1].sum() / occ.w.sum() * 100), 1)}
treat_by = []
for sex, sm in [("women", occ.female), ("men", ~occ.female)]:
    for bmi_lab, bm in [("BMI<25", occ.lean), ("BMI>=25", ~occ.lean)]:
        s = occ[sm & bm]
        if len(s) == 0:
            continue
        treat_by.append({"sex": sex, "bmi": bmi_lab, "n": int(len(s)),
                         "millions": round(float(s.w.sum()) / 1e6, 2),
                         "any_drug_pct": round(float(s.w[s.any_drug == 1].sum() / s.w.sum() * 100), 1),
                         "any_indication_pct": round(float(s.w[s.any_indication == 1].sum() / s.w.sum() * 100), 1)})

# ---- 种族分层 capture ----
race_lab = {1: "Mexican American", 3: "NH White", 4: "NH Black"}
race_rows = []
for rv, lab in race_lab.items():
    for sex, sm in [("women", d.female), ("men", ~d.female)]:
        s = d[(d.RIDRETH1 == rv) & sm]
        c = s[s["any"]]
        if len(c) < 10:
            continue
        race_rows.append({"race": lab, "sex": sex, "n": int(len(s)), "cases": int(len(c)),
                          "capture": round(float(c.w[c.capture == 1].sum() / c.w.sum() * 100), 1)})

out = {
    "meta": {"n": int(len(d)), "any_n": int(d["any"].sum()), "occult_n": int(d["occult"].sum()),
             "bootstrap": BOOT, "src": SRC},
    "A1_pathways": base,
    "A2_strata_capture": strat,
    "B1_interaction": {
        "capture_lean_women": round(p_lw * 100, 1), "capture_lean_men": round(p_lm * 100, 1),
        "capture_nonlean_women": round(p_nw * 100, 1), "capture_nonlean_men": round(p_nm * 100, 1),
        "rd_interaction_pp": round(rd_int * 100, 1), "rd_interaction_ci_pp": [round(x * 100, 1) for x in ci(boot_rd)] if ci(boot_rd) else None,
        "multiplicative": mult,
    },
    "treatment_indication_occult": treat,
    "treatment_by_sex_bmi": treat_by,
    "race_capture": race_rows,
}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("\nwritten", OUT)
