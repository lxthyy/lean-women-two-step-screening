# -*- coding: utf-8 -*-
r"""
dc_numbers_v1.00.py — Diabetes Care 版唯一数字源

产出 dc_numbers_v1.00.json，供稿件、表格、摘要、投稿信、审计脚本统一回填。

内容：
  A 队列与表型
  B 检出比例（capture = FPG 或 HbA1c 阳性 / 任一试验阳性），按性别、BMI、
    性别×BMI、年龄；PSU 分层 bootstrap 置信区间
  C 化验阴性者的患病后验概率（1-NPV）与需检测人数
  D 拆半复现（2005–2010 / 2011–2016）
  E 周期趋势（加权线性回归斜率）
  F 指南式 OGTT 路径（检测比例、检出、漏诊、NNT）
  G 死亡率：加权 Cox（coxw），年龄校正与全校正；全因与心血管
  H 读入已验证的 NHANES III 与 CKM 数字（标注来源）

所有比例均按 NHANES  fasting subsample 权重计算。
"""
import json
import os
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import os

import numpy as np
import pandas as pd

D = os.path.join(HERE, "输出")
SRC = os.path.join(HERE, "数据", "ogtt_dataset_v1.00.csv")
UP = os.path.join(HERE, "外部输入")

import sys
sys.path.insert(0, D)
from coxw import hr  # noqa: E402

d = pd.read_csv(SRC)
s = d[~d.known].copy()
s["anypos"] = s.F | s.A | s.O
s["det"] = s.F | s.A
s["hidden"] = s.O & ~s.F & ~s.A
s["lean"] = s.BMXBMI < 25

w = s.w.values / s.w.mean()
out = {}

# ---------- A 队列 ----------
out["A_cohort"] = {
    "n": int(len(s)),
    "pop_millions": round(float(s.w.sum()) / 1e6, 1),
    "mean_age": round(float(np.average(s.RIDAGEYR, weights=s.w)), 1),
    "women_n": int((s.female == 1).sum()),
    "men_n": int((s.female == 0).sum()),
    "dysglycaemia_n": int(s.anypos.sum()),
    "dysglycaemia_pct": round(float(s.w[s.anypos].sum() / s.w.sum() * 100), 2),
    "hidden_n": int(s.hidden.sum()),
    "deaths_10y": int(s.ev.sum()),
}
t1 = []
for lab, mask in [("none", ~s.anypos), ("all_three", s.F & s.A & s.O),
                  ("fpg_only", s.F & ~s.A & ~s.O), ("a1c_only", s.A & ~s.F & ~s.O),
                  ("2h_only", s.O & ~s.F & ~s.A),
                  ("two", (s.F.astype(int) + s.A.astype(int) + s.O.astype(int)) == 2)]:
    x = s[mask]
    t1.append({"phenotype": lab, "n": int(len(x)),
               "millions": round(float(x.w.sum()) / 1e6, 2),
               "pct": round(float(x.w.sum() / s.w.sum() * 100), 2),
               "mean_age": round(float(np.average(x.RIDAGEYR, weights=x.w)), 1),
               "female_pct": round(float(x.w[x.female == 1].sum() / x.w.sum() * 100), 1),
               "mean_bmi": round(float(np.average(x.BMXBMI[x.BMXBMI.notna()],
                                                  weights=x.w[x.BMXBMI.notna()])), 1),
               "mean_fpg": round(float(np.average(x.LBXGLU, weights=x.w)), 1),
               "mean_a1c": round(float(np.average(x.a1c, weights=x.w)), 2),
               "mean_2hpg": round(float(np.average(x.ogtt2h, weights=x.w)), 1)})
out["A_phenotypes"] = t1

# 表型 → 全校正死亡 HR（与 step8 同口径）
s["npos"] = s.F.astype(int) + s.A.astype(int) + s.O.astype(int)
s["pheno"] = "none"
s.loc[s.npos == 3, "pheno"] = "all_three"
s.loc[s.F & (s.npos == 1), "pheno"] = "fpg_only"
s.loc[s.A & (s.npos == 1), "pheno"] = "a1c_only"
s.loc[s.O & (s.npos == 1), "pheno"] = "2h_only"
s.loc[s.npos == 2, "pheno"] = "two"
COV0 = ["RIDAGEYR", "female", "RIDRETH1", "BMXBMI", "sbp", "SMQ020", "DMDEDUC2",
        "INDFMPIR", "hgb", "egfr", "uacr"]
phen_hr = []
for ph in ["all_three", "fpg_only", "a1c_only", "2h_only", "two"]:
    x = s[s.pheno.isin(["none", ph])].dropna(subset=["t10", "ev", "w"] + COV0).copy()
    x = x[x.w > 0]
    g = (x.pheno == ph).astype(float).values
    X = np.column_stack([g] + [x[c].values for c in COV0])
    r = hr(X, x.t10.values, x.ev.values, x.w.values, label=ph)
    phen_hr.append(r)
out["A_phenotype_hr"] = phen_hr

# ---------- B 检出比例 ----------
def capture(df):
    a = float(df.w[df.anypos & df.det].sum())
    b = float(df.w[df.anypos & ~df.det].sum())
    return 100 * a / (a + b)


def missed(df):
    return 100 - capture(df)


def posttest(df):
    b = float(df.w[df.anypos & ~df.det].sum())
    e = float(df.w[~df.anypos & ~df.det].sum())
    return 100 * b / (b + e)


CELLS = {
    "all": lambda x: np.ones(len(x), bool),
    "women": lambda x: (x.female == 1).values,
    "men": lambda x: (x.female == 0).values,
    "bmi_lt25": lambda x: (x.BMXBMI < 25).values,
    "bmi_25_30": lambda x: ((x.BMXBMI >= 25) & (x.BMXBMI < 30)).values,
    "bmi_ge30": lambda x: (x.BMXBMI >= 30).values,
    "women_lt25": lambda x: ((x.female == 1) & (x.BMXBMI < 25)).values,
    "men_lt25": lambda x: ((x.female == 0) & (x.BMXBMI < 25)).values,
    "women_ge25": lambda x: ((x.female == 1) & (x.BMXBMI >= 25)).values,
    "men_ge25": lambda x: ((x.female == 0) & (x.BMXBMI >= 25)).values,
    "women_25_30": lambda x: ((x.female == 1) & (x.BMXBMI >= 25) & (x.BMXBMI < 30)).values,
    "men_25_30": lambda x: ((x.female == 0) & (x.BMXBMI >= 25) & (x.BMXBMI < 30)).values,
    "women_ge30": lambda x: ((x.female == 1) & (x.BMXBMI >= 30)).values,
    "men_ge30": lambda x: ((x.female == 0) & (x.BMXBMI >= 30)).values,
    "age_20_34": lambda x: (x.RIDAGEYR < 35).values,
    "age_35_44": lambda x: ((x.RIDAGEYR >= 35) & (x.RIDAGEYR < 45)).values,
    "age_45_54": lambda x: ((x.RIDAGEYR >= 45) & (x.RIDAGEYR < 55)).values,
    "age_55_64": lambda x: ((x.RIDAGEYR >= 55) & (x.RIDAGEYR < 65)).values,
    "age_ge65": lambda x: (x.RIDAGEYR >= 65).values,
}

base = {}
for k, fn in CELLS.items():
    x = s[fn(s)]
    base[k] = {"n": int(len(x)), "cases": int(x.anypos.sum()),
               "capture": round(capture(x), 1), "missed": round(missed(x), 1),
               "posttest": round(posttest(x), 1)}
out["B_capture"] = base

# PSU bootstrap
groups = {}
for (st, ps), ii in s.groupby(["stratum", "psu"]).indices.items():
    groups.setdefault(st, []).append(np.array(ii))
rng = np.random.default_rng(20261103)
boot = {k: [] for k in CELLS}
boot["diff_women_men"] = []
boot["diff_lean"] = []
boot["diff_25_30"] = []
boot["diff_ge30"] = []
for _ in range(600):
    pick = []
    for st, lst in groups.items():
        k = len(lst)
        for j in rng.integers(0, k, k):
            pick.append(lst[j])
    b = s.iloc[np.concatenate(pick)]
    vals = {}
    for k, fn in CELLS.items():
        v = capture(b[fn(b)])
        vals[k] = v
        boot[k].append(v)
    boot["diff_women_men"].append(vals["women"] - vals["men"])
    boot["diff_lean"].append(vals["women_lt25"] - vals["men_lt25"])
    boot["diff_25_30"].append(vals["women_25_30"] - vals["men_25_30"])
    boot["diff_ge30"].append(vals["women_ge30"] - vals["men_ge30"])


def ci(v):
    return [round(float(np.percentile(v, 2.5)), 1), round(float(np.percentile(v, 97.5)), 1)]


for k in CELLS:
    base[k]["ci"] = ci(boot[k])
o2 = s[s.O]
out["B_among_2hpg"] = {"n": int(len(o2)), "missed_pct": round(missed(o2), 1),
                       "women": round(missed(o2[o2.female == 1]), 1),
                       "men": round(missed(o2[o2.female == 0]), 1)}
out["B_diff"] = {"women_minus_men": round(base["women"]["capture"] - base["men"]["capture"], 1),
                 "women_minus_men_ci": ci(boot["diff_women_men"]),
                 "lean_women_minus_men": round(base["women_lt25"]["capture"] - base["men_lt25"]["capture"], 1),
                 "lean_women_minus_men_ci": ci(boot["diff_lean"]),
                 "bmi25_30_diff": round(base["women_25_30"]["capture"] - base["men_25_30"]["capture"], 1),
                 "bmi25_30_diff_ci": ci(boot["diff_25_30"]),
                 "bmi30_diff": round(base["women_ge30"]["capture"] - base["men_ge30"]["capture"], 1),
                 "bmi30_diff_ci": ci(boot["diff_ge30"]),
                 "fpg_gap_at_2hpg": round(
                     float(np.average(o2[o2.female == 0].LBXGLU, weights=o2[o2.female == 0].w))
                     - float(np.average(o2[o2.female == 1].LBXGLU, weights=o2[o2.female == 1].w)), 1),
                 "a1c_gap_at_2hpg": round(
                     float(np.average(o2[o2.female == 0].a1c, weights=o2[o2.female == 0].w))
                     - float(np.average(o2[o2.female == 1].a1c, weights=o2[o2.female == 1].w)), 2)}

# ---------- C 阴性后验 ----------
out["C_posttest"] = {
    "all": base["all"]["posttest"], "women": base["women"]["posttest"],
    "men": base["men"]["posttest"], "women_lt25": base["women_lt25"]["posttest"],
    "men_lt25": base["men_lt25"]["posttest"],
    "nns_women_lt25": round(100 / base["women_lt25"]["posttest"], 0),
    "nns_all": round(100 / base["all"]["posttest"], 0),
}

# ---------- D 拆半 ----------
half1 = s[s.cycle.isin(["2005-06", "2007-08", "2009-10"])]
half2 = s[s.cycle.isin(["2011-12", "2013-14", "2015-16"])]
split = {}
for lab, x in [("2005_2010", half1), ("2011_2016", half2)]:
    split[lab] = {"n": int(len(x)), "cases": int(x.anypos.sum()),
                  "all": round(capture(x), 1), "women": round(capture(x[x.female == 1]), 1),
                  "men": round(capture(x[x.female == 0]), 1),
                  "diff": round(capture(x[x.female == 1]) - capture(x[x.female == 0]), 1),
                  "women_lt25": round(capture(x[(x.female == 1) & (x.BMXBMI < 25)]), 1),
                  "men_lt25": round(capture(x[(x.female == 0) & (x.BMXBMI < 25)]), 1)}
out["D_split_half"] = split

# ---------- E 趋势 ----------
xs, ys, rows = [], [], []
for c in sorted(s.cycle.unique()):
    x = s[s.cycle == c]
    ys.append(capture(x)); xs.append(len(xs))
    rows.append({"cycle": c, "capture": round(capture(x), 1), "missed": round(missed(x), 1),
                 "women": round(capture(x[x.female == 1]), 1),
                 "men": round(capture(x[x.female == 0]), 1),
                 "missed_women": round(missed(x[x.female == 1]), 1),
                 "missed_men": round(missed(x[x.female == 0]), 1), "n": int(len(x))})
coef = np.polyfit(xs, ys, 1)
_diffs = [round(r["missed_women"] - r["missed_men"], 1) for r in rows]
out["E_trend"] = {"slope_pp_per_cycle": round(float(coef[0]), 2),
                  "missed_slope_pp_per_cycle": round(-float(coef[0]), 2),
                  "sex_diff_range": [min(_diffs), max(_diffs)],
                  "rows": rows}

# ---------- F 路径 ----------
RULES = {
    "OGTT for all": lambda x: pd.Series(True, index=x.index),
    "age>=35": lambda x: x.RIDAGEYR >= 35,
    "age>=35 & BMI>=25": lambda x: (x.RIDAGEYR >= 35) & (x.BMXBMI >= 25),
    "age>=45": lambda x: x.RIDAGEYR >= 45,
    "age>=45 or BMI>=25": lambda x: (x.RIDAGEYR >= 45) | (x.BMXBMI >= 25),
    "age>=45 & BMI>=25": lambda x: (x.RIDAGEYR >= 45) & (x.BMXBMI >= 25),
    "BMI>=30": lambda x: x.BMXBMI >= 30,
}
pop, tot = float(s.w.sum()), float(s.w[s.anypos].sum())
base_hidden = float(s.w[s.hidden].sum())          # 仅 2hPG 阳性，基线漏诊量
path = []
for name, fn in RULES.items():
    t = fn(s).fillna(False)
    tw = float(s.w[t].sum())
    extra = float(s.w[t & s.hidden].sum())        # OGTT 在该阈值下额外检出
    remaining = base_hidden - extra
    path.append({"pathway": name,
                 "tested_pct": round(tw / pop * 100, 1),
                 "tested_millions": round(tw / 1e6, 1),
                 "extra_cases_millions": round(extra / 1e6, 2),
                 "extra_per_100_ogtt": round(extra / tw * 100, 1),
                 "remaining_missed_millions": round(remaining / 1e6, 2),
                 "remaining_missed_pct": round(remaining / tot * 100, 1),
                 "ogtt_per_extra_case": round(tw / extra, 1)})
out["F_pathways"] = path

# ---------- G 死亡率 ----------
s["grp"] = np.where(s.hidden, 1, np.where(~s.anypos, 0, np.nan))
COV = ["RIDAGEYR", "female", "RIDRETH1", "BMXBMI", "sbp", "SMQ020", "DMDEDUC2",
       "INDFMPIR", "hgb", "egfr", "uacr"]


def fit(mask, tcol, cov, label):
    x = s[mask].dropna(subset=[tcol, "ev", "grp", "w"] + cov).copy()
    x = x[x.grp.notna() & (x.w > 0)]
    X = np.column_stack([x.grp.values] + [x[c].values for c in cov])
    r = hr(X, x[tcol].values, x.ev.values, x.w.values, label=label)
    r["deaths_hidden"] = int(x.loc[x.grp == 1, "ev"].sum())
    return r


mort = {}
SUBS = {"all": np.ones(len(s), bool), "women": (s.female == 1).values,
        "men": (s.female == 0).values, "bmi_lt25": s.lean.values,
        "bmi_ge25": (~s.lean).values,
        "women_lt25": ((s.female == 1) & s.lean).values,
        "men_lt25": ((s.female == 0) & s.lean).values}
MODELS = [("all_cause", "ev", ["RIDAGEYR"], "age"),
          ("all_cause", "ev", COV, "full"),
          ("cv", "ev_cvd", ["RIDAGEYR"], "age")]
for tname, ev, cov, mod in MODELS:
    s["_ev"] = s[ev]
    for k, m in SUBS.items():
        if mod == "full" and k not in ("all", "women", "men"):
            continue
        x = s[m].dropna(subset=["t10", "_ev", "grp", "w"] + cov).copy()
        x = x[x.grp.notna() & (x.w > 0)]
        X = np.column_stack([x.grp.values] + [x[c].values for c in cov])
        try:
            r = hr(X, x["t10"].values, x["_ev"].values, x.w.values, label=f"{tname}|{k}|{mod}")
        except np.linalg.LinAlgError:
            mort[f"{tname}|{k}|{mod}"] = {"label": f"{tname}|{k}|{mod}", "note": "singular"}
            continue
        r["deaths_hidden"] = int(x.loc[x.grp == 1, "_ev"].sum())
        r["deaths_total"] = int(x["_ev"].sum())
        mort[f"{tname}|{k}|{mod}"] = r
out["G_mortality"] = mort

# 隐匿者按 2hPG 严重度分层（年龄校正，vs 无血糖异常）
sev = {}
for lab, mask in [("2hpg_200_249", s.hidden & (s.ogtt2h < 250)),
                  ("2hpg_ge250", s.hidden & (s.ogtt2h >= 250))]:
    s["grp_sev"] = np.where(mask, 1, np.where(~s.anypos, 0, np.nan))
    x = s.dropna(subset=["t10", "ev", "grp_sev", "w", "RIDAGEYR"]).copy()
    x = x[x.w > 0]
    X = np.column_stack([x.grp_sev.values, x.RIDAGEYR.values])
    r = hr(X, x.t10.values, x.ev.values, x.w.values, label=lab)
    r["deaths_hidden"] = int(x.loc[x.grp_sev == 1, "ev"].sum())
    r["n_hidden"] = int((x.grp_sev == 1).sum())
    sev[lab] = r
h2 = s[s.hidden]
sev["distribution"] = {
    "n_hidden": int(len(h2)),
    "pct_200_249": round(float(h2.w[(h2.ogtt2h < 250)].sum() / h2.w.sum() * 100), 1),
    "pct_ge250": round(float(h2.w[(h2.ogtt2h >= 250)].sum() / h2.w.sum() * 100), 1),
    "median_2hpg": float(np.median(h2.ogtt2h)),
}
out["G_severity"] = sev

# ---------- H 外部验证与 CKM ----------
n3 = json.load(open(os.path.join(UP, "step5_nhanes3_validation.json"), encoding="utf-8"))
ckm = json.load(open(os.path.join(UP, "step3_ckm_occult.json"), encoding="utf-8"))
out["H_nhanes3"] = {
    "n": n3["n"], "pop_millions": n3["population_millions"],
    "invisible_pct": n3["overall"]["invisible_share_pct"],
    "dysglycaemia_n": n3["overall"]["n_dysglycaemia"],
    "women": n3["sex"]["women_pct"], "men": n3["sex"]["men_pct"],
    "diff": n3["sex"]["diff_pp"], "diff_ci": n3["sex"]["diff_ci"],
    "women_ci": n3["sex"]["women_ci"], "men_ci": n3["sex"]["men_ci"],
    "bmi": n3["by_bmi"], "by_age": n3["by_age"], "main_40_74": n3["main_40_74"],
    "mortality": n3["mortality"],
    "among_2hpg_positive": n3["among_2hpg_positive"],
    "definition_sensitivity": n3["definition_sensitivity"],
}
out["H_ckm"] = {"stage2_age_adjusted_hr": ckm["stage2_age_adjusted_hr"],
                "within_stage2": ckm["within_stage2"],
                "by_stage": ckm["by_stage"]}

# ---------- I 图数据 ----------
BANDS = [(20, 34, "20–34"), (35, 44, "35–44"), (45, 54, "45–54"),
         (55, 64, "55–64"), (65, 74, "65–74"), (75, 200, "75+")]
fig1a = []
for lo, hi, lab in BANDS:
    x = s[(s.RIDAGEYR >= lo) & (s.RIDAGEYR <= hi)]
    fig1a.append({"band": lab,
                  "women": round(missed(x[x.female == 1]), 1),
                  "men": round(missed(x[x.female == 0]), 1),
                  "nw": int(x[x.female == 1].anypos.sum()),
                  "nm": int(x[x.female == 0].anypos.sum())})
o = s[s.O]
fig1b = {lab: {"fpg": round(float(np.average(o[o.female == fem].LBXGLU, weights=o[o.female == fem].w)), 1),
               "a1c": round(float(np.average(o[o.female == fem].a1c, weights=o[o.female == fem].w)), 2),
               "2hpg": round(float(np.average(o[o.female == fem].ogtt2h, weights=o[o.female == fem].w)), 1),
               "bmi": round(float(np.average(o[o.female == fem].BMXBMI[o[o.female == fem].BMXBMI.notna()],
                                             weights=o[o.female == fem].w[o[o.female == fem].BMXBMI.notna()])), 1)}
         for fem, lab in [(1, "Women"), (0, "Men")]}
out["I_figures"] = {"fig1a": fig1a, "fig1b": fig1b}

# ---------- J 单试验口径与交互 ----------
M = json.load(open(os.path.join(UP, "step2_mechanism.json"), encoding="utf-8"))
strict = s.O & (s.LBXGLU < 100) & (s.a1c < 5.7)
out["J_secondary"] = {"definition_sensitivity": M["definition_sensitivity"],
                      "logit_interaction": M["logit_interaction"],
                      "strict_definition": {
                          "n_cases": int(strict.sum()),
                          "women": int((strict & (s.female == 1)).sum()),
                          "men": int((strict & (s.female == 0)).sum()),
                          "lean_women": int((strict & (s.female == 1) & s.lean).sum())}}

json.dump(out, open(os.path.join(D, "dc_numbers_v1.00.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

print(json.dumps({"A": out["A_cohort"], "B_all": base["all"], "B_women": base["women"],
                  "B_men": base["men"], "lean_women": base["women_lt25"],
                  "lean_men": base["men_lt25"], "diff": out["B_diff"],
                  "C": out["C_posttest"], "D": out["D_split_half"],
                  "E": out["E_trend"]["slope_pp_per_cycle"]}, ensure_ascii=False, indent=1))
for p in path:
    print(p)
for k, v in mort.items():
    print(k, v)
