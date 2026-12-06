# -*- coding: utf-8 -*-
r"""OGTT subsample selectivity: compare adults included in the analytic cohort with those excluded.

Universe: NHANES 2005-2016, age >=20, not pregnant (n = 33,527).
Excluded = universe minus the frozen cohort (10,686).

Weighted with WTMEC2YR/6 (MEC exam weight), because the comparison is about who entered the
examination-based subsample, not about OGTT-weighted prevalence.

Deterministic: no absolute paths, no timestamps.
"""
import json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CACHE = os.path.join(ROOT, "99_外部数据", "nhanes_主缓存_286XPT")
CSV = os.path.join(ROOT, "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv")
CYCLES = ["D", "E", "F", "G", "H", "I"]

demo = []
bmx = []
for c in CYCLES:
    d = pd.read_sas(os.path.join(CACHE, f"DEMO_{c}.XPT"), format="xport")
    demo.append(d[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "WTMEC2YR", "RIDEXPRG"]])
    b = pd.read_sas(os.path.join(CACHE, f"BMX_{c}.XPT"), format="xport")
    bmx.append(b[["SEQN", "BMXBMI"]])
demo = pd.concat(demo, ignore_index=True)
bmx = pd.concat(bmx, ignore_index=True)
d = demo.merge(bmx, on="SEQN", how="left")

uni = d[(d.RIDAGEYR >= 20) & (d.RIDEXPRG != 1)].copy()
frozen = set(pd.read_csv(CSV, usecols=["SEQN"])["SEQN"].astype(int))
uni["included"] = uni.SEQN.astype(int).isin(frozen)
uni["w"] = pd.to_numeric(uni.WTMEC2YR, errors="coerce").fillna(0) / 6.0

RACE = {1: "Mexican American", 2: "Other Hispanic", 3: "Non-Hispanic White",
        4: "Non-Hispanic Black", 5: "Other/multi"}

def stats(mask):
    s = uni[mask]
    w = s.w.values
    tw = w.sum()
    out = {"n": int(len(s)), "weighted_millions": round(tw / 1e6, 2)}
    out["age_mean"] = round(float(np.average(s.RIDAGEYR.values, weights=w)), 1)
    out["female_pct"] = round(float(100 * w[s.RIAGENDR.values == 2].sum() / tw), 1)
    ok = ~np.isnan(s.BMXBMI.values) & (w > 0)
    out["bmi_mean"] = round(float(np.average(s.BMXBMI.values[ok], weights=w[ok])), 1)
    out["bmi_ge25_pct"] = round(float(100 * w[(s.BMXBMI.values >= 25) & (w > 0)].sum() / w[w > 0].sum()), 1)
    out["race_pct"] = {RACE[k]: round(float(100 * w[s.RIDRETH1.values == k].sum() / tw), 1)
                       for k in RACE}
    out["bmi_missing_n"] = int(np.isnan(s.BMXBMI.values).sum())
    return out

res = {"meta": {"weight": "WTMEC2YR/6 (MEC exam weight)",
                "universe": "age >=20, not pregnant",
                "note": "included = frozen analytic cohort (all three tests, no diagnosed diabetes)"},
       "universe": stats(np.ones(len(uni), bool)),
       "included": stats(uni.included.values),
       "excluded": stats(~uni.included.values)}

json.dump(res, open(os.path.join(HERE, "ogtt_selection_v1.00.json"), "w", encoding="utf-8", newline="\n"),
          ensure_ascii=False, indent=1)

lbl = {"universe": "Age >=20, not pregnant", "included": "Included (analytic cohort)",
       "excluded": "Excluded"}
print(f"{'':28s}{'n':>8s}{'weighted M':>12s}{'age':>7s}{'female%':>9s}{'BMI':>7s}{'BMI>=25%':>10s}")
for k in ("universe", "included", "excluded"):
    v = res[k]
    print(f"{lbl[k]:28s}{v['n']:8d}{v['weighted_millions']:12.2f}{v['age_mean']:7.1f}"
          f"{v['female_pct']:9.1f}{v['bmi_mean']:7.1f}{v['bmi_ge25_pct']:10.1f}")
print("\n种族构成 (%)")
for k in ("universe", "included", "excluded"):
    print(f"  {lbl[k]:28s}" + "  ".join(f"{r}:{p}" for r, p in res[k]["race_pct"].items()))
