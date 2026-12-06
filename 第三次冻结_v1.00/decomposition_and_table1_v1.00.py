# -*- coding: utf-8 -*-
r"""Two frozen artifacts:
  decomposition_v1.00.json  - joint invisibility split into gate vs detection, BOTH sexes, four rules
  table1_descriptives_v1.00.json - Table 1: three groups x descriptive variables
Deterministic: no absolute paths, no timestamps.
"""
import json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CSV = os.path.join(ROOT, "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv")
OGDIR = os.path.join(ROOT, "99_外部数据", "nhanes_主缓存_286XPT")

d = pd.read_csv(CSV, low_memory=False)
parts = []
for c in ["D", "E", "F", "G", "H", "I"]:
    p = os.path.join(OGDIR, f"OGTT_{c}.XPT")
    if not os.path.exists(p):
        p = os.path.join(OGDIR, f"OGTT_{c}.xpt")
    parts.append(pd.read_sas(p, format="xport")[["SEQN", "WTSOG2YR"]])
d = d.merge(pd.concat(parts, ignore_index=True), on="SEQN", how="left")
d["W"] = pd.to_numeric(d["WTSOG2YR"], errors="coerce").fillna(0) / 6.0
d = d[d["W"] > 0].reset_index(drop=True)

w = d["W"].values
F = d["LBXGLU"].values >= 126
A = d["a1c"].values >= 6.5
O = d["ogtt2h"].values >= 200
case = F | A | O
det = F | A
inv = O & ~F & ~A
fem = d["female"].values == 1
age = d["RIDAGEYR"].values
bmi = d["BMXBMI"].values

RULES = {
    "age35": age >= 35,
    "bmi25": bmi >= 25,
    "age35_and_bmi25": (age >= 35) & (bmi >= 25),
    "age35_or_bmi25": (age >= 35) | (bmi >= 25),
}

# ---------- decomposition ----------
out = {"meta": {"weight": "WTSOG2YR/6", "n_valid": int(len(d)), "denominator": "all cases"},
       "definitions": {
           "gate_leak": "P(not covered by the rule | case)",
           "detection_leak": "P(covered) x P(not detected by FPG or HbA1c | covered, case)",
           "total": "gate_leak + detection_leak  (= OR joint invisibility)",
           "and_blindspot": "P(not covered AND not detected | case)"},
       "results": {}}

for k, r in RULES.items():
    row = {}
    for s, lab in [(True, "women"), (False, "men")]:
        m = case & (fem == s)
        tw = w[m].sum()
        gate = w[m & ~r].sum() / tw
        cov = 1 - gate
        dgc = w[m & r & ~det].sum() / w[m & r].sum()
        row[lab] = {
            "gate_leak": round(100 * gate, 2),
            "detection_leak": round(100 * cov * dgc, 2),
            "total": round(100 * (gate + cov * dgc), 2),
            "and_blindspot": round(100 * w[m & ~r & ~det].sum() / tw, 2),
        }
    row["diff_women_minus_men"] = {
        "gate": round(row["women"]["gate_leak"] - row["men"]["gate_leak"], 2),
        "detection": round(row["women"]["detection_leak"] - row["men"]["detection_leak"], 2),
        "total": round(row["women"]["total"] - row["men"]["total"], 2),
    }
    out["results"][k] = row

json.dump(out, open(os.path.join(HERE, "decomposition_v1.00.json"), "w", encoding="utf-8", newline="\n"),
          ensure_ascii=False, indent=1)

print("=== decomposition ===")
print(f"{'rule':18s}{'sex':7s}{'gate':>8s}{'detect':>8s}{'total':>8s}{'AND':>7s}")
for k, v in out["results"].items():
    for lab in ("women", "men"):
        x = v[lab]
        print(f"{k:18s}{lab:7s}{x['gate_leak']:8.2f}{x['detection_leak']:8.2f}{x['total']:8.2f}{x['and_blindspot']:7.2f}")
    g = v["diff_women_minus_men"]
    print(f"{'':18s}{'diff':7s}{g['gate']:8.2f}{g['detection']:8.2f}{g['total']:8.2f}")

# ---------- Table 1 ----------
grp = np.where(case & ~inv, "detected", np.where(inv, "invisible", "none"))
d["_grp"] = grp
anyind = (d[["statin", "acei", "arb", "sglt2", "glp1"]].fillna(0).sum(axis=1) > 0).values | \
         (d["sbp"].values >= 130) | ((d["egfr"].values < 60) | (d["uacr"].values >= 30))
d["_anyind"] = anyind

def wmean(vals, ww, mask):
    v = vals[mask]
    ok = ~pd.isna(v)
    return float(np.average(v[ok], weights=ww[mask][ok])) if ok.any() else None

t1 = {"meta": {"weight": "WTSOG2YR/6", "denominator": "all adults with valid weight",
               "groups": "none = no diabetes; detected = FPG>=126 or A1c>=6.5; invisible = 2hPG>=200 with FPG<126 and A1c<6.5"},
      "groups": {}}
for g in ("none", "detected", "invisible"):
    m = d["_grp"].values == g
    t1["groups"][g] = {
        "n": int(m.sum()),
        "weighted_millions": round(w[m].sum() / 1e6, 2),
        "age_mean": round(wmean(age.astype(float), w, m), 1),
        "female_pct": round(100 * w[m & fem].sum() / w[m].sum(), 1),
        "bmi_mean": round(wmean(bmi.astype(float), w, m), 1),
        "fpg_mean": round(wmean(d["LBXGLU"].values.astype(float), w, m), 1),
        "a1c_mean": round(wmean(d["a1c"].values.astype(float), w, m), 2),
        "twohour_mean": round(wmean(d["ogtt2h"].values.astype(float), w, m), 1),
        "egfr_mean": round(wmean(d["egfr"].values.astype(float), w, m), 1),
        "sbp_mean": round(wmean(d["sbp"].values.astype(float), w, m), 1),
        "any_indication_pct": round(100 * w[m & anyind].sum() / w[m].sum(), 1),
        "death10_pct": round(100 * w[m & (d["ev"].values == 1)].sum() / w[m].sum(), 1),
    }
json.dump(t1, open(os.path.join(HERE, "table1_descriptives_v1.00.json"), "w", encoding="utf-8", newline="\n"),
          ensure_ascii=False, indent=1)

print("\n=== Table 1 ===")
print(f"{'group':11s}{'n':>6s}{'M':>8s}{'age':>6s}{'fem%':>6s}{'BMI':>6s}{'FPG':>6s}{'A1c':>6s}{'2hPG':>7s}{'eGFR':>6s}{'SBP':>6s}{'ind%':>6s}{'d10%':>6s}")
for g, v in t1["groups"].items():
    print(f"{g:11s}{v['n']:6d}{v['weighted_millions']:8.2f}{v['age_mean']:6.1f}{v['female_pct']:6.1f}"
          f"{v['bmi_mean']:6.1f}{v['fpg_mean']:6.1f}{v['a1c_mean']:6.2f}{v['twohour_mean']:7.1f}"
          f"{v['egfr_mean']:6.1f}{v['sbp_mean']:6.1f}{v['any_indication_pct']:6.1f}{v['death10_pct']:6.1f}")
