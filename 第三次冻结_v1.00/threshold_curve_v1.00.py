# -*- coding: utf-8 -*-
r"""FPG threshold curves for women and men (WTSOG2YR/6).

sensitivity(t)  = share of 2hPG>=200 cases with FPG >= t
positive_rate(t)= share of all adults of that sex with FPG >= t

Deterministic: no absolute paths, no timestamps.
Self-check against third_freeze F2: female sens 34.6 @126, 55.7 @116; positive 2.7 @126, 6.8 @116, 8.5 @114.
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
fpg = d["LBXGLU"].values
O = d["ogtt2h"].values >= 200
fem = d["female"].values == 1
grid = list(range(100, 141))

out = {"meta": {"weight": "WTSOG2YR/6", "grid": "FPG 100-140 mg/dL, 1-unit steps",
                "sensitivity_denominator": "2hPG>=200 cases of that sex",
                "positive_rate_denominator": "all adults of that sex with valid weight"},
       "women": {}, "men": {}}
for sex, lab in [(True, "women"), (False, "men")]:
    m_all = fem == sex
    m_case = m_all & O
    tot = w[m_all].sum()
    cs = w[m_case].sum()
    sens, pos = {}, {}
    for t in grid:
        sens[str(t)] = round(100 * w[m_case & (fpg >= t)].sum() / cs, 1)
        pos[str(t)] = round(100 * w[m_all & (fpg >= t)].sum() / tot, 1)
    out[lab]["n_cases"] = int(m_case.sum())
    out[lab]["sensitivity"] = sens
    out[lab]["positive_rate"] = pos

# self-check
ref = json.load(open(os.path.join(HERE, "third_freeze_v1.00.json"), encoding="utf-8"))["F2"]
checks = [
    ("women", "sensitivity", "126", ref["female_sens_126"][0]),
    ("women", "sensitivity", "116", ref["female_sens_116"][0]),
    ("women", "positive_rate", "126", ref["female_positive_rate"]["126"]),
    ("women", "positive_rate", "116", ref["female_positive_rate"]["116"]),
    ("women", "positive_rate", "114", ref["female_positive_rate"]["114"]),
    ("men", "sensitivity", "126", ref["male_sens_126"][0]),
]
fails = []
for sex, kind, t, exp in checks:
    got = out[sex][kind][t]
    if abs(got - float(exp)) > 0.05:
        fails.append((sex, kind, t, got, exp))
out["self_check"] = {"fields": len(checks), "fail": len(fails), "detail": fails}

json.dump(out, open(os.path.join(HERE, "threshold_curve_v1.00.json"), "w", encoding="utf-8", newline="\n"),
          ensure_ascii=False, indent=1)

for sex in ("women", "men"):
    print(f"{sex}: n_cases={out[sex]['n_cases']}  "
          f"sens@126={out[sex]['sensitivity']['126']}  pos@126={out[sex]['positive_rate']['126']}")
print("self_check:", out["self_check"]["fields"], "fields,", out["self_check"]["fail"], "fail")
if fails:
    for f in fails:
        print("  MISMATCH", f)
