# -*- coding: utf-8 -*-
r"""Six eligibility rules under the OGTT subsample weight (WTSOG2YR/6).

Deterministic: no absolute paths, no timestamps. Reads only the frozen dataset
and the six OGTT XPT files (for WTSOG2YR), both located relative to this file.

Self-check: the four rules already in third_freeze_v1.00.json must reproduce exactly.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CSV = os.path.join(ROOT, "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv")
OGDIR = os.path.join(ROOT, "99_外部数据", "nhanes_主缓存_286XPT")
CYCLES = ["D", "E", "F", "G", "H", "I"]

d = pd.read_csv(CSV, low_memory=False)
parts = []
for c in CYCLES:
    p = os.path.join(OGDIR, f"OGTT_{c}.XPT")
    if not os.path.exists(p):
        p = os.path.join(OGDIR, f"OGTT_{c}.xpt")
    parts.append(pd.read_sas(p, format="xport")[["SEQN", "WTSOG2YR"]])
og = pd.concat(parts, ignore_index=True)
d = d.merge(og, on="SEQN", how="left")
d["W"] = pd.to_numeric(d["WTSOG2YR"], errors="coerce").fillna(0) / 6.0
d = d[d["W"] > 0].reset_index(drop=True)

w = d["W"].values
F = d["LBXGLU"].values >= 126
A = d["a1c"].values >= 6.5
O = d["ogtt2h"].values >= 200
case = F | A | O
inv = O & ~F & ~A
age = d["RIDAGEYR"].values
bmi = d["BMXBMI"].values
tot = w.sum()
casetot = w[case].sum()

RULES = [
    ("age>=35 or BMI>=25", (age >= 35) | (bmi >= 25)),
    ("age 35-70 & BMI>=25", (age >= 35) & (age <= 70) & (bmi >= 25)),
    ("age 40-74", (age >= 40) & (age <= 74)),
    ("age>=45 or BMI>=25", (age >= 45) | (bmi >= 25)),
    ("age>=45", age >= 45),
    ("BMI>=30", bmi >= 30),
]

out = {"meta": {"weight": "WTSOG2YR/6", "n_valid": int(len(d)), "pop_millions": round(tot / 1e6, 2),
                "cases_n": int(case.sum()), "cases_millions": round(casetot / 1e6, 2)}, "rules": []}
for name, m in RULES:
    tp = w[m].sum()
    ex = w[m & inv].sum()
    miss = w[case & inv & ~m].sum()
    out["rules"].append({
        "rule": name,
        "tested_pct": round(100 * tp / tot, 1),
        "tested_millions": round(tp / 1e6, 2),
        "extra_millions": round(ex / 1e6, 2),
        "per_1000": round(1000 * ex / tp, 1),
        "missed_pct": round(100 * miss / casetot, 1),
        "nns": round(tp / ex, 1),
    })

# 自检：与第三冻已有四条比对
ref = json.load(open(os.path.join(HERE, "third_freeze_v1.00.json"), encoding="utf-8"))["rules"]
alias = {"age>=35 or BMI>=25": "ADA_approx", "age 35-70 & BMI>=25": "USPSTF",
         "age>=45": "age>=45", "BMI>=30": "BMI>=30"}
checks = 0
fails = []
FIELDMAP = {"tested_pct": "tested_pct", "extra_millions": "extra_M",
            "per_1000": "per_1000", "missed_pct": "miss_pct", "nns": "nns"}
for row in out["rules"]:
    key = alias.get(row["rule"])
    if not key:
        continue
    ref_row = ref[key]
    for fld, refkey in FIELDMAP.items():
        a = row[fld]
        b = ref_row.get(refkey)
        if b is None:
            fails.append((row["rule"], fld, a, "MISSING_REF_KEY"))
            continue
        checks += 1
        if abs(float(a) - float(b)) > 0.051:
            fails.append((row["rule"], fld, a, b))
out["self_check"] = {"fields": checks, "fail": len(fails), "detail": fails}

with open(os.path.join(HERE, "six_rules_v1.00.json"), "w", encoding="utf-8", newline="\n") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)

for r in out["rules"]:
    print(f"{r['rule']:22s} tested={r['tested_pct']:5.1f} extra={r['extra_millions']:5.2f} "
          f"per1000={r['per_1000']:5.1f} miss={r['missed_pct']:5.1f} nns={r['nns']:5.1f}")
print("self_check:", out["self_check"]["fields"], "fields,", out["self_check"]["fail"], "fail")
