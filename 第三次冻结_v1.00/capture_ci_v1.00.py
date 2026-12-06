# -*- coding: utf-8 -*-
r"""Capture (FPG or HbA1c among all diabetes cases) by sex x BMI, with 95% CIs.

Bootstrap implementation mirrors wtsog_boot_ci_v1.00.py exactly:
  - blocks are (SDMVSTRA, SDMVPSU) groups; strata are SDMVSTRA (90 levels, 184 PSUs)
  - resample PSUs with replacement within stratum
  - 600 replicates, seed 20261206, rng consumption identical to the canonical script
  - rows with a missing OGTT weight are retained and treated as weight 0 (as in wtsog_boot_ci)

Deterministic: no absolute paths, no timestamps.
"""
import json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CSV = os.path.join(ROOT, "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv")
OGDIR = os.path.join(ROOT, "99_外部数据", "nhanes_主缓存_286XPT")

d = pd.read_csv(CSV)
og = pd.concat([pd.read_sas(os.path.join(OGDIR, f"OGTT_{c}.XPT"), format="xport")[["SEQN", "WTSOG2YR"]]
                for c in ["D", "E", "F", "G", "H", "I"]], ignore_index=True).drop_duplicates("SEQN")
d["W"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0
w = np.nan_to_num(d["W"].values, nan=0.0)

F = (d.LBXGLU >= 126).values
A = (d.a1c >= 6.5).values
O = (d.ogtt2h >= 200).values
case = F | A | O
det = F | A
fem = (d.RIAGENDR == 2).values
bmi = d.BMXBMI.values
lean = bmi < 25          # NaN -> False -> non-lean, matching third_freeze

CELLS = {"women_lean": fem & lean, "women_nonlean": fem & ~lean,
         "men_lean": ~fem & lean, "men_nonlean": ~fem & ~lean}

def capture(mask, ww, dd):
    return 100 * ww[mask & dd].sum() / ww[mask].sum()

out = {"meta": {"weight": "WTSOG2YR/6",
                "denominator": "all diabetes cases (FPG>=126 or A1c>=6.5 or 2hPG>=200)",
                "design": "stratified cluster bootstrap: PSUs (SDMVPSU) resampled with replacement within strata (SDMVSTRA); 90 strata, 184 PSUs",
                "bootstrap": 600, "seed": 20261206,
                "missing_weight": "treated as 0, as in wtsog_boot_ci_v1.00.py",
                "bmi_missing": "treated as non-lean"},
       "cells": {}}
for name, m in CELLS.items():
    mc = case & m
    out["cells"][name] = {"n": int(mc.sum()), "point": round(capture(mc, w, det), 1)}

strata = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    strata.setdefault(st, []).append(g.index.values)

rng = np.random.default_rng(20261206)
draws = {k: [] for k in CELLS}
for _ in range(600):
    idx = []
    for st, blocks in strata.items():
        pick = rng.integers(0, len(blocks), len(blocks))
        for j in pick:
            idx.append(blocks[j])
    cat = np.concatenate(idx)
    ww, cc, dd, ff, ll = w[cat], case[cat], det[cat], fem[cat], lean[cat]
    for name, sel in [("women_lean", ff & ll), ("women_nonlean", ff & ~ll),
                      ("men_lean", ~ff & ll), ("men_nonlean", ~ff & ~ll)]:
        m = cc & sel
        if ww[m].sum() > 0:
            draws[name].append(100 * ww[m & dd].sum() / ww[m].sum())

for name, v in draws.items():
    a = np.array(v)
    out["cells"][name]["ci_low"] = round(float(np.percentile(a, 2.5)), 1)
    out["cells"][name]["ci_high"] = round(float(np.percentile(a, 97.5)), 1)

ref = json.load(open(os.path.join(HERE, "third_freeze_v1.00.json"), encoding="utf-8"))["interaction"]["capture"]
pairs = [("women_lean", ref["F_lean"]), ("women_nonlean", ref["F_nonlean"]),
         ("men_lean", ref["M_lean"]), ("men_nonlean", ref["M_nonlean"])]
fails = [(k, out["cells"][k]["point"], v) for k, v in pairs if abs(out["cells"][k]["point"] - v) > 0.05]
out["self_check"] = {"fields": 4, "fail": len(fails), "detail": fails}

json.dump(out, open(os.path.join(HERE, "capture_ci_v1.00.json"), "w", encoding="utf-8", newline="\n"),
          ensure_ascii=False, indent=1)

for k, v in out["cells"].items():
    print(f"{k:14s} n={v['n']:4d}  {v['point']:5.1f}%  ({v['ci_low']:.1f}-{v['ci_high']:.1f})")
print("self_check:", out["self_check"]["fail"], "fail")
