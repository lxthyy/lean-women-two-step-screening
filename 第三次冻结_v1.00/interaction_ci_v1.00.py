# -*- coding: utf-8 -*-
r"""Interaction estimates with intervals, and a check that 600 bootstrap replicates are adequate.

Additive interaction: (capture_F_lean - capture_F_nonlean) - (capture_M_lean - capture_M_nonlean), percentage points.
Multiplicative interaction: ratio of odds ratios across sex and BMI strata.
Canonical bootstrap: PSUs (SDMVPSU) resampled within SDMVSTRA strata, rng.integers, seed 20261206.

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
w = np.nan_to_num(d.W.values, nan=0.0)

F = (d.LBXGLU >= 126).values
A = (d.a1c >= 6.5).values
O = (d.ogtt2h >= 200).values
case = F | A | O
det = F | A
fem = (d.RIAGENDR == 2).values
lean = d.BMXBMI.values < 25

blocks = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    blocks.setdefault(st, []).append(g.index.values)
strata = {st: blocks[st] for st in sorted(blocks)}

def stats(idx):
    ww, cc, dd, ff, ll = w[idx], case[idx], det[idx], fem[idx], lean[idx]
    cap = {}
    for name, sel in [("F_lean", ff & ll), ("F_nonlean", ff & ~ll),
                      ("M_lean", ~ff & ll), ("M_nonlean", ~ff & ~ll)]:
        m = cc & sel
        cap[name] = ww[m & dd].sum() / ww[m].sum()
    od = lambda p: p / (1 - p)
    return {"add": (cap["F_lean"] - cap["F_nonlean"]) - (cap["M_lean"] - cap["M_nonlean"]),
            "or_ratio": (od(cap["F_lean"]) / od(cap["F_nonlean"])) / (od(cap["M_lean"]) / od(cap["M_nonlean"]))}

def boot(n):
    rng = np.random.default_rng(20261206)
    out = {"add": [], "or_ratio": []}
    for _ in range(n):
        idx = []
        for st in strata:
            bl = strata[st]
            ch = rng.integers(0, len(bl), len(bl))
            for c in ch:
                idx.extend(bl[c])
        s = stats(np.array(idx))
        out["add"].append(100 * s["add"])
        out["or_ratio"].append(s["or_ratio"])
    return out

base = stats(np.arange(len(d)))
b600 = boot(600)
b2000 = boot(2000)

def ci(a):
    a = np.array(a)
    return [round(float(np.percentile(a, 2.5)), 3), round(float(np.percentile(a, 97.5)), 3)]

res = {
 "meta": {"weight": "WTSOG2YR/6", "design": "stratified cluster bootstrap, PSUs within SDMVSTRA, rng.integers",
          "seed": 20261206, "denominator": "all diabetes cases"},
 "additive_interaction_pp": {"point": round(100 * base["add"], 1), "ci95_600": [round(v, 1) for v in ci(b600["add"])]},
 "multiplicative_or_ratio": {"point": round(base["or_ratio"], 3), "ci95_600": ci(b600["or_ratio"])},
 "replicate_adequacy": {
    "ci95_2000_additive": [round(v, 1) for v in ci(b2000["add"])],
    "ci95_2000_or_ratio": ci(b2000["or_ratio"]),
    "max_endpoint_change_additive_pp": round(max(abs(ci(b600["add"])[0] - ci(b2000["add"])[0]),
                                                 abs(ci(b600["add"])[1] - ci(b2000["add"])[1])), 1),
    "max_endpoint_change_or_ratio": round(max(abs(ci(b600["or_ratio"])[0] - ci(b2000["or_ratio"])[0]),
                                              abs(ci(b600["or_ratio"])[1] - ci(b2000["or_ratio"])[1])), 3)},
}

json.dump(res, open(os.path.join(HERE, "interaction_ci_v1.00.json"), "w", encoding="utf-8", newline="\n"),
          ensure_ascii=False, indent=1)
print(json.dumps(res, ensure_ascii=False, indent=1))
