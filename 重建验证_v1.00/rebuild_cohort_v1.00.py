# -*- coding: utf-8 -*-
r"""从原始 XPT 重建 10,686 队列，并与冻结 CSV 逐人比对"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
CSV = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
OUT = os.path.join(HERE, "rebuild_cohort_v1.00.json")
SUF = ["_D", "_E", "_F", "_G", "_H", "_I"]

frames = []
for s in SUF:
    parts = []
    for pref, cols in [
        ("DEMO", ["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "WTMEC2YR", "SDMVPSU", "SDMVSTRA", "RIDEXPRG", "INDFMPIR", "DMDEDUC2"]),
        ("GLU", ["SEQN", "LBXGLU", "WTSAF2YR"]),
        ("GHB", ["SEQN", "LBXGH"]),
        ("BMX", ["SEQN", "BMXBMI"]),
        ("DIQ", ["SEQN", "DIQ010"]),
        ("OGTT", ["SEQN", "LBXGLT", "WTSOG2YR"]),
    ]:
        p = os.path.join(RAW, pref + s + ".XPT")
        f = pd.read_sas(p, format="xport")
        parts.append(f[[c for c in cols if c in f.columns]])
    m = parts[0]
    for x in parts[1:]:
        m = m.merge(x, on="SEQN", how="outer")
    m["cycle"] = s
    frames.append(m)
raw = pd.concat(frames, ignore_index=True)

n0 = len(raw)
a = raw[raw.RIDAGEYR >= 20]
n1 = len(a)
b = a[a.RIDEXPRG != 1]
n2 = len(b)
c = b[b.DIQ010 != 1]
n3 = len(c)
d = c.dropna(subset=["LBXGLU", "LBXGH", "LBXGLT", "WTSAF2YR"])
d = d[d.WTSAF2YR > 0]
n4 = len(d)

frozen = pd.read_csv(CSV)
fs = set(frozen.SEQN.astype(int))
rs = set(d.SEQN.astype(int))
inter = fs & rs
only_f = fs - rs
only_r = rs - fs

cmp = frozen.merge(d[["SEQN", "RIDAGEYR", "BMXBMI", "LBXGLU", "LBXGH", "LBXGLT"]],
                   on="SEQN", how="inner", suffixes=("", "_raw"))
vars_ = [("RIDAGEYR", "RIDAGEYR"), ("BMXBMI", "BMXBMI"), ("LBXGLU", "LBXGLU"), ("a1c", "LBXGH"), ("ogtt2h", "LBXGLT")]
vd = []
for a_, b_ in vars_:
    x = pd.to_numeric(cmp[a_], errors="coerce")
    y = pd.to_numeric(cmp[b_], errors="coerce")
    m = x.notna() & y.notna()
    diff = (x[m] - y[m]).abs()
    vd.append({"var": a_, "n": int(m.sum()), "max_abs_diff": float(diff.max()) if len(diff) else None,
               "n_diff": int((diff > 1e-9).sum())})

out = {"funnel": {"raw": n0, "age20": n1, "not_pregnant": n2, "no_diabetes": n3, "three_tests_w": n4},
       "set": {"frozen": len(fs), "rebuilt": len(rs), "intersection": len(inter),
               "only_frozen": len(only_f), "only_rebuilt": len(only_r)},
       "vars": vd}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("written", OUT)
