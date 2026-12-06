# -*- coding: utf-8 -*-
r"""
ogtt_verify_v1.00.py — OGTT 原始 XPT 逐人比对 + 权重口径核验
只读：冻结 CSV + 主缓存 OGTT_D–I
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "ogtt_verify_v1.00.json")
SUF = ["_D", "_E", "_F", "_G", "_H", "_I"]

d = pd.read_csv(SRC)
frames = []
for suf in SUF:
    p = os.path.join(RAW, f"OGTT{suf}.XPT")
    f = pd.read_sas(p, format="xport")
    cols = [c for c in ["SEQN", "LBXGLT", "WTSOG2YR", "WTSAF2YR"] if c in f.columns]
    f = f[cols].copy()
    f["cycle"] = suf
    frames.append(f)
    print(suf, "cols", cols, "n", len(f))
raw = pd.concat(frames, ignore_index=True)

print("OGTT cols all", raw.columns.tolist())
cmp = d[["SEQN", "ogtt2h", "WTSAF2YR"]].merge(raw, on="SEQN", how="left", suffixes=("", "_ogtt"))
m = cmp.LBXGLT.notna() & cmp.ogtt2h.notna()
diff = (cmp.loc[m, "ogtt2h"] - cmp.loc[m, "LBXGLT"]).abs()
res = {"ogtt_files": [], "match": {"n_matched": int(m.sum()), "n_csv": int(len(d)),
                                    "max_abs_diff": float(diff.max()) if len(diff) else None,
                                    "n_exact": int((diff <= 1e-9).sum())}}

for suf in SUF:
    p = os.path.join(RAW, f"OGTT{suf}.XPT")
    f = pd.read_sas(p, format="xport")
    row = {"suffix": suf, "bytes": os.path.getsize(p),
           "has_WTSOG2YR": "WTSOG2YR" in f.columns,
           "has_WTSAF2YR": "WTSAF2YR" in f.columns,
           "n": int(len(f))}
    if "WTSOG2YR" in f.columns:
        row["sum_WTSOG2YR"] = round(float(f.WTSOG2YR.sum()), 1)
    if "WTSAF2YR" in f.columns:
        row["sum_WTSAF2YR"] = round(float(f.WTSAF2YR.sum()), 1)
    res["ogtt_files"].append(row)

# 权重口径
for wname in ["WTSAF2YR", "WTSOG2YR"]:
    if wname not in raw.columns:
        continue
    ww = raw.set_index("SEQN")[wname]
    w = d.SEQN.map(ww).values.astype(float)
    ok = np.isfinite(w) & (w > 0)
    F = (d.LBXGLU >= 126).values
    A = (d.a1c >= 6.5).values
    O = (d.ogtt2h >= 200).values
    any_ = F | A | O
    occ = O & ~F & ~A
    fem = (d.RIAGENDR == 2).values
    bmi = d.BMXBMI.values
    lean = bmi < 25
    w = w / 6.0
    def prop(num, den):
        mm = ok & np.array(num, bool) & np.array(den, bool)
        dd = ok & np.array(den, bool)
        return float(w[mm].sum() / w[dd].sum() * 100) if w[dd].sum() else np.nan
    res[wname + "_/6"] = {
        "total_M": round(float(w[ok].sum() / 1e6), 2),
        "hidden_share": round(float(w[ok & occ].sum() / w[ok & any_].sum() * 100), 2),
        "lean_women_capture": round(prop(any_ & (F | A) & fem & lean, any_ & fem & lean), 1),
        "lean_men_capture": round(prop(any_ & (F | A) & ~fem & lean, any_ & ~fem & lean), 1),
        "women_fpg126_sens": round(prop(O & fem & F, O & fem), 1),
        "men_fpg126_sens": round(prop(O & ~fem & F, O & ~fem), 1),
    }

json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(res, ensure_ascii=False, indent=1))
print("written", OUT)
