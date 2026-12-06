# -*- coding: utf-8 -*-
r"""
five_way_raw_v1.00.py — 第 5 维：原始 NHANES 模块逐人比对
验证冻结 CSV 的核心变量不是“凭空生成”，而是来自原始 XPT。
不比对 2hPG（原始 OGTT XPT 缺失，见未闭合项）。
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "five_way_raw_v1.00.json")
SUF = ["_D", "_E", "_F", "_G", "_H", "_I"]

d = pd.read_csv(SRC)
frames = []
for suf in SUF:
    parts = []
    for pref, cols in [("DEMO", ["SEQN", "RIDAGEYR", "RIAGENDR"]),
                       ("GLU", ["SEQN", "LBXGLU", "WTSAF2YR"]),
                       ("GHB", ["SEQN", "LBXGH"]),
                       ("BMX", ["SEQN", "BMXBMI"]),
                       ("BIOPRO", ["SEQN", "LBXSCR"]),
                       ("CBC", ["SEQN", "LBXHGB"])]:
        p = os.path.join(RAW, f"{pref}{suf}.xpt")
        if not os.path.exists(p):
            continue
        f = pd.read_sas(p, format="xport")
        keep = [c for c in cols if c in f.columns]
        parts.append(f[keep])
    if parts:
        m = parts[0]
        for x in parts[1:]:
            m = m.merge(x, on="SEQN", how="outer")
        frames.append(m)
raw = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")

cmp = d.merge(raw, on="SEQN", how="left", suffixes=("", "_raw"))
pairs = [("RIDAGEYR", "RIDAGEYR_raw"), ("RIAGENDR", "RIAGENDR_raw"),
         ("BMXBMI", "BMXBMI_raw"), ("LBXGLU", "LBXGLU_raw"),
         ("a1c", "LBXGH"), ("scr", "LBXSCR"), ("hgb", "LBXHGB"),
         ("WTSAF2YR", "WTSAF2YR_raw")]
res = []
for a, b in pairs:
    if a not in cmp.columns or b not in cmp.columns:
        res.append({"var": a, "status": "MISSING"})
        continue
    x = pd.to_numeric(cmp[a], errors="coerce")
    y = pd.to_numeric(cmp[b], errors="coerce")
    m = x.notna() & y.notna()
    diff = (x[m] - y[m]).abs()
    res.append({"var": a, "n_compared": int(m.sum()), "n_mismatch": int((diff > 1e-6).sum()),
                "max_abs_diff": float(diff.max()) if len(diff) else None,
                "match_pct": round(float((diff <= 1e-6).mean() * 100), 3) if len(diff) else None})

out = {"n_csv": int(len(d)), "n_raw": int(len(raw)), "vars": res,
       "note": "2hPG/ogtt2h 未比对：原始 OGTT_D–I XPT 缺失（见未闭合项）"}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("written", OUT)
