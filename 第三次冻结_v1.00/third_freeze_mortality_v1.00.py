# -*- coding: utf-8 -*-
r"""死亡 HR：WTSOG2YR/6 + coxw.py（沿用旧方差方法）"""
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
COX = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "脚本"))
OUT = os.path.join(HERE, "third_freeze_mortality_v1.00.json")
sys.path.insert(0, COX)
from coxw import hr  # noqa: E402

d = pd.read_csv(SRC)
frames = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(os.path.join(RAW, "OGTT" + s + ".XPT"), format="xport")
    frames.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d["w"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0

d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["anypos"] = d.F | d.A | d.O
d["hidden"] = d.O & ~d.F & ~d.A
d["grp"] = np.where(d.hidden, 1, np.where(~d.anypos, 0, np.nan))
d["female"] = d.RIAGENDR == 2

out = {}
for tname, ev in [("all_cause", "ev"), ("cv", "ev_cvd")]:
    for k, m in [("all", np.ones(len(d), bool)), ("women", (d.female == 1).values), ("men", (d.female == 0).values)]:
        x = d[m].dropna(subset=["t10", ev, "grp", "w", "RIDAGEYR"]).copy()
        x = x[x.grp.notna() & (x.w > 0)]
        X = np.column_stack([x.grp.values, x.RIDAGEYR.values])
        try:
            r = hr(X, x.t10.values, x[ev].values, x.w.values, label=f"{tname}|{k}|age")
        except np.linalg.LinAlgError:
            r = {"label": f"{tname}|{k}|age", "note": "singular"}
        out[f"{tname}|{k}|age"] = r

json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("written", OUT)
