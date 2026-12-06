# -*- coding: utf-8 -*-
r"""
third_freeze_ckm_v1.00.py — CKM 层按 WTSOG2YR/6 重算
只读：冻结 CSV + 原始 NHANES 模块 + OGTT_D–I
"""
import json
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "third_freeze_ckm_v1.00.json")
SUF = ["_D", "_E", "_F", "_G", "_H", "_I"]

d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["any"] = d.F | d.A | d.O
d["occ"] = d.O & ~d.F & ~d.A
d["female"] = d.RIAGENDR == 2

# OGTT 权重
frames = []
for s in SUF:
    f = pd.read_sas(os.path.join(RAW, "OGTT" + s + ".XPT"), format="xport")
    frames.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d["w"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0

frames = []
for s in SUF:
    parts = []
    for pref, cols in [("BMX", ["SEQN", "BMXWAIST"]),
                       ("BIOPRO", ["SEQN", "LBXSATSI", "LBXSASSI", "LBXSGTSI"]),
                       ("CBC", ["SEQN", "LBXPLTSI"]),
                       ("TRIGLY", ["SEQN", "LBXTR"]),
                       ("HDL", ["SEQN", "LBDHDD"]),
                       ("MCQ", ["SEQN", "MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]),
                       ("BPQ", ["SEQN", "BPQ020"]),
                       ("DPQ", ["SEQN"] + [f"DPQ0{i}0" for i in range(1, 10)])]:
        p = os.path.join(RAW, f"{pref}{s}.XPT")
        if os.path.exists(p):
            f = pd.read_sas(p, format="xport")
            parts.append(f[[c for c in cols if c in f.columns]])
    if parts:
        m = parts[0]
        for x in parts[1:]:
            m = m.merge(x, on="SEQN", how="outer")
        frames.append(m)
raw = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d = d.merge(raw, on="SEQN", how="left", suffixes=("", "_raw"))


def col(n):
    return d[n] if n in d.columns else pd.Series(np.nan, index=d.index)


d["waist"] = col("BMXWAIST")
d["tg"] = col("LBXTR")
d["hdl"] = col("LBDHDD")
cv = [c for c in ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"] if c in d.columns]
d["cvd"] = d[cv].eq(1).any(axis=1) if cv else False
d["htn"] = (col("BPQ020") == 1) | (d.sbp >= 130)
d["ckd"] = (d.egfr < 60) | (d.uacr >= 30)
d["vhigh"] = (d.egfr < 30) | (d.uacr >= 300)
cut = np.where(d.female, 88, 102)
comp = pd.DataFrame({
    "waist": (d.waist >= cut).where(d.waist.notna()),
    "tg": (d.tg >= 150).where(d.tg.notna()),
    "hdl": (d.hdl < np.where(d.female, 50, 40)).where(d.hdl.notna()),
    "bp": d.htn.astype(float),
    "glu": ((d.LBXGLU >= 100) | (d.F | d.A)).astype(float),
})
d["mets"] = (comp.sum(axis=1, min_count=0) >= 3).astype(float)

for tag, dm in [("before", d.F | d.A), ("after", d["any"])]:
    d["ckm_" + tag] = 0
    d.loc[(d.BMXBMI >= 25) | (d.waist >= cut) | ((d.a1c >= 5.7) & (d.a1c < 6.5)), "ckm_" + tag] = 1
    d.loc[dm | d.htn | d.ckd | (d.tg >= 150) | (d.mets == 1), "ckm_" + tag] = 2
    d.loc[d.vhigh, "ckm_" + tag] = 3
    d.loc[d.cvd, "ckm_" + tag] = 4

out = {}
by = []
for k in range(5):
    s = d[d["ckm_before"] == k]
    by.append({"stage": k, "n": int(len(s)), "M": round(float(s.w.sum() / 1e6), 2),
               "occ_n": int(s.occ.sum()), "occ_M": round(float(s.w[s.occ].sum() / 1e6), 2)})
out["by_stage_ogttw"] = by
up = d[(d["ckm_before"] <= 1) & (d["ckm_after"] == 2)]
out["upstage"] = {"n": int(len(up)), "M": round(float(up.w.sum() / 1e6), 2),
                  "pct_of_01": round(float(up.w.sum() / d[d["ckm_before"] <= 1].w.sum() * 100), 2)}
c2 = d[d["ckm_before"] == 2]
c2d = c2[c2["any"]]
out["ckm2_occult"] = {"M": round(float(c2[c2.occ].w.sum() / 1e6), 2),
                      "share_pct": round(float(c2[c2.occ].w.sum() / c2d.w.sum() * 100), 1)}

s2 = d[(d["ckm_before"] == 2) & d.ev.notna() & d.t10.notna() & (d.w > 0)].copy()
s2["occult"] = s2.occ.astype(int)
s2["visible"] = (s2.F | s2.A).astype(int)
s2["age_c"] = s2.RIDAGEYR - 50
hrs = []
for lab, sub in [("all", s2), ("women", s2[s2.female]), ("men", s2[~s2.female])]:
    cph = CoxPHFitter()
    cph.fit(sub[["t10", "ev", "w", "occult", "visible", "age_c"]],
            duration_col="t10", event_col="ev", weights_col="w", robust=True)
    for v in ["occult", "visible"]:
        hrs.append({"group": lab, "var": v,
                    "hr": round(float(np.exp(cph.params_[v])), 2),
                    "lo": round(float(np.exp(cph.confidence_intervals_.loc[v].iloc[0])), 2),
                    "hi": round(float(np.exp(cph.confidence_intervals_.loc[v].iloc[1])), 2)})
out["hr"] = hrs
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("written", OUT)
