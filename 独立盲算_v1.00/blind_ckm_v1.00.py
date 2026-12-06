# -*- coding: utf-8 -*-
r"""
blind_ckm_v1.00.py — CKM 层独立盲算（不 import 旧脚本、不读旧 JSON）
只读：冻结 CSV + 本机 NHANES 主缓存原始模块
输出：blind_ckm_v1.00.json + PASS/FAIL 表
"""
import json
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "blind_ckm_v1.00.json")
SUF = ["_D", "_E", "_F", "_G", "_H", "_I"]

d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["any"] = d.F | d.A | d.O
d["occ"] = d.O & ~d.F & ~d.A
d["female"] = d.RIAGENDR == 2


def pull(prefix, cols):
    frames = []
    for suf in SUF:
        p = os.path.join(RAW, f"{prefix}{suf}.xpt")
        if not os.path.exists(p):
            continue
        f = pd.read_sas(p, format="xport")
        keep = [c for c in cols if c in f.columns]
        if "SEQN" in keep and len(keep) > 1:
            frames.append(f[keep])
    return pd.concat(frames, ignore_index=True) if frames else None


for pref, cols in [("BMX", ["SEQN", "BMXWAIST"]),
                   ("BIOPRO", ["SEQN", "LBXSATSI", "LBXSASSI", "LBXSGTSI"]),
                   ("CBC", ["SEQN", "LBXPLTSI"]),
                   ("TRIGLY", ["SEQN", "LBXTR"]),
                   ("HDL", ["SEQN", "LBDHDD"]),
                   ("MCQ", ["SEQN", "MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]),
                   ("BPQ", ["SEQN", "BPQ020"]),
                   ("DPQ", ["SEQN"] + [f"DPQ0{i}0" for i in range(1, 10)])]:
    t = pull(pref, cols)
    if t is not None:
        d = d.merge(t.drop_duplicates("SEQN"), on="SEQN", how="left")


def col(name):
    return d[name] if name in d.columns else pd.Series(np.nan, index=d.index)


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

checks = []


def chk(name, calc, exp, tol=0.06):
    try:
        ok = abs(float(calc) - float(exp)) <= tol
    except (TypeError, ValueError):
        ok = str(calc) == str(exp)
    checks.append({"name": name, "calc": calc, "exp": exp, "ok": bool(ok)})


for k in range(5):
    s = d[d["ckm_before"] == k]
    chk("CKM%d M before" % k, round(float(s.w.sum() / 1e6), 2),
        {0: 29.60, 1: 46.63, 2: 89.81, 3: 1.38, 4: 12.44}[k], 0.03)

up = d[(d["ckm_before"] <= 1) & (d["ckm_after"] == 2)]
chk("upstage n", len(up), 41, 0)
chk("upstage M", round(float(up.w.sum() / 1e6), 2), 0.63, 0.02)
chk("upstage pct 0-1", round(float(up.w.sum() / d[d["ckm_before"] <= 1].w.sum() * 100), 2), 0.83, 0.02)

c2 = d[d["ckm_before"] == 2]
c2d = c2[c2["any"]]
chk("CKM2 occult M", round(float(c2[c2.occ].w.sum() / 1e6), 2), 3.16, 0.02)
chk("CKM2 occult share", round(float(c2[c2.occ].w.sum() / c2d.w.sum() * 100), 1), 34.1, 0.1)

# 加权 Cox（lifelines，weights_col）
s2 = d[(d["ckm_before"] == 2) & d.ev.notna() & d.t10.notna()].copy()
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

for h in hrs:
    if h["group"] == "all":
        chk("HR all %s" % h["var"], h["hr"], 1.63 if h["var"] == "occult" else 1.92, 0.03)

out = {"meta": {"n": int(len(d))}, "checks": checks, "hrs": hrs,
       "summary": {"total": len(checks), "pass": sum(1 for c in checks if c["ok"]),
                   "fail": sum(1 for c in checks if not c["ok"])}}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for c in checks:
    print(("PASS " if c["ok"] else "FAIL ") + "%-28s calc=%-8s exp=%s" % (c["name"], c["calc"], c["exp"]))
print("HRS", json.dumps(hrs, ensure_ascii=False))
print("SUMMARY", out["summary"])
print("written", OUT)
