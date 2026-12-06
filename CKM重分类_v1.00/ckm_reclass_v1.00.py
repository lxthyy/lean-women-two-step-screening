# -*- coding: utf-8 -*-
r"""
ckm_reclass_v1.00.py
目的：在冻结数据上，回答“把 2hPG 纳入糖尿病定义后，CKM 分期会重分类多少人”。

- 现行分期（before）：糖尿病只按 FPG>=126 或 HbA1c>=6.5（与 step3 一致）
- 新分期（after）：糖尿病按 FPG>=126 或 HbA1c>=6.5 或 2hPG>=200

只读冻结 CSV + 本机 NHANES 主缓存；不改冻结数据、不改稿。
输出：ckm_reclass_v1.00.json
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "ckm_reclass_v1.00.json")
SUF = {"2005-06": "_D", "2007-08": "_E", "2009-10": "_F",
       "2011-12": "_G", "2013-14": "_H", "2015-16": "_I"}


def pull(prefix, cols):
    frames = []
    for suf in SUF.values():
        p = os.path.join(RAW, f"{prefix}{suf}.xpt")
        if not os.path.exists(p):
            continue
        f = pd.read_sas(p, format="xport")
        keep = [c for c in cols if c in f.columns]
        if "SEQN" in keep and len(keep) > 1:
            frames.append(f[keep].copy())
    return pd.concat(frames, ignore_index=True) if frames else None


d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["dm_visible"] = d.F | d.A
d["any"] = d.F | d.A | d.O
d["occult"] = d.O & ~d.dm_visible
d["female"] = d.RIAGENDR == 2
d["age"] = d.RIDAGEYR
d["bmi"] = d.BMXBMI

for pref, cols in [("BMX", ["SEQN", "BMXWAIST"]),
                   ("BIOPRO", ["SEQN", "LBXSATSI", "LBXSASSI", "LBXSGTSI"]),
                   ("CBC", ["SEQN", "LBXPLTSI"]),
                   ("TRIGLY", ["SEQN", "LBXTR"]),
                   ("HDL", ["SEQN", "LBDHDD"]),
                   ("TCHOL", ["SEQN", "LBXTC"]),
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
d["alt"] = col("LBXSATSI")
d["ast"] = col("LBXSASSI")
d["ggt"] = col("LBXSGTSI")
d["plt"] = col("LBXPLTSI")
d["hdl"] = col("LBDHDD")

cv = [c for c in ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"] if c in d.columns]
d["cvd"] = d[cv].eq(1).any(axis=1) if cv else False
bpq = col("BPQ020")
d["htn"] = (bpq == 1) | (d.sbp >= 130)
d["ckd"] = (d.egfr < 60) | (d.uacr >= 30)
d["vhigh_ckd"] = (d.egfr < 30) | (d.uacr >= 300)

waist_cut = np.where(d.female, 88, 102)
comp = pd.DataFrame({
    "waist": (d.waist >= waist_cut).where(d.waist.notna()),
    "tg": (d.tg >= 150).where(d.tg.notna()),
    "hdl": (d.hdl < np.where(d.female, 50, 40)).where(d.hdl.notna()),
    "bp": d.htn.astype(float),
    "glu": ((d.LBXGLU >= 100) | d.dm_visible).astype(float),
})
d["mets"] = (comp.sum(axis=1, min_count=0) >= 3).astype(float)

# 现行 CKM 分期
d["ckm_before"] = 0
d.loc[(d.bmi >= 25) | (d.waist >= waist_cut) | ((d.a1c >= 5.7) & (d.a1c < 6.5)), "ckm_before"] = 1
d.loc[d.dm_visible | d.htn | d.ckd | (d.tg >= 150) | (d.mets == 1), "ckm_before"] = 2
d.loc[d.vhigh_ckd, "ckm_before"] = 3
d.loc[d.cvd, "ckm_before"] = 4

# 新 CKM 分期：2hPG 纳入糖尿病定义
d["ckm_after"] = 0
d.loc[(d.bmi >= 25) | (d.waist >= waist_cut) | ((d.a1c >= 5.7) & (d.a1c < 6.5)), "ckm_after"] = 1
d.loc[d["any"] | d.htn | d.ckd | (d.tg >= 150) | (d.mets == 1), "ckm_after"] = 2
d.loc[d.vhigh_ckd, "ckm_after"] = 3
d.loc[d.cvd, "ckm_after"] = 4

out = {"meta": {"src": SRC, "n": int(len(d)), "dysglycaemia_n": int(d["any"].sum()),
                "occult_n": int(d["occult"].sum())}}


def stage_block(k):
    s = d[d.ckm_before == k]
    return {"stage": k, "n": int(len(s)), "millions": round(float(s.w.sum()) / 1e6, 2),
            "occult_n": int(s.occult.sum()), "occult_millions": round(float(s.w[s.occult].sum()) / 1e6, 2)}


def stage_block_after(k):
    s = d[d.ckm_after == k]
    return {"stage": k, "n": int(len(s)), "millions": round(float(s.w.sum()) / 1e6, 2),
            "occult_n": int(s.occult.sum()), "occult_millions": round(float(s.w[s.occult].sum()) / 1e6, 2)}


out["by_stage_before"] = [stage_block(k) for k in range(5)]
out["by_stage_after"] = [stage_block_after(k) for k in range(5)]

# 转移矩阵（加权人口，百万）
trans = []
for a in range(5):
    for b in range(5):
        s = d[(d.ckm_before == a) & (d.ckm_after == b)]
        if len(s) == 0:
            continue
        trans.append({"from": a, "to": b, "n": int(len(s)),
                      "millions": round(float(s.w.sum()) / 1e6, 2)})
out["transition"] = trans

up = d[(d.ckm_before <= 1) & (d.ckm_after == 2)]
out["upstage"] = {
    "n": int(len(up)),
    "millions": round(float(up.w.sum()) / 1e6, 2),
    "pct_of_stage01": round(float(up.w.sum() / d[d.ckm_before <= 1].w.sum() * 100), 2),
    "pct_of_stage2_after": round(float(up.w.sum() / d[d.ckm_after == 2].w.sum() * 100), 2),
    "women_millions": round(float(up[up.female].w.sum()) / 1e6, 2),
    "men_millions": round(float(up[~up.female].w.sum()) / 1e6, 2),
}

occ = d[d.occult]
c2 = d[d.ckm_before == 2]
c2_dys = c2[c2["any"]]
out["occult"] = {
    "n": int(len(occ)),
    "millions": round(float(occ.w.sum()) / 1e6, 2),
    "share_of_all_dysglycaemia_pct": round(float(occ.w.sum() / d[d["any"]].w.sum() * 100), 2),
    "in_stage2_millions": round(float(occ[occ.ckm_before == 2].w.sum()) / 1e6, 2),
    "share_of_stage2_dysglycaemia_pct": round(float(occ[occ.ckm_before == 2].w.sum() / c2_dys.w.sum() * 100), 2),
    "women_millions": round(float(occ[occ.female].w.sum()) / 1e6, 2),
    "men_millions": round(float(occ[~occ.female].w.sum()) / 1e6, 2),
}

# 质控：与冻结 step3 JSON 的 by_stage 对照
frozen = json.load(open(os.path.join(HERE, "..", "冻结复现包_v1.00", "外部输入", "step3_ckm_occult.json"),
                        encoding="utf-8"))
fz = {r["label"]: r["millions"] for r in frozen["by_stage"]}
qc = []
for r in out["by_stage_before"]:
    lab = "CKM %d" % r["stage"]
    if lab in fz:
        qc.append({"stage": lab, "calc_millions": r["millions"], "frozen_millions": fz[lab],
                   "match": abs(r["millions"] - fz[lab]) <= 0.02})
out["qc_vs_frozen_step3"] = qc

json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("\nwritten", OUT)
