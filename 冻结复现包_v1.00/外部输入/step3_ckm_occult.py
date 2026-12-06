# -*- coding: utf-8 -*-
r"""
step3_ckm_occult.py
核心问题：按现行标准（FPG/HbA1c 定义糖尿病）分 CKM 0–4 期后，
        被分到 0–1 期的人里，藏了多少"仅 2hPG 阳性"的糖尿病？
        他们的共病负担与 10 年死亡风险如何？男女是否不同？
"""
import json
import os

import numpy as np
import pandas as pd

D = os.path.dirname(os.path.abspath(__file__))
SRC = r"c:\Users\lxddz\Desktop\多队列评估\40_糖尿病双轴\ogtt_dataset_v1.00.csv"
RAW = r"C:\Users\lxddz\Desktop\搬家_20261101\04_数据\NHANES_主缓存"
SUF = {"2005-06": "_D", "2007-08": "_E", "2009-10": "_F",
       "2011-12": "_G", "2013-14": "_H", "2015-16": "_I"}


def pull(prefix, cols):
    frames = []
    for cyc, suf in SUF.items():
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
d["dm_visible"] = d.F | d.A                  # 临床能看见的糖尿病（FPG 或 A1c）
d["any"] = d.F | d.A | d.O
d["occult"] = d.O & ~d.dm_visible            # 仅餐后：现行标准看不见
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

print("merge done, n =", len(d))
d["waist"] = d.get("BMXWAIST")
d["tg"] = d.get("LBXTR")
d["alt"] = d.get("LBXSATSI")
d["ast"] = d.get("LBXSASSI")
d["ggt"] = d.get("LBXSGTSI")
d["plt"] = d.get("LBXPLTSI")

cv = [c for c in ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"] if c in d]
d["cvd"] = d[cv].eq(1).any(axis=1) if cv else False
d["htn"] = (d.get("BPQ020") == 1) | (d.sbp >= 130)
d["ckd"] = (d.egfr < 60) | (d.uacr >= 30)
d["vhigh_ckd"] = (d.egfr < 30) | (d.uacr >= 300)

# 代谢综合征
comp = pd.DataFrame({
    "waist": (d.waist >= np.where(d.female, 88, 102)).where(d.waist.notna()),
    "tg": (d.tg >= 150).where(d.tg.notna()),
    "hdl": (d.get("LBDHDD") < np.where(d.female, 50, 40)).where(d.get("LBDHDD").notna()),
    "bp": d.htn.astype(float),
    "glu": ((d.LBXGLU >= 100) | d.dm_visible).astype(float),
})
d["mets"] = (comp.sum(axis=1, min_count=0) >= 3).astype(float)

# 脂肪肝指数 FLI（TG mg/dL, GGT U/L, waist cm）
with np.errstate(all="ignore"):
    y = (0.953 * np.log(d.tg) + 0.139 * d.bmi + 0.718 * np.log(d.ggt)
         + 0.053 * d.waist - 15.745)
d["fli"] = np.where(d.tg.notna() & d.ggt.notna() & d.bmi.notna() & d.waist.notna(),
                    100 / (1 + np.exp(-y)), np.nan)
# FIB-4
with np.errstate(all="ignore"):
    d["fib4"] = (d.age * d.ast) / (d.plt * np.sqrt(d.alt))

# PHQ-9
phq_cols = [c for c in d.columns if c.startswith("DPQ0")]
if len(phq_cols) == 9:
    d["phq9"] = d[phq_cols].sum(axis=1, min_count=8)
    d["depressed"] = (d.phq9 >= 10).astype(float)
else:
    d["depressed"] = np.nan

# ---- 现行 CKM 分期（糖尿病只按 FPG/A1c）----
d["ckm"] = 0
d.loc[(d.bmi >= 25) | (d.waist >= np.where(d.female, 88, 102))
      | ((d.a1c >= 5.7) & (d.a1c < 6.5)), "ckm"] = 1
d.loc[d.dm_visible | d.htn | d.ckd | (d.tg >= 150) | (d.mets == 1), "ckm"] = 2
d.loc[d.vhigh_ckd, "ckm"] = 3
d.loc[d.cvd, "ckm"] = 4

out = {}


def wmean(x, w):
    m = x.notna()
    return float(np.average(x[m], weights=w[m])) if m.sum() else np.nan


def block(mask, label):
    s = d[mask]
    if len(s) == 0:
        return None
    return {
        "label": label, "n": int(len(s)),
        "millions": round(float(s.w.sum()) / 1e6, 2),
        "mean_age": round(wmean(s.age, s.w), 1),
        "occult_pct": round(float(s.w[s.occult].sum() / s.w.sum() * 100), 1),
        "occult_millions": round(float(s.w[s.occult].sum()) / 1e6, 2),
        "fib4_mean": round(wmean(s.fib4, s.w), 2) if wmean(s.fib4, s.w) == wmean(s.fib4, s.w) else None,
        "fib4_ge2_67_pct": round(float(s.w[(s.fib4 >= 2.67)].sum() / s.w[s.fib4.notna()].sum() * 100), 1),
        "fli_ge60_pct": round(float(s.w[(s.fli >= 60)].sum() / s.w[s.fli.notna()].sum() * 100), 1),
        "ckd_pct": round(float(s.w[s.ckd].sum() / s.w.sum() * 100), 1),
        "cvd_pct": round(float(s.w[s.cvd].sum() / s.w.sum() * 100), 1),
        "depressed_pct": round(float(s.w[(s.depressed == 1)].sum() / s.w[s.depressed.notna()].sum() * 100), 1)
        if s.depressed.notna().any() else None,
        "death10_pct": round(float(s.w[s.ev == 1].sum() / s.w.sum() * 100), 1) if s.ev.notna().any() else None,
    }


rows = []
rows.append(block(d.ckm == 0, "CKM 0"))
rows.append(block(d.ckm == 1, "CKM 1"))
rows.append(block((d.ckm == 0) | (d.ckm == 1), "CKM 0-1"))
rows.append(block(d.ckm == 2, "CKM 2"))
rows.append(block(d.ckm == 3, "CKM 3"))
rows.append(block(d.ckm == 4, "CKM 4"))
out["by_stage"] = rows
print("\n=== 现行 CKM 分期下的隐匿餐后糖尿病 ===")
print(pd.DataFrame(rows).to_string(index=False))

# 0-1 期里：occult vs 无任何血糖异常
lo = (d.ckm <= 1)
nodys = ~d["any"]
rows2 = [block(lo & d.occult, "CKM0-1 & occult"),
         block(lo & nodys, "CKM0-1 & no dysglycemia"),
         block(lo & d.occult & d.female, "CKM0-1 & occult & women"),
         block(lo & d.occult & ~d.female, "CKM0-1 & occult & men")]
out["occult_within_low_stage"] = rows2
print("\n=== 0-1 期内部：隐匿餐后 vs 无血糖异常 ===")
print(pd.DataFrame(rows2).to_string(index=False))

# 2 期内部：隐匿 vs 可见糖尿病 vs 无血糖异常
m2 = (d.ckm == 2)
rows3 = [block(m2 & d.occult, "CKM2 & occult"),
         block(m2 & d.dm_visible, "CKM2 & visible diabetes"),
         block(m2 & nodys, "CKM2 & no dysglycemia"),
         block(m2 & d.occult & d.female, "CKM2 & occult & women"),
         block(m2 & d.occult & ~d.female, "CKM2 & occult & men"),
         block(m2 & d.dm_visible & d.female, "CKM2 & visible & women"),
         block(m2 & d.dm_visible & ~d.female, "CKM2 & visible & men")]
out["within_stage2"] = rows3
print("\n=== 2 期内部：隐匿 vs 可见糖尿病 vs 无血糖异常 ===")
print(pd.DataFrame(rows3).to_string(index=False))

json.dump(out, open(os.path.join(D, "step3_ckm_occult.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

# ---- 2 期内部：年龄校正死亡 HR（coxw：无惩罚加权 Cox）----
import sys
sys.path.insert(0, D)
from coxw import cox_w  # noqa: E402

s2 = d[(d.ckm == 2) & d.ev.notna() & d.t10.notna()].copy()
s2["occult_f"] = s2.occult.astype(float)
s2["visible_f"] = s2.dm_visible.astype(float)
s2["age_c"] = s2.age - 50
hrs = {}
for lab, sub in [("all", s2), ("women", s2[s2.female]), ("men", s2[~s2.female])]:
    r = cox_w(np.column_stack([sub.occult_f, sub.visible_f, sub.age_c]),
              sub.t10, sub.ev, sub.w)
    b, s = r["beta"], r["se"]
    hrs[lab] = {"n": int(len(sub)), "events": r["events"],
                "occult": [round(float(np.exp(b[0])), 2),
                           round(float(np.exp(b[0] - 1.96 * s[0])), 2),
                           round(float(np.exp(b[0] + 1.96 * s[0])), 2)],
                "visible": [round(float(np.exp(b[1])), 2),
                            round(float(np.exp(b[1] - 1.96 * s[1])), 2),
                            round(float(np.exp(b[1] + 1.96 * s[1])), 2)]}
out["stage2_age_adjusted_hr"] = hrs
json.dump(out, open(os.path.join(D, "step3_ckm_occult.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\n=== 2 期内部：年龄校正死亡 HR（参照=同阶段无血糖异常）===")
print(json.dumps(hrs, ensure_ascii=False, indent=1))
print("\nwritten step3_ckm_occult.json")

