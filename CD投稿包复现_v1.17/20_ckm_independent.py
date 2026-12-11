# -*- coding: utf-8 -*-
"""CKM 分期（实现 A，未校正 eGFR）
自包含版本：所有输入来自本目录 ./数据/，不依赖任何绝对路径。
"""
import os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "数据", "ogtt_dataset_v1.00.csv")
DERIVED = os.path.join(HERE, "数据", "derived_inputs.csv")

if not os.path.exists(DATA):
    sys.exit(f"找不到冻结数据：{DATA}")
if not os.path.exists(DERIVED):
    sys.exit(f"找不到派生输入：{DERIVED}")

d = pd.read_csv(DATA)
drv = pd.read_csv(DERIVED)
d = d.merge(drv, on="SEQN", how="left")

# --- 分组 ---
fp = d.LBXGLU >= 126
a1c_hi = d.a1c >= 6.5
two = d.ogtt2h >= 200
d["occ"] = two & ~fp & ~a1c_hi
d["vis"] = (fp | a1c_hi | two) & ~d.occ
d["grp"] = np.where(d.occ, "occult", np.where(d.vis, "visible", "none"))
d["diabetes"] = fp | a1c_hi

# --- CKM 组分 ---
sex_cut = np.where(d.RIAGENDR == 2, 88, 102)
waist_hi = (d.BMXWAIST >= sex_cut)
tg_hi = (d.LBXTR >= 150)
hdl_lo = (d.LBDHDD < np.where(d.RIAGENDR == 2, 50, 40))
bp_hi = (d.BPQ020 == 1) | (d.sbp >= 130)
glu_hi = (d.LBXGLU >= 100) | d.diabetes
cvd = d[["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]].eq(1).any(axis=1)

comp = pd.concat([waist_hi, tg_hi, hdl_lo, bp_hi, glu_hi], axis=1).sum(axis=1, min_count=0)
mets = comp >= 3

ckd = (d.egfr < 60) | (d.uacr >= 30)
vhigh = (d.egfr < 30) | (d.uacr >= 300)
adipo = (d.BMXBMI >= 25) | waist_hi | ((d.a1c >= 5.7) & (d.a1c < 6.5))

stage = np.zeros(len(d), dtype=int)
stage = np.where(adipo, 1, stage)
stage = np.where(d.diabetes | bp_hi | ckd | tg_hi | mets, 2, stage)
stage = np.where(vhigh, 3, stage)
stage = np.where(cvd, 4, stage)
d["stage"] = stage

# --- 权重 ---
d["w"] = d.WTSOG2YR.astype(float) / 6.0
d = d[d.w > 1e-6]

print("=== 独立重建：CKM 分期人数（未加权）===")
for g in ["none", "occult", "visible"]:
    s = d[d.grp == g]
    cnt = [int((s.stage == k).sum()) for k in range(5)]
    print(f"  {g:8s} n={len(s):5d}  " + " / ".join(str(x) for x in cnt) + f"   ≥2 = {sum(cnt[2:])}")

print("\n=== ≥2 比例 ===")
for g in ["none", "occult", "visible"]:
    s = d[d.grp == g]
    unw = 100 * (s.stage >= 2).mean()
    wtd = 100 * (s.w * (s.stage >= 2)).sum() / s.w.sum()
    print(f"  {g:8s} 未加权 {unw:.1f}%   加权 {wtd:.1f}%")

print("\n=== CKM2 内 occult vs visible（年龄校正，加权）===")
s2 = d[(d.stage == 2) & d.grp.isin(["occult", "visible"])].dropna(subset=["t10", "ev", "w", "RIDAGEYR"])
s2 = s2[s2.ev.notna() & s2.t10.notna()]
try:
    from lifelines import CoxPHFitter
    x = s2[["t10", "ev", "occ", "RIDAGEYR", "w"]].copy()
    x["occ"] = x.occ.astype(float)
    x["w"] = x.w / x.w.mean()
    m = CoxPHFitter()
    m.fit(x, duration_col="t10", event_col="ev", weights_col="w")
    r = m.summary.loc["occ"]
    print(f"  n={len(x)} events={int(x.ev.sum())}  HR {r['exp(coef)']:.3f} "
          f"({r['exp(coef) lower 95%']:.3f}-{r['exp(coef) upper 95%']:.3f})")
    print(f"  occult n={int(x.occ.sum())} 死亡={int(x.loc[x.occ==1,'ev'].sum())}  "
          f"visible n={int((1-x.occ).sum())} 死亡={int(x.loc[x.occ==0,'ev'].sum())}")
except Exception as e:
    print("  lifelines 失败:", e)
