# -*- coding: utf-8 -*-
"""补强 1：TyG 指数（漏诊者是否代谢风险更高）。"""
import os, sys, warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
P = os.environ.get("REPRO_ROOT", r"C:\Users\lxddz\Desktop\科研稿件总库\12_糖尿病_瘦型女性\31_瘦型女性_eClin\复现总包_v1.00")
X = os.path.join(P, "99_外部数据", "nhanes_主缓存_286XPT")
d = pd.read_csv(os.path.join(P, "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))

# 体重
fr = [pd.read_sas(os.path.join(X, "OGTT_" + c + ".XPT"), format="xport")[["SEQN", "WTSOG2YR"]]
      for c in ["D", "E", "F", "G", "H", "I"]]
og = pd.concat(fr, ignore_index=True).drop_duplicates("SEQN")
d["W"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0
d = d[d.W > 1e-6].copy()

# TG
tr = []
for c in ["D", "E", "F", "G", "H", "I"]:
    f = pd.read_sas(os.path.join(X, f"TRIGLY_{c}.XPT"), format="xport")
    f.columns = [x.upper() for x in f.columns]
    tr.append(f[["SEQN", "LBXTR"]])
tg = pd.concat(tr, ignore_index=True).drop_duplicates("SEQN")
d = d.merge(tg, on="SEQN", how="left")

d["occ"] = (d.ogtt2h >= 200) & (d.LBXGLU < 126) & (d.a1c < 6.5)
d["vis"] = (((d.LBXGLU >= 126) | (d.a1c >= 6.5) | (d.ogtt2h >= 200)) & ~d.occ)
d["grp"] = np.where(d.occ, "occult", np.where(d.vis, "visible", "none"))

# TyG = ln[TG(mg/dL) × FPG(mg/dL)/2]
d["tyg"] = np.where((d.LBXTR > 0) & (d.LBXGLU > 0),
                    np.log(d.LBXTR * d.LBXGLU / 2.0), np.nan)

print("TyG 可用:", int(d.tyg.notna().sum()))
for g in ["none", "occult", "visible"]:
    s = d[d.grp == g]
    m = s.tyg.notna()
    wmean = np.average(s.tyg[m], weights=s.W[m])
    print(f"  {g:8s} n={len(s):5d}  TyG 加权均值 {wmean:.3f}  "
          f"中位 {s.tyg[m].median():.3f}  ≥8.8 比例 {100*(s.tyg[m]>=8.8).mean():.1f}%")

# TyG 与死亡的粗关联（加权，仅提示）
from lifelines import CoxPHFitter
sub = d[d.tyg.notna() & d.t10.notna() & d.ev.notna()].copy()
sub["occ"] = sub.occ.astype(float)
sub["vis"] = sub.vis.astype(float)
sub["w"] = sub.W / sub.W.mean()
m = CoxPHFitter()
m.fit(sub[["t10", "ev", "w", "tyg"]], duration_col="t10", event_col="ev", weights_col="w")
r = m.summary.loc["tyg"]
print(f"\nTyG 每升 1 单位：HR {r['exp(coef)']:.3f} ({r['exp(coef) lower 95%']:.3f}-{r['exp(coef) upper 95%']:.3f})")
