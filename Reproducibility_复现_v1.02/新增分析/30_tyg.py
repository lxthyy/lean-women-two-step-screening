# -*- coding: utf-8 -*-
"""TyG index (v1.02, package-data only; no NHANES XPT required)."""
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

d = pd.read_csv(os.path.join(ROOT, "数据", "ogtt_dataset_v1.00.csv"))
drv = pd.read_csv(os.path.join(ROOT, "数据", "derived_inputs.csv"),
                  usecols=["SEQN", "LBXTR", "WTSOG2YR"])
d = d.merge(drv, on="SEQN", how="left")
d["W"] = d["WTSOG2YR"].astype(float) / 6.0
d = d[d.W > 1e-6].copy()

d["occ"] = (d.ogtt2h >= 200) & (d.LBXGLU < 126) & (d.a1c < 6.5)
d["vis"] = (((d.LBXGLU >= 126) | (d.a1c >= 6.5) | (d.ogtt2h >= 200)) & ~d.occ)
d["grp"] = np.where(d.occ, "occult", np.where(d.vis, "visible", "none"))
d["tyg"] = np.where((d.LBXTR > 0) & (d.LBXGLU > 0),
                    np.log(d.LBXTR * d.LBXGLU / 2.0), np.nan)

print("TyG 可用:", int(d.tyg.notna().sum()))
for g in ["none", "occult", "visible"]:
    s = d[d.grp == g]
    m = s.tyg.notna()
    wmean = np.average(s.tyg[m], weights=s.W[m])
    print(f"  {g:8s} n={len(s):5d}  TyG 加权均值 {wmean:.3f}  "
          f"中位 {s.tyg[m].median():.3f}  ≥8.8 比例 {100*(s.tyg[m]>=8.8).mean():.1f}%")

from lifelines import CoxPHFitter

sub = d[d.tyg.notna() & d.t10.notna() & d.ev.notna()].copy()
sub["w"] = sub.W / sub.W.mean()
m = CoxPHFitter()
m.fit(sub[["t10", "ev", "w", "tyg"]], duration_col="t10", event_col="ev", weights_col="w")
r = m.summary.loc["tyg"]
print(f"\nTyG 每升 1 单位：HR {r['exp(coef)']:.3f} "
      f"({r['exp(coef) lower 95%']:.3f}-{r['exp(coef) upper 95%']:.3f})")
