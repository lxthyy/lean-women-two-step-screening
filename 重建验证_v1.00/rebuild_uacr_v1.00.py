# -*- coding: utf-8 -*-
r"""从 ALB_CR 原始 XPT 重建 UACR，与冻结 CSV 逐人比对"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
CSV = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
OUT = os.path.join(HERE, "rebuild_uacr_v1.00.json")

frames = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(os.path.join(RAW, "ALB_CR" + s + ".XPT"), format="xport")
    keep = [c for c in ["SEQN", "URXUMA", "URXUCR", "URDACT"] if c in f.columns]
    f = f[keep].copy()
    f["cycle"] = s
    frames.append(f)
alb = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
if "URDACT" in alb.columns:
    calc = np.where(alb.URDACT.notna(), alb.URDACT, alb.URXUMA / alb.URXUCR * 100)
else:
    calc = alb.URXUMA / alb.URXUCR * 100
alb["uacr_calc"] = calc

d = pd.read_csv(CSV)
cmp = d[["SEQN", "uacr"]].merge(alb[["SEQN", "uacr_calc"]], on="SEQN", how="left")
x = pd.to_numeric(cmp.uacr, errors="coerce")
y = pd.to_numeric(cmp.uacr_calc, errors="coerce")
m = x.notna() & y.notna()
diff = (x[m] - y[m]).abs()
res = {"n_csv": int(len(d)), "n_uacr_csv": int(x.notna().sum()), "n_matched": int(m.sum()),
       "n_diff": int((diff > 1e-6).sum()), "max_abs_diff": float(diff.max()) if len(diff) else None}
json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(res, ensure_ascii=False, indent=1))
print("written", OUT)
