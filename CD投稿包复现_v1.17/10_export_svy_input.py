# -*- coding: utf-8 -*-
"""10_export_svy_input.py — v1.01 导出（PIR 保留、教育缺失剔除、三套样本）。"""
import os, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "数据", "ogtt_dataset_v1.00.csv")
DERIVED = os.path.join(HERE, "数据", "derived_inputs.csv")
OUTDIR = os.path.join(HERE, "输入")
os.makedirs(OUTDIR, exist_ok=True)

if not os.path.exists(DATA):
    sys.exit(f"找不到冻结数据：{DATA}")

d = pd.read_csv(DATA)
drv = pd.read_csv(DERIVED)
d = d.merge(drv, on="SEQN", how="left")

d["occult"] = ((d.ogtt2h >= 200) & (d.LBXGLU < 126) & (d.a1c < 6.5)).astype(float)
d["visible"] = ((((d.LBXGLU >= 126) | (d.a1c >= 6.5) | (d.ogtt2h >= 200)) & (d.occult == 0))).astype(float)
d["female"] = (d.RIAGENDR == 2).astype(float)
for k, v in [("black", 4), ("mex", 1), ("othhisp", 2), ("othrace", 5)]:
    d[k] = (d.RIDRETH1 == v).astype(float)
d["former"] = np.where(d.SMQ020.eq(1) & d.SMQ040.eq(3), 1.0, 0.0)
d["current"] = np.where(d.SMQ020.eq(1) & d.SMQ040.isin([1, 2]), 1.0, 0.0)
d["college"] = d.edu_college            # 缺失保持 NaN → dropna 剔除
d["loguacr"] = np.log(d.uacr.clip(lower=1))

# --- 2005–2006 肌酐 CDC 校正 → 重算 eGFR（CKD-EPI 2021）---
# CDC BIOPRO_D: standard creatinine = -0.016 + 0.978 * released value
# 2007 起发布值已标准化（BIOPRO_E）/IDMS（2008+），不再校正。
m0506 = d.cycle.astype(str).eq("2005-06")
scr_cal = d.scr.astype(float).copy()
scr_cal[m0506] = -0.016 + 0.978 * scr_cal[m0506]
_kk = np.where(d.RIAGENDR == 2, 0.7, 0.9)
_aa = np.where(d.RIAGENDR == 2, -0.241, -0.302)
d["egfr_cal"] = (142 * np.minimum(scr_cal / _kk, 1) ** _aa
                 * np.maximum(scr_cal / _kk, 1) ** -1.2
                 * 0.9938 ** d.RIDAGEYR.astype(float)
                 * np.where(d.RIAGENDR == 2, 1.012, 1.0))
d["logegfr"] = np.log(d.egfr_cal.clip(lower=5))
# 权重必须无条件重算为 WTSOG2YR/6（冻结集自带的 w 列是 SAF，不可用）
d["w"] = d.WTSOG2YR.astype(float) / 6.0

# 只保留权重、随访、分组有效的行（10,675）
base = d[d.ev.notna() & d.t10.notna() & d.w.notna() & (d.w > 1e-6) &
         d.RIDAGEYR.notna() & d.female.notna() & d.occult.notna()].copy()
print(f"基础可分析集: {len(base)}")

# A) 全样本（仅年龄+性别）
base[["SEQN", "t10", "ev", "w", "SDMVSTRA", "SDMVPSU", "RIDAGEYR", "female", "occult", "visible"]] \
    .to_csv(os.path.join(OUTDIR, "svy_full.csv"), index=False)

# B) 主模型样本：吸烟已知 + PIR 保留 + 教育非缺失
m = base[base.SMQ020.isin([1, 2])].copy()
m["pir"] = m.PIR_RAW
cols = ["SEQN", "t10", "ev", "w", "SDMVSTRA", "SDMVPSU", "RIDAGEYR", "female", "black",
        "mex", "othhisp", "othrace", "college", "pir", "former", "current",
        "BMXBMI", "sbp", "loguacr", "logegfr", "occult", "visible"]
main = m[cols].dropna(subset=["RIDAGEYR", "female", "black", "mex", "othhisp", "othrace",
                              "college", "pir", "former", "current"])
main.to_csv(os.path.join(OUTDIR, "svy_main.csv"), index=False)
print(f"主模型样本: {len(main)}  事件 {int(main.ev.sum())}  occult {int(main.occult.sum())}")

# C) 敏感性：PIR<0.06 置缺失
s = m.copy()
s.loc[s.PIR_RAW < 0.06, "PIR_RAW"] = np.nan
s["pir"] = s.PIR_RAW
sens = s[cols].dropna(subset=["RIDAGEYR", "female", "black", "mex", "othhisp", "othrace",
                              "college", "pir", "former", "current"])
sens.to_csv(os.path.join(OUTDIR, "svy_pir_drop.csv"), index=False)
print(f"PIR置缺样本: {len(sens)}  事件 {int(sens.ev.sum())}")

# D) 洗脱（基于主模型样本）
w = main[main.t10 > 24].copy()
w["t10"] = w.t10 - 24
w.to_csv(os.path.join(OUTDIR, "svy_washout.csv"), index=False)
print(f"洗脱样本: {len(w)}  事件 {int(w.ev.sum())}")
