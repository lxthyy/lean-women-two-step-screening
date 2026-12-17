# -*- coding: utf-8 -*-
"""13_build_rcs_input.py — build the RCS/C-index input (n=9752 PIR-drop sample)
from packaged files only. Output: 输入/rcs_input.csv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

HERE = os.path.dirname(os.path.abspath(__file__))

svy = pd.read_csv(os.path.join(HERE, "输入", "svy_pir_drop.csv"))
og = pd.read_csv(os.path.join(HERE, "数据", "ogtt_dataset_v1.00.csv"),
                 usecols=["SEQN", "ogtt2h", "LBXGLU", "a1c"])
drv = pd.read_csv(os.path.join(HERE, "数据", "derived_inputs.csv"),
                  usecols=["SEQN", "WTSOG2YR"])
x = svy.merge(og, on="SEQN", how="left").merge(drv, on="SEQN", how="left")
x["W"] = x["WTSOG2YR"].astype(float) / 6.0
x["occ"] = x["occult"]
x["vis"] = x["visible"]
cols = ["SEQN", "t10", "ev", "W", "SDMVSTRA", "SDMVPSU", "ogtt2h", "LBXGLU", "a1c",
        "occ", "vis", "RIDAGEYR", "female", "black", "mex", "othhisp", "othrace",
        "college", "pir", "former", "current"]
x[cols].to_csv(os.path.join(HERE, "输入", "rcs_input.csv"), index=False)
print(f"rcs_input: n={len(x)}  deaths={int(x.ev.sum())}  (PIR<0.06 sensitivity sample)")
