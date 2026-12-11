# -*- coding: utf-8 -*-
"""Additional file 5：RCS 曲线（2hPG 与 10 年死亡）。"""
import os, sys

sys.stdout.reconfigure(encoding="utf-8")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

NAVY, ORANGE = "#1F4E79", "#D9772B"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10,
                     "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.8, "legend.frameon": False})

PKG = os.path.dirname(os.path.dirname(HERE))  # 包根（相对）
ADD = os.path.join(PKG, "2_Additional_files")
df = pd.read_csv(r"C:\Users\lxddz\AppData\Local\Temp\_eclin_audit\rcs_curve.csv")

fig, ax = plt.subplots(figsize=(4.6, 3.3))
ax.fill_between(df.ogtt2h, df.lo, df.hi, color=NAVY, alpha=0.15, lw=0)
ax.plot(df.ogtt2h, df.hr, color=NAVY, lw=1.8)
ax.axhline(1.0, color="#999999", ls="--", lw=0.8)
ax.axvline(11.1 * 18, color=ORANGE, ls=":", lw=0.9)
ax.set_xlabel("2-hour plasma glucose (mg/dL)")
ax.set_ylabel("Hazard ratio for 10-year mortality")
ax.set_xlim(60, 320); ax.set_ylim(0.5, 2.0)
ax.set_title("Restricted cubic spline, reference 140 mg/dL", loc="left", fontweight="bold", fontsize=9)

fig.tight_layout(pad=0.4)
for ext in ["pdf", "svg", "png"]:
    fig.savefig(os.path.join(ADD, f"Additional_file_5_Figure_S2_RCS.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("Additional file 5 已生成")
