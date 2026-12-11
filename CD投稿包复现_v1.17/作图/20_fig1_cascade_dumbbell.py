# -*- coding: utf-8 -*-
"""Figure 1：级联闭合 + 行距放宽（v1.16）。路径按脚本位置推导，不写死版本号。"""
import os, sys, warnings

warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

sys.stdout.reconfigure(encoding="utf-8")
NAVY, ORANGE, GREY = "#1F4E79", "#D9772B", "#7F7F7F"
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "DejaVu Sans", "font.size": 10.5,
    "axes.titlesize": 11, "axes.labelsize": 10.5,
    "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "legend.frameon": False,
})

HERE = os.path.dirname(os.path.abspath(__file__))          # .../Reproducibility_复现/作图
PKG = os.path.dirname(os.path.dirname(HERE))               # .../包根
FIG = os.path.join(PKG, "1_Figures")

fig, axes = plt.subplots(1, 2, figsize=(6.7, 4.3))

# ---------------- A ----------------
ax = axes[0]
ax.set_xlim(0, 10); ax.set_ylim(0, 13); ax.axis("off")
ax.set_title("A  Screening cascade", loc="left", fontweight="bold")

STEPS = [
    (11.6, "Eligible adults", "10686", False),
    (9.2, "Valid OGTT weight", "10682  (−4 without weight)", False),
    (6.8, "First-step tests", "detected 603  |  negative 10079", False),
    (4.4, "2-hour glucose measured", "in first-step-negative adults", False),
    (1.8, "Invisible to both tests", "382 (39.4%)  |  no diabetes 9697", True),
]
ax.plot([0.55, 0.55], [11.6, 1.8], color="#BBBBBB", lw=1.2, zorder=1)
for y, title, val, hot in STEPS:
    ax.scatter([0.55], [y], s=65, color=ORANGE if hot else NAVY, zorder=3)
    ax.text(1.15, y + 0.40, title, ha="left", va="center", fontsize=9.8,
            fontweight="bold", color=ORANGE if hot else "black")
    ax.text(1.15, y - 0.42, val, ha="left", va="center", fontsize=8.8,
            color=ORANGE if hot else "#333333")

# ---------------- B ----------------
ax = axes[1]
rows = [("All undiagnosed (n=985)", 50.0, 71.0),
        ("BMI <25", 25.3, 70.4),
        ("2hPG ≥11.1 mmol/L", 34.6, 54.2)]
for i, (lab, wv, mv) in enumerate(rows):
    y = 2 - i
    ax.plot([wv, mv], [y, y], color=GREY, lw=2.0, zorder=1, solid_capstyle="round")
    ax.scatter([wv], [y], s=50, color=ORANGE, zorder=3)
    ax.scatter([mv], [y], s=50, color=NAVY, zorder=3)
    ax.text(wv - 2, y + 0.18, f"{wv:.1f}", ha="right", va="bottom", fontsize=9, color=ORANGE)
    ax.text(mv + 2, y + 0.18, f"{mv:.1f}", ha="left", va="bottom", fontsize=9, color=NAVY)
    ax.text((wv + mv) / 2, y - 0.22, f"Δ {mv - wv:+.1f} pp", ha="center", va="top",
            fontsize=8, color="#333333")
ax.set_yticks([2, 1, 0]); ax.set_yticklabels([r[0] for r in rows], fontsize=8.5)
ax.set_xlim(10, 100); ax.set_ylim(-0.80, 2.85)
ax.set_xlabel("Detected by first-step tests, %")
ax.set_title("B  Sex gap by denominator", loc="left", fontweight="bold")
ax.grid(axis="x", color="#E5E5E5", lw=0.6)
ax.set_axisbelow(True)

fig.tight_layout(pad=0.6)
for ext in ["pdf", "svg", "png"]:
    fig.savefig(os.path.join(FIG, f"Figure_1.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)

im = Image.open(os.path.join(FIG, "Figure_1.png")).convert("RGB")
im.save(os.path.join(FIG, "Figure_1.tif"), format="TIFF", compression="tiff_lzw", dpi=(600, 600))
print("Figure 1 v1.16:", im.size)
