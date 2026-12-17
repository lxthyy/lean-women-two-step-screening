# -*- coding: utf-8 -*-
"""GA 重画：把 HR 1.59 vs 1.50 改为 HRs 1.59 / 1.50, both vs no diabetes。"""
import os, sys

sys.stdout.reconfigure(encoding="utf-8")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from PIL import Image

NAVY, ORANGE, GREY = "#1F4E79", "#D9772B", "#7F7F7F"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"})

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "输出")
os.makedirs(FIG, exist_ok=True)

fig = plt.figure(figsize=(9.19, 3.0), dpi=300)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 30); ax.set_ylim(0, 10); ax.axis("off")

ax.text(15, 9.35, "Two-step screening misses 4 in 10 undiagnosed diabetes",
        ha="center", va="center", fontsize=13, fontweight="bold")
for x0 in (0.4, 10.5, 20.6):
    ax.add_patch(FancyBboxPatch((x0, 1.35), 8.9, 7.1, boxstyle="round,pad=0.02,rounding_size=0.25",
                                facecolor="#F7F7F7", edgecolor="#CCCCCC", linewidth=0.8))

ax.text(4.85, 8.05, "PROBLEM", ha="center", fontsize=8.5, color=GREY, fontweight="bold")
ax.text(4.85, 6.95, "4 in 10", ha="center", fontsize=15, color=ORANGE, fontweight="bold")
ax.text(4.85, 6.35, "invisible to FPG + HbA1c", ha="center", fontsize=8.5)
for i in range(10):
    r, c = i // 5, i % 5
    ax.add_patch(Rectangle((2.05 + c * 1.12, 5.05 - r * 1.15), 0.85, 0.85,
                           facecolor=ORANGE if i < 4 else "#DDDDDD", edgecolor="white", linewidth=1.2))
ax.text(4.85, 2.95, "of undiagnosed diabetes", ha="center", fontsize=8.5)

ax.text(14.95, 8.05, "FINDING", ha="center", fontsize=8.5, color=GREY, fontweight="bold")
ax.text(14.95, 6.95, "Mortality comparable", ha="center", fontsize=9.5, fontweight="bold")
ax.text(14.95, 6.30, "HR 1.59 occult", ha="center", fontsize=10.5, color=NAVY, fontweight="bold")
ax.text(14.95, 5.80, "HR 1.50 detected", ha="center", fontsize=10.5, color=NAVY, fontweight="bold")
ax.text(14.95, 5.30, "both vs no diabetes", ha="center", fontsize=8, color="#444444")
ax.text(14.95, 4.35, "87.1% already at", ha="center", fontsize=9.5)
ax.text(14.95, 3.75, "CKM stage ≥2", ha="center", fontsize=11, color=ORANGE, fontweight="bold")
ax.text(14.95, 3.15, "vs 54.5% without diabetes", ha="center", fontsize=8, color="#444444")

ax.text(25.05, 8.05, "IMPLICATION", ha="center", fontsize=8.5, color=GREY, fontweight="bold")
ax.text(25.05, 6.75, "A normal first step", ha="center", fontsize=9.5)
ax.text(25.05, 6.15, "does not exclude", ha="center", fontsize=9.5)
ax.text(25.05, 5.55, "diabetes or", ha="center", fontsize=9.5)
ax.text(25.05, 4.95, "high CKM risk", ha="center", fontsize=9.5, color=ORANGE, fontweight="bold")
ax.text(25.05, 3.75, "Measure 2hPG in\nfirst-step-negative adults", ha="center", fontsize=8, color="#333333")

ax.text(15, 0.55,
        "In NHANES 2005-2016, 39.4% of undiagnosed diabetes was invisible to fasting glucose and HbA1c; "
        "mortality matched detected diabetes and most were at advanced CKM stage.",
        ha="center", va="center", fontsize=6.8, style="italic")

fig.savefig(os.path.join(FIG, "Graphical_abstract_920x300.png"), dpi=300)
fig.savefig(os.path.join(FIG, "Graphical_abstract_920x300.svg"))
plt.close(fig)

im = Image.open(os.path.join(FIG, "Graphical_abstract_920x300.png")).convert("RGB")
im.save(os.path.join(FIG, "Graphical_abstract_920x300.tif"),
        format="TIFF", compression="tiff_lzw", dpi=(600, 600))
print("GA 重画:", im.size)
