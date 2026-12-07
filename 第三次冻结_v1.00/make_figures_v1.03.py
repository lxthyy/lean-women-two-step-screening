# -*- coding: utf-8 -*-
r"""Publication figures v1.03 — all fonts >= 7 pt, taller canvases, no overlapping labels.

v1.01 fixes:
  Fig1  NNS moved to a column outside the axes (was colliding with % labels)
  Fig2A ylim raised so the legend clears the tallest bar
  Fig2B redrawn as a reduction chart (the two metrics differ 4-fold in level)
  Fig3A value labels placed above the upper CI, not on the whisker

Reads only frozen JSON under 第三次冻结_v1.00. PDF (vector) + PNG (600 dpi).
Palette: Okabe-Ito (colour-blind safe).
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.dirname(HERE)
FZ = os.path.join(B, "第三次冻结_v1.00")
OUT = os.path.join(os.path.dirname(B), "figures")
os.makedirs(OUT, exist_ok=True)

WOMEN = "#D55E00"
MEN = "#0072B2"
GREY = "#8C8C8C"
LGREY = "#D9D9D9"
TEAL = "#56B4E9"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.5,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

def clean(ax, left=True, bottom=True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if not left: ax.spines["left"].set_visible(False)
    if not bottom: ax.spines["bottom"].set_visible(False)
    ax.grid(False)

def panel(ax, letter, x=-0.16, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11, fontweight="bold",
            va="top", ha="left")

def save(fig, name):
    for ext, kw in [("pdf", {}), ("png", {"dpi": 600})]:
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    plt.close(fig)
    print("wrote", name)

six = json.load(open(os.path.join(FZ, "six_rules_v1.00.json"), encoding="utf-8"))
dec = json.load(open(os.path.join(FZ, "decomposition_v1.00.json"), encoding="utf-8"))["results"]
ji = json.load(open(os.path.join(FZ, "joint_invisible_v1.00.json"), encoding="utf-8"))["results"]
cap = json.load(open(os.path.join(FZ, "capture_ci_v1.00.json"), encoding="utf-8"))["cells"]
thr = json.load(open(os.path.join(FZ, "threshold_curve_v1.00.json"), encoding="utf-8"))

# ============================ Figure 1 ============================
LAB = {"age>=35 or BMI>=25": "Age ≥35 or BMI ≥25",
       "age 35-70 & BMI>=25": "Age 35–70 + BMI ≥25",
       "age 40-74": "Age 40–74",
       "age>=45 or BMI>=25": "Age ≥45 or BMI ≥25",
       "age>=45": "Age ≥45",
       "BMI>=30": "BMI ≥30"}
rules = sorted(six["rules"], key=lambda r: r["tested_pct"])
names = [LAB[r["rule"]] for r in rules]
tested = [r["tested_pct"] for r in rules]
missed = [r["missed_pct"] for r in rules]
nns = [r["nns"] for r in rules]
y = np.arange(len(rules))

fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True, gridspec_kw={"wspace": 0.10})

ax = axes[0]
ax.barh(y, tested, height=0.60, color=LGREY, edgecolor="none")
for i, v in enumerate(tested):
    ax.text(v + 1.2, i, f"{v:.1f}", va="center", fontsize=7)
ax.set_xlim(0, 100)
ax.set_xlabel("Adults assigned to the two-test pathway (%)")
ax.set_yticks(y); ax.set_yticklabels(names)
ax.invert_yaxis()
clean(ax, left=False)
ax.tick_params(axis="y", length=0)
panel(ax, "A", x=-0.10)

ax = axes[1]
ax.barh(y, missed, height=0.60, color=TEAL, edgecolor="none")
for i, v in enumerate(missed):
    ax.text(v + 0.7, i, f"{v:.1f}", va="center", fontsize=7)
ax.set_xlim(0, 30)
ax.set_xlabel("All diabetes both invisible and not reached (%)")
ax.invert_yaxis()
clean(ax, left=False)
ax.tick_params(axis="y", length=0)
ax.text(1.06, 1.085, "NNS", transform=ax.transAxes, fontsize=7, color=GREY,
        ha="left", va="bottom")
for i, n in enumerate(nns):
    ax.text(1.05, i, f"{n:.1f}", transform=ax.get_yaxis_transform(), fontsize=7,
            color=GREY, ha="left", va="center")
panel(ax, "B", x=-0.10)
save(fig, "Figure1_eligibility_rules")

# ============================ Figure 2 ============================
order = ["age35", "bmi25", "age35_and_bmi25", "age35_or_bmi25"]
LAB2 = {"age35": "Age ≥35", "bmi25": "BMI ≥25",
        "age35_and_bmi25": "Age ≥35\nand BMI ≥25", "age35_or_bmi25": "Age ≥35\nor BMI ≥25"}

fig = plt.figure(figsize=(7.0, 3.55))
gs = fig.add_gridspec(1, 2, width_ratios=[1.6, 1.0], wspace=0.34)

# --- A: stacked decomposition ---
ax = fig.add_subplot(gs[0, 0])
xpos, labels = [], []
x = 0
for k in order:
    for sex, col, off in [("women", WOMEN, -0.19), ("men", MEN, 0.19)]:
        g = dec[k][sex]["gate_leak"]; d = dec[k][sex]["detection_leak"]; t = dec[k][sex]["total"]
        ax.bar(x + off, g, width=0.34, color="none", edgecolor=col, linewidth=1.0, hatch="////")
        ax.bar(x + off, d, width=0.34, bottom=g, color=col, edgecolor="white", linewidth=0.6)
        ax.text(x + off, t + 1.0, f"{t:.1f}", ha="center", fontsize=7, color=col)
    xpos.append(x); labels.append(LAB2[k]); x += 1
ax.set_xticks(xpos); ax.set_xticklabels(labels, fontsize=7)
ax.set_ylim(0, 78)
ax.set_ylabel("Any-step miss among cases (%)")
clean(ax)
ax.legend(handles=[Patch(facecolor=WOMEN, label="Women — detection"),
                   Patch(facecolor="none", edgecolor=WOMEN, hatch="////", label="Women — eligibility"),
                   Patch(facecolor=MEN, label="Men — detection"),
                   Patch(facecolor="none", edgecolor=MEN, hatch="////", label="Men — eligibility")],
          fontsize=7, loc="upper left", ncol=2, handlelength=1.2, columnspacing=0.9,
          borderaxespad=0.2)
panel(ax, "A", x=-0.13)

# --- B: reduction chart (avoids the 4-fold scale clash) ---
ax = fig.add_subplot(gs[0, 1])
metrics = [("any-step miss", "OR"), ("dual miss", "AND")]
labels_b = []
yy = np.arange(len(metrics))
for i, (name, metric) in enumerate(metrics):
    for sex, col, off in [("women", WOMEN, 0.17), ("men", MEN, -0.17)]:
        a = ji["bmi25"][metric][sex]
        b = ji["age35"][metric][sex]
        red = a - b
        ax.barh(i + off, red, height=0.30, color=col, edgecolor="none")
        ax.text(red + 0.25, i + off, f"{a:.1f}→{b:.1f}", va="center", fontsize=7, color=col)
    labels_b.append(name)
ax.set_yticks(yy); ax.set_yticklabels(["Any-step\nmiss", "Dual\nmiss"], fontsize=7)
ax.set_ylim(-0.55, 1.55); ax.invert_yaxis()
ax.set_xlim(0, 19)
ax.set_xlabel("Reduction in under-detection (pp)", fontsize=7.5)
clean(ax)
ax.legend(handles=[Patch(facecolor=WOMEN, label="Women"), Patch(facecolor=MEN, label="Men")],
          fontsize=7, loc="upper right", handlelength=1.2, borderaxespad=0.2)
panel(ax, "B", x=-0.22)
save(fig, "Figure2_detection_not_eligibility")

# ============================ Figure 3 ============================
fig = plt.figure(figsize=(7.0, 3.0))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.15], height_ratios=[1, 1], wspace=0.30, hspace=0.16)

# --- A: capture by sex x BMI ---
ax = fig.add_subplot(gs[:, 0])
cells = [("women_lean", "Women\nBMI <25", WOMEN, 1.00), ("men_lean", "Men\nBMI <25", MEN, 1.00),
         ("women_nonlean", "Women\nBMI ≥25", WOMEN, 1.00), ("men_nonlean", "Men\nBMI ≥25", MEN, 1.00)]
for i, (k, lab, col, alpha) in enumerate(cells):
    v = cap[k]
    ax.bar(i, v["point"], width=0.60, color=col, alpha=alpha, edgecolor="none")
    ax.errorbar(i, v["point"], yerr=[[v["point"] - v["ci_low"]], [v["ci_high"] - v["point"]]],
                fmt="none", ecolor="#333333", elinewidth=0.9, capsize=2.6, capthick=0.9)
    ax.text(i, v["ci_high"] + 2.2, f"{v['point']:.1f}", ha="center", fontsize=7)
ax.set_xticks(range(4)); ax.set_xticklabels([c[1] for c in cells], fontsize=7)
ax.set_ylim(0, 96)
ax.set_ylabel("Detected by FPG or HbA1c (% of cases)")
clean(ax)
ax.annotate("", xy=(0, 91), xytext=(1, 91), arrowprops=dict(arrowstyle="<->", lw=0.8, color=GREY))
ax.text(0.5, 93, "−45.1 pp", ha="center", fontsize=7, color=GREY)
ax.annotate("", xy=(2, 91), xytext=(3, 91), arrowprops=dict(arrowstyle="<->", lw=0.8, color=GREY))
ax.text(2.5, 93, "−16.0 pp", ha="center", fontsize=7, color=GREY)
panel(ax, "A", x=-0.20)

x = np.array([int(t) for t in thr["women"]["sensitivity"].keys()])

ax1 = fig.add_subplot(gs[0, 1])
for sex, col in [("women", WOMEN), ("men", MEN)]:
    ax1.plot(x, [thr[sex]["sensitivity"][str(t)] for t in x], color=col, lw=1.4)
ax1.axvline(126, color=GREY, lw=0.8, ls=(0, (3, 2)))
ax1.axvline(116, color=GREY, lw=0.8, ls=(0, (1, 2)))
ax1.plot([116], [thr["women"]["sensitivity"]["116"]], "o", color=WOMEN, ms=3.6,
         markeredgecolor="white", markeredgewidth=0.6, zorder=4)
ax1.plot([126], [thr["men"]["sensitivity"]["126"]], "o", color=MEN, ms=3.6,
         markeredgecolor="white", markeredgewidth=0.6, zorder=4)
ax1.annotate("55.7", xy=(116, 55.7), xytext=(104, 72), fontsize=7, color=WOMEN,
             arrowprops=dict(arrowstyle="-", lw=0.6, color=WOMEN))
ax1.annotate("54.2", xy=(126, 54.2), xytext=(129, 36), fontsize=7, color=MEN,
             arrowprops=dict(arrowstyle="-", lw=0.6, color=MEN))
ax1.set_ylim(0, 100); ax1.set_xlim(100, 140)
ax1.set_ylabel("Sensitivity (%)", fontsize=7)
ax1.set_xticklabels([])
clean(ax1)
ax1.text(126.8, 3, "126", fontsize=7, color=GREY)
ax1.text(113.2, 3, "116", fontsize=7, color=GREY)
panel(ax1, "B", x=-0.18)

ax2 = fig.add_subplot(gs[1, 1], sharex=ax1)
for sex, col in [("women", WOMEN), ("men", MEN)]:
    ax2.plot(x, [thr[sex]["positive_rate"][str(t)] for t in x], color=col, lw=1.4)
ax2.axvline(126, color=GREY, lw=0.8, ls=(0, (3, 2)))
ax2.axvline(116, color=GREY, lw=0.8, ls=(0, (1, 2)))
for t in (116, 126):
    ax2.plot([t], [thr["women"]["positive_rate"][str(t)]], "o", color=WOMEN, ms=3.6,
             markeredgecolor="white", markeredgewidth=0.6, zorder=4)
ax2.set_ylim(0, 24); ax2.set_xlim(100, 140)
ax2.set_ylabel("Screen-positive (%)", fontsize=7)
ax2.set_xlabel("Fasting plasma glucose threshold (mg/dL)", fontsize=7)
clean(ax2)
ax2.legend(handles=[Line2D([], [], color=WOMEN, lw=1.4, label="Women"),
                    Line2D([], [], color=MEN, lw=1.4, label="Men")],
           fontsize=7, loc="upper right", handlelength=1.4, borderaxespad=0.2)
ax2.text(126.8, 22.0, "126", fontsize=7, color=GREY)
ax2.text(113.2, 22.0, "116", fontsize=7, color=GREY)
save(fig, "Figure3_capture_and_threshold")

print("\nall figures ->", OUT)
