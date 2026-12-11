import os
# -*- coding: utf-8 -*-
"""顶刊版 Figure 2：A KM+CI，B 100% 堆叠 CKM，C 风险表，D 森林图。"""
import json, os, sys, warnings
from decimal import Decimal, ROUND_HALF_UP

warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

sys.stdout.reconfigure(encoding="utf-8")
NAVY, ORANGE, GREY = "#1F4E79", "#D9772B", "#7F7F7F"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "font.size": 11, "axes.titlesize": 11.5,
                     "axes.labelsize": 9, "xtick.labelsize": 10, "ytick.labelsize": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.8, "legend.frameon": False})

PKG = os.path.dirname(os.path.dirname(HERE))  # 包根（相对）
P = os.environ.get("REPRO_ROOT", r"C:\Users\lxddz\Desktop\科研稿件总库\12_糖尿病_瘦型女性\31_瘦型女性_eClin\复现总包_v1.00")
X = os.path.join(P, "99_外部数据", "nhanes_主缓存_286XPT")
FIG = os.path.join(PKG, "1_Figures")
J = json.load(open(os.path.join(P, "第四次冻结_v1.00", "results_svy_v1.01.json"), encoding="utf-8"))

d = pd.read_csv(os.path.join(P, "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
d["W"] = np.nan
for c in ["D", "E", "F", "G", "H", "I"]:
    f = pd.read_sas(os.path.join(X, f"OGTT_{c}.XPT"), format="xport")
    f.columns = [x.upper() for x in f.columns]
    sel = d.SEQN.isin(f.SEQN)
    d.loc[sel, "W"] = d.loc[sel, "SEQN"].map(f.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0
d = d[(d.W > 1e-6) & d.t10.notna() & d.ev.notna()].copy()
d["occ"] = (d.ogtt2h >= 200) & (d.LBXGLU < 126) & (d.a1c < 6.5)
d["vis"] = (((d.LBXGLU >= 126) | (d.a1c >= 6.5) | (d.ogtt2h >= 200)) & ~d.occ)
d["grp"] = np.where(d.occ, "Occult", np.where(d.vis, "Detected", "No diabetes"))

# --- CKM 分期（与 22 脚本一致）---
mods = []
for c in ["D", "E", "F", "G", "H", "I"]:
    parts = []
    for pref, cols in [("BMX", ["SEQN", "BMXWAIST"]), ("TRIGLY", ["SEQN", "LBXTR"]),
                       ("HDL", ["SEQN", "LBDHDD"]),
                       ("MCQ", ["SEQN", "MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]),
                       ("BPQ", ["SEQN", "BPQ020"])]:
        p = os.path.join(X, f"{pref}_{c}.XPT")
        if not os.path.exists(p):
            continue
        f = pd.read_sas(p, format="xport"); f.columns = [x.upper() for x in f.columns]
        parts.append(f[[x for x in cols if x in f.columns]])
    m = parts[0]
    for p2 in parts[1:]:
        m = m.merge(p2, on="SEQN", how="outer")
    mods.append(m)
raw = pd.concat(mods, ignore_index=True).drop_duplicates("SEQN")
d = d.merge(raw, on="SEQN", how="left")

scr = d.scr.astype(float).copy()
m0506 = d.cycle.astype(str).eq("2005-06")
scr[m0506] = -0.016 + 0.978 * scr[m0506]
k = np.where(d.RIAGENDR == 2, 0.7, 0.9); a = np.where(d.RIAGENDR == 2, -0.241, -0.302)
egfr = 142 * np.minimum(scr / k, 1) ** a * np.maximum(scr / k, 1) ** -1.2 * 0.9938 ** d.RIDAGEYR * np.where(d.RIAGENDR == 2, 1.012, 1.0)
ckd = (egfr < 60) | (d.uacr >= 30)
vhigh = (egfr < 30) | (d.uacr >= 300)
waist = d.BMXWAIST >= np.where(d.RIAGENDR == 2, 88, 102)
tg = d.LBXTR >= 150
bp = (d.sbp >= 130) | (d.BPQ020 == 1)
hdl = d.LBDHDD < np.where(d.RIAGENDR == 2, 50, 40)
glu = (d.LBXGLU >= 100) | ((d.LBXGLU >= 126) | (d.a1c >= 6.5))
mets = pd.concat([waist, tg, hdl, bp, glu], axis=1).sum(axis=1, min_count=0) >= 3
adipo = (d.BMXBMI >= 25) | waist | ((d.a1c >= 5.7) & (d.a1c < 6.5))
cvd = d[["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"]].eq(1).any(axis=1)
stage = np.zeros(len(d), dtype=int)
stage = np.where(adipo, 1, stage)
stage = np.where(((d.LBXGLU >= 126) | (d.a1c >= 6.5)) | bp | ckd | tg | mets, 2, stage)
stage = np.where(vhigh, 3, stage)
stage = np.where(cvd, 4, stage)
d["stage"] = stage

fig = plt.figure(figsize=(6.7, 6.0))
gs = gridspec.GridSpec(2, 2, height_ratios=[3.0, 1.35], width_ratios=[1.15, 1.0],
                       hspace=0.42, wspace=0.62)

# A: KM + CI + 线端标注
ax = fig.add_subplot(gs[0, 0])
COLS = {"No diabetes": NAVY, "Occult": ORANGE, "Detected": GREY}
for g in ["No diabetes", "Occult", "Detected"]:
    s = d[d.grp == g]
    km = KaplanMeierFitter(); km.fit(s.t10, s.ev, weights=s.W)
    sf = km.survival_function_; ci = km.confidence_interval_
    x = sf.index.values
    y = 1 - sf.iloc[:, 0].values
    ax.step(x, y, where="post", color=COLS[g], lw=1.6)
    ax.fill_between(x, 1 - ci.iloc[:, 0].values, 1 - ci.iloc[:, 1].values,
                    step="post", color=COLS[g], alpha=0.16, lw=0)
    ax.text(122, y[-1], f"{g}\n{y[-1]*100:.1f}%", va="center", ha="left",
            fontsize=9.5, color=COLS[g], fontweight="bold")
ax.set_xlim(0, 150); ax.set_ylim(0, 0.36)
ax.set_xticks([0, 24, 48, 72, 96, 120])
ax.set_xlabel("Months"); ax.set_ylabel("Cumulative mortality")
ax.set_title("A  Cumulative mortality (95% CI)", loc="left", fontweight="bold")

# C: 风险表
axr = fig.add_subplot(gs[1, 0])
axr.axis("off")
times = [0, 60, 120]
axr.set_xlim(0, 1); axr.set_ylim(0, 1)
axr.set_xlim(0, 1); axr.set_ylim(0, 1)
axr.text(0.00, 0.95, "No. at risk", fontsize=8, fontweight="bold", ha="left")
for j, t in enumerate(times):
    axr.text(0.46 + j * 0.18, 0.95, str(t), fontsize=8, ha="center")
for i, g in enumerate(["No diabetes", "Occult", "Detected"]):
    y = 0.66 - i * 0.27
    axr.text(0.00, y, ("None" if g == "No diabetes" else g), fontsize=8, color=COLS[g], ha="left")
    for j, t in enumerate(times):
        n = int(((d.grp == g) & (d.t10 >= t)).sum())
        axr.text(0.46 + j * 0.18, y, str(n), fontsize=8, ha="center")

# B: 100% 堆叠
axb = fig.add_subplot(gs[0, 1])
order = ["No diabetes", "Occult", "Detected"]
shades = ["#F2F2F2", "#D9E2EC", "#9FB3C8", "#486581", "#102A43"]
labels = ["Stage 0", "Stage 1", "Stage 2", "Stage 3", "Stage 4"]
bottom = np.zeros(3)
for k in range(5):
    vals = []
    for g in order:
        s = d[d.grp == g]
        vals.append(100 * (s.stage == k).mean())
    axb.barh(order, vals, left=bottom, color=shades[k], edgecolor="white", height=0.6)
    for i, v in enumerate(vals):
        if v >= 8:
            axb.text(bottom[i] + v / 2, i, f"{v:.0f}", ha="center", va="center",
                     fontsize=9, color="black" if k < 3 else "white")
    bottom += np.array(vals)
axb.set_xlim(0, 100); axb.set_xlabel("Distribution across CKM stage, %")
axb.invert_yaxis()
axb.set_title("B  CKM stage at baseline", loc="left", fontweight="bold")

# D: 森林图
axf = fig.add_subplot(gs[1, 1])
rows = [("Main", J["cox"]["main"]), ("+BMI/SBP", J["cox"]["plus_bmi_sbp"]),
        ("+Kidney", J["cox"]["plus_kidney"]), ("Washout", J["cox"]["washout24"]),
        ("PIR drop", J["cox"]["sens_pir_dropped"])]
ys = np.arange(len(rows))[::-1]
for y, (lab, v) in zip(ys, rows):
    hr, lo, hi = v["occult"]
    axf.plot([lo, hi], [y, y], color=NAVY, lw=1.4)
    axf.scatter([hr], [y], color=ORANGE, s=40, zorder=3)
    q2 = lambda v: str(Decimal(str(v)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    axf.text(1.03, (y + 0.2) / 4.4, f"{q2(hr)} ({q2(lo)}-{q2(hi)})", transform=axf.transAxes, va="center", fontsize=8.5)
axf.axvline(1.0, color="#999999", ls="--", lw=0.8)
axf.set_yticks(ys); axf.set_yticklabels([r[0] for r in rows], fontsize=9)
axf.set_xlim(0.85, 2.45); axf.set_xlabel("Hazard ratio (95% CI)")
axf.set_title("C  Occult vs no diabetes", loc="left", fontweight="bold")

for ext in ["pdf", "svg", "png"]:
    fig.savefig(os.path.join(FIG, f"Figure_2.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("Figure 2 done")
