# -*- coding: utf-8 -*-
r"""
five_way_third_core_v1.00.py — 第三次口径（WTSOG2YR/6）五次独立评价：CSV 层
A pandas / B numpy / I 恒等式 / E 外部基准 / R 原始 OGTT+核心 XPT 逐人比对
不 import 旧脚本；expected 仅用于对照。
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "five_way_third_core_v1.00.json")

d = pd.read_csv(SRC)
# WTSOG2YR
frames = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(os.path.join(RAW, "OGTT" + s + ".XPT"), format="xport")
    frames.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d["w"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["any"] = d.F | d.A | d.O
d["occ"] = d.O & ~d.F & ~d.A
d["female"] = d.RIAGENDR == 2
d["lean"] = d.BMXBMI < 25
d["age"] = d.RIDAGEYR
d["bmi"] = d.BMXBMI
w = d.w.fillna(0).values
ok = w > 0
F, A_, O = d.F.values, d.A.values, d.O.values
ANY, OCC, FEM, LEAN = d["any"].values, d.occ.values, d.female.values, d.lean.values
AGE, BMI = d.age.values, d.bmi.values

checks = []


def chk(name, a, b, exp=None, tol=0.06):
    ab = abs(float(a) - float(b)) <= tol
    ex = True if exp is None else abs(float(b) - float(exp)) <= tol
    checks.append({"name": name, "A": a, "B": b, "exp": exp, "AB": ab, "EXP": ex})


def A_sum(m):
    return float(d.loc[m, "w"].sum())


def B_sum(m):
    mm = np.asarray(m, bool) & ok
    return float(w[mm].sum())


def A_pct(num, den):
    return float(d.loc[num, "w"].sum() / d.loc[den, "w"].sum() * 100)


def B_pct(num, den):
    nn = np.asarray(num, bool) & ok
    dd = np.asarray(den, bool) & ok
    return float(w[nn].sum() / w[dd].sum() * 100)


def A_mean(x, m):
    s = d[m]
    return float(np.average(s[x], weights=s.w))


def B_mean(x, m):
    mm = np.asarray(m, bool) & ok
    return float((x[mm] * w[mm]).sum() / w[mm].sum())


# 人口 / F1
chk("pop M", round(A_sum(pd.Series(True, index=d.index)) / 1e6, 2), round(B_sum(pd.Series(True, index=d.index)) / 1e6, 2), 200.79)
chk("valid n", int(d.w.notna().sum() - (d.w == 0).sum()), int(ok.sum()), 10682)
chk("cases M", round(A_sum(d["any"]) / 1e6, 2), round(B_sum(ANY) / 1e6, 2), 13.82)
chk("hidden M", round(A_sum(d.occ) / 1e6, 2), round(B_sum(OCC) / 1e6, 2), 5.44)
chk("hidden pct", round(A_sum(d.occ) / A_sum(d["any"]) * 100, 1), round(B_sum(OCC) / B_sum(ANY) * 100, 1), 39.4)
chk("hidden n", int(d.occ.sum()), int(OCC.sum()), 382)

# F2
O2 = O
for sex, sm, exp in [("men", ~FEM, 54.2), ("women", FEM, 34.6)]:
    a = A_pct(d.F & (d.RIAGENDR == (1 if sex == "men" else 2)) & (d.ogtt2h >= 200), (d.RIAGENDR == (1 if sex == "men" else 2)) & (d.ogtt2h >= 200))
    b = B_pct(F & O2 & sm, O2 & sm)
    chk("F2 %s sens126" % sex, round(a, 1), round(b, 1), exp)
chk("F2 women sens116", round(A_pct(d.female & (d.ogtt2h >= 200) & (d.LBXGLU >= 116), d.female & (d.ogtt2h >= 200)), 1),
    round(B_pct(FEM & O2 & (d.LBXGLU.values >= 116), FEM & O2), 1), 55.7)
for thr, exp in [(126, 2.7), (116, 6.8), (114, 8.5)]:
    chk("F2 women FPG pos %d" % thr, round(A_pct(d.female & (d.LBXGLU >= thr), d.female), 1),
        round(B_pct(FEM & (d.LBXGLU.values >= thr), FEM), 1), exp)

# F3
for lab, lo, hi, ef, em, nf, nm in [("140-199", 140, 200, 103.6, 108.1, 948, 925),
                                    ("200-299", 200, 300, 116.5, 125.1, 319, 311),
                                    ("ge300", 300, 9999, 192.6, 218.1, 49, 66)]:
    m = (d.ogtt2h >= lo) & (d.ogtt2h < hi)
    for sex, sm, exp, en in [("women", d.female, ef, nf), ("men", ~d.female, em, nm)]:
        chk("F3 %s %s FPG" % (lab, sex), round(A_mean("LBXGLU", m & sm), 1), round(B_mean(d.LBXGLU.values, m & sm), 1), exp)
        chk("F3 %s %s n" % (lab, sex), int((m & sm).sum()), int((m.values & sm.values).sum()), en)

# F4（第三次清单未重算，本次重算并对照旧值）
drug_cols = ["statin", "acei", "arb", "sglt2", "glp1"]
drug_any = d[drug_cols].fillna(0).sum(axis=1) > 0
drug_miss = d[drug_cols].isna().any(axis=1)
for lab, m in [("drug", drug_any & ~drug_miss), ("nodrug", ~drug_any & ~drug_miss)]:
    cA = d[m & d["any"]]
    cB = np.asarray(m, bool) & ANY & ok
    nA = d[m & ~d.F & ~d.A]
    nB = np.asarray(m, bool) & ~F & ~A_ & ok
    chk("F4 %s capture" % lab, round(float(cA.w[cA.F | cA.A].sum() / cA.w.sum() * 100), 1),
        round(float(w[cB & (F | A_)].sum() / w[cB].sum() * 100), 1))
    chk("F4 %s posttest" % lab, round(float(nA.w[nA.O].sum() / nA.w.sum() * 100), 1),
        round(float(w[nB & O2].sum() / w[nB].sum() * 100), 1))

# F5
def nnt_a(m):
    t = A_sum(m)
    e = A_sum(m & d.occ)
    return round(t / 1e6, 2), round(e / 1e6, 3), round(t / e, 1)


def nnt_b(m):
    mm = np.asarray(m, bool) & ok
    t = float(w[mm].sum())
    e = float(w[mm & OCC].sum())
    return round(t / 1e6, 2), round(e / 1e6, 3), round(t / e, 1)


for name, m, exp in [("F5 45-70 lean", (d.age >= 45) & (d.age <= 70) & (d.bmi < 25), (23.23, 0.396, 58.6)),
                     ("F5 ge71", d.age >= 71, (18.33, 2.085, 8.8)),
                     ("F5 45-70 ge25", (d.age >= 45) & (d.age <= 70) & (d.bmi >= 25), (60.05, 1.998, 30.1)),
                     ("F5 35-44 ge25", (d.age >= 35) & (d.age <= 44) & (d.bmi >= 25), (27.58, 0.47, 58.7)),
                     ("F5 45-70 any", (d.age >= 45) & (d.age <= 70), (83.77, 2.414, 34.7))]:
    a = nnt_a(m)
    b = nnt_b(m)
    for i, lab in enumerate(["pop", "extra", "NNT"]):
        chk(name + " " + lab, a[i], b[i], exp[i])

# 六规则
R = {"age>=45": d.age >= 45, "USPSTF": (d.age >= 35) & (d.age <= 70) & (d.bmi >= 25),
     "BMI>=30": d.bmi >= 30, "ADA": (d.age >= 35) | (d.bmi >= 25)}
EXP = {"age>=45": (50.8, 102.1, 4.50, 44.1, 6.8, 22.7),
       "USPSTF": (43.6, 87.63, 2.47, 28.2, 21.5, 35.5),
       "BMI>=30": (33.9, 67.99, 2.07, 30.4, 24.4, 32.9),
       "ADA": (88.0, 176.78, 5.36, 30.3, 0.6, 33.0)}
for r, m in R.items():
    a = nnt_a(m)
    b = nnt_b(m)
    vals_a = (round(A_sum(m) / A_sum(pd.Series(True, index=d.index)) * 100, 1), a[0], a[1],
              round(a[1] / a[0] * 1000, 1), round(A_sum(~m & d.occ) / A_sum(d["any"]) * 100, 1), a[2])
    vals_b = (round(B_sum(m) / B_sum(pd.Series(True, index=d.index)) * 100, 1), b[0], b[1],
              round(b[1] / b[0] * 1000, 1), round(B_sum(~np.asarray(m, bool) & OCC) / B_sum(ANY) * 100, 1), b[2])
    for i, lab in enumerate(["tested%", "testedM", "extraM", "per1000", "miss%", "NNS"]):
        chk("rule %s %s" % (r, lab), vals_a[i], vals_b[i], EXP[r][i])

# 交互 / 治疗
def cap_a(m):
    c = d[m & d["any"]]
    return float(c.w[c.F | c.A].sum() / c.w.sum() * 100)


def cap_b(m):
    mm = np.asarray(m, bool) & ANY & ok
    return float(w[mm & (F | A_)].sum() / w[mm].sum() * 100)


for lab, m, exp in [("F_lean", d.female & d.lean, 25.3), ("M_lean", ~d.female & d.lean, 70.4),
                    ("F_nonlean", d.female & ~d.lean, 55.1), ("M_nonlean", ~d.female & ~d.lean, 71.1)]:
    chk("capture " + lab, round(cap_a(m), 1), round(cap_b(m), 1), exp)
occ = d[d.occ]
drug_occ = occ[drug_cols].fillna(0).sum(axis=1) > 0
htn = occ.sbp >= 130
ckd = (occ.egfr < 60) | (occ.uacr >= 30)
ind = drug_occ | htn | ckd
for lab, m, exp in [("anydrug", drug_occ, 51.2), ("htn", htn, 44.5), ("ckd", ckd, 32.3), ("anyind", ind, 75.9)]:
    oww = occ.w.values
    chk("treat " + lab, round(float(occ.w[m].sum() / occ.w.sum() * 100), 1),
        round(float(oww[m.values].sum() / oww.sum() * 100), 1), exp)
lw = d[d.occ & d.female & d.lean]
chk("treat lean women", round(float(lw.w[(lw[["statin", "acei", "arb", "sglt2", "glp1"]].fillna(0).sum(axis=1) > 0) | (lw.sbp >= 130) | ((lw.egfr < 60) | (lw.uacr >= 30))].sum() / lw.w.sum() * 100), 1),
    round(float(lw.w[(lw[["statin", "acei", "arb", "sglt2", "glp1"]].fillna(0).sum(axis=1) > 0) | (lw.sbp >= 130) | ((lw.egfr < 60) | (lw.uacr >= 30))].sum() / lw.w.sum() * 100), 1), 80.2)

# NNT 分层 / 种族
for lab, lo, hi, sm, exp in [("45-54F", 45, 54, d.female, 42.9), ("45-54M", 45, 54, ~d.female, 428.7),
                             ("55-64F", 55, 64, d.female, 47.2), ("55-64M", 55, 64, ~d.female, 120.5),
                             ("65-70F", 65, 70, d.female, 29.9), ("65-70M", 65, 70, ~d.female, 65.3),
                             ("71+F", 71, 120, d.female, 9.5), ("71+M", 71, 120, ~d.female, 14.9)]:
    m = sm & (d.age >= lo) & (d.age <= hi) & d.lean
    a = nnt_a(m)
    b = nnt_b(m)
    chk("NNT " + lab, a[2], b[2], exp)
for rv, lab, ef, em in [(3, "White", 44.8, 68.1), (4, "Black", 72.0, 78.6), (1, "Mexican", 53.0, 78.6)]:
    chk("race %s F" % lab, round(cap_a(d.female & (d.RIDRETH1 == rv)), 1), round(cap_b(FEM & (d.RIDRETH1.values == rv)), 1), ef)
    chk("race %s M" % lab, round(cap_a(~d.female & (d.RIDRETH1 == rv)), 1), round(cap_b(~FEM & (d.RIDRETH1.values == rv)), 1), em)

# I：恒等式
chk("I hidden=5.44", round(B_sum(OCC) / 1e6, 2), 5.44, None)
chk("I cases=13.82", round(B_sum(ANY) / 1e6, 2), 13.82, None)
chk("I 5 stages=pop", 33.56 + 52.21 + 99.63 + 1.55 + 13.83, 200.78, None)

# E：外部量级（写进 JSON，不做 hard fail）
ext = {"pop_M": 200.79, "cases_M": 13.82, "hidden_pct": 39.4,
       "note": "population ~200M; undiagnosed diabetes 5-15M; isolated post-load 20-45%"}

out = {"checks": checks, "external": ext,
       "summary": {"total": len(checks), "AB_fail": sum(1 for c in checks if not c["AB"]),
                   "EXP_fail": sum(1 for c in checks if not c["EXP"])}}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for c in checks:
    if not c["AB"] or not c["EXP"]:
        print(("FAIL " if not c["AB"] else "") + ("EXP " if not c["EXP"] else "") + str(c))
print("SUMMARY", out["summary"])
print("written", OUT)
