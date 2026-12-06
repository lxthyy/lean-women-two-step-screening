# -*- coding: utf-8 -*-
r"""
third_freeze_verify_v1.00.py — 独立核验 DS 第三次冻结（WTSOG2YR/6）
不读 DS JSON 作为计算输入，只用于对照。
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
DS = os.path.join(HERE, "third_freeze_v1.00.json")
OUT = os.path.join(HERE, "third_freeze_verify_v1.00.json")

d = pd.read_csv(SRC)
frames = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(os.path.join(RAW, "OGTT" + s + ".XPT"), format="xport")
    frames.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d["wog"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float)
w = d.wog.values / 6.0
ok = np.isfinite(w) & (w > 0)
F = (d.LBXGLU >= 126).values
A = (d.a1c >= 6.5).values
O = (d.ogtt2h >= 200).values
ANY = F | A | O
OCC = O & ~F & ~A
FEM = (d.RIAGENDR == 2).values
LEAN = (d.BMXBMI < 25).values
AGE = d.RIDAGEYR.values
BMI = d.BMXBMI.values

checks = []


def chk(name, calc, exp, tol=0.06):
    try:
        good = abs(float(calc) - float(exp)) <= tol
    except (TypeError, ValueError):
        good = str(calc) == str(exp)
    checks.append({"name": name, "calc": calc, "exp": exp, "ok": bool(good)})


def ws(m):
    mm = np.asarray(m, bool) & ok
    return float(w[mm].sum())


def pct(num, den):
    dd = np.asarray(den, bool) & ok
    nn = np.asarray(num, bool) & dd
    return float(w[nn].sum() / w[dd].sum() * 100) if w[dd].sum() else np.nan


def mean(x, m):
    mm = np.asarray(m, bool) & ok
    return float((x[mm] * w[mm]).sum() / w[mm].sum()) if w[mm].sum() else np.nan


chk("pop M", round(float(w[ok].sum() / 1e6), 2), 200.79, 0.02)
chk("n valid", int(ok.sum()), 10682, 0)
chk("F1 cases n", int(ANY.sum()), 985, 0)
chk("F1 cases M", round(ws(ANY) / 1e6, 2), 13.82, 0.02)
chk("F1 inv n", int(OCC.sum()), 382, 0)
chk("F1 inv M", round(ws(OCC) / 1e6, 2), 5.44, 0.02)
chk("F1 inv pct", round(ws(OCC) / ws(ANY) * 100, 1), 39.4, 0.1)

O2 = O
chk("F2 male sens126", round(pct(F & O2 & ~FEM, O2 & ~FEM), 1), 54.2, 0.1)
chk("F2 female sens126", round(pct(F & O2 & FEM, O2 & FEM), 1), 34.6, 0.1)
chk("F2 female sens116", round(pct((d.LBXGLU >= 116).values & O2 & FEM, O2 & FEM), 1), 55.7, 0.1)
for thr, exp in [(126, 2.7), (116, 6.8), (114, 8.5)]:
    chk("F2 female pos %d" % thr, round(pct((d.LBXGLU >= thr).values & FEM, FEM), 1), exp, 0.1)
for thr, exp in [(6.5, 24.0), (6.4, 27.5), (6.2, 37.4)]:
    chk("F2 female A1c sens %.1f" % thr, round(pct((d.a1c >= thr).values & O2 & FEM, O2 & FEM), 1), exp, 0.1)
chk("F2 male A1c sens6.5", round(pct((d.a1c >= 6.5).values & O2 & ~FEM, O2 & ~FEM), 1), 34.7, 0.1)
for thr, exp in [(6.5, 1.8), (6.2, 4.1)]:
    chk("F2 female A1c pos %.1f" % thr, round(pct((d.a1c >= thr).values & FEM, FEM), 1), exp, 0.1)

for lab, lo, hi in [("140-199", 140, 200), ("200-299", 200, 300), ("ge300", 300, 9999)]:
    m = (d.ogtt2h >= lo).values & (d.ogtt2h < hi).values
    for sex, sm in [("women", FEM), ("men", ~FEM)]:
        chk("F3 %s %s n" % (lab, sex), int((m & sm).sum()), {"140-199 women": 948, "140-199 men": 925,
                                                             "200-299 women": 319, "200-299 men": 311,
                                                             "ge300 women": 49, "ge300 men": 66}[lab + " " + sex], 0)
        chk("F3 %s %s FPG" % (lab, sex), round(mean(d.LBXGLU.values, m & sm), 1),
            {"140-199 women": 103.6, "140-199 men": 108.1, "200-299 women": 116.5, "200-299 men": 125.1,
             "ge300 women": 192.6, "ge300 men": 218.1}[lab + " " + sex], 0.1)

# F5
def nm(m):
    t = ws(m)
    e = ws(np.asarray(m, bool) & OCC)
    return round(t / 1e6, 2), round(e / 1e6, 3), round(t / e, 1)


for name, m, exp in [
    ("F5 45-70 lean", (AGE >= 45) & (AGE <= 70) & (BMI < 25), (23.23, 0.396, 58.6)),
    ("F5 ge71", AGE >= 71, (18.33, 2.085, 8.8)),
    ("F5 45-70 ge25", (AGE >= 45) & (AGE <= 70) & (BMI >= 25), (60.05, 1.998, 30.1)),
    ("F5 35-44 ge25", (AGE >= 35) & (AGE <= 44) & (BMI >= 25), (27.58, 0.47, 58.7)),
    ("F5 45-70 any", (AGE >= 45) & (AGE <= 70), (83.77, 2.414, 34.7))]:
    a = nm(m)
    chk(name + " pop", a[0], exp[0], 0.05)
    chk(name + " extra", a[1], exp[1], 0.01)
    chk(name + " NNT", a[2], exp[2], 0.2)

# rules
R = {"age>=45": AGE >= 45,
     "USPSTF": (AGE >= 35) & (AGE <= 70) & (BMI >= 25),
     "BMI>=30": BMI >= 30,
     "ADA_approx": (AGE >= 35) | (BMI >= 25)}
EXP = {"age>=45": (50.8, 102.1, 4.5, 44.1, 6.8, 22.7),
       "USPSTF": (43.6, 87.63, 2.47, 28.2, 21.5, 35.5),
       "BMI>=30": (33.9, 67.99, 2.07, 30.4, 24.4, 32.9),
       "ADA_approx": (88.0, 176.78, 5.36, 30.3, 0.6, 33.0)}
for r, m in R.items():
    t = ws(m)
    e = ws(np.asarray(m, bool) & OCC)
    miss = ws(~np.asarray(m, bool) & OCC) / ws(ANY) * 100
    a = (round(t / ws(pd.Series(True, index=d.index)) * 100, 1), round(t / 1e6, 2), round(e / 1e6, 2),
         round(e / t * 1000, 1), round(miss, 1), round(t / e, 1))
    for i, lab in enumerate(["tested%", "testedM", "extraM", "per1000", "miss%", "NNS"]):
        chk("rule %s %s" % (r, lab), a[i], EXP[r][i], 0.2)

# interaction
caps = {}
for key, m in [("F_lean", FEM & LEAN), ("F_nonlean", FEM & ~LEAN),
               ("M_lean", ~FEM & LEAN), ("M_nonlean", ~FEM & ~LEAN)]:
    caps[key] = pct(ANY & (F | A) & m, ANY & m)
    chk("capture " + key, round(caps[key], 1), {"F_lean": 25.3, "F_nonlean": 55.1,
                                                "M_lean": 70.4, "M_nonlean": 71.1}[key], 0.1)
rd = (caps["F_lean"] - caps["M_lean"]) - (caps["F_nonlean"] - caps["M_nonlean"])
chk("additive pp", round(rd, 1), -29.1, 0.1)
p = [caps[k] / 100 for k in ["F_lean", "M_lean", "F_nonlean", "M_nonlean"]]
orr = (p[0] / (1 - p[0])) / (p[1] / (1 - p[1])) / ((p[2] / (1 - p[2])) / (p[3] / (1 - p[3])))
chk("OR ratio", round(orr, 3), 0.286, 0.005)

# treatment
drug = (d[["statin", "acei", "arb", "sglt2", "glp1"]].fillna(0).sum(axis=1) > 0).values
htn = (d.sbp >= 130).values
ckd = ((d.egfr < 60) | (d.uacr >= 30)).values
ind = drug | htn | ckd
chk("treat anydrug", round(pct(drug & OCC, OCC), 1), 51.2, 0.1)
chk("treat htn", round(pct(htn & OCC, OCC), 1), 44.5, 0.1)
chk("treat ckd", round(pct(ckd & OCC, OCC), 1), 32.3, 0.1)
chk("treat anyind", round(pct(ind & OCC, OCC), 1), 75.9, 0.1)
chk("treat lean women", round(pct(ind & OCC & FEM & LEAN, OCC & FEM & LEAN), 1), 80.2, 0.1)

# NNT by age
for lab, lo, hi, sex, exp in [("45-54 F", 45, 54, FEM, 42.9), ("45-54 M", 45, 54, ~FEM, 428.7),
                              ("55-64 F", 55, 64, FEM, 47.2), ("55-64 M", 55, 64, ~FEM, 120.5),
                              ("65-70 F", 65, 70, FEM, 29.9), ("65-70 M", 65, 70, ~FEM, 65.3),
                              ("71+ F", 71, 120, FEM, 9.5), ("71+ M", 71, 120, ~FEM, 14.9)]:
    m = sex & (AGE >= lo) & (AGE <= hi) & LEAN
    t = ws(m)
    e = ws(m & OCC)
    chk("NNT " + lab, round(t / e, 1), exp, 0.2)

# race
for rv, lab, ef, em in [(3, "White", 44.8, 68.1), (4, "Black", 72.0, 78.6), (1, "Mexican", 53.0, 78.6)]:
    chk("race %s F" % lab, round(pct(ANY & (F | A) & FEM & (d.RIDRETH1 == rv).values,
                                     ANY & FEM & (d.RIDRETH1 == rv).values), 1), ef, 0.1)
    chk("race %s M" % lab, round(pct(ANY & (F | A) & ~FEM & (d.RIDRETH1 == rv).values,
                                     ANY & ~FEM & (d.RIDRETH1 == rv).values), 1), em, 0.1)

# mortality HR（WTSOG2YR/6 + coxw.py，与 third_freeze_mortality 同口径）
import sys as _sys
_sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "脚本")))
from coxw import hr as _hr  # noqa: E402

_d = d.copy()
_d["w"] = w
_d["anypos"] = F | A | O
_d["hidden"] = O & ~F & ~A
_d["grp"] = np.where(_d.hidden, 1, np.where(~_d.anypos, 0, np.nan))
EXP_HR = {
    ("all_cause", "all"): 1.60, ("all_cause", "women"): 1.92, ("all_cause", "men"): 1.33,
    ("cv", "all"): 1.80, ("cv", "women"): 2.70, ("cv", "men"): 1.19,
}
for _tname, _ev in [("all_cause", "ev"), ("cv", "ev_cvd")]:
    for _k, _m in [("all", np.ones(len(_d), bool)), ("women", FEM), ("men", ~FEM)]:
        _x = _d[_m].dropna(subset=["t10", _ev, "grp", "w"]).copy()
        _x = _x[_x.grp.notna() & (_x.w > 0)]
        _X = np.column_stack([_x.grp.values, _x.RIDAGEYR.values])
        try:
            _r = _hr(_X, _x.t10.values, _x[_ev].values, _x.w.values,
                     label="%s|%s|age" % (_tname, _k))
            chk("HR %s %s" % (_tname, _k), round(_r["hr"], 2), EXP_HR[(_tname, _k)], 0.03)
        except np.linalg.LinAlgError:
            checks.append({"name": "HR %s %s" % (_tname, _k), "calc": "singular", "exp": "-", "ok": False})

out = {"checks": checks, "summary": {"total": len(checks), "pass": sum(1 for c in checks if c["ok"]),
                                      "fail": sum(1 for c in checks if not c["ok"])}}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for c in checks:
    print(("PASS " if c["ok"] else "FAIL ") + "%-30s calc=%-9s exp=%s" % (c["name"], c["calc"], c["exp"]))
print("SUMMARY", out["summary"])
print("written", OUT)
