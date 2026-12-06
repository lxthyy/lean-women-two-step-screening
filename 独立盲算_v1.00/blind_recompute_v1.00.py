# -*- coding: utf-8 -*-
r"""
blind_recompute_v1.00.py — 独立盲算（不 import 任何旧脚本、不读旧 JSON 结果）
只读：冻结复现包_v1.00\数据\ogtt_dataset_v1.00.csv
对照：00_第二次冻结清单_最终版.md 中的数字
输出：blind_recompute_v1.00.json + 控制台 PASS/FAIL 表
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
OUT = os.path.join(HERE, "blind_recompute_v1.00.json")
rng = np.random.default_rng(20261205)

d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["any"] = d.F | d.A | d.O
d["occ"] = d.O & ~d.F & ~d.A
d["female"] = d.RIAGENDR == 2
d["lean"] = d.BMXBMI < 25
d["age"] = d.RIDAGEYR
d["bmi"] = d.BMXBMI
w = d.w

checks = []


def chk(name, calc, exp, tol=0.06):
    try:
        ok = abs(float(calc) - float(exp)) <= tol
    except (TypeError, ValueError):
        ok = str(calc) == str(exp)
    checks.append({"name": name, "calc": calc, "exp": exp, "ok": bool(ok)})


def wm(x, m):
    return float(np.average(x[m], weights=w[m])) if m.sum() else np.nan


def wsum(m):
    return float(w[m].sum())


def pct(m_num, m_den):
    return float(wsum(m_num) / wsum(m_den) * 100) if wsum(m_den) else np.nan


# ---- 权重 ----
chk("sum(w) M", round(wsum(pd.Series(True, index=d.index)) / 1e6, 2), 179.85, 0.1)
chk("max|w-WTSAF2YR/6|", float((w - d.WTSAF2YR / 6).abs().max()), 0.0, 1e-8)
chk("corr(w,WTSAF2YR)", float(w.corr(d.WTSAF2YR / 6)), 1.0, 1e-6)

# ---- F1 ----
occ = d[d.occ]
chk("F1 occult n", len(occ), 382, 0)
chk("F1 occult 2hPG>=200", int((occ.ogtt2h >= 200).sum()), 382, 0)
chk("F1 occult 140-199", int(((occ.ogtt2h >= 140) & (occ.ogtt2h < 200)).sum()), 0, 0)
chk("F1 occult M", round(wsum(d.occ) / 1e6, 2), 4.90, 0.02)
chk("F1 all diabetes n", int(d["any"].sum()), 985, 0)
chk("F1 all diabetes M", round(wsum(d["any"]) / 1e6, 2), 12.47, 0.02)
chk("F1 hidden share %", round(wsum(d.occ) / wsum(d["any"]) * 100, 1), 39.2, 0.1)

# ---- F2：2hPG>=200 分母 ----
o2 = d[d.ogtt2h >= 200]
for sex, m in [("men", ~o2.female), ("women", o2.female)]:
    s = o2[m]
    chk("F2 %s n" % sex, len(s), 377 if sex == "men" else 368, 0)
    chk("F2 %s FPG>=126 sens" % sex, round(float(s.w[s.LBXGLU >= 126].sum() / s.w.sum() * 100), 1),
        54.3 if sex == "men" else 34.4, 0.1)
women = o2[o2.female]
chk("F2 women FPG>=116 sens", round(float(women.w[women.LBXGLU >= 116].sum() / women.w.sum() * 100), 1), 55.5, 0.1)
wf = d[d.female]
chk("F2 women FPG>=126 pos%", round(float(wf.w[wf.LBXGLU >= 126].sum() / wf.w.sum() * 100), 1), 2.7, 0.1)
chk("F2 women FPG>=116 pos%", round(float(wf.w[wf.LBXGLU >= 116].sum() / wf.w.sum() * 100), 1), 6.9, 0.1)
for thr in [6.5, 6.4]:
    chk("F2 women A1c>=%.1f sens" % thr, round(float(women.w[women.a1c >= thr].sum() / women.w.sum() * 100), 1),
        23.8 if thr == 6.5 else 27.3, 0.1)
chk("F2 men A1c>=6.5 sens", round(float(o2[~o2.female].w[o2[~o2.female].a1c >= 6.5].sum() / o2[~o2.female].w.sum() * 100), 1), 34.7, 0.1)
chk("F2 women A1c>=6.2 sens", round(float(women.w[women.a1c >= 6.2].sum() / women.w.sum() * 100), 1), 37.4, 0.1)
chk("F2 women A1c>=6.5 pos%", round(float(wf.w[wf.a1c >= 6.5].sum() / wf.w.sum() * 100), 1), 1.8, 0.1)
chk("F2 women A1c>=6.2 pos%", round(float(wf.w[wf.a1c >= 6.2].sum() / wf.w.sum() * 100), 1), 4.1, 0.1)

# ---- F3 ----
for lab, lo, hi in [("140-199", 140, 200), ("200-299", 200, 300), ("ge300", 300, 9999)]:
    m = (d.ogtt2h >= lo) & (d.ogtt2h < hi)
    for sex, sm in [("women", d.female), ("men", ~d.female)]:
        s = d[m & sm]
        pre = "F3 %s %s" % (lab, sex)
        chk(pre + " n", len(s), {"140-199 women": 948, "140-199 men": 925, "200-299 women": 319,
                                  "200-299 men": 311, "ge300 women": 49, "ge300 men": 66}[pre.replace("F3 ", "")], 0)
        chk(pre + " FPG", round(wm(s.LBXGLU.values, pd.Series(True, index=s.index)) if False else float(np.average(s.LBXGLU, weights=s.w)), 1),
            {"140-199 women": 103.6, "140-199 men": 108.1, "200-299 women": 116.5, "200-299 men": 125.1,
             "ge300 women": 192.1, "ge300 men": 219.0}[pre.replace("F3 ", "")], 0.1)
        chk(pre + " A1c", round(float(np.average(s.a1c, weights=s.w)), 2),
            {"140-199 women": 5.58, "140-199 men": 5.57, "200-299 women": 5.93, "200-299 men": 6.04,
             "ge300 women": 8.15, "ge300 men": 8.98}[pre.replace("F3 ", "")], 0.01)

# ---- F4 ----
drug_cols = ["statin", "acei", "arb", "sglt2", "glp1"]
drug_any = d[drug_cols].fillna(0).sum(axis=1) > 0
drug_missing = d[drug_cols].isna().any(axis=1)
for lab, m in [("drug", drug_any & ~drug_missing), ("nodrug", ~drug_any & ~drug_missing)]:
    s = d[m]
    c = s[s["any"]]
    neg = s[~s.F & ~s.A]
    chk("F4 %s M" % lab, round(float(s.w.sum() / 1e6), 1), 39.1 if lab == "drug" else 128.9, 0.2)
    chk("F4 %s capture" % lab, round(float(c.w[c.F | c.A].sum() / c.w.sum() * 100), 1), 55.6 if lab == "drug" else 65.0, 0.1)
    chk("F4 %s posttest" % lab, round(float(neg.w[neg.O].sum() / neg.w.sum() * 100), 1), 6.9 if lab == "drug" else 1.8, 0.1)
for alab, am in [("<60", d.age < 60), (">=60", d.age >= 60)]:
    for lab, m in [("drug", drug_any & ~drug_missing & am), ("nodrug", ~drug_any & ~drug_missing & am)]:
        s = d[m]
        c = s[s["any"]]
        neg = s[~s.F & ~s.A]
        chk("F4 %s %s capture" % (alab, lab), round(float(c.w[c.F | c.A].sum() / c.w.sum() * 100), 1),
            {"<60drug": 68.7, "<60nodrug": 68.8, ">=60drug": 50.5, ">=60nodrug": 57.1}[alab + lab], 0.1)
        chk("F4 %s %s posttest" % (alab, lab), round(float(neg.w[neg.O].sum() / neg.w.sum() * 100), 1),
            {"<60drug": 3.0, "<60nodrug": 1.2, ">=60drug": 10.2, ">=60nodrug": 5.4}[alab + lab], 0.1)

# ---- F5 ----
def nnt(m):
    t = wsum(m)
    e = wsum(m & d.occ)
    return round(t / 1e6, 2), round(e / 1e6, 2), round(e / t * 1000, 1), round(t / e, 1)


def show_nnt(name, m, exp):
    p, e, per, n = nnt(m)
    chk(name + " pop", p, exp[0], 0.05)
    chk(name + " extra", e, exp[1], 0.02)
    chk(name + " per1000", per, exp[2], 0.1)
    chk(name + " NNT", n, exp[3], 0.1)


show_nnt("F5 45-70 BMI<25", (d.age >= 45) & (d.age <= 70) & (d.BMXBMI < 25), (21.24, 0.36, 16.8, 59.4))
show_nnt("F5 age>=71", d.age >= 71, (16.40, 1.87, 113.9, 8.8))
show_nnt("F5 45-70 BMI>=25", (d.age >= 45) & (d.age <= 70) & (d.BMXBMI >= 25), (54.95, 1.80, 32.7, 30.6))
show_nnt("F5 35-44 BMI>=25", (d.age >= 35) & (d.age <= 44) & (d.BMXBMI >= 25), (24.90, 0.43, 17.3, 57.9))
show_nnt("F5 45-70 any", (d.age >= 45) & (d.age <= 70), (76.65, 2.17, 28.4, 35.3))

# ---- 六规则 ----
RULES = {
    "age>=45": d.age >= 45,
    "USPSTF": (d.age >= 35) & (d.age <= 70) & (d.bmi >= 25),
    "BMI>=30": d.bmi >= 30,
    "age>=45 or BMI>=25": (d.age >= 45) | (d.bmi >= 25),
    "age>=35 or BMI>=25": (d.age >= 35) | (d.bmi >= 25),
    "age 40-74": (d.age >= 40) & (d.age <= 74),
    "universal": pd.Series(True, index=d.index),
}
for rname, m in RULES.items():
    t = wsum(m)
    e = wsum(m & d.occ)
    miss = wsum(~m & d.occ) / wsum(d["any"]) * 100
    chk("rule %s tested%%" % rname, round(t / wsum(pd.Series(True, index=d.index)) * 100, 1),
        {"age>=45": 51.7, "USPSTF": 44.4, "BMI>=30": 33.8, "age>=45 or BMI>=25": 82.8,
         "age>=35 or BMI>=25": 88.5, "age 40-74": 55.4, "universal": 100.0}[rname], 0.1)
    chk("rule %s extra M" % rname, round(e / 1e6, 2),
        {"age>=45": 4.04, "USPSTF": 2.23, "BMI>=30": 1.84, "age>=45 or BMI>=25": 4.66,
         "age>=35 or BMI>=25": 4.82, "age 40-74": 3.02, "universal": 4.90}[rname], 0.02)
    chk("rule %s per1000" % rname, round(e / t * 1000, 1),
        {"age>=45": 43.4, "USPSTF": 27.9, "BMI>=30": 30.3, "age>=45 or BMI>=25": 31.3,
         "age>=35 or BMI>=25": 30.3, "age 40-74": 30.3, "universal": 27.2}[rname], 0.1)
    chk("rule %s NNT" % rname, round(t / e, 1),
        {"age>=45": 23.0, "USPSTF": 35.8, "BMI>=30": 33.0, "age>=45 or BMI>=25": 32.0,
         "age>=35 or BMI>=25": 33.0, "age 40-74": 33.0, "universal": 36.7}[rname], 0.1)
    chk("rule %s missed%%" % rname, round(miss, 1),
        {"age>=45": 6.8, "USPSTF": 21.4, "BMI>=30": 24.5, "age>=45 or BMI>=25": 1.9,
         "age>=35 or BMI>=25": 0.6, "age 40-74": 15.0, "universal": 0.0}[rname], 0.1)

# ---- 交互 ----
def cap4(s):
    c = s[s["any"]]
    return float(c.w[c.F | c.A].sum() / c.w.sum()) * 100 if c.w.sum() else np.nan


chk("B1 lean women", round(cap4(d[d.female & d.lean]), 1), 24.9, 0.1)
chk("B1 lean men", round(cap4(d[~d.female & d.lean]), 1), 70.7, 0.1)
chk("B1 nonlean women", round(cap4(d[d.female & ~d.lean]), 1), 54.9, 0.1)
chk("B1 nonlean men", round(cap4(d[~d.female & ~d.lean]), 1), 71.2, 0.1)
p = [cap4(d[d.female & d.lean]) / 100, cap4(d[~d.female & d.lean]) / 100,
     cap4(d[d.female & ~d.lean]) / 100, cap4(d[~d.female & ~d.lean]) / 100]
rd = (p[0] - p[1]) - (p[2] - p[3])
chk("B1 RD interaction pp", round(rd * 100, 1), -29.5, 0.1)
orr = (p[0] / (1 - p[0])) / (p[1] / (1 - p[1])) / ((p[2] / (1 - p[2])) / (p[3] / (1 - p[3])))
chk("B1 OR ratio", round(orr, 2), 0.28, 0.01)

# ---- 治疗指征 ----
occ2 = d[d.occ].copy()
for c in drug_cols:
    occ2[c] = occ2[c].fillna(0)
occ2["anydrug"] = (occ2[drug_cols].sum(axis=1) > 0).astype(int)
occ2["htn"] = (occ2.sbp >= 130).astype(int)
occ2["ckd"] = ((occ2.egfr < 60) | (occ2.uacr >= 30)).astype(int)
occ2["anyind"] = ((occ2.anydrug == 1) | (occ2.htn == 1) | (occ2.ckd == 1)).astype(int)
chk("treat anydrug", round(float(occ2.w[occ2.anydrug == 1].sum() / occ2.w.sum() * 100), 1), 50.8, 0.1)
chk("treat htn", round(float(occ2.w[occ2.htn == 1].sum() / occ2.w.sum() * 100), 1), 44.9, 0.1)
chk("treat ckd", round(float(occ2.w[occ2.ckd == 1].sum() / occ2.w.sum() * 100), 1), 32.1, 0.1)
chk("treat any indication", round(float(occ2.w[occ2.anyind == 1].sum() / occ2.w.sum() * 100), 1), 75.8, 0.1)
lw = occ2[occ2.female & occ2.lean]
chk("treat lean women any indication", round(float(lw.w[lw.anyind == 1].sum() / lw.w.sum() * 100), 1), 80.1, 0.1)

# ---- 年龄×BMI×性别 NNT ----
for alab, li, hi in [("45-54", 45, 54), ("55-64", 55, 64), ("65-70", 65, 70), ("71+", 71, 120)]:
    for sex, sm in [("women", d.female), ("men", ~d.female)]:
        m = sm & (d.age >= li) & (d.age <= hi) & (d.BMXBMI < 25)
        p, e, per, n = nnt(m)
        chk("NNT %s %s" % (alab, sex), n, {"45-54 women": 43.5, "45-54 men": 429.8, "55-64 women": 46.6,
                                            "55-64 men": 125.6, "65-70 women": 29.8, "65-70 men": 66.9,
                                            "71+ women": 9.5, "71+ men": 15.3}[alab + " " + sex], 0.2)
for sex, sm in [("women", d.female), ("men", ~d.female)]:
    m = sm & (d.age >= 45) & (d.BMXBMI < 25)
    p, e, per, n = nnt(m)
    chk("NNT 45+ %s pop" % sex, p, 15.65 if sex == "women" else 11.06, 0.05)
    chk("NNT 45+ %s extra" % sex, e, 0.644 if sex == "women" else 0.202, 0.01)
    chk("NNT 45+ %s NNT" % sex, n, 24.3 if sex == "women" else 54.8, 0.2)

# ---- 种族 ----
for rv, lab in [(3, "White"), (4, "Black"), (1, "Mexican")]:
    for sex, sm in [("women", d.female), ("men", ~d.female)]:
        s = d[(d.RIDRETH1 == rv) & sm]
        chk("race %s %s" % (lab, sex), round(cap4(s), 1),
            {"White women": 44.6, "White men": 68.4, "Black women": 71.7, "Black men": 78.5,
             "Mexican women": 52.6, "Mexican men": 78.4}[lab + " " + sex], 0.1)

# ---- bootstrap：NNS CI + RD CI ----
strata = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    strata.setdefault(st, []).append(g.index.values)

BOOT = 600
rule_boot = {r: [] for r in ["age>=45", "USPSTF", "BMI>=30"]}
rd_boot = []
for _ in range(BOOT):
    idx = []
    for st, blocks in strata.items():
        pick = rng.integers(0, len(blocks), len(blocks))
        for j in pick:
            idx.append(blocks[j])
    s = d.loc[np.concatenate(idx)]
    for r in rule_boot:
        if r == "age>=45":
            m = s.age >= 45
        elif r == "USPSTF":
            m = (s.age >= 35) & (s.age <= 70) & (s.bmi >= 25)
        else:
            m = s.bmi >= 30
        t = float(s.w[m].sum())
        e = float(s.w[m & s.occ].sum())
        rule_boot[r].append(t / e if e else np.nan)
    q = [cap4(s[s.female & s.lean]) / 100, cap4(s[~s.female & s.lean]) / 100,
         cap4(s[s.female & ~s.lean]) / 100, cap4(s[~s.female & ~s.lean]) / 100]
    rd_boot.append((q[0] - q[1]) - (q[2] - q[3]))


def ci(v):
    v = np.array(v, dtype=float)
    v = v[np.isfinite(v)]
    return None if not len(v) else [round(float(np.percentile(v, 2.5)), 1), round(float(np.percentile(v, 97.5)), 1)]


chk("NNS CI age>=45 lo", ci(rule_boot["age>=45"])[0], 21.1, 0.3)
chk("NNS CI age>=45 hi", ci(rule_boot["age>=45"])[1], 25.5, 0.3)
chk("NNS CI USPSTF lo", ci(rule_boot["USPSTF"])[0], 31.7, 0.3)
chk("NNS CI USPSTF hi", ci(rule_boot["USPSTF"])[1], 40.9, 0.3)
chk("NNS CI BMI>=30 lo", ci(rule_boot["BMI>=30"])[0], 29.2, 0.3)
chk("NNS CI BMI>=30 hi", ci(rule_boot["BMI>=30"])[1], 37.8, 0.3)
rci = [round(x * 100, 1) for x in ci(rd_boot)]
chk("RD CI lo", rci[0], -40.0, 0.5)
chk("RD CI hi", rci[1], -20.0, 0.5)

out = {"meta": {"n": int(len(d)), "boot": BOOT, "src": SRC}, "checks": checks,
       "summary": {"total": len(checks), "pass": sum(1 for c in checks if c["ok"]),
                   "fail": sum(1 for c in checks if not c["ok"])}}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for c in checks:
    print(("PASS " if c["ok"] else "FAIL ") + "%-34s calc=%-10s exp=%s" % (c["name"], c["calc"], c["exp"]))
print("\nSUMMARY", out["summary"])
print("written", OUT)
