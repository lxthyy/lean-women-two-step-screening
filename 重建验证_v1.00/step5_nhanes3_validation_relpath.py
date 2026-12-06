# -*- coding: utf-8 -*-
r"""
step5_nhanes3_validation.py
外部验证：NHANES III (1988–1994) OGTT 亚样本（40–74 岁）中复算
"仅 2hPG 阳性（FPG<126 且 HbA1c<6.5）"占全部血糖异常的比例，并按性别/BMI 分层。

数据来源（CDC 原始固定宽度文件，已下载至 _nhanes3/）：
  lab.dat   -> G1P(空腹血糖) G2P(2h血糖) GHP(HbA1c) HSSEX HSAGEIR 权重 WTPFEX6
  exam.dat  -> BMPBMI
  DIQ.xpt   -> DIQ010 (是否已诊断糖尿病)
  nh3_mort.dat -> 死亡链接 (2019 公共版)

口径与主分析完全一致：FPG>=126 / HbA1c>=6.5% / 2hPG>=200 mg/dL；
盲区 = 2hPG>=200 且 FPG<126 且 HbA1c<6.5%。
"""
import json
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

D = os.path.dirname(os.path.abspath(__file__))
N3 = os.path.join(D, "..", "99_外部数据", "NHANES_III")
MAIN = os.path.join(D, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv")
CACHE = os.path.join(D, "..", "99_外部数据", "nhanes_主缓存_286XPT")


# ---------------- NHANES III ----------------
lab_cols = {
    "SEQN": (0, 5), "DMARACER": (12, 13), "HSSEX": (14, 15), "HSAGEIR": (15, 17),
    "DMPPIR": (33, 39), "SDPPSU6": (40, 41), "SDPSTRA6": (41, 43),
    "WTPFEX6": (58, 67), "GHP": (1860, 1864), "G1P": (1865, 1870), "G2P": (1884, 1889),
}
lab = pd.read_fwf(os.path.join(N3, "lab.dat"), colspecs=list(lab_cols.values()),
                  names=list(lab_cols), header=None)
for c in ("GHP", "G1P", "G2P"):
    lab.loc[lab[c].isin([8888, 88888]), c] = np.nan

exam = pd.read_fwf(os.path.join(N3, "exam.dat"), colspecs=[(0, 5), (1523, 1527)],
                   names=["SEQN", "BMPBMI"], header=None)
exam.loc[exam.BMPBMI >= 8888, "BMPBMI"] = np.nan

adult = pd.read_fwf(os.path.join(N3, "adult.dat"), colspecs=[(0, 5), (1560, 1561)],
                    names=["SEQN", "HAD1"], header=None)  # HAD1: 医生是否告知糖尿病

mort = pd.read_fwf(os.path.join(N3, "nh3_mort.dat"),
                   colspecs=[(0, 5), (14, 15), (15, 16), (16, 19), (42, 45), (45, 48)],
                   names=["SEQN", "ELIGSTAT", "MORTSTAT", "UCOD", "PERMTH_INT", "PERMTH_EXM"],
                   header=None)
for c in ("ELIGSTAT", "MORTSTAT", "PERMTH_INT", "PERMTH_EXM"):
    mort[c] = pd.to_numeric(mort[c], errors="coerce")

d = lab.merge(exam, on="SEQN", how="left").merge(adult, on="SEQN", how="left") \
       .merge(mort, on="SEQN", how="left")
d["age"] = d.HSAGEIR
d["female"] = d.HSSEX == 2
d["bmi"] = d.BMPBMI
d["w"] = d.WTPFEX6
d["stratum"] = d.SDPSTRA6
d["psu"] = d.SDPPSU6

# 队列：40–74 岁（NHANES III OGTT 的设计年龄范围）、无自报糖尿病、三检齐全
coh = d[(d.age >= 40) & (d.age <= 74)]
coh = coh[coh.HAD1 != 1]
coh = coh.dropna(subset=["G1P", "G2P", "GHP", "bmi", "w"])
coh = coh[(coh.w > 0) & coh.stratum.notna() & coh.psu.notna()].copy()

coh["F"] = coh.G1P >= 126
coh["A"] = coh.GHP >= 6.5
coh["O"] = coh.G2P >= 200
coh["any"] = coh.F | coh.A | coh.O
coh["hidden"] = coh.O & ~coh.F & ~coh.A
coh["stratum"] = coh.stratum.astype(int)
coh["psu"] = coh.psu.astype(int)

# 10 年死亡随访（自体检日起）
coh["ev"] = ((coh.MORTSTAT == 1) & (coh.PERMTH_EXM <= 120)).astype(int)
coh["t10"] = coh.PERMTH_EXM.clip(upper=120)
coh.loc[coh.PERMTH_EXM.isna(), ["ev", "t10"]] = np.nan


def share(df, mask):
    s = df[mask]
    den = float(s.w[s["any"]].sum())
    return (float(s.w[s["hidden"]].sum()) / den * 100 if den > 0 else np.nan), int(len(s))


def contrast(df):
    w, _ = share(df, df.female)
    m, _ = share(df, ~df.female)
    return {"women": w, "men": m, "diff": w - m}


def boot_ci(df, reps=600, seed=20261103, fn=None):
    gpsu = {}
    for (st, p), idx in df.groupby(["stratum", "psu"]).indices.items():
        gpsu.setdefault(st, []).append(idx)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(reps):
        idx = []
        for st, pl in gpsu.items():
            pick = rng.integers(0, len(pl), len(pl))
            for j in pick:
                idx.append(pl[j])
        b = df.iloc[np.concatenate(idx)].copy()
        b["w"] = b.w / b.w.mean() * df.w.mean()
        vals.append((fn or contrast)(b)["diff"])
    return [round(float(np.percentile(vals, 2.5)), 1), round(float(np.percentile(vals, 97.5)), 1)]


def boot_share(df, mask, reps=600, seed=20261103):
    """单个比例的设计bootstrap CI。"""
    s = df[mask].copy()
    gpsu = {}
    for (st, p), idx in s.groupby(["stratum", "psu"]).indices.items():
        gpsu.setdefault(st, []).append(idx)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(reps):
        idx = []
        for st, pl in gpsu.items():
            pick = rng.integers(0, len(pl), len(pl))
            for j in pick:
                idx.append(pl[j])
        b = s.iloc[np.concatenate(idx)]
        den = float(b.w[b["any"]].sum())
        vals.append(float(b.w[b["hidden"]].sum()) / den * 100 if den > 0 else np.nan)
    return [round(float(np.percentile(vals, 2.5)), 1), round(float(np.percentile(vals, 97.5)), 1)]


def subgroup(df, mask, label):
    sub = df[mask]
    c = contrast(sub)
    return {"subgroup": label, "n": int(len(sub)),
            "women_pct": round(c["women"], 1), "men_pct": round(c["men"], 1),
            "diff_pp": round(c["diff"], 1),
            "diff_ci": boot_ci(sub),
            "women_ci": boot_share(sub, sub.female),
            "men_ci": boot_share(sub, ~sub.female)}


out = {"n": int(len(coh)), "population_millions": round(float(coh.w.sum()) / 1e6, 1),
       "age_mean": round(float(np.average(coh.age, weights=coh.w)), 1)}

# 表型分布
tbl = []
for name, m in [("all three", coh.F & coh.A & coh.O), ("FPG only", coh.F & ~coh.A & ~coh.O),
                ("HbA1c only", coh.A & ~coh.F & ~coh.O), ("2hPG only", coh.hidden),
                ("two tests", (coh.F.astype(int) + coh.A.astype(int) + coh.O.astype(int)) == 2)]:
    tbl.append({"phenotype": name, "n": int(m.sum()),
                "pct": round(float(coh.w[m].sum() / coh.w.sum() * 100), 2),
                "millions": round(float(coh.w[m].sum()) / 1e6, 2)})
out["phenotypes"] = tbl

out["overall"] = {
    "n_dysglycaemia": int(coh["any"].sum()),
    "invisible_share_pct": round(float(coh.w[coh.hidden].sum() / coh.w[coh["any"]].sum() * 100), 1),
}
out["sex"] = {"women_pct": round(share(coh, coh.female)[0], 1),
              "men_pct": round(share(coh, ~coh.female)[0], 1),
              "women_ci": boot_share(coh, coh.female),
              "men_ci": boot_share(coh, ~coh.female),
              "diff_pp": round(contrast(coh)["diff"], 1),
              "diff_ci": boot_ci(coh),
              "n_women": int(coh.female.sum()), "n_men": int((~coh.female).sum())}

out["by_bmi"] = [subgroup(coh, coh.bmi < 25, "BMI<25"),
                 subgroup(coh, (coh.bmi >= 25) & (coh.bmi < 30), "BMI 25-30"),
                 subgroup(coh, coh.bmi >= 30, "BMI>=30")]
out["by_age"] = [subgroup(coh, (coh.age >= 40) & (coh.age < 55), "40-54"),
                 subgroup(coh, (coh.age >= 55) & (coh.age < 65), "55-64"),
                 subgroup(coh, (coh.age >= 65) & (coh.age <= 74), "65-74")]

# 2hPG 阳性者的指标水平（机制）
o = coh[coh.O]
rows = []
for fem, lab_ in [(False, "men"), (True, "women")]:
    s = o[o.female == fem]
    rows.append({"sex": lab_, "n": int(len(s)),
                 "mean_fpg": round(float(np.average(s.G1P, weights=s.w)), 1),
                 "mean_a1c": round(float(np.average(s.GHP, weights=s.w)), 2),
                 "mean_2hpg": round(float(np.average(s.G2P, weights=s.w)), 1),
                 "mean_bmi": round(float(np.average(s.bmi, weights=s.w)), 1),
                 "mean_age": round(float(np.average(s.age, weights=s.w)), 1)})
out["among_2hpg_positive"] = rows

# 定义敏感性：只用一个前置试验时性别差是否仍在
sens = []
for name, mask in [("FPG only", coh.O & ~coh.F), ("HbA1c only", coh.O & ~coh.A)]:
    r = {"definition": name}
    for fem, lab_ in [(True, "women"), (False, "men")]:
        s = coh[(coh.female == fem) & coh["any"]]
        r[lab_] = round(float(coh.loc[(coh.female == fem) & mask, "w"].sum() / s.w.sum() * 100), 1)
    r["diff_pp"] = round(r["women"] - r["men"], 1)
    sens.append(r)
out["definition_sensitivity"] = sens


# 死亡（coxw：无惩罚加权 Cox，年龄校正）
import sys
sys.path.insert(0, D)
sys.path.insert(0, os.path.join(D, "..", "冻结复现包_v1.00", "脚本"))
from coxw import hr as cox_hr  # noqa: E402


def fit(sub, label):
    s = sub.dropna(subset=["ev", "t10", "w"]).copy()
    s["grp"] = np.where(s["hidden"], 1, np.where(~s["any"], 0, np.nan))
    s = s.dropna(subset=["grp"])
    s = s[s.w > 0]
    if s.grp.sum() < 10 or (s.grp == 0).sum() < 50:
        return {"label": label, "n": int(len(s)), "n_hidden": int(s.grp.sum()), "note": "too few"}
    r = cox_hr(np.column_stack([s.grp, s.age]), s.t10, s.ev, s.w, label=label)
    r["n_hidden"] = int(s.grp.sum())
    r["events_hidden"] = int(s.loc[s.grp == 1, "ev"].sum())
    return r


out["mortality"] = [fit(coh, "all"), fit(coh[coh.female], "women"),
                    fit(coh[~coh.female], "men"), fit(coh[coh.bmi < 25], "BMI<25"),
                    fit(coh[coh.female & (coh.bmi < 25)], "women & BMI<25")]

# ---------------- 主队列同龄段（40–74）对照 ----------------
m = pd.read_csv(MAIN)
m = m[(m.RIDAGEYR >= 40) & (m.RIDAGEYR <= 74)]
m["F"] = m.LBXGLU >= 126
m["A"] = m.a1c >= 6.5
m["O"] = m.ogtt2h >= 200
m["any"] = m.F | m.A | m.O
m["hidden"] = m.O & ~m.F & ~m.A
m["female"] = m.RIAGENDR == 2
m["bmi"] = m.BMXBMI
m["stratum"] = m.SDMVSTRA.astype(int)
m["psu"] = m.SDMVPSU.astype(int)
out["main_40_74"] = {
    "n": int(len(m)),
    "n_dysglycaemia": int(m["any"].sum()),
    "invisible_share_pct": round(float(m.w[m.hidden].sum() / m.w[m["any"]].sum() * 100), 1),
    "women_pct": round(share(m, m.female)[0], 1),
    "men_pct": round(share(m, ~m.female)[0], 1),
    "diff_pp": round(contrast(m)["diff"], 1),
    "diff_ci": boot_ci(m),
    "lean_women_pct": round(share(m, m.female & (m.bmi < 25))[0], 1),
    "lean_women_ci": boot_share(m, m.female & (m.bmi < 25)),
    "lean_men_pct": round(share(m, (~m.female) & (m.bmi < 25))[0], 1),
    "lean_men_ci": boot_share(m, (~m.female) & (m.bmi < 25)),
}

json.dump(out, open(os.path.join(D, "step5_nhanes3_validation.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
