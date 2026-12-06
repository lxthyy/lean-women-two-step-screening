# -*- coding: utf-8 -*-
r"""
joint_invisible_v1.00.py — 联合不可见（两步法漏诊）双定义，第三次冻结口径 WTSOG2YR/6。

定义（写死）：
  病例 case      = FPG>=126 或 A1c>=6.5 或 2hPG>=200
  检出 detected  = FPG>=126 或 A1c>=6.5
  覆盖 covered   = 规则会安排此人做检查
  OR  ：case 且（未覆盖 或 未检出）   —— 总漏诊（任一步漏）
  AND ：case 且（未覆盖 且 未检出）   —— 双重盲区（两步同时漏）
  分母 = 全部病例

输出：joint_invisible_v1.00.json（无绝对路径、无时间戳，可固定哈希）
bootstrap：按 (cycle, stratum) 分层，PSU 级别有放回重抽，600 次，种子 20261206。
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "joint_invisible_v1.00.json")

SEED = 20261206
NBOOT = 600

d = pd.read_csv(SRC)
frames = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(os.path.join(RAW, "OGTT" + s + ".XPT"), format="xport")
    frames.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d["w"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0
d = d[np.isfinite(d.w) & (d.w > 0)].reset_index(drop=True)

w = d.w.values
F = (d.LBXGLU >= 126).values
A = (d.a1c >= 6.5).values
O = (d.ogtt2h >= 200).values
FEM = (d.RIAGENDR == 2).values
AGE = d.RIDAGEYR.values
BMI = d.BMXBMI.values
CASE = F | A | O
DET = F | A

RULES = {
    "age35": AGE >= 35,
    "bmi25": BMI >= 25,
    "age35_and_bmi25": (AGE >= 35) & (BMI >= 25),
    "age35_or_bmi25": (AGE >= 35) | (BMI >= 25),
}


def pct(num, den, ww):
    num = np.asarray(num, bool)
    den = np.asarray(den, bool)
    return float(ww[num & den].sum() / ww[den].sum() * 100) if ww[den].sum() else np.nan


def joint_or(rule):
    return CASE & (~rule | ~DET)


def joint_and(rule):
    return CASE & (~rule & ~DET)


out = {
    "meta": {
        "n": int(len(d)),
        "pop_M": round(float(w.sum() / 1e6), 2),
        "bootstrap": NBOOT,
        "seed": SEED,
    },
    "definitions": {
        "case": "FPG>=126 or A1c>=6.5 or 2hPG>=200",
        "detected": "FPG>=126 or A1c>=6.5",
        "covered": "rule assigns this person to screening",
        "OR": "case and (not covered or not detected)",
        "AND": "case and (not covered and not detected)",
        "denominator": "all cases",
    },
    "results": {},
}

for name, rule in RULES.items():
    inv_or = joint_or(rule)
    inv_and = joint_and(rule)
    row = {}
    for label, inv in [("OR", inv_or), ("AND", inv_and)]:
        fw = pct(inv & FEM, CASE & FEM, w)
        mn = pct(inv & ~FEM, CASE & ~FEM, w)
        fu = pct(inv & FEM, CASE & FEM, np.ones_like(w))
        mu = pct(inv & ~FEM, CASE & ~FEM, np.ones_like(w))
        row[label] = {
            "women": round(fw, 2),
            "men": round(mn, 2),
            "diff": round(fw - mn, 2),
            "unw_women": round(fu, 2),
            "unw_men": round(mu, 2),
            "unw_diff": round(fu - mu, 2),
        }
    # 女性代数分解：OR = 门控漏 + 覆盖内检测漏
    gate = pct(CASE & ~rule & FEM, CASE & FEM, w)
    det = pct(CASE & rule & ~DET & FEM, CASE & FEM, w)
    row["decomposition_women"] = {
        "gate_leak": round(gate, 2),
        "detection_leak": round(det, 2),
        "total": round(gate + det, 2),
    }
    out["results"][name] = row

# FPG 116 政策段所需的三个数
out["fpg116"] = {
    "women_fpg126_sensitivity": round(pct(F & O & FEM, O & FEM, w), 1),
    "men_fpg126_sensitivity": round(pct(F & O & ~FEM, O & ~FEM, w), 1),
    "women_fpg116_sensitivity": round(pct((d.LBXGLU >= 116).values & O & FEM, O & FEM, w), 1),
    "women_fpg126_positive_pct": round(pct(F & FEM, FEM, w), 1),
    "women_fpg116_positive_pct": round(pct((d.LBXGLU >= 116).values & FEM, FEM, w), 1),
}

# 分层整群 bootstrap：层 = (cycle, stratum)，PSU 去重后按层有放回重抽
cyc = d.cycle.values
st = d.stratum.values
ps = d.psu.values
psu_index = {}
for i, k in enumerate(zip(cyc, st, ps)):
    psu_index.setdefault(k, []).append(i)
layer_psus = {}
for k in psu_index:
    layer_psus.setdefault((k[0], k[1]), []).append(k)

# Bootstrap: identical construction to wtsog_boot_ci_v1.00.py and capture_ci_v1.00.py
#   blocks = (SDMVSTRA, SDMVPSU) groups, strata = SDMVSTRA, PSUs resampled with rng.integers
blocks = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    blocks.setdefault(st, []).append(g.index.values)
strata = {st: blocks[st] for st in sorted(blocks)}

rng = np.random.default_rng(SEED)
boot = {name: {"OR": [], "AND": []} for name in RULES}
for _ in range(NBOOT):
    pick = []
    for st in strata:
        bl = strata[st]
        chosen = rng.integers(0, len(bl), len(bl))
        for c in chosen:
            pick.extend(bl[c])
    pick = np.array(pick)
    ww = w[pick]
    ff = FEM[pick]
    cc = CASE[pick]
    dd = DET[pick]
    for name in RULES:
        rr = RULES[name][pick]
        for label, inv_full in [("OR", cc & (~rr | ~dd)), ("AND", cc & (~rr & ~dd))]:
            den_w = ww[inv_full & ff].sum() / ww[cc & ff].sum()
            den_m = ww[inv_full & ~ff].sum() / ww[cc & ~ff].sum()
            boot[name][label].append((den_w - den_m) * 100)

for name in RULES:
    for label in ["OR", "AND"]:
        arr = np.array(boot[name][label])
        lo, hi = np.percentile(arr, [2.5, 97.5])
        out["results"][name][label]["ci95"] = [round(float(lo), 2), round(float(hi), 2)]

with open(OUT, "w", encoding="utf-8", newline="\n") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("written", OUT)
