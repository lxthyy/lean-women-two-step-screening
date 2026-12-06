# -*- coding: utf-8 -*-
r"""WTSOG2YR/6 + PSU/stratum bootstrap：NNS CI 核验（400/600 次）"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
RAW = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "nhanes_主缓存_286XPT"))
OUT = os.path.join(HERE, "wtsog_boot_ci_v1.00.json")

d = pd.read_csv(SRC)
frames = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(os.path.join(RAW, "OGTT" + s + ".XPT"), format="xport")
    frames.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(frames, ignore_index=True).drop_duplicates("SEQN")
d["wog"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6.0
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["occ"] = d.O & ~d.F & ~d.A
d["age"] = d.RIDAGEYR
d["bmi"] = d.BMXBMI

strata = {}
for (st, psu), g in d.groupby(["SDMVSTRA", "SDMVPSU"]):
    strata.setdefault(st, []).append(g.index.values)

RULES = {
    "age>=45": d.age >= 45,
    "USPSTF": (d.age >= 35) & (d.age <= 70) & (d.bmi >= 25),
    "BMI>=30": d.bmi >= 30,
    "ADA_approx": (d.age >= 35) | (d.bmi >= 25),
}


def point(w):
    w = np.nan_to_num(w, nan=0.0)
    out = {}
    for r, m in RULES.items():
        t = float(w[m].sum())
        e = float(w[m & d.occ].sum())
        out[r] = (round(t / e, 1), round(e / t * 1000, 1))
    return out


def boot(wcol, n):
    w = np.nan_to_num(d[wcol].values, nan=0.0)
    rng = np.random.default_rng(20261206)
    res = {r: [] for r in RULES}
    for _ in range(n):
        idx = []
        for st, blocks in strata.items():
            pick = rng.integers(0, len(blocks), len(blocks))
            for j in pick:
                idx.append(blocks[j])
        idx = np.concatenate(idx)
        s = d.loc[idx]
        sw = w[idx]
        for r, m in RULES.items():
            mm = m.values[idx]
            t = float(sw[mm].sum())
            e = float(sw[mm & s.occ.values].sum())
            res[r].append(t / e if e else np.nan)
    out = {}
    for r, v in res.items():
        v = np.array(v)
        v = v[np.isfinite(v)]
        out[r] = [round(float(np.percentile(v, 2.5)), 1), round(float(np.percentile(v, 97.5)), 1)]
    return out


out = {
    "point_wog": point(d.wog.values),
    "boot400_wog": boot("wog", 400),
    "boot600_wog": boot("wog", 600),
    "point_wsaf": point((d.WTSAF2YR / 6).values),
    "boot600_wsaf": boot("WTSAF2YR", 600),
}
json.dump(out, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("written", OUT)
