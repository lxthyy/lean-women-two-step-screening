# -*- coding: utf-8 -*-
r"""从 MORT 原始文件重建死亡变量，与冻结 CSV 逐人比对"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MORT = os.path.normpath(os.path.join(HERE, "..", "99_外部数据", "NHANES_MORT"))
CSV = os.path.normpath(os.path.join(HERE, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv"))
OUT = os.path.join(HERE, "rebuild_mortality_v1.00.json")

rows = []
for y in ["2005_2006", "2007_2008", "2009_2010", "2011_2012", "2013_2014", "2015_2016"]:
    p = os.path.join(MORT, f"NHANES_{y}_MORT_2019_PUBLIC.dat")
    for line in open(p, encoding="latin-1"):
        line = line.rstrip("\n").ljust(48)
        s = line[0:6].strip()
        if s:
            rows.append({"SEQN": int(float(s)), "mortstat_raw": line[15:16],
                         "ucod_raw": line[16:19].strip(), "permth_raw": line[42:45].strip()})
m = pd.DataFrame(rows)
m["permth_raw"] = pd.to_numeric(m.permth_raw, errors="coerce")
d = pd.read_csv(CSV)
cmp = d.merge(m, on="SEQN", how="left")
cmp["mortstat_raw"] = pd.to_numeric(cmp.mortstat_raw, errors="coerce")
cmp["t10_calc"] = cmp.permth_raw.clip(upper=120)
cmp["ev_calc"] = np.where(cmp.t10_calc >= 120, 0, cmp.mortstat_raw)

res = {"n_csv": int(len(d)), "n_matched_mort": int(cmp.mortstat_raw.notna().sum())}
for a, b in [("mortstat", "mortstat_raw"), ("permth", "permth_raw"), ("ucod", "ucod_raw"), ("t10", "t10_calc"), ("ev", "ev_calc")]:
    x = pd.to_numeric(cmp[a], errors="coerce")
    y = pd.to_numeric(cmp[b], errors="coerce")
    mm = x.notna() & y.notna()
    diff = (x[mm] - y[mm]).abs()
    res[a] = {"n": int(mm.sum()), "n_diff": int((diff > 1e-9).sum()),
              "max_abs_diff": float(diff.max()) if len(diff) else None}
json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(res, ensure_ascii=False, indent=1))
print("written", OUT)
