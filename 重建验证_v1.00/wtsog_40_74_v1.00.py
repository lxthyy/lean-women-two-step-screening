import os
import pandas as pd
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D, "..", "冻结复现包_v1.00", "数据", "ogtt_dataset_v1.00.csv")
raw = os.path.join(D, "..", "99_外部数据", "nhanes_主缓存_286XPT")
SEED = 20261206
d = pd.read_csv(p)
fs = []
for s in ["_D", "_E", "_F", "_G", "_H", "_I"]:
    f = pd.read_sas(raw + r"\OGTT" + s + ".XPT", format="xport")
    fs.append(f[["SEQN", "WTSOG2YR"]])
og = pd.concat(fs, ignore_index=True).drop_duplicates("SEQN")
d["w"] = d.SEQN.map(og.set_index("SEQN")["WTSOG2YR"]).astype(float) / 6
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["any"] = d.F | d.A | d.O
d["female"] = d.RIAGENDR == 2
d["lean"] = d.BMXBMI < 25

s = d[(d.RIDAGEYR >= 40) & (d.RIDAGEYR <= 74) & (d.w > 0)].copy()
c = s[s["any"]]
print("n", len(s), "cases", len(c), "popM", round(float(s.w.sum()/1e6), 2))

def cap(sub):
    return float(sub.w[sub.F | sub.A].sum() / sub.w.sum() * 100) if sub.w.sum() else np.nan

w = cap(c[c.female]); m = cap(c[~c.female])
print("capture women", round(w, 1), "men", round(m, 1), "diff", round(w - m, 1))
print("missed women", round(100 - w, 1), "men", round(100 - m, 1))
for lab, sub in [("lean women", c[c.female & c.lean]), ("lean men", c[~c.female & c.lean])]:
    print(lab, "missed", round(100 - cap(sub), 1), "n", len(sub))
print("missed all", round(100 - cap(c), 1))

# stratified bootstrap CI for diff
strata = {}
for (st, psu), g in s.groupby(["SDMVSTRA", "SDMVPSU"]):
    strata.setdefault(st, []).append(g.index.values)
rng = np.random.default_rng(SEED)
diffs = []
for _ in range(600):
    idx = []
    for st, blocks in strata.items():
        pick = rng.integers(0, len(blocks), len(blocks))
        for j in pick:
            idx.append(blocks[j])
    ss = s.loc[np.concatenate(idx)]
    cc = ss[ss["any"]]
    if cc.w.sum() == 0:
        continue
    diffs.append(cap(cc[cc.female]) - cap(cc[~cc.female]))
diffs = np.array(diffs)
print("diff CI", [round(float(np.percentile(diffs, 2.5)), 1), round(float(np.percentile(diffs, 97.5)), 1)])
