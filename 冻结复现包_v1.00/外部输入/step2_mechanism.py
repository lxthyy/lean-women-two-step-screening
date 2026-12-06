# -*- coding: utf-8 -*-
r"""
step2_mechanism.py
1) 2hPG 阳性者中，男女的 FPG / HbA1c / BMI 差异（盲区的机制）
2) 换掉判定用哪一项后，性别差是否仍在（排除单一指标的伪影）
3) 加权 logistic：female × BMI 交互
"""
import json
import os

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

D = os.path.dirname(os.path.abspath(__file__))
SRC = r"c:\Users\lxddz\Desktop\多队列评估\40_糖尿病双轴\ogtt_dataset_v1.00.csv"

d = pd.read_csv(SRC)
d["F"] = d.LBXGLU >= 126
d["A"] = d.a1c >= 6.5
d["O"] = d.ogtt2h >= 200
d["any"] = d.F | d.A | d.O
d["hidden"] = d.O & ~d.F & ~d.A
d["female"] = d.RIAGENDR == 2
d["bmi"] = d.BMXBMI
d["stratum"] = d.SDMVSTRA.astype(int)
d["psu"] = d.SDMVPSU.astype(int)
d["age"] = d.RIDAGEYR

out = {}

# ---- 1. 2hPG 阳性者的指标水平 ----
o = d[d.O].copy()
rows = []
for fem, lab in [(False, "men"), (True, "women")]:
    s = o[o.female == fem]
    sb = s[s.bmi.notna()]
    rows.append({
        "sex": lab, "n": int(len(s)),
        "mean_fpg": round(float(np.average(s.LBXGLU, weights=s.w)), 1),
        "mean_a1c": round(float(np.average(s.a1c, weights=s.w)), 2),
        "mean_2hpg": round(float(np.average(s.ogtt2h, weights=s.w)), 1),
        "mean_bmi": round(float(np.average(sb.bmi, weights=sb.w)), 1),
        "mean_age": round(float(np.average(s.age, weights=s.w)), 1),
    })
out["among_2hpg_positive"] = rows
print("=== 2hPG 阳性者中男女的指标水平 ===")
print(pd.DataFrame(rows).to_string(index=False))


# ---- 2. 换定义后性别差 ----
def hidden_share(df, fem, test):
    s = df[(df.female == fem) & (df[test])]
    tot = float(df[(df.female == fem) & (df["any"])].w.sum())
    if tot == 0:
        return np.nan
    return float(s.w.sum()) / tot * 100


defs = {
    "full_FPG+A1c": d.hidden,
    "FPG_only": d.O & ~d.F,
    "A1c_only": d.O & ~d.A,
}
res = []
for name, mask in defs.items():
    dd = d.copy()
    dd["hid"] = mask
    # share among all dysglycemia (same denominator)
    for fem, lab in [(False, "men"), (True, "women")]:
        tot = float(dd[(dd.female == fem) & (dd["any"])].w.sum())
        val = float(dd[(dd.female == fem) & dd.hid].w.sum()) / tot * 100 if tot else np.nan
        res.append({"definition": name, "sex": lab, "share_pct": round(val, 1)})
tab = pd.DataFrame(res).pivot(index="definition", columns="sex", values="share_pct")
tab["diff"] = (tab["women"] - tab["men"]).round(1)
out["definition_sensitivity"] = tab.reset_index().to_dict(orient="records")
print("\n=== 换定义后：仅2hPG阳性占全部血糖异常的比例 ===")
print(tab.to_string())

# ---- 3. 加权 logistic：hidden ~ female*BMI + age（仅在血糖异常者中）----
sub = d[d["any"]].copy()
sub["hid"] = sub["hidden"].astype(float)
sub["lean"] = (sub.bmi < 25).astype(float)
sub = sub.dropna(subset=["bmi", "age"])
sub["w"] = sub.w / sub.w.mean()
m = smf.glm("hid ~ female * lean + age", data=sub,
            family=sm.families.Binomial(), freq_weights=sub.w).fit()
out["logit_interaction"] = {
    "n": int(len(sub)),
    "term": ["Intercept", "female", "lean", "female:lean", "age"],
    "coef": [round(float(x), 3) for x in m.params],
    "or": [round(float(np.exp(x)), 2) for x in m.params],
    "p": [round(float(x), 4) for x in m.pvalues],
}
print("\n=== 加权 logistic（血糖异常者中，结局=仅2hPG阳性）===")
print(pd.DataFrame(out["logit_interaction"]).to_string(index=False))

json.dump(out, open(os.path.join(D, "step2_mechanism.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\nwritten step2_mechanism.json")
