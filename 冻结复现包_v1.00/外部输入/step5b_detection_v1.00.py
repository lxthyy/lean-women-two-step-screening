# -*- coding: utf-8 -*-
"""step5b_detection_v1.00 — turn step5's invisible share into a detection rate.

The manuscripts quote detection (53.9% / 73.9%) while step5 stores the
complement (invisible share 46.1% / 26.1%). This script performs that
conversion explicitly and freezes it, so the published numbers have a
generator of their own.

Input : step5_nhanes3_validation.json
Output: step5b_detection_v1.00.json
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "step5_nhanes3_validation.json")
OUT = os.path.join(HERE, "step5b_detection_v1.00.json")

d = json.load(open(SRC, encoding="utf-8"))
main = d["main_40_74"]


def detection(invisible_pct):
    return None if invisible_pct is None else round(100.0 - float(invisible_pct), 1)


res = {
    "source": "step5_nhanes3_validation.json",
    "source_sha256": __import__("hashlib").sha256(open(SRC, "rb").read()).hexdigest(),
    "definition": {
        "detection_pct": "100 - invisible_share_pct",
        "stratum": "NHANES III, ages 40-74, 2005-2016 comparison window",
    },
    "main_40_74": {
        "n": main["n"],
        "n_dysglycaemia": main["n_dysglycaemia"],
        "invisible_share_pct": main["invisible_share_pct"],
        "detection_all_pct": detection(main["invisible_share_pct"]),
        "invisible_women_pct": main["women_pct"],
        "detection_women_pct": detection(main["women_pct"]),
        "invisible_men_pct": main["men_pct"],
        "detection_men_pct": detection(main["men_pct"]),
        "difference_pp": main["diff_pp"],
        "difference_ci": main["diff_ci"],
    },
}
json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
print(json.dumps(res["main_40_74"], ensure_ascii=False, indent=1))
