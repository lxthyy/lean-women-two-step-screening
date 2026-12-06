# -*- coding: utf-8 -*-
r"""复现总包一键运行。默认全跑；--fast 只跑 3 个核心步骤。"""
import hashlib
import os
import subprocess
import sys

try:
    import pandas  # noqa: F401
    import numpy  # noqa: F401
    import lifelines  # noqa: F401
except ImportError as e:
    print("\nMissing dependency:", e.name)
    print("Install with: pip install -r requirements.txt")
    sys.exit(1)

HERE = os.path.dirname(os.path.abspath(__file__))
FAST = "--fast" in sys.argv

steps = [
    ("第一次冻结 dc_numbers", r"冻结复现包_v1.00\脚本\dc_numbers_v1.00_relpath.py"),
    ("第三次 CKM", r"第三次冻结_v1.00\third_freeze_ckm_v1.00.py"),
    ("第三次 死亡 HR", r"第三次冻结_v1.00\third_freeze_mortality_v1.00.py"),
]
if not FAST:
    steps += [
        ("重建验证 队列", r"重建验证_v1.00\rebuild_cohort_v1.00.py"),
        ("重建验证 死亡", r"重建验证_v1.00\rebuild_mortality_v1.00.py"),
        ("重建验证 UACR", r"重建验证_v1.00\rebuild_uacr_v1.00.py"),
        ("NHANES III step5", r"重建验证_v1.00\step5_nhanes3_validation_relpath.py"),
        ("重建验证 40-74", r"重建验证_v1.00\wtsog_40_74_v1.00.py"),
        ("第三次 NNS CI", r"第三次冻结_v1.00\wtsog_boot_ci_v1.00.py"),
        ("第三次 五维盲算", r"第三次冻结_v1.00\five_way_third_core_v1.00.py"),
        ("第三次 联合不可见", r"第三次冻结_v1.00\joint_invisible_v1.00.py"),
        ("第三次 权威自检", r"第三次冻结_v1.00\third_freeze_verify_v1.00.py"),
    ]

NEEDS = {
    r"第三次冻结_v1.00\third_freeze_ckm_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
    r"第三次冻结_v1.00\third_freeze_mortality_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
    r"重建验证_v1.00\rebuild_mortality_v1.00.py": r"99_外部数据\NHANES_MORT\NHANES_2005_2006_MORT_2019_PUBLIC.dat",
    r"重建验证_v1.00\rebuild_cohort_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\DEMO_D.XPT",
    r"重建验证_v1.00\rebuild_uacr_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\ALB_CR_D.XPT",
    r"重建验证_v1.00\step5_nhanes3_validation_relpath.py": r"99_外部数据\NHANES_III\lab.dat",
    r"重建验证_v1.00\wtsog_40_74_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
    r"第三次冻结_v1.00\wtsog_boot_ci_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
    r"第三次冻结_v1.00\five_way_third_core_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
    r"第三次冻结_v1.00\joint_invisible_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
    r"第三次冻结_v1.00\third_freeze_verify_v1.00.py": r"99_外部数据\nhanes_主缓存_286XPT\OGTT_D.XPT",
}

print("NOTE: CKM重分类 / JNO分析 / strata_threshold are second-freeze (SAF, historical).")
print("      They are NOT run. Submission numbers are in 第三次冻结_v1.00.")

for name, rel in steps:
    p = os.path.join(HERE, rel)
    print("\n===", name, "===")
    if not os.path.exists(p):
        print("MISSING", p)
        sys.exit(1)
    need = NEEDS.get(rel)
    if need and not os.path.exists(os.path.join(HERE, need)):
        print("SKIP（需要完整包）:", need)
        continue
    r = subprocess.run([sys.executable, "-u", p], cwd=HERE)
    if r.returncode != 0:
        print("FAILED", name)
        sys.exit(r.returncode)

EXPECT = {
    r"第三次冻结_v1.00\third_freeze_v1.00.json":
        "F1AA247DE22E6BCA376F882A71FB2995BD7578B78F9C89B264EDF872CF8E471A",
    r"第三次冻结_v1.00\third_freeze_ckm_v1.00.json":
        "F3923AA7576C5D846026A59DF5F41E31AF5A52794F36A3A67D022B07F8DCB64B",
    r"第三次冻结_v1.00\third_freeze_mortality_v1.00.json":
        "3C6095C930CC5CB8B53499BB94BBBC8D6B4AA95D13F1DD64A9EA3B9AE03AC738",
    r"第三次冻结_v1.00\wtsog_boot_ci_v1.00.json":
        "F449A01C542ECBB0D95423D3B5AE2F4B949A706503FEB48798BD53D4AB5BFF9C",
    r"第三次冻结_v1.00\joint_invisible_v1.00.json":
        "AAB5C58A264D6FA943BAE1A1CB3BB86E1E2EAC4553DB25E554667E74C87B8A9F",
    r"第三次冻结_v1.00\six_rules_v1.00.json":
        "EE8295F6ABD1EF7F2C6E6FBF3479E03987A1052D32F9605E857111BBA5D323DE",
    r"第三次冻结_v1.00\decomposition_v1.00.json":
        "BDCB1AB4DC6733C632E0344C4D17B21D065D3090F340A68DA688D34B5DEEC1F8",
    r"第三次冻结_v1.00\table1_descriptives_v1.00.json":
        "D680CA0B00B6CE500198EA69024DB570B3F725035681074FD9F640506B89F06F",
    r"第三次冻结_v1.00\threshold_curve_v1.00.json":
        "B7B2E65F2EABF577D97E39D69787EE94825801C5CC995B1ED5A8C87E5E8CF616",
    r"第三次冻结_v1.00\capture_ci_v1.00.json":
        "739D0DFFBAFA4CABFC13A4AF70347733C8E1FBCF4E44D40225E9FF28A26F5B6C",
    r"第三次冻结_v1.00\interaction_ci_v1.00.json":
        "CFBC6C3E32CE20F4673AFD1FC530CFB3C64653F515B3E42A7546592A2B29991A",
    r"第三次冻结_v1.00\ogtt_selection_v1.00.json":
        "6D0B428B74FBCF815BD7B1C77C0EB81DF331DC39FF289D5868C6B3D1BAD3AC9D",
}

fail = 0
print("\n=== checksums (third freeze) ===")
for rel, exp in EXPECT.items():
    p = os.path.join(HERE, rel)
    if not os.path.exists(p):
        print("MISSING ", rel)
        fail += 1
        continue
    h = hashlib.sha256(open(p, "rb").read()).hexdigest().upper()
    ok = h == exp
    print(("MATCH    " if ok else "MISMATCH ") + rel)
    if not ok:
        print("  got", h)
        print("  exp", exp)
        fail += 1

out = os.path.join(HERE, "冻结复现包_v1.00", "输出", "dc_numbers_v1.00.json")
if os.path.exists(out):
    h = hashlib.sha256(open(out, "rb").read()).hexdigest()
    print("\nfirst-freeze output SHA256:", h)
    print("expected:", "F53A5A397C060F913415952700FDF9000F112FD2731A7D7D4C124F502C0F2F43")
    if h.lower() != "f53a5a397c060f913415952700fdf9000f112fd2731a7d7d4c124f502c0f2f43":
        fail += 1
        print("MISMATCH")
    else:
        print("MATCH")

if fail:
    print("\nFAILED: %d checksum(s) mismatched or missing" % fail)
    sys.exit(1)
print("\nDONE")