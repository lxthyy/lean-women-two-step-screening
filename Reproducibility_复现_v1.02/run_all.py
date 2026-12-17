# -*- coding: utf-8 -*-
"""run_all.py — one-command reproduction for the v1.02 package.

Runs: input export -> mortality models -> direct contrast -> CKM -> TyG ->
RCS -> C-index -> figures. Checks key expected outputs.
"""
import glob
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def find_rscript():
    cand = []
    env = os.environ.get("RSCRIPT")
    if env:
        cand.append(env)
    w = shutil.which("Rscript")
    if w:
        cand.append(w)
    cand += glob.glob(r"C:\Program Files\R\R-*\bin\Rscript.exe")
    cand += glob.glob(r"C:\Program Files\R\R-*\bin\x64\Rscript.exe")
    cand += ["/usr/bin/Rscript", "/usr/local/bin/Rscript", "/opt/homebrew/bin/Rscript"]
    for c in cand:
        if c and os.path.exists(c):
            return c
    return None


def main():
    py = sys.executable
    rscript = find_rscript()
    if rscript is None:
        print("Rscript not found. Install R 4.6.x and make Rscript available, "
              "or set the RSCRIPT environment variable to its full path.")
        sys.exit(2)

    steps = [
        ("input export", [py, "10_export_svy_input.py"], ["9863", "9752", "9711"]),
        ("design-based Cox", [rscript, "11_svy_mortality.R"],
         ["occult 1.592 (1.179-2.150)", "visible 1.497 (1.158-1.934)"]),
        ("direct contrast", [rscript, "12_direct_contrast.R"],
         ["1.064 (95% CI 0.750-1.511)"]),
        ("CKM (A)", [py, "20_ckm_independent.py"], ["6 / 35 / 256 / 13 / 72", "87.1%"]),
        ("CKM (B, calibrated)", [py, "22_ckm_independent_calibrated.py"],
         ["6 / 35 / 256 / 13 / 72", "87.1%"]),
        ("RCS input", [py, "13_build_rcs_input.py"], ["n=9752"]),
        ("TyG", [py, os.path.join("新增分析", "30_tyg.py")], ["1.338 (1.183-1.513)"]),
        ("RCS", [rscript, os.path.join("新增分析", "31_rcs_export.R")],
         ["200 mg/dL: HR 1.21 (0.86-1.72)", "280 mg/dL: HR 1.35 (0.89-2.05)"]),
        ("C-index", [rscript, os.path.join("新增分析", "32_cindex_bootstrap.R")],
         ["0.8735 (bootstrap 95% CI 0.8639-0.8836)"]),
        ("Figure 1", [py, os.path.join("作图", "20_fig1_cascade_dumbbell.py")], ["Figure 1 v1.16"]),
        ("Figure 2", [py, os.path.join("作图", "21_fig2_km_ckm_forest.py")], ["Figure 2 done"]),
        ("Figure S2", [py, os.path.join("作图", "22_figS2_rcs.py")], ["Additional file 5"]),
        ("Graphical abstract", [py, os.path.join("作图", "23_graphical_abstract.py")], ["GA 重画"]),
    ]

    failed = []
    for label, cmd, checks in steps:
        print(f"\n>>> {label}: {' '.join(cmd)}", flush=True)
        p = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True,
                           encoding="utf-8", errors="replace")
        out = (p.stdout or "") + "\n" + (p.stderr or "")
        ok = p.returncode == 0 and all(c in out for c in checks)
        if ok:
            print("    PASS")
        else:
            print(f"    FAIL (returncode={p.returncode})")
            print(out[-2500:])
            failed.append(label)

    if failed:
        print("\nFAILED:", ", ".join(failed))
        sys.exit(1)
    print("\nAll steps passed. Figures written to 作图/输出/.")


if __name__ == "__main__":
    main()
