"""
Experiment 2g: Clean Re-Run on Pure `Microglia_Macrophages` Only (GSE118257)

Fixes the cell-type contamination found by inspect_celltypes.py:
  - Exp 2e/2f grouped `Immune_cells` (423 MS / 0 CTR, B/plasma + T/NK) and `Macrophages`
    (367 MS / 1 CTR, macrophage + neutrophil-like) together with `Microglia_Macrophages`.
  - Exp 2g restricts strictly to:
      * label == "microglia_macrophages" -> "microglia"  (350 MS / 78 CTR)
      * label in ("opcs", "cops")        -> "opc"        (for loader parity; microglia arm run)
  - Recomputes the CP10K donor-level pseudobulk profiles AND the MS-vs-CTR Mean Global baseline
    using ONLY `Microglia_Macrophages` nuclei (does NOT reuse exp2e_runs_raw.json).

PRE-SPECIFIED STOP / SUCCESS RULE (committed before running; do not modify after results):
  The transcriptomic microglia signal is considered SUPPORTED for follow-up ONLY IF BOTH hold:
    (1) Paired contrast `Combo - Glucose decoy (length-matched)` has mean_diff > 0 AND
        its 95% t-CI excludes 0 (df = n_donors - 1).
    (2) `Combo (names only)` retains >= 0.50 of the `Combo` donor-mean composite
        (with `Combo` donor-mean composite > 0).
  If EITHER criterion fails -> CLOSE the zero-shot CellGemma transcriptomic chapter as negative.

NOTE: Exploratory in silico research only - not clinical advice.
"""

import json
import os
import random
import sys

os.environ.setdefault(
    "MYELIN_OUT_DIR",
    "./exp2g_selftest_out" if os.environ.get("SELFTEST", "0") == "1" else "./exp2g_out",
)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import exp2e_donor_level as E  # noqa: E402
import exp2f_text_ablation as F  # noqa: E402


# --------------------------------------------------------------------------------------
# Clean exact-match classifier (fixes Immune_cells & Macrophages contamination)
# --------------------------------------------------------------------------------------
def classify_celltype_clean(ct):
    c = ct.strip().lower()
    if c in ("opcs", "cops"):
        return "opc"
    if c == "microglia_macrophages":
        return "microglia"
    return None


E.classify_celltype = classify_celltype_clean
E.GROUPS = [("microglia", "microglia", F.MIC_ALL)]
E.EXTRA_CONTRASTS = F.E.EXTRA_CONTRASTS


# --------------------------------------------------------------------------------------
# Pre-specified pass/fail stop rule
# --------------------------------------------------------------------------------------
def evaluate_stop_rule(result):
    mg = result["groups"]["microglia"]
    stats = mg["perturbations"]
    contrasts = mg["paired_contrasts"]

    combo_mean = stats.get(E.N_COMBO, {}).get("mean")
    names_mean = stats.get(F.N_NAME, {}).get("mean")
    glu_mean = stats.get(F.N_GLU, {}).get("mean")
    blind_mean = stats.get(F.N_BLIND, {}).get("mean")

    c_vs_glu = next(
        (c for c in contrasts if c["a"] == E.N_COMBO and c["b"] == F.N_GLU),
        None,
    )

    crit1_pass = bool(
        c_vs_glu is not None
        and c_vs_glu["mean_diff"] > 0
        and c_vs_glu["ci_excludes_0"]
    )
    names_ret = (
        round(names_mean / combo_mean, 3)
        if (combo_mean is not None and combo_mean > 0 and names_mean is not None)
        else None
    )
    blind_ret = (
        round(blind_mean / combo_mean, 3)
        if (combo_mean is not None and combo_mean > 0 and blind_mean is not None)
        else None
    )
    glu_ret = (
        round(glu_mean / combo_mean, 3)
        if (combo_mean is not None and combo_mean > 0 and glu_mean is not None)
        else None
    )
    crit2_pass = bool(names_ret is not None and names_ret >= 0.5)

    verdict = "PASS_FOR_FOLLOWUP" if (crit1_pass and crit2_pass) else "FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER"
    return {
        "cell_type_filter": "Microglia_Macrophages only (Immune_cells & Macrophages excluded)",
        "n_ms_donors": mg["n_ms_donors_used"],
        "n_ctr_donors_in_baseline": mg["n_ctr_donors_in_baseline"],
        "combo_mean": combo_mean,
        "retention": {
            "Glucose decoy (length-matched)": glu_ret,
            "Combo (drug names blinded)": blind_ret,
            "Combo (names only)": names_ret,
        },
        "criterion_1_combo_minus_glucose_ci_gt_0": {
            "passed": crit1_pass,
            "contrast": c_vs_glu,
        },
        "criterion_2_names_only_retention_ge_0.5": {
            "passed": crit2_pass,
            "names_only_retention": names_ret,
            "threshold": 0.5,
        },
        "verdict": verdict,
    }


def write_synthetic_geo_clean(dir_):
    """Tiny GSE118257-shaped files using exact clean labels (for SELFTEST=1 only)."""
    os.makedirs(dir_, exist_ok=True)
    import gzip
    nrng = np.random.default_rng(1)
    panel_genes = sorted(set(sum(E.MIC_PANELS.values(), []) + sum(E.OPC_PANELS.values(), [])))
    genes = panel_genes + [f"GENE{i}" for i in range(500)] + ["MT.CO2"]
    cells = []
    for cond, donors in (("MS", [f"MS{i}" for i in range(1, 5)]), ("Ctrl", ["CO39", "SD48/16"])):
        for d in donors:
            for ctype in ("Microglia_Macrophages", "Immune_cells", "Macrophages", "OPCs", "COPs"):
                for k in range(25):
                    cells.append((f"{d}_{ctype}_{k}.1", d, cond, ctype))
    meta_path = os.path.join(dir_, "meta.txt.gz")
    expr_path = os.path.join(dir_, "expr.txt.gz")
    with gzip.open(meta_path, "wt") as f:
        f.write('"Detected"\t"Sample"\t"Condition"\t"Celltypes"\n')
        for cid, d, cond, ct in cells:
            f.write(f'"{cid}"\t"{d}"\t"{cond}"\t"{ct}"\n')
    with gzip.open(expr_path, "wt") as f:
        f.write("\t".join(f'"{c[0]}"' for c in cells) + "\n")
        scale = nrng.uniform(0.5, 2.0, size=len(cells))
        for g in genes:
            vals = nrng.poisson(2.0, size=len(cells)) * scale
            f.write(f'"{g}"\t' + "\t".join(f"{v:.3f}" for v in vals) + "\n")
    return expr_path, meta_path


def main():
    rng = random.Random(E.RNG_SEED)
    if E.SELFTEST:
        print("=== SELFTEST: clean Microglia_Macrophages synthetic GEO (no GPU) ===", flush=True)
        expr_file, meta_file = write_synthetic_geo_clean(os.path.join(E.OUT_DIR, "synthetic_geo"))
        profiles = E.load_donor_profiles(expr_file, meta_file, rng)
        universe = set(sum(E.MIC_PANELS.values(), []) + sum(E.OPC_PANELS.values(), [])
                       + [f"GENE{i}" for i in range(500)])
        generate = E.make_mock_generator(universe)
    else:
        E.download_if_missing(E.META_URL, E.META_FILE)
        E.download_if_missing(E.EXPR_URL, E.EXPR_FILE)
        profiles = E.load_donor_profiles(E.EXPR_FILE, E.META_FILE, rng)
        generate = E.build_model_generator()

    # Always generate fresh on the clean Microglia_Macrophages baseline (do NOT reuse Exp 2e).
    runs_path = os.path.join(E.OUT_DIR, "exp2g_runs_raw.json")
    runs = E.run_generation(profiles, generate, runs_path)
    result, plot_data = E.analyse(runs, profiles)

    diag = F.diagnostic(runs)
    stop_eval = evaluate_stop_rule(result)

    with open(os.path.join(E.OUT_DIR, "exp2g_donor_level.json"), "w") as f:
        json.dump(result, f, indent=2)
    with open(os.path.join(E.OUT_DIR, "exp2g_diagnostic.json"), "w") as f:
        json.dump(diag, f, indent=2)
    with open(os.path.join(E.OUT_DIR, "exp2g_stop_rule.json"), "w") as f:
        json.dump(stop_eval, f, indent=2)
    E.write_csv(runs, os.path.join(E.OUT_DIR, "exp2g_donor_table.csv"))
    F.plot_microglia(plot_data["microglia"], os.path.join(E.OUT_DIR, "exp2g_clean_microglia.png"))

    print("\n===== PRE-SPECIFIED STOP RULE EVALUATION =====", flush=True)
    print(json.dumps(stop_eval, indent=2), flush=True)
    print(f"\n=== Experiment 2g COMPLETE. Outputs in {os.path.abspath(E.OUT_DIR)} ===", flush=True)


if __name__ == "__main__":
    main()
