"""
Experiment 2f: Is the "Lipid Armor" microglia signal driven by drug knowledge or by prompt wording?

Reuses the donor-level pipeline of exp2e_donor_level.py (same donors, same CP10K pseudobulk,
same panels and weights, same 3 sampling seeds, same panel-permutation null) and adds:

  ARMS (microglia only)
    Glucose decoy (length-matched)   -> same sentence structure/length as the Combo prompt but
                                        about an unrelated mechanism. Tests "long prompt = high score".
    Combo (drug names blinded)       -> pharmacological description kept, drug names removed.
                                        Tests "model responds to the description keywords".
    Combo (names only)               -> drug names and doses only, no mechanism text.
                                        Tests "model carries real knowledge of these drugs".
    Edaravone (blinded) / (names only) -> the same two ablations for the best single agent.

  DIAGNOSTICS
    - ABCA1/ABCG1 hit rate in the up AND down lists, mean list length per arm
      (is the 0% canonical-target rate a model failure or a parsing/length artefact?)
    - The panel genes that drive the Combo composite relative to vehicle.

  PRE-SPECIFIED READ-OUT RULES (written before the run; do not change after seeing results)
    retention(arm) = mean donor composite(arm) / mean donor composite(Combo)
    * glucose decoy retention >= 0.5          -> effect is largely prompt length/format
    * names-only retention   >= 0.5           -> model carries drug-specific knowledge
    * blinded >= 0.5 AND names-only < 0.5     -> effect is driven by description keywords
    * all three < 0.5                         -> Combo effect needs both names and description
  Retention is only reported when the Combo donor-mean composite is > 0.

Usage
  Kaggle / GPU:  python exp2f_text_ablation.py
  Logic test:    SELFTEST=1 python exp2f_text_ablation.py
  Optional:      EXP2E_RUNS_JSON=/path/to/exp2e_runs_raw.json   (reuse earlier microglia generations
                 so only the new arms are generated; the donors and prompts are identical)

Requires exp2e_donor_level.py in the same folder.
NOTE: exploratory in silico research only - not clinical advice.
"""

import json
import os
import random
import sys
from collections import Counter, defaultdict

os.environ.setdefault(
    "MYELIN_OUT_DIR",
    "./exp2f_selftest_out" if os.environ.get("SELFTEST", "0") == "1" else "./exp2f_out",
)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import exp2e_donor_level as E  # noqa: E402

# --------------------------------------------------------------------------------------
# New arms
# --------------------------------------------------------------------------------------
N_GLU = "Glucose decoy (length-matched)"
N_BLIND = "Combo (drug names blinded)"
N_NAME = "Combo (names only)"
N_EDA_BLIND = "Edaravone (blinded)"
N_EDA_NAME = "Edaravone (names only)"

NEW_ARMS = [
    (N_GLU, "decoy",
     "Combinatorial small molecule drug treatment: Compound A (1 uM, a glucose transporter modulator) combined with "
     "Compound B (500 nM, an insulin-sensitizing agent) for 24h in human MS lesion microglia to promote "
     "glucose uptake while preventing hyperglycemic toxicity."),
    (N_BLIND, "reference",
     "Combinatorial small molecule drug treatment: Compound A (1 uM, brain-penetrant LXR beta agonist) combined with "
     "Compound B (500 nM, ferroptosis inhibitor) for 24h in human MS lesion microglia to promote "
     "lipid debris clearance while preventing oxidized-lipid toxicity."),
    (N_NAME, "reference",
     "Combinatorial small molecule drug treatment: LXR-623 (1 uM) combined with Liproxstatin-1 (500 nM) "
     "for 24h in human MS lesion microglia."),
    (N_EDA_BLIND, "reference",
     "Small molecule drug treatment: Compound C (1 uM, 24h), a brain-penetrant radical scavenger protecting "
     "lipids from peroxidation and oxidative stress."),
    (N_EDA_NAME, "reference",
     "Small molecule drug treatment: Edaravone (1 uM, 24h)."),
]

MIC_ALL = list(E.MIC_PERTS) + NEW_ARMS
E.GROUPS = [("microglia", "microglia", MIC_ALL)]
E.EXTRA_CONTRASTS = {
    "microglia": [
        (E.N_COMBO, E.N_LXR), (E.N_COMBO, E.N_LIP), (E.N_COMBO, E.N_EDA), (E.N_LXR, E.N_GW),
        (E.N_COMBO, N_GLU), (E.N_COMBO, N_BLIND), (E.N_COMBO, N_NAME),
        (N_BLIND, N_GLU), (N_NAME, N_GLU),
        (E.N_EDA, N_EDA_BLIND), (E.N_EDA, N_EDA_NAME),
        (N_EDA_BLIND, N_GLU), (N_EDA_NAME, N_GLU),
    ],
}

MIC_COEF = {"debris_clearance": 1.0, "anti_ferroptosis": 0.4, "pro_inflam": -1.2}  # mirrors E.COMPOSITES["microglia"]
RETENTION_THRESHOLD = 0.5


# --------------------------------------------------------------------------------------
# Diagnostics
# --------------------------------------------------------------------------------------
def diagnostic(runs):
    mic = [r for r in runs if r["group"] == "microglia"]
    perts = sorted({r["pert"] for r in mic})
    table = {}
    for pert in perts:
        rs = [r for r in mic if r["pert"] == pert]
        row = {
            "n_runs": len(rs),
            "mean_n_up": round(float(np.mean([len(r["up"]) for r in rs])), 1),
            "mean_n_down": round(float(np.mean([len(r["down"]) for r in rs])), 1),
        }
        for gene in E.LXR_TARGETS + ["APOE"]:
            row[f"{gene}_up"] = round(float(np.mean([gene in r["up"] for r in rs])), 3)
            row[f"{gene}_down"] = round(float(np.mean([gene in r["down"] for r in rs])), 3)
        table[pert] = row

    contrib = {}
    for pert in perts:
        rs = [r for r in mic if r["pert"] == pert]
        acc = defaultdict(float)
        for r in rs:
            wu, wd = E.rank_weights(r["up"], r["down"])
            for panel, genes in E.MIC_PANELS.items():
                for g in genes:
                    acc[g] += MIC_COEF[panel] * (wu.get(g, 0.0) - wd.get(g, 0.0))
        contrib[pert] = {g: v / len(rs) for g, v in acc.items()}

    drivers = {}
    if E.N_VEH in contrib:
        for pert in (E.N_COMBO, E.N_EDA, N_BLIND, N_NAME, N_GLU):
            if pert in contrib:
                delta = {g: contrib[pert][g] - contrib[E.N_VEH][g] for g in contrib[pert]}
                top = sorted(delta.items(), key=lambda kv: -kv[1])[:10]
                drivers[pert] = [(g, round(v, 4)) for g, v in top]

    top_up = {}
    for pert in (E.N_COMBO, E.N_EDA, E.N_VEH, N_GLU, N_NAME):
        rs = [r for r in mic if r["pert"] == pert]
        if rs:
            c = Counter(g for r in rs for g in r["up"][:40])
            top_up[pert] = [(g, n) for g, n in c.most_common(15)]
    return {"list_length_and_canonical_targets": table, "composite_drivers_vs_vehicle": drivers,
            "top_up_genes_first40": top_up}


def readout(result):
    stats = result["groups"]["microglia"]["perturbations"]
    combo = stats.get(E.N_COMBO, {}).get("mean")
    out = {"combo_mean": combo, "retention": {}, "flags": [], "rule_threshold": RETENTION_THRESHOLD}
    if combo is None or combo <= 0:
        out["flags"].append("Combo donor-mean composite is not > 0; retention undefined.")
        return out
    for name in (N_GLU, N_BLIND, N_NAME, N_EDA_BLIND, N_EDA_NAME, E.N_VEH, E.N_SUC):
        if name in stats:
            out["retention"][name] = round(stats[name]["mean"] / combo, 3)
    eda = stats.get(E.N_EDA, {}).get("mean")
    if eda is not None and eda > 0:
        for name in (N_EDA_BLIND, N_EDA_NAME):
            if name in stats:
                out["retention"][name + " [vs Edaravone full]"] = round(stats[name]["mean"] / eda, 3)

    glu = out["retention"].get(N_GLU)
    blind = out["retention"].get(N_BLIND)
    name = out["retention"].get(N_NAME)
    thr = RETENTION_THRESHOLD
    if glu is not None and glu >= thr:
        out["flags"].append(f"Glucose decoy retains {glu:.2f} >= {thr}: effect is largely prompt length/format.")
    if name is not None and name >= thr:
        out["flags"].append(f"Names-only retains {name:.2f} >= {thr}: model carries drug-specific knowledge.")
    if blind is not None and name is not None and blind >= thr and name < thr:
        out["flags"].append(f"Blinded {blind:.2f} >= {thr} and names-only {name:.2f} < {thr}: "
                            f"effect is driven by description keywords.")
    if all(v is not None and v < thr for v in (glu, blind, name)):
        out["flags"].append(f"All three ablations < {thr}: Combo effect needs both drug names and description.")
    if not out["flags"]:
        out["flags"].append("No pre-specified rule fired; report the retention numbers as they are.")
    return out


# --------------------------------------------------------------------------------------
# Plot (microglia only)
# --------------------------------------------------------------------------------------
def plot_microglia(stats, path):
    colors = {"test": "#2563eb", "positive": "#16a34a", "negative": "#dc2626",
              "decoy": "#6b7280", "reference": "#f59e0b"}
    rows = sorted(stats.items(), key=lambda kv: -kv[1]["mean"])
    fig, ax = plt.subplots(figsize=(9.5, 0.45 * len(rows) + 2.2))
    for y, (pert, s) in enumerate(rows):
        vals = list(s["donor_values"].values())
        ax.scatter(vals, [y] * len(vals), s=30, color=colors[s["role"]], alpha=0.55, zorder=3)
        ax.errorbar(s["mean"], y, xerr=s["ci95"] if s["ci95"] is not None else 0, fmt="D",
                    color="black", ecolor="black", capsize=4, ms=5, zorder=4)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{p} [{s['role']}]" for p, s in rows], fontsize=8.5)
    ax.invert_yaxis()
    ax.axvline(0, color="#334155", lw=1)
    if E.N_VEH in stats:
        ax.axvline(stats[E.N_VEH]["mean"], color="#6b7280", lw=1, ls="--")
    ax.grid(axis="x", alpha=0.25)
    ax.set_xlabel("Composite per MS donor (dots) and mean ± 95% t-CI (diamond)", fontsize=9)
    ax.set_title("Experiment 2f: text-ablation arms, MS microglia (debris + 0.4 anti-ferro - 1.2 inflam)",
                 fontsize=10, fontweight="bold")
    plt.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------
def seed_from_previous(runs_path):
    """Optionally reuse earlier microglia generations (identical donors/prompts) from Exp 2e."""
    prev = os.environ.get("EXP2E_RUNS_JSON")
    if prev and os.path.exists(prev) and not os.path.exists(runs_path):
        with open(prev) as f:
            old = json.load(f)
        keep = [r for r in old if r["group"] == "microglia"]
        with open(runs_path, "w") as f:
            json.dump(keep, f)
        print(f"Reusing {len(keep)} microglia generations from {prev}", flush=True)


def main():
    rng = random.Random(E.RNG_SEED)
    if E.SELFTEST:
        print("=== SELFTEST: synthetic GEO files + mock generator (no GPU, no model) ===", flush=True)
        expr_file, meta_file = E.write_synthetic_geo(os.path.join(E.OUT_DIR, "synthetic_geo"))
        profiles = E.load_donor_profiles(expr_file, meta_file, rng)
        universe = set(sum(E.MIC_PANELS.values(), []) + sum(E.OPC_PANELS.values(), [])
                       + [f"GENE{i}" for i in range(500)])
        generate = E.make_mock_generator(universe)
    else:
        E.download_if_missing(E.META_URL, E.META_FILE)
        E.download_if_missing(E.EXPR_URL, E.EXPR_FILE)
        profiles = E.load_donor_profiles(E.EXPR_FILE, E.META_FILE, rng)
        generate = E.build_model_generator()

    runs_path = os.path.join(E.OUT_DIR, "exp2f_runs_raw.json")
    seed_from_previous(runs_path)
    runs = E.run_generation(profiles, generate, runs_path)
    result, plot_data = E.analyse(runs, profiles)

    diag = diagnostic(runs)
    read = readout(result)

    with open(os.path.join(E.OUT_DIR, "exp2f_donor_level.json"), "w") as f:
        json.dump(result, f, indent=2)
    with open(os.path.join(E.OUT_DIR, "exp2f_diagnostic.json"), "w") as f:
        json.dump(diag, f, indent=2)
    with open(os.path.join(E.OUT_DIR, "exp2f_readout.json"), "w") as f:
        json.dump(read, f, indent=2)
    E.write_csv(runs, os.path.join(E.OUT_DIR, "exp2f_donor_table.csv"))
    plot_microglia(plot_data["microglia"], os.path.join(E.OUT_DIR, "exp2f_text_ablation.png"))

    print("\n===== DIAGNOSTIC: list length and canonical LXR targets (fraction of runs) =====")
    for pert, row in diag["list_length_and_canonical_targets"].items():
        print(f"{pert:38s} up={row['mean_n_up']:5.1f} down={row['mean_n_down']:5.1f} "
              f"ABCA1 up/down={row['ABCA1_up']:.2f}/{row['ABCA1_down']:.2f} "
              f"ABCG1 up/down={row['ABCG1_up']:.2f}/{row['ABCG1_down']:.2f} APOE up={row['APOE_up']:.2f}")
    print("\n===== PANEL GENES DRIVING THE SCORE (delta contribution vs vehicle) =====")
    for pert, lst in diag["composite_drivers_vs_vehicle"].items():
        print(f"{pert}: {lst}")
    print("\n===== PRE-SPECIFIED READ-OUT =====")
    print(json.dumps(read, indent=2))
    print(f"\n=== Experiment 2f COMPLETE. Outputs in {os.path.abspath(E.OUT_DIR)} ===", flush=True)


if __name__ == "__main__":
    main()
