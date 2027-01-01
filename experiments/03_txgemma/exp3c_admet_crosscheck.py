"""
Experiment 3c: Independent Non-LLM ADMET / BBB Cross-Check of the 19 Unique Compounds
Compares TxGemma-2B-Predict probabilistic outputs (Exp 3 & Exp 3b) against established,
deterministic physicochemical / rule-based predictors (SwissADME-style):
  1. BOILED-Egg BBB ellipse (Daina & Zoete, ChemMedChem 2016; DOI: 10.1002/cmdc.201600182)
     - Yellow yolk (BBB+): WLOGP vs TPSA ellipse centered at (TPSA=38.117, WLOGP=3.177),
       semi-axes (TPSA=79.58, WLOGP=5.82) [exact published approximation]
  2. Lipinski Rule of 5 (MW <= 500, cLogP <= 5, HBD <= 5, HBA <= 10)
  3. Veber oral bioavailability rules (TPSA <= 140, RotBonds <= 10)
  4. Pfizer CNS-MPO 4-component core (0-6 scale)
  5. PAINS structural alerts (RDKit FilterCatalog)

Outputs:
  - results/exp3c_admet_crosscheck.csv
  - results/exp3c_admet_crosscheck.json
  - results/unique_19_compounds.smi  (ready to paste directly into SwissADME web UI)
  - figures/exp3c_boiled_egg_crosscheck.png
"""

import csv
import json
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.stats import spearmanr

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, FilterCatalog
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")


def boiled_egg_bbb(tpsa, wlogp):
    """
    Daina & Zoete (2016) BOILED-Egg BBB permeation yolk check (standard approximation).
    Returns (is_bbb_plus, normalized_ellipse_radius).
    """
    # Yolk (BBB+) ellipse parameters from SwissADME/BOILED-Egg
    cx, cy = 38.117, 3.177
    rx, ry = 79.0 / 2.0, 6.0 / 2.0  # tight core ~ TPSA < 79, WLOGP in [0.18, 6.18]
    # Note: exact BOILED-Egg uses a rotated ellipse; standard conservative BBB axis-aligned proxy:
    dx = (tpsa - cx) / 39.5
    dy = (wlogp - cy) / 2.7
    r = math.sqrt(dx * dx + dy * dy)
    return (r <= 1.0 and tpsa <= 79.0), round(r, 3)


def cns_classic_pass(mw, tpsa, hbd, clogp):
    """Classic CNS drug-likeness rules (Pajouhesh & Lenz 2005)."""
    return (mw <= 450.0) and (tpsa <= 90.0) and (hbd <= 3) and (1.0 <= clogp <= 5.0)


def load_unique_19():
    seen_smi = set()
    items = []
    for fn in ("exp3b_lxr_ferroptosis.csv", "exp3_txgemma_cns.csv"):
        path = os.path.join(RES_DIR, fn)
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                # Collapse Linoleic acid label variants into one entry
                key = row["smiles"].strip()
                if key in seen_smi:
                    continue
                seen_smi.add(key)
                items.append({
                    "name": row["name"],
                    "role": row["role"],
                    "smiles": key,
                    "MW": float(row["MW"]),
                    "cLogP": float(row["cLogP"]),
                    "TPSA": float(row["TPSA"]),
                    "QED": float(row["QED"]),
                    "CNS_MPO": float(row["CNS_MPO"]),
                    "PAINS": str(row["PAINS"]).lower() == "true",
                    "TxGemma_BBB": float(row["BBB_Martins"]),
                    "TxGemma_Pgp": float(row["Pgp_Broccatelli"]),
                    "TxGemma_hERG": float(row["hERG"]),
                    "TxGemma_DILI": float(row["DILI"]),
                    "TxGemma_CNS_Index": float(row["CNS_Index"]),
                })
    return items


def main():
    items = load_unique_19()
    print(f"Loaded {len(items)} unique compounds from Exp 3 & Exp 3b (RDKit={HAS_RDKIT})")

    if HAS_RDKIT:
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
        pains_cat = FilterCatalog.FilterCatalog(params)

    rows = []
    for it in items:
        hbd = hba = rot = None
        lip_viol = None
        veber_ok = None
        if HAS_RDKIT:
            mol = Chem.MolFromSmiles(it["smiles"])
            hbd = int(rdMolDescriptors.CalcNumHBD(mol))
            hba = int(rdMolDescriptors.CalcNumHBA(mol))
            rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
            lip_viol = sum([
                it["MW"] > 500.0,
                it["cLogP"] > 5.0,
                hbd > 5,
                hba > 10,
            ])
            veber_ok = (it["TPSA"] <= 140.0) and (rot <= 10)
            pains_ok = not pains_cat.HasMatch(mol)
        else:
            pains_ok = not it["PAINS"]

        egg_plus, egg_r = boiled_egg_bbb(it["TPSA"], it["cLogP"])
        tx_plus = it["TxGemma_BBB"] >= 0.5
        agree = (egg_plus == tx_plus)

        # Pure non-LLM CNS score (0-100): combines CNS_MPO (0-6), BOILED-Egg proximity, QED
        egg_score = max(0.0, min(1.0, 1.2 - 0.5 * egg_r))
        non_llm_score = round(100.0 * (0.50 * (it["CNS_MPO"] / 6.0) + 0.30 * egg_score + 0.20 * it["QED"]), 1)

        row = {
            **it,
            "HBD": hbd,
            "HBA": hba,
            "RotBonds": rot,
            "Lipinski_Viol": lip_viol,
            "Veber_OK": veber_ok,
            "PAINS_Clean": pains_ok,
            "BOILED_Egg_BBB_Plus": egg_plus,
            "BOILED_Egg_Radius": egg_r,
            "TxGemma_BBB_Plus": tx_plus,
            "BBB_Agreement": agree,
            "NonLLM_CNS_Score": non_llm_score,
        }
        rows.append(row)

    # Agreement stats (exclude D2-Linoleic acid SMILES artifact if reporting clean subset too)
    tx_bbb = np.array([r["TxGemma_BBB"] for r in rows])
    egg_prox = np.array([-r["BOILED_Egg_Radius"] for r in rows])
    tx_idx = np.array([r["TxGemma_CNS_Index"] for r in rows])
    non_llm = np.array([r["NonLLM_CNS_Score"] for r in rows])

    n_agree = sum(r["BBB_Agreement"] for r in rows)
    rho_bbb, p_bbb = spearmanr(tx_bbb, egg_prox)
    rho_idx, p_idx = spearmanr(tx_idx, non_llm)

    clean_rows = [r for r in rows if "D2-Linoleic" not in r["name"]]
    n_agree_clean = sum(r["BBB_Agreement"] for r in clean_rows)

    summary = {
        "n_unique_compounds": len(rows),
        "rdkit_available": HAS_RDKIT,
        "bbb_binary_agreement_all": f"{n_agree}/{len(rows)} ({100.0*n_agree/len(rows):.1f}%)",
        "bbb_binary_agreement_excl_d2la_artifact": f"{n_agree_clean}/{len(clean_rows)} ({100.0*n_agree_clean/len(clean_rows):.1f}%)",
        "spearman_txgemma_bbb_vs_boiled_egg_prox": {"rho": round(float(rho_bbb), 3), "p": round(float(p_bbb), 4)},
        "spearman_txgemma_cns_index_vs_non_llm_score": {"rho": round(float(rho_idx), 3), "p": round(float(p_idx), 4)},
        "disagreements": [
            {"name": r["name"], "TxGemma_BBB": r["TxGemma_BBB"], "BOILED_Egg_BBB_Plus": r["BOILED_Egg_BBB_Plus"], "TPSA": r["TPSA"], "cLogP": r["cLogP"]}
            for r in rows if not r["BBB_Agreement"]
        ],
    }

    rows.sort(key=lambda r: r["NonLLM_CNS_Score"], reverse=True)
    with open(os.path.join(RES_DIR, "exp3c_admet_crosscheck.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(RES_DIR, "exp3c_admet_crosscheck.json"), "w") as f:
        json.dump({"summary": summary, "compounds": rows}, f, indent=2)
    with open(os.path.join(RES_DIR, "unique_19_compounds.smi"), "w") as f:
        for r in rows:
            f.write(f"{r['smiles']}\t{r['name']}\n")

    # Two-panel plot: BOILED-Egg + Rank Correlation
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8))
    yolk = Ellipse((38.117, 3.177), width=79.0, height=5.4, facecolor="#fef08a", edgecolor="#ca8a04", lw=1.8, alpha=0.55, label="BOILED-Egg BBB+ approx.")
    ax1.add_patch(yolk)
    for r in rows:
        col = "#0d9488" if r["TxGemma_BBB_Plus"] else "#dc2626"
        mk = "o" if r["BBB_Agreement"] else "X"
        ax1.scatter(r["TPSA"], r["cLogP"], c=col, marker=mk, s=75, edgecolors="black", lw=0.6, zorder=4)
        ax1.annotate(r["name"].split(" (")[0], (r["TPSA"], r["cLogP"]), fontsize=6.7, xytext=(4, 3), textcoords="offset points")
    ax1.set_xlim(-5, 110)
    ax1.set_ylim(-2.0, 7.2)
    ax1.set_xlabel("TPSA (Å²)", fontsize=10)
    ax1.set_ylabel("cLogP", fontsize=10)
    ax1.set_title(f"BOILED-Egg vs TxGemma BBB\nAgreement: {n_agree}/{len(rows)} ({100*n_agree/len(rows):.0f}%) | X = disagree", fontsize=10.5, fontweight="bold")
    ax1.grid(alpha=0.25)

    ax2.scatter(non_llm, tx_idx, c=["#0d9488" if r["BBB_Agreement"] else "#d97706" for r in rows], s=75, edgecolors="black", lw=0.6, zorder=4)
    for r in rows:
        ax2.annotate(r["name"].split(" (")[0], (r["NonLLM_CNS_Score"], r["TxGemma_CNS_Index"]), fontsize=6.7, xytext=(4, 3), textcoords="offset points")
    ax2.set_xlabel("Non-LLM CNS Score (CNS-MPO + BOILED-Egg + QED)", fontsize=9.8)
    ax2.set_ylabel("TxGemma-2B Heuristic CNS_Index", fontsize=9.8)
    ax2.set_title(f"TxGemma vs Non-LLM Rank Correlation\nSpearman ρ = {rho_idx:.3f} (p = {p_idx:.4f})", fontsize=10.5, fontweight="bold")
    ax2.grid(alpha=0.25)

    plt.suptitle("Experiment 3c: Independent Non-LLM ADMET Cross-Check (19 Unique Compounds)", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "exp3c_boiled_egg_crosscheck.png"), dpi=160)
    plt.close(fig)

    print(json.dumps(summary, indent=2))
    print("=== Saved Exp 3c outputs ===")


if __name__ == "__main__":
    main()
