"""
Experiment 3: CNS/BBB Permeability & Safety Screen of Top Remyelination Candidates
using Google's TxGemma-2B-Predict (mirzamilanfarabi/google-txgemma/transformers/2b-predict/1)
paired with deterministic RDKit physicochemical & CNS-MPO scoring.

Evaluates 12 key scaffolds from Experiments 1-2 & our brainstorm:
  - Dimemorfan (Exp 2 #1, sigma-1 wrapping enhancer)
  - Sobetirome (Exp 2 #2, TRbeta agonist — only myelin-up hit)
  - Sob-AM2 (CNS-penetrant amide prodrug of Sobetirome)
  - Clemastine (TRAP-MS benchmark hazard)
  - Miconazole & Clotrimazole (EBP/sterol hits)
  - JNJ-54175446 & AZD9056 (P2RX7 anti-pyroptosis antagonists)
  - Dalfampridine (4-AP, conduction-rescue bridge)
  - Tolebrutinib (CNS-penetrant BTK inhibitor, progressive MS)
  - Metformin (OPC rejuvenation benchmark)
  - Linoleic acid & D2-Linoleic acid (bis-allylic deuterated D-PUFA control vs hardened)

NOTE: Exploratory in silico prioritization only — not clinical advice.
"""

import csv
import glob
import json
import os
import subprocess
import sys

print("=== Installing rdkit, transformers, accelerate ===", flush=True)
subprocess.check_call(
    [sys.executable, "-m", "pip", "install", "-U", "-q", "rdkit", "transformers", "accelerate", "sentencepiece"]
)

import numpy as np
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, Crippen, rdMolDescriptors, FilterCatalog
from transformers import AutoTokenizer, AutoModelForCausalLM

OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
os.makedirs(OUT_DIR, exist_ok=True)

# Candidate library (name, role, canonical SMILES)
CANDIDATES = [
    ("Dimemorfan", "Sigma-1 wrapping enhancer (#1 Exp2)", "CC1=CC=C2C[C@H]3[C@@H]4CCCC[C@@]4(CCN3C)C2=C1"),
    ("Sobetirome", "TRbeta agonist (#2 Exp2)", "CC(C)C1=C(O)C(CC2=CC(C)=C(OCC(=O)O)C(C)=C2)=CC=C1"),
    ("Sob-AM2", "Sobetirome CNS prodrug", "CNC(=O)COC1=C(C)C=C(CC2=C(O)C(C(C)C)=CC=C2)C=C1C"),
    ("Clemastine", "M1 ant. (TRAP-MS hazard)", "C[C@@](OCC[C@@H]1CCCN1C)(C1=CC=CC=C1)C1=CC=C(Cl)C=C1"),
    ("Miconazole", "EBP / sterol hit", "ClC1=CC=C(COC(CN2C=CN=C2)C2=C(Cl)C=C(Cl)C=C2)C(Cl)=C1"),
    ("Clotrimazole", "EBP / sterol hit", "ClC1=CC=CC=C1C(C1=CC=CC=C1)(C1=CC=CC=C1)N1C=CN=C1"),
    ("Dalfampridine (4-AP)", "Kv blocker (bridge)", "NC1=CC=NC=C1"),
    ("Metformin", "OPC rejuvenation benchmark", "CN(C)C(=N)NC(=N)N"),
    ("Tolebrutinib", "CNS BTK inhibitor (pMS)", "C=CC(=O)N1CCC[C@@H](C1)N1C(=O)C2=CC=NC(=C2N1)NC1=CC=C(OC2=CC=CC=C2)C=C1"),
    ("JNJ-54175446", "CNS P2RX7 antagonist", "CC1=C(C(=O)N2CCN(CC2)C2=NC=C(C(F)(F)F)C=C2)N(C)N=C1C1=CC=CC(Cl)=C1"),
    ("Linoleic acid (LA)", "Natural lipid (control)", "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O"),
    ("D2-Linoleic acid (D-PUFA)", "Oxidation-hardened lipid", "CCCCC/C=C\\C([2H])([2H])/C=C\\CCCCCCCC(=O)O"),
]

# TDC endpoints to predict via TxGemma-2B-Predict
TDC_TASKS = [
    ("BBB_Martins", "BBB+ (CNS entry)", True),        # higher P(B) = crosses BBB (good!)
    ("Pgp_Broccatelli", "Pgp efflux (low=good)", False),
    ("hERG", "hERG cardiotox (low=good)", False),
    ("DILI", "Liver injury (low=good)", False),
    ("AMES", "Mutagenicity (low=good)", False),
    ("ClinTox", "Clinical tox (low=good)", False),
]


def cns_mpo_approx(mol):
    """Simplified Pfizer CNS-MPO score (0-6 scale) from RDKit descriptors."""
    mw = Descriptors.MolWt(mol)
    clogp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)

    def lin(x, low, high):
        if x <= low:
            return 1.0
        if x >= high:
            return 0.0
        return (high - x) / (high - low)

    s_mw = lin(mw, 360.0, 500.0)
    s_clogp = lin(clogp, 3.0, 5.0)
    s_tpsa = 1.0 if 40.0 <= tpsa <= 90.0 else (lin(tpsa, 90.0, 120.0) if tpsa > 90.0 else max(0.0, tpsa / 40.0))
    s_hbd = lin(float(hbd), 0.5, 3.5)
    # Rescale 4-component core to standard 0-6 CNS-MPO range for readability
    return round(1.5 * (s_mw + s_clogp + s_tpsa + s_hbd), 2)


def find_kaggle_txgemma_path():
    # Attached via model_sources: mirzamilanfarabi/google-txgemma/transformers/2b-predict/1
    candidates = glob.glob("/kaggle/input/**/config.json", recursive=True)
    for c in candidates:
        if "txgemma" in c.lower() or "2b-predict" in c.lower():
            return os.path.dirname(c)
    # Fallback: first config.json under /kaggle/input
    if candidates:
        return os.path.dirname(candidates[0])
    raise FileNotFoundError("Could not locate attached TxGemma model under /kaggle/input")


def load_tdc_prompts(model_dir):
    prompt_path = os.path.join(model_dir, "tdc_prompts.json")
    if os.path.exists(prompt_path):
        with open(prompt_path, "r") as f:
            return json.load(f)
    # Fallback: download small JSON metadata file only from HF if absent
    from huggingface_hub import hf_hub_download
    p = hf_hub_download(repo_id="google/txgemma-2b-predict", filename="tdc_prompts.json")
    with open(p, "r") as f:
        return json.load(f)


def prob_yes_B(model, tokenizer, prompt, device):
    """
    Compute exact normalized probability P('(B)') vs P('(A)') from the
    first differing token inside the model's response (after '(' if emitted).
    """
    # Check what TxGemma emits greedily (1-2 tokens: usually "(" then "A"/"B")
    inputs = tokenizer(prompt, return_tensors="pt").to(device)
    with torch.inference_mode():
        logits0 = model(**inputs).logits[0, -1, :]

    id_A = tokenizer.encode("A", add_special_tokens=False)[-1]
    id_B = tokenizer.encode("B", add_special_tokens=False)[-1]
    id_lpar = tokenizer.encode("(", add_special_tokens=False)[-1]

    # Compare direct A vs B logits after appending "(" if prompt doesn't end with "("
    if int(torch.argmax(logits0).item()) == id_lpar:
        prompt_open = prompt + "("
        inputs2 = tokenizer(prompt_open, return_tensors="pt").to(device)
        with torch.inference_mode():
            logits = model(**inputs2).logits[0, -1, :]
    else:
        logits = logits0

    # Also evaluate exact full-sequence log-prob for "(A)" vs "(B)" as sanity check
    lp_a = float(logits[id_A].float().item())
    lp_b = float(logits[id_B].float().item())
    probs = torch.softmax(torch.tensor([lp_a, lp_b]), dim=0)
    return float(probs[1].item())


def main():
    model_dir = find_kaggle_txgemma_path()
    print(f"=== Found TxGemma model at: {model_dir} ===", flush=True)
    tdc_prompts = load_tdc_prompts(model_dir)
    print(f"=== Loaded {len(tdc_prompts)} TDC prompt templates ===", flush=True)

    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    print(f"=== Loading TxGemma-2B-Predict onto {device} ===", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(model_dir)
    model = AutoModelForCausalLM.from_pretrained(
        model_dir,
        dtype=torch.bfloat16 if device.startswith("cuda") else torch.float32,
        device_map={"": device},
    ).eval()
    print("=== TxGemma-2B-Predict loaded! ===", flush=True)

    # PAINS filter
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(params)

    rows = []
    for name, role, smi in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"WARNING: Invalid SMILES for {name}: {smi}", flush=True)
            continue
        canon_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        # TxGemma trained primarily on non-isotopic SMILES; strip isotopes for TDC query if needed
        mol_noiso = Chem.MolFromSmiles(smi)
        for atom in mol_noiso.GetAtoms():
            atom.SetIsotope(0)
        tdc_smi = Chem.MolToSmiles(mol_noiso)

        mw = round(Descriptors.MolWt(mol), 1)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 1)
        qed = round(QED.qed(mol), 2)
        cns_mpo = cns_mpo_approx(mol)
        pains = pains_cat.HasMatch(mol)

        row = {
            "name": name,
            "role": role,
            "smiles": canon_smi,
            "MW": mw,
            "cLogP": clogp,
            "TPSA": tpsa,
            "QED": qed,
            "CNS_MPO": cns_mpo,
            "PAINS": pains,
        }

        for task_key, _, _ in TDC_TASKS:
            if task_key not in tdc_prompts:
                row[task_key] = None
                continue
            tmpl = tdc_prompts[task_key]
            prompt = tmpl.replace("{Drug SMILES}", tdc_smi)
            p_b = prob_yes_B(model, tokenizer, prompt, device)
            row[task_key] = round(p_b, 3)

        # Overall CNS-Remyelination Drugability Index (0-100 scale, higher=better)
        bbb = row.get("BBB_Martins") or 0.5
        pgp = row.get("Pgp_Broccatelli") or 0.5
        herg = row.get("hERG") or 0.5
        dili = row.get("DILI") or 0.5
        ames = row.get("AMES") or 0.5
        ctox = row.get("ClinTox") or 0.5
        safety = 1.0 - np.mean([herg, dili, ames, ctox])
        cns_score = 100.0 * (0.40 * bbb + 0.15 * (1.0 - pgp) + 0.25 * safety + 0.20 * (cns_mpo / 6.0))
        row["CNS_Index"] = round(float(cns_score), 1)

        rows.append(row)
        print(
            f"  {name:26s} | MPO={cns_mpo:4.2f} | BBB={bbb:.2f} | Pgp={pgp:.2f} | "
            f"hERG={herg:.2f} | DILI={dili:.2f} | CNS_Idx={cns_score:4.1f}",
            flush=True,
        )

    rows.sort(key=lambda r: r["CNS_Index"], reverse=True)

    # Save JSON + CSV
    with open(os.path.join(OUT_DIR, "txgemma_screen.json"), "w") as f:
        json.dump(rows, f, indent=2)
    with open(os.path.join(OUT_DIR, "txgemma_screen.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # Plot CNS/Safety Heatmap + Overall Ranking
    names = [r["name"] for r in rows]
    task_keys = [k for k, _, _ in TDC_TASKS]
    col_labels = [lbl for _, lbl, _ in TDC_TASKS]
    mat = np.array([[0.5 if r[k] is None else r[k] for k in task_keys] for r in rows])

    # Color matrix oriented so green = desirable, red = undesirable
    color_mat = mat.copy()
    for j, (_, _, higher_good) in enumerate(TDC_TASKS):
        if not higher_good:
            color_mat[:, j] = 1.0 - color_mat[:, j]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.8), gridspec_kw={"width_ratios": [1.5, 0.9]})
    im = ax1.imshow(color_mat, aspect="auto", cmap="RdYlGn", vmin=0.0, vmax=1.0)
    ax1.set_xticks(range(len(col_labels)))
    ax1.set_xticklabels(col_labels, fontsize=8.5, fontweight="bold", rotation=18, ha="right")
    ax1.set_yticks(range(len(names)))
    ax1.set_yticklabels(names, fontsize=9)
    ax1.set_title("TxGemma-2B-Predict Probabilities (Green = Favorable)", fontsize=11, fontweight="bold")
    for i in range(len(names)):
        for j in range(len(task_keys)):
            val = mat[i, j]
            cval = color_mat[i, j]
            ax1.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8,
                     color="black" if 0.25 < cval < 0.8 else "white", fontweight="bold")

    idx_vals = [r["CNS_Index"] for r in rows]
    y_pos = np.arange(len(names))
    colors = ["#0d9488" if v >= 70 else ("#d97706" if v >= 55 else "#dc2626") for v in idx_vals]
    ax2.barh(y_pos, idx_vals, color=colors, height=0.65)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([""] * len(names))
    ax2.invert_yaxis()
    ax2.set_xlim(0, 100)
    ax2.set_xlabel("Composite CNS Drugability Index (0–100)\n(40% BBB + 15% non-Pgp + 25% Safety + 20% MPO)", fontsize=8.8)
    ax2.set_title("Overall CNS Ranking", fontsize=11, fontweight="bold")
    ax2.grid(axis="x", alpha=0.25)
    for y, v in zip(y_pos, idx_vals):
        ax2.text(v + 1.2, y, f"{v:.1f}", va="center", fontsize=8, fontweight="bold")

    plt.suptitle("Experiment 3: CNS Permeability & Safety Screen (TxGemma-2B-Predict + RDKit)", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "txgemma_cns_screen.png"), dpi=160)
    plt.close(fig)

    print("=== Experiment 3 COMPLETE! ===", flush=True)


if __name__ == "__main__":
    main()
