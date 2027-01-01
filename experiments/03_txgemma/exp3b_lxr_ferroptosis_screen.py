"""
Experiment 3b: TxGemma-2B-Predict + RDKit CNS/BBB & Safety Screen
Focused on the #1 biological winner from Experiment 2c (Microglia Debris Clearance: LXR)
PLUS RXR agonists, anti-ferroptosis lipid-peroxidation brakes, and our top Exp 1-3 anchors.

Compounds screened (12):
  - GW3965 (Exp 2c #1 Microglia hit, classic LXR agonist)
  - T0901317 (brain-penetrant tool LXR agonist)
  - LXR-623 (clinical-stage CNS-penetrant LXR beta-biased agonist)
  - Bexarotene (RXR agonist — real human MS remyelination trial benchmark!)
  - Ferrostatin-1 (classic lipid-peroxidation / ferroptosis brake)
  - Liproxstatin-1 (potent spiroquinoxalinamine ferroptosis brake)
  - UAMC-3203 (next-gen soluble ferrostatin analog)
  - Edaravone (approved CNS radical scavenger / lipid-peroxidation brake)
  - Dalfampridine (4-AP, Exp 1b + Exp 3 anchor)
  - Dimemorfan (Exp 2 + Exp 3 anchor)
  - JNJ-54175446 (CNS P2RX7 antagonist anchor)
  - Sob-AM2 (CNS TRbeta prodrug anchor)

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

CANDIDATES = [
    ("GW3965", "LXR agonist (#1 Exp2c microglia)", "CCC(CC)N(Cc1cccc(C(F)(F)F)c1)CC1(c2ccccc2)CCN(CC(=O)O)CC1"),
    ("T0901317", "Brain-penetrant LXR agonist", "O=S(=O)(N(CC(F)(F)F)c1ccc(C(O)(C(F)(F)F)C(F)(F)F)cc1)c1ccccc1"),
    ("LXR-623", "Clinical LXRb-biased agonist", "O=C(Nc1ccc(C(F)(F)F)c(Cl)c1)c1ccc(OCCN2CCCC2)cc1"),
    ("Bexarotene", "RXR agonist (MS trial ref.)", "CC1(C)CCC(C)(C)c2cc(C(=C)c3ccc(C(=O)O)cc3)ccc21"),
    ("Ferrostatin-1", "Lipid-peroxidation brake", "CCOC(=O)c1ccc(NCc2ccccc2)c(N)c1"),
    ("Liproxstatin-1", "Ferroptosis inhibitor", "Cc1nc2ccccc2n1CC1=NC2(CCCC2)C(=O)N1"),
    ("Edaravone", "CNS radical scavenger (approved)", "CC1=NN(c2ccccc2)C(=O)C1"),
    ("Dalfampridine (4-AP)", "Kv1 blocker (Exp1b/3 anchor)", "NC1=CC=NC=C1"),
    ("Dimemorfan", "Sigma-1 agonist (Exp2/3 anchor)", "CC1=CC=C2C[C@H]3[C@@H]4CCCC[C@@]4(CCN3C)C2=C1"),
    ("JNJ-54175446", "CNS P2RX7 ant. (anchor)", "CC1=C(C(=O)N2CCN(CC2)C2=NC=C(C(F)(F)F)C=C2)N(C)N=C1C1=CC=CC(Cl)=C1"),
    ("Sob-AM2", "CNS TRbeta prodrug (anchor)", "CNC(=O)COC1=C(C)C=C(CC2=C(O)C(C(C)C)=CC=C2)C=C1C"),
    ("Linoleic acid (ref.)", "Natural PUFA reference", "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O"),
]

TDC_TASKS = [
    ("BBB_Martins", "BBB+ (CNS entry)", True),
    ("Pgp_Broccatelli", "Pgp efflux (low=good)", False),
    ("hERG", "hERG cardiotox (low=good)", False),
    ("DILI", "Liver injury (low=good)", False),
    ("AMES", "Mutagenicity (low=good)", False),
    ("ClinTox", "Clinical tox (low=good)", False),
]


def cns_mpo_approx(mol):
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
    return round(1.5 * (s_mw + s_clogp + s_tpsa + s_hbd), 2)


def find_kaggle_txgemma_path():
    candidates = glob.glob("/kaggle/input/**/config.json", recursive=True)
    for c in candidates:
        if "txgemma" in c.lower() or "2b-predict" in c.lower():
            return os.path.dirname(c)
    if candidates:
        return os.path.dirname(candidates[0])
    raise FileNotFoundError("Could not locate attached TxGemma model under /kaggle/input")


def load_tdc_prompts(model_dir):
    prompt_path = os.path.join(model_dir, "tdc_prompts.json")
    if os.path.exists(prompt_path):
        with open(prompt_path, "r") as f:
            return json.load(f)
    from huggingface_hub import hf_hub_download
    p = hf_hub_download(repo_id="google/txgemma-2b-predict", filename="tdc_prompts.json")
    with open(p, "r") as f:
        return json.load(f)


def prob_yes_B(model, tokenizer, prompt, device):
    inputs = tokenizer(prompt, return_tensors="pt").to(device)
    with torch.inference_mode():
        logits0 = model(**inputs).logits[0, -1, :]

    id_A = tokenizer.encode("A", add_special_tokens=False)[-1]
    id_B = tokenizer.encode("B", add_special_tokens=False)[-1]
    id_lpar = tokenizer.encode("(", add_special_tokens=False)[-1]

    if int(torch.argmax(logits0).item()) == id_lpar:
        inputs2 = tokenizer(prompt + "(", return_tensors="pt").to(device)
        with torch.inference_mode():
            logits = model(**inputs2).logits[0, -1, :]
    else:
        logits = logits0

    probs = torch.softmax(
        torch.tensor([float(logits[id_A].float().item()), float(logits[id_B].float().item())]),
        dim=0,
    )
    return float(probs[1].item())


def main():
    model_dir = find_kaggle_txgemma_path()
    tdc_prompts = load_tdc_prompts(model_dir)
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    tokenizer = AutoTokenizer.from_pretrained(model_dir)
    model = AutoModelForCausalLM.from_pretrained(
        model_dir,
        dtype=torch.bfloat16 if device.startswith("cuda") else torch.float32,
        device_map={"": device},
    ).eval()

    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(params)

    rows = []
    for name, role, smi in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"SKIP invalid SMILES: {name}", flush=True)
            continue
        tdc_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        cns_mpo = cns_mpo_approx(mol)
        row = {
            "name": name,
            "role": role,
            "smiles": tdc_smi,
            "MW": round(Descriptors.MolWt(mol), 1),
            "cLogP": round(Crippen.MolLogP(mol), 2),
            "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 1),
            "QED": round(QED.qed(mol), 2),
            "CNS_MPO": cns_mpo,
            "PAINS": pains_cat.HasMatch(mol),
        }
        for task_key, _, _ in TDC_TASKS:
            prompt = tdc_prompts[task_key].replace("{Drug SMILES}", tdc_smi)
            row[task_key] = round(prob_yes_B(model, tokenizer, prompt, device), 3)

        safety = 1.0 - np.mean([row["hERG"], row["DILI"], row["AMES"], row["ClinTox"]])
        row["CNS_Index"] = round(
            float(100.0 * (0.40 * row["BBB_Martins"] + 0.15 * (1.0 - row["Pgp_Broccatelli"]) + 0.25 * safety + 0.20 * (cns_mpo / 6.0))),
            1,
        )
        rows.append(row)
        print(
            f"  {name:22s} | MPO={cns_mpo:4.2f} | BBB={row['BBB_Martins']:.2f} | Pgp={row['Pgp_Broccatelli']:.2f} | "
            f"hERG={row['hERG']:.2f} | DILI={row['DILI']:.2f} | CNS_Idx={row['CNS_Index']:4.1f}",
            flush=True,
        )

    rows.sort(key=lambda r: r["CNS_Index"], reverse=True)
    with open(os.path.join(OUT_DIR, "exp3b_screen.json"), "w") as f:
        json.dump(rows, f, indent=2)
    with open(os.path.join(OUT_DIR, "exp3b_screen.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    names = [r["name"] for r in rows]
    task_keys = [k for k, _, _ in TDC_TASKS]
    col_labels = [lbl for _, lbl, _ in TDC_TASKS]
    mat = np.array([[r[k] for k in task_keys] for r in rows])
    color_mat = mat.copy()
    for j, (_, _, higher_good) in enumerate(TDC_TASKS):
        if not higher_good:
            color_mat[:, j] = 1.0 - color_mat[:, j]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.8), gridspec_kw={"width_ratios": [1.5, 0.9]})
    ax1.imshow(color_mat, aspect="auto", cmap="RdYlGn", vmin=0.0, vmax=1.0)
    ax1.set_xticks(range(len(col_labels)))
    ax1.set_xticklabels(col_labels, fontsize=8.5, fontweight="bold", rotation=18, ha="right")
    ax1.set_yticks(range(len(names)))
    ax1.set_yticklabels(names, fontsize=9)
    ax1.set_title("TxGemma-2B-Predict: LXR + Ferroptosis + Anchors", fontsize=11, fontweight="bold")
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
    ax2.set_xlabel("Composite CNS Drugability Index (0–100)", fontsize=9)
    ax2.set_title("Overall CNS Ranking", fontsize=11, fontweight="bold")
    ax2.grid(axis="x", alpha=0.25)
    for y, v in zip(y_pos, idx_vals):
        ax2.text(v + 1.2, y, f"{v:.1f}", va="center", fontsize=8, fontweight="bold")

    plt.suptitle("Experiment 3b: LXR Debris-Clearance & Anti-Ferroptosis CNS Screen (TxGemma-2B-Predict)", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "exp3b_lxr_ferroptosis_screen.png"), dpi=160)
    plt.close(fig)
    print("=== Experiment 3b COMPLETE! ===", flush=True)


if __name__ == "__main__":
    main()
