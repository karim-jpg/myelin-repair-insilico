"""
Experiment 2 (v2): Zero-Shot In Silico Remyelination vs. Pyroptosis Screen
using Google DeepMind's CellGemma (google/cellgemma-e4b, Gemma 4)
via Hugging Face Transformers + Accelerate (device_map="auto" across 2x T4 GPUs).

Tests 10 perturbations (small molecules, CRISPR edits, negative control cytokine)
on a human MS-lesion stalled OPC (oligodendrocyte progenitor cell) baseline profile.
Scores the ranked +GENE (upregulated) / -GENE (downregulated) output lists on:
  1. Myelination / oligodendrocyte maturation program
  2. Lipid & sterol biosynthesis (rate-limiting for myelin membranes)
  3. Pyroptosis & neuroinflammation hazard (TRAP-MS / clemastine safety axis)
  4. Oxidative stress / ferroptosis axis

NOTE: Exploratory computational hypothesis-ranking only; RNA predictions
do not substitute for wet-lab validation.
"""

import csv
import json
import os
import subprocess
import sys

print("=== Installing/updating transformers & accelerate ===", flush=True)
subprocess.check_call(
    [sys.executable, "-m", "pip", "install", "-U", "-q", "transformers", "accelerate", "sentencepiece"]
)

import numpy as np
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from transformers import AutoTokenizer, AutoModelForCausalLM

# Log hardware
print(f"=== PyTorch {torch.__version__} | CUDA GPUs: {torch.cuda.device_count()} ===", flush=True)
for i in range(torch.cuda.device_count()):
    props = torch.cuda.get_device_properties(i)
    print(f"  GPU {i}: {props.name} | {props.total_memory / 1e9:.2f} GB | CC {props.major}.{props.minor}", flush=True)

OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
os.makedirs(OUT_DIR, exist_ok=True)
MODEL_ID = "google/cellgemma-e4b"

# ---------------------------------------------------------------------
# 1. Human stalled-OPC baseline (uppercase HGNC symbols only!)
# ---------------------------------------------------------------------
BASELINE_OPC_GENES = [
    # Core OPC & housekeeping
    "MALAT1", "ACTB", "GAPDH", "EEF1A1", "FTL", "FTH1", "B2M", "TMSB4X", "PTMA",
    "RPLP0", "RPS27A", "TUBA1A", "TUBB", "HSP90AA1", "HSPA1A", "HSPA5", "CALR",
    "CLU", "APOE", "CST3", "SPP1", "ATP1A1", "ATP1B1", "ATP5F1B", "PKM", "LDHA",
    # OPC lineage markers (stalled pre-myelinating state)
    "PDGFRA", "CSPG4", "VCAN", "PTPRZ1", "OLIG2", "OLIG1", "SOX10", "NKX2-2",
    "SOX9", "SOX6", "SOX5", "GPR17", "PCDH15", "LHFPL3", "TNR", "MEGF11",
    "LUZP2", "ST8SIA1", "SEMA5A", "MMP16", "DSCAM", "NLGN1", "LRRTM4", "GRID2",
    "BCAN", "NCAN", "S100B", "NFIA", "NFIB", "ZEB1", "ID2", "ID4", "HES5",
    "NOTCH1", "DLL1", "CTNNB1", "TCF7L2", "MYC", "CCND1", "CDK4", "MKI67",
    # Early commitment (low/poised)
    "FYN", "BCAS1", "ENPP6", "ITPR2", "MYRF", "QKI", "MBP", "PLP1", "CNP",
    # Lesion-induced stress / inflammatory / purinergic exposure
    "HLA-A", "HLA-B", "HLA-C", "STAT1", "STAT3", "IRF1", "JUN", "FOS", "ATF4",
    "DDIT3", "TXNIP", "NFKB1", "NFKBIA", "P2RX7", "TNFRSF1A", "IFNGR1", "LRP1",
    "SOD1", "SOD2", "PRDX1", "PRDX6", "GPX4", "NFE2L2", "HMOX1", "SQSTM1",
    # Lipid metabolism baseline
    "HMGCR", "HMGCS1", "FDFT1", "SQLE", "DHCR7", "DHCR24", "EBP", "SREBF2",
    "SREBF1", "FASN", "SCD", "ACACA", "ELOVL1", "ELOVL7", "UGT8", "FA2H",
    "NPC1", "NPC2", "ABCA1", "ABCG1", "LDLR", "INSIG1", "SLC16A1",
]
BASELINE_OPC_GENES = list(dict.fromkeys(g.upper() for g in BASELINE_OPC_GENES))

MEAN_GLOBAL_GENES = [
    "+HSP90AA1", "+HSPA1A", "+ATF4", "+DDIT3", "+ACTB", "+GAPDH",
    "+EEF1A1", "+MALAT1", "+FTL", "+B2M", "+FOS", "+JUN",
    "-CCND1", "-MKI67", "-CDK4", "-MYC", "-ID2", "-ID4",
]

# ---------------------------------------------------------------------
# 2. Gene scoring panels (uppercase HGNC)
# ---------------------------------------------------------------------
PANELS = {
    "myelination": [
        "SOX10", "OLIG2", "OLIG1", "MYRF", "MBP", "PLP1", "MOG", "MAG",
        "CNP", "MOBP", "CLDN11", "UGT8", "FA2H", "ERMN", "ENPP2", "ENPP6",
        "TCF7L2", "BCAS1", "OPALIN", "TF", "FYN", "NKX2-2", "QKI", "GPR37",
    ],
    "lipid_sterol": [
        "HMGCR", "HMGCS1", "SQLE", "DHCR7", "DHCR24", "EBP", "FDFT1",
        "MSMO1", "SREBF2", "SREBF1", "SCD", "FASN", "ELOVL1", "ELOVL7",
        "INSIG1", "ACACA", "ABCA1", "LDLR", "NPC1",
    ],
    "pyroptosis_inflam": [
        "P2RX7", "CASP1", "CASP4", "GSDMD", "GSDME", "NLRP3", "PYCARD",
        "IL1B", "IL18", "TNF", "IFNG", "STAT1", "GBP1", "GBP2", "CXCL10",
        "HLA-DRA", "HLA-DPA1", "CD74", "NFKBIA", "NFKB1", "IRF1", "B2M",
    ],
    "ox_stress_ferroptosis": [
        "GPX4", "SLC7A11", "NFE2L2", "HMOX1", "NQO1", "SOD2", "PTGS2",
        "ACSL4", "TXNIP", "DDIT3", "ATF4", "CHAC1", "HSPA5", "HSPA1A",
    ],
}

# ---------------------------------------------------------------------
# 3. Perturbations to screen
# ---------------------------------------------------------------------
PERTURBATIONS = [
    ("Clemastine (M1 ant., TRAP-MS hazard)", "Small molecule drug treatment: Clemastine fumarate (1 uM, 24h), a muscarinic M1/M3 receptor antagonist and antihistamine tested for remyelination."),
    ("Dimemorfan (sigma-1 agonist, 2026)", "Small molecule drug treatment: Dimemorfan (1 uM, 24h), a central sigma-1 receptor agonist identified as a myelin wrapping enhancer."),
    ("Sobetirome (TRbeta agonist)", "Small molecule drug treatment: Sobetirome (GC-1, 100 nM, 24h), a selective thyroid hormone receptor beta agonist that promotes oligodendrocyte differentiation."),
    ("Miconazole (EBP/sterol hit)", "Small molecule drug treatment: Miconazole (1 uM, 24h), an antifungal that inhibits EBP and accumulates 8,9-unsaturated sterols to induce OPC differentiation."),
    ("CRISPR KO: GPR17 (brake removal)", "CRISPR gene knockout perturbation targeting GPR17 in human oligodendrocyte progenitor cells."),
    ("CRISPR KO: P2RX7 (anti-pyroptosis)", "CRISPR gene knockout perturbation targeting P2RX7 (purinergic ATP receptor driving inflammasome/pyroptosis) in human oligodendrocyte lineage cells."),
    ("CRISPRa: SOX10 + OLIG2 (Dec 2026)", "CRISPR activation (overexpression) of transcription factors SOX10 and OLIG2 to rapidly drive human oligodendrocyte differentiation."),
    ("CRISPRa: MYRF (master factor)", "CRISPR activation (overexpression) of MYRF (myelin regulatory factor) in stalled human oligodendrocyte progenitor cells."),
    ("Combo: SOX10+OLIG2 + P2RX7 KO", "Combinatorial genetic perturbation: CRISPR activation of SOX10 and OLIG2 together with CRISPR knockout of P2RX7 in human oligodendrocyte progenitor cells."),
    ("IFNG (negative control)", "Cytokine treatment: Interferon gamma (IFNG, 10 ng/mL, 24h), a pro-inflammatory cytokine that suppresses remyelination."),
]

LT, GT = chr(60), chr(62)


def build_prompt(pert_desc):
    source_str = " ".join(BASELINE_OPC_GENES)
    mean_str = " ".join(MEAN_GLOBAL_GENES)
    body = (
        "Predict the residual differentially expressed genes (+GENE for upregulated, "
        "-GENE for downregulated) relative to the dataset-wide mean-shift baseline "
        "for the following human oligodendrocyte progenitor cell perturbation.\n"
        f"Perturbation: {pert_desc}\n"
        f"Source: {source_str}\n"
        f"Mean Global prediction: {mean_str}\n"
        "Target: "
    )
    return f"{LT}|turn{GT}user\n{body}{LT}turn|{GT}\n{LT}|turn{GT}model\n"


def parse_gene_list(output_text):
    clean = output_text.split(f"{LT}turn|{GT}")[0]
    tokens = clean.strip().split()
    up, down = [], []
    seen_up, seen_down = set(), set()
    for t in tokens:
        if t.startswith("+") and len(t) > 1:
            g = t[1:].strip(",.;:").upper()
            if g and g not in seen_up:
                seen_up.add(g)
                up.append(g)
        elif t.startswith("-") and len(t) > 1:
            g = t[1:].strip(",.;:").upper()
            if g and g not in seen_down:
                seen_down.add(g)
                down.append(g)
    return up, down


def score_panel(up, down, panel_genes):
    panel = set(panel_genes)
    score = 0.0
    hits_up, hits_down = [], []
    for idx, g in enumerate(up):
        if g in panel:
            score += 1.0 / np.log2(idx + 2)
            hits_up.append(g)
    for idx, g in enumerate(down):
        if g in panel:
            score -= 1.0 / np.log2(idx + 2)
            hits_down.append(g)
    return float(score), hits_up, hits_down


def main():
    print(f"=== Loading {MODEL_ID} with device_map='auto' ===", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID,
        device_map="auto",
        torch_dtype=torch.bfloat16,
    ).eval()
    print(f"=== Loaded! Device map summary: {set(model.hf_device_map.values())} ===", flush=True)

    raw_results = {}
    rows = []

    for i, (label, desc) in enumerate(PERTURBATIONS, 1):
        print(f"[{i}/{len(PERTURBATIONS)}] Running: {label} ...", flush=True)
        prompt = build_prompt(desc)
        inputs = tokenizer(prompt, return_tensors="pt")
        # Move inputs to first GPU device
        first_device = next(iter(model.parameters())).device
        inputs = {k: v.to(first_device) for k, v in inputs.items()}
        in_len = inputs["input_ids"].shape[1]

        with torch.inference_mode():
            gen = model.generate(
                **inputs,
                max_new_tokens=900,
                do_sample=True,
                top_p=0.95,
                top_k=64,
                temperature=0.5,
                eos_token_id=tokenizer.eos_token_id,
            )

        output = tokenizer.decode(gen[0][in_len:], skip_special_tokens=False)
        up, down = parse_gene_list(output)

        p_scores = {}
        p_hits = {}
        for pname, pgenes in PANELS.items():
            sc, hu, hd = score_panel(up, down, pgenes)
            p_scores[pname] = round(sc, 4)
            p_hits[pname] = {"up": hu, "down": hd}

        composite = (
            p_scores["myelination"]
            + 0.5 * p_scores["lipid_sterol"]
            - 1.2 * p_scores["pyroptosis_inflam"]
            - 0.3 * p_scores["ox_stress_ferroptosis"]
        )

        row = {
            "perturbation": label,
            "n_up": len(up),
            "n_down": len(down),
            "myelination": p_scores["myelination"],
            "lipid_sterol": p_scores["lipid_sterol"],
            "pyroptosis_inflam": p_scores["pyroptosis_inflam"],
            "ox_stress_ferroptosis": p_scores["ox_stress_ferroptosis"],
            "composite_score": round(float(composite), 4),
        }
        rows.append(row)
        raw_results[label] = {
            "description": desc,
            "scores": row,
            "panel_hits": p_hits,
            "top_30_up": up[:30],
            "top_30_down": down[:30],
            "raw_excerpt": output[:1200],
        }
        print(
            f"   -> +genes={len(up):3d} -genes={len(down):3d} | "
            f"myelin={p_scores['myelination']:+.2f} | lipid={p_scores['lipid_sterol']:+.2f} | "
            f"pyro={p_scores['pyroptosis_inflam']:+.2f} | COMPOSITE={composite:+.2f}",
            flush=True,
        )

    rows.sort(key=lambda r: r["composite_score"], reverse=True)

    with open(os.path.join(OUT_DIR, "cellgemma_raw_outputs.json"), "w") as f:
        json.dump(raw_results, f, indent=2)

    csv_path = os.path.join(OUT_DIR, "screen_scores.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    labels = [r["perturbation"] for r in rows]
    cols = ["myelination", "lipid_sterol", "pyroptosis_inflam", "ox_stress_ferroptosis"]
    col_titles = ["Myelination\n(+ good)", "Lipid/Sterol\n(+ good)", "Pyroptosis\n(- hazard)", "Ox Stress\n(- hazard)"]
    mat = np.array([[r[c] for c in cols] for r in rows])

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13, 6.2), gridspec_kw={"width_ratios": [1.3, 1.0]}
    )
    vmax = max(np.abs(mat).max(), 0.5)
    im = ax1.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax1.set_xticks(range(len(cols)))
    ax1.set_xticklabels(col_titles, fontsize=9, fontweight="bold")
    ax1.set_yticks(range(len(labels)))
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.set_title("CellGemma-E4B Panel Scores (Stalled Human OPC)", fontsize=11, fontweight="bold")
    for i in range(len(labels)):
        for j in range(len(cols)):
            v = mat[i, j]
            ax1.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8,
                     color="white" if abs(v) > 0.55 * vmax else "black", fontweight="bold")
    fig.colorbar(im, ax=ax1, shrink=0.8)

    comp = [r["composite_score"] for r in rows]
    bar_colors = ["#0d9488" if c >= 0 else "#dc2626" for c in comp]
    y_pos = np.arange(len(labels))
    ax2.barh(y_pos, comp, color=bar_colors, height=0.65)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([""] * len(labels))
    ax2.invert_yaxis()
    ax2.axvline(0, color="#334155", lw=1)
    ax2.set_xlabel("Composite Remyelination Score\n(Myelin + 0.5·Lipid − 1.2·Pyroptosis − 0.3·OxStress)", fontsize=9)
    ax2.set_title("Net Safety-Adjusted Rank", fontsize=11, fontweight="bold")
    ax2.grid(axis="x", alpha=0.25)

    plt.suptitle("Experiment 2: In Silico Remyelination vs. Pyroptosis Screen (CellGemma / Gemma 4)", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "cellgemma_screen.png"), dpi=160)
    plt.close(fig)

    print("=== Experiment 2 COMPLETE! Saved outputs to", OUT_DIR, "===", flush=True)


if __name__ == "__main__":
    main()
