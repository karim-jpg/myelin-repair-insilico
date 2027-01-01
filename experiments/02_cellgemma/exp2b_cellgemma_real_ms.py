"""
Experiment 2b: Calibrated CellGemma-E4B Screen on REAL Human MS Lesion OPCs
Data: Jäkel et al., Nature 2019 (GEO: GSE118257) — human progressive MS vs control
single-nucleus RNA-seq (snRNA-seq) white matter.

Key upgrades over Experiment 2:
  1. Uses REAL top-1,000 expressed uppercase HGNC genes from human MS-lesion OPCs
     (exact length CellGemma was trained on).
  2. Uses a REAL data-derived Mean Global shift (top observed MS-vs-Control OPC
     up/down shifts from GSE118257).
  3. Tests our unified Experiment 1-3 top candidates AND exact pairwise/triple combos:
       - Dimemorfan (sigma-1 wrapping enhancer)
       - Sob-AM2 (CNS-penetrant TRbeta prodrug)
       - JNJ-54175446 (CNS-penetrant P2RX7 antagonist)
       - Dimemorfan + JNJ-54175446
       - Dimemorfan + Sob-AM2
       - Triple: Dimemorfan + JNJ-54175446 + Sob-AM2
       - Clemastine (TRAP-MS pyroptosis benchmark)
       - CRISPRa: SOX10 + OLIG2 (Dec 2026 protocol)
       - IFNG (inflammatory negative control for calibration)

NOTE: Exploratory in silico research only — not clinical advice.
"""

import csv
import gzip
import json
import os
import subprocess
import sys
import urllib.request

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

OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
os.makedirs(OUT_DIR, exist_ok=True)
MODEL_ID = "google/cellgemma-e4b"

EXPR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118257/suppl/GSE118257_MSCtr_snRNA_ExpressionMatrix_R.txt.gz"
META_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118257/suppl/GSE118257_MSCtr_snRNA_FinalAnnotationTable.txt.gz"
EXPR_FILE = "/tmp/gse118257_expr.txt.gz"
META_FILE = "/tmp/gse118257_meta.txt.gz"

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

PERTURBATIONS = [
    ("Dimemorfan (sigma-1)", "Small molecule drug treatment: Dimemorfan (1 uM, 24h), a central sigma-1 receptor agonist that promotes myelin wrapping."),
    ("Sob-AM2 (CNS TRbeta prodrug)", "Small molecule drug treatment: Sob-AM2 (100 nM, 24h), a CNS-penetrant amide prodrug of the selective thyroid receptor beta agonist sobetirome promoting oligodendrocyte differentiation."),
    ("JNJ-54175446 (CNS P2RX7 ant.)", "Small molecule drug treatment: JNJ-54175446 (1 uM, 24h), a brain-penetrant selective P2RX7 purinergic receptor antagonist blocking inflammasome and pyroptosis signaling."),
    ("Combo: Dimemorfan + JNJ-54175446", "Combinatorial small molecule drug treatment: Dimemorfan (1 uM, sigma-1 receptor agonist) combined with JNJ-54175446 (1 uM, P2RX7 antagonist) for 24h in human MS lesion oligodendrocyte progenitor cells."),
    ("Combo: Dimemorfan + Sob-AM2", "Combinatorial small molecule drug treatment: Dimemorfan (1 uM, sigma-1 receptor agonist) combined with Sob-AM2 (100 nM, CNS-penetrant TRbeta agonist) for 24h in human MS lesion oligodendrocyte progenitor cells."),
    ("Triple: Dim + JNJ + Sob-AM2", "Triple small molecule drug combination: Dimemorfan (1 uM, sigma-1 agonist) + JNJ-54175446 (1 uM, P2RX7 antagonist) + Sob-AM2 (100 nM, TRbeta agonist) for 24h in human MS lesion oligodendrocyte progenitor cells."),
    ("Clemastine (TRAP-MS hazard)", "Small molecule drug treatment: Clemastine fumarate (1 uM, 24h), a muscarinic M1/M3 antagonist associated with P2RX7-mediated pyroptosis risk in progressive MS."),
    ("CRISPRa: SOX10 + OLIG2", "CRISPR activation (overexpression) of SOX10 and OLIG2 to drive rapid human oligodendrocyte differentiation."),
    ("IFNG (negative control)", "Cytokine treatment: Interferon gamma (IFNG, 10 ng/mL, 24h), a pro-inflammatory cytokine that blocks remyelination and induces MHC class II and STAT1/GBP1 interferon-stimulated genes."),
]

LT, GT = chr(60), chr(62)


def download_if_missing(url, dest):
    if not os.path.exists(dest):
        print(f"Downloading {url} -> {dest} ...", flush=True)
        urllib.request.urlretrieve(url, dest)
        print(f"  Downloaded {os.path.getsize(dest) / 1e6:.2f} MB", flush=True)


def extract_real_ms_opc_profiles():
    """
    Stream GSE118257 metadata + expression matrix to compute:
      - Top 1,000 expressed uppercase HGNC genes in REAL human MS-lesion OPCs
      - Observed MS-vs-Control OPC residual shift (+GENE / -GENE)
    """
    download_if_missing(META_URL, META_FILE)
    download_if_missing(EXPR_URL, EXPR_FILE)

    # Parse annotation table
    with gzip.open(META_FILE, "rt", errors="ignore") as f:
        header = f.readline().strip().replace('"', "").split("\t")
        print(f"Metadata columns: {header}", flush=True)
        cell_col = next((i for i, c in enumerate(header) if c.lower() in ("detected", "cell", "barcode", "id", "row.names")), 0)
        type_col = next((i for i, c in enumerate(header) if c.lower() == "celltypes"), None)
        cond_col = next((i for i, c in enumerate(header) if c.lower() == "condition"), None)
        if type_col is None:
            type_col = next((i for i, c in enumerate(header) if "celltype" in c.lower()), None)
        if cond_col is None:
            cond_col = next((i for i, c in enumerate(header) if "condition" in c.lower()), None)

        ms_opcs = set()
        ctr_opcs = set()
        type_counts = {}
        cond_counts = {}

        for line in f:
            parts = line.strip().replace('"', "").split("\t")
            if len(parts) <= max(cell_col, type_col or 0, cond_col or 0):
                continue
            cell_id = parts[cell_col]
            ctype = parts[type_col] if type_col is not None else "UNK"
            cond = parts[cond_col] if cond_col is not None else "UNK"
            type_counts[ctype] = type_counts.get(ctype, 0) + 1
            cond_counts[cond] = cond_counts.get(cond, 0) + 1

            ctype_l = ctype.lower()
            cond_l = cond.lower()
            if "opc" in ctype_l or "cop" in ctype_l or "imol" in ctype_l:
                if "ctr" in cond_l or "control" in cond_l:
                    ctr_opcs.add(cell_id)
                elif "ms" in cond_l:
                    ms_opcs.add(cell_id)

    print(f"Cell types (top 12): {sorted(type_counts.items(), key=lambda x: -x[1])[:12]}", flush=True)
    print(f"Conditions: {cond_counts}", flush=True)
    print(f"Matched REAL nuclei -> MS OPCs/COPs: {len(ms_opcs)} | Control OPCs/COPs: {len(ctr_opcs)}", flush=True)

    # Stream expression matrix (genes x cells)
    ms_means = []
    ctr_means = []
    gene_names = []
    with gzip.open(EXPR_FILE, "rt", errors="ignore") as f:
        hdr_line = f.readline().strip().replace('"', "")
        delim = "\t" if "\t" in hdr_line else " "
        cols = hdr_line.split(delim)
        # In R-exported matrices, header may have N cells while data rows have N+1 (gene + N cells)
        sample_row = f.readline().strip().replace('"', "").split(delim)
        offset = 1 if len(sample_row) == len(cols) + 1 else 0

        # Normalize cell IDs (R sometimes replaces '-' with '.')
        def norm_id(s):
            return s.replace(".", "-")

        ms_norm = {norm_id(x) for x in ms_opcs}
        ctr_norm = {norm_id(x) for x in ctr_opcs}
        ms_idx = [i + offset for i, c in enumerate(cols) if norm_id(c) in ms_norm]
        ctr_idx = [i + offset for i, c in enumerate(cols) if norm_id(c) in ctr_norm]
        print(f"Mapped matrix columns -> MS OPCs: {len(ms_idx)} | Control OPCs: {len(ctr_idx)}", flush=True)

        if len(ms_idx) < 5 or len(ctr_idx) < 5:
            raise RuntimeError(f"Too few matched OPC nuclei (MS={len(ms_idx)}, Ctr={len(ctr_idx)})")

        def process_row(parts):
            g = parts[0].strip().upper()
            if not g or g.startswith("ENSG"):
                return
            vals = np.array([float(parts[i]) for i in ms_idx], dtype=np.float32)
            cvals = np.array([float(parts[i]) for i in ctr_idx], dtype=np.float32)
            gene_names.append(g)
            ms_means.append(float(np.mean(vals)))
            ctr_means.append(float(np.mean(cvals)))

        process_row(sample_row)
        for line_i, line in enumerate(f, 1):
            parts = line.strip().replace('"', "").split(delim)
            if len(parts) < len(cols) + offset:
                continue
            process_row(parts)
            if line_i % 5000 == 0:
                print(f"  Streamed {line_i} genes ...", flush=True)

    ms_arr = np.array(ms_means)
    ctr_arr = np.array(ctr_means)
    # Top 1,000 expressed genes in REAL human MS OPCs
    top_idx = np.argsort(-ms_arr)[:1000]
    top_1000_genes = [gene_names[i] for i in top_idx]

    # Real MS-vs-Control log2 fold-change shift for Mean Global prediction
    lfc = np.log2((ms_arr + 0.05) / (ctr_arr + 0.05))
    # Filter to reasonably expressed genes
    expr_ok = (ms_arr + ctr_arr) >= 0.05
    valid_idx = np.where(expr_ok)[0]
    sorted_valid = valid_idx[np.argsort(-lfc[valid_idx])]
    up_shift = [f"+{gene_names[i]}" for i in sorted_valid[:25]]
    down_shift = [f"-{gene_names[i]}" for i in sorted_valid[-25:][::-1]]
    # Interleave up/down like CellGemma training examples
    mean_global = []
    for u, d in zip(up_shift, down_shift):
        mean_global.append(u)
        mean_global.append(d)

    profile_info = {
        "dataset": "GSE118257 (Jakel et al., Nature 2019)",
        "n_ms_opc_nuclei": len(ms_idx),
        "n_control_opc_nuclei": len(ctr_idx),
        "n_genes_parsed": len(gene_names),
        "top_50_ms_opc_genes": top_1000_genes[:50],
        "mean_global_shift_sample": mean_global[:30],
    }
    with open(os.path.join(OUT_DIR, "real_ms_profile_summary.json"), "w") as f:
        json.dump(profile_info, f, indent=2)

    print(f"=== Extracted top 1000 MS OPC genes (top 10: {top_1000_genes[:10]}) ===", flush=True)
    return top_1000_genes, mean_global, profile_info


def build_prompt(pert_desc, source_genes, mean_global_genes):
    body = (
        "Predict the residual differentially expressed genes (+GENE for upregulated, "
        "-GENE for downregulated) relative to the dataset-wide mean-shift baseline "
        "for the following human oligodendrocyte progenitor cell perturbation.\n"
        f"Perturbation: {pert_desc}\n"
        f"Source: {' '.join(source_genes)}\n"
        f"Mean Global prediction: {' '.join(mean_global_genes)}\n"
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
    source_genes, mean_global_genes, _ = extract_real_ms_opc_profiles()

    print(f"=== Loading {MODEL_ID} across available GPUs ===", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID,
        device_map="auto",
        dtype=torch.bfloat16,
    ).eval()
    print(f"=== Loaded! Devices: {set(model.hf_device_map.values())} ===", flush=True)

    raw_results = {}
    rows = []

    for i, (label, desc) in enumerate(PERTURBATIONS, 1):
        print(f"[{i}/{len(PERTURBATIONS)}] {label} ...", flush=True)
        prompt = build_prompt(desc, source_genes, mean_global_genes)
        inputs = tokenizer(prompt, return_tensors="pt")
        first_dev = next(iter(model.parameters())).device
        inputs = {k: v.to(first_dev) for k, v in inputs.items()}
        in_len = inputs["input_ids"].shape[1]

        with torch.inference_mode():
            gen = model.generate(
                **inputs,
                max_new_tokens=600,
                do_sample=True,
                top_p=0.95,
                top_k=64,
                temperature=0.5,
                eos_token_id=tokenizer.eos_token_id,
            )

        output = tokenizer.decode(gen[0][in_len:], skip_special_tokens=False)
        up, down = parse_gene_list(output)

        p_scores, p_hits = {}, {}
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
        }
        print(
            f"   -> +={len(up):3d} -={len(down):3d} | myelin={p_scores['myelination']:+.2f} | "
            f"lipid={p_scores['lipid_sterol']:+.2f} | pyro={p_scores['pyroptosis_inflam']:+.2f} | "
            f"COMPOSITE={composite:+.2f}",
            flush=True,
        )

    rows.sort(key=lambda r: r["composite_score"], reverse=True)

    with open(os.path.join(OUT_DIR, "cellgemma_exp2b_raw.json"), "w") as f:
        json.dump(raw_results, f, indent=2)
    with open(os.path.join(OUT_DIR, "exp2b_scores.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    labels = [r["perturbation"] for r in rows]
    cols = ["myelination", "lipid_sterol", "pyroptosis_inflam", "ox_stress_ferroptosis"]
    col_titles = ["Myelination\n(+ good)", "Lipid/Sterol\n(+ good)", "Pyroptosis\n(- hazard)", "Ox Stress\n(- hazard)"]
    mat = np.array([[r[c] for c in cols] for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2), gridspec_kw={"width_ratios": [1.35, 1.0]})
    vmax = max(np.abs(mat).max(), 0.5)
    im = ax1.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    ax1.set_xticks(range(len(cols)))
    ax1.set_xticklabels(col_titles, fontsize=9, fontweight="bold")
    ax1.set_yticks(range(len(labels)))
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.set_title("CellGemma-E4B on REAL Human MS OPCs (GSE118257)", fontsize=11, fontweight="bold")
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
    ax2.set_xlabel("Composite Remyelination Score", fontsize=9.5)
    ax2.set_title("Calibrated Safety-Adjusted Rank", fontsize=11, fontweight="bold")
    ax2.grid(axis="x", alpha=0.25)

    plt.suptitle("Experiment 2b: Calibrated CellGemma Screen (Real MS snRNA-seq + Pairwise Combos)", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "exp2b_real_ms_screen.png"), dpi=160)
    plt.close(fig)
    print("=== Experiment 2b COMPLETE! ===", flush=True)


if __name__ == "__main__":
    main()
