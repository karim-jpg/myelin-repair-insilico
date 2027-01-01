"""
Experiment 2c: Statistical CellGemma Replicates on REAL Individual Human MS Nuclei
(OPCs AND Microglia) from Jäkel et al., Nature 2019 (GEO: GSE118257).

Upgrades over Experiment 2b:
  1. Fixes R-exported mitochondrial gene names ('MT.CO2' -> 'MT-CO2') for exact HGNC tokens.
  2. Runs INDIVIDUAL REAL MS NUCLEI REPLICATES (not 1 pseudobulk average!) so we get
     mean, SD, SEM, and consistency (% of cells moving in the same direction).
  3. Screens TWO key MS lesion cell types:
       - Part A: 8 individual real MS OPC/COP nuclei x 5 perturbations (40 runs)
       - Part B: 6 individual real MS Microglia nuclei x 3 debris/inflam perturbations (18 runs)

NOTE: Exploratory in silico hypothesis testing — not clinical advice.
"""

import csv
import gzip
import json
import os
import re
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

N_OPC_CELLS = 8
N_MIC_CELLS = 6
MAX_NEW_TOKENS = 260

OPC_PANELS = {
    "myelination": [
        "SOX10", "OLIG2", "OLIG1", "MYRF", "MBP", "PLP1", "MOG", "MAG",
        "CNP", "MOBP", "CLDN11", "UGT8", "FA2H", "ERMN", "ENPP2", "ENPP6",
        "TCF7L2", "BCAS1", "OPALIN", "TF", "FYN", "NKX2-2", "QKI", "GPR37",
    ],
    "pyroptosis_inflam": [
        "P2RX7", "CASP1", "CASP4", "GSDMD", "GSDME", "NLRP3", "PYCARD",
        "IL1B", "IL18", "TNF", "IFNG", "STAT1", "GBP1", "GBP2", "CXCL10",
        "HLA-DRA", "HLA-DPA1", "CD74", "NFKBIA", "NFKB1", "IRF1", "B2M",
    ],
    "ox_stress": [
        "GPX4", "SLC7A11", "NFE2L2", "HMOX1", "NQO1", "SOD2", "PTGS2",
        "ACSL4", "TXNIP", "DDIT3", "ATF4", "CHAC1", "HSPA5", "HSPA1A",
    ],
}

MIC_PANELS = {
    "debris_clearance": [
        "TREM2", "TYROBP", "APOE", "APOC1", "LPL", "ABCA1", "ABCG1",
        "MSR1", "CD68", "CD9", "MERTK", "AXL", "LAMP1", "LAMP2", "CTSD",
        "CTSB", "NPC1", "NPC2", "LIPA", "SPP1", "LGALS3", "GPNMB",
    ],
    "pro_inflam": [
        "P2RX7", "CASP1", "GSDMD", "NLRP3", "IL1B", "IL18", "TNF", "IL6",
        "CCL2", "CCL3", "CCL4", "CXCL10", "STAT1", "IRF1", "NFKBIA",
        "HLA-DRA", "CD74", "GBP1", "NOS2",
    ],
}

OPC_PERTS = [
    ("Sob-AM2", "Small molecule drug treatment: Sob-AM2 (100 nM, 24h), a CNS-penetrant amide prodrug of sobetirome (TRbeta agonist) promoting oligodendrocyte differentiation."),
    ("Dimemorfan", "Small molecule drug treatment: Dimemorfan (1 uM, 24h), a central sigma-1 receptor agonist that promotes myelin wrapping."),
    ("JNJ-54175446", "Small molecule drug treatment: JNJ-54175446 (1 uM, 24h), a brain-penetrant selective P2RX7 purinergic receptor antagonist blocking inflammasome and pyroptosis signaling."),
    ("Clemastine", "Small molecule drug treatment: Clemastine fumarate (1 uM, 24h), a muscarinic M1/M3 receptor antagonist associated with P2RX7-mediated pyroptosis risk in progressive MS."),
    ("IFNG (neg. ctrl)", "Cytokine treatment: Interferon gamma (IFNG, 10 ng/mL, 24h), a pro-inflammatory cytokine that suppresses remyelination."),
]

MIC_PERTS = [
    ("GW3965 (LXR agonist)", "Small molecule drug treatment: GW3965 (1 uM, 24h), a brain-penetrant LXR agonist promoting ABCA1/ABCG1/APOE cholesterol efflux and myelin debris clearance in human microglia."),
    ("TREM2 agonist", "Antibody/biologic treatment: Agonistic anti-TREM2 activation (24h) driving microglial lipid-debris phagocytosis and remyelination support."),
    ("JNJ-54175446 (P2RX7 ant.)", "Small molecule drug treatment: JNJ-54175446 (1 uM, 24h), a selective P2RX7 antagonist suppressing microglial NLRP3 inflammasome and pyroptosis."),
]

LT, GT = chr(60), chr(62)


def normalize_hgnc(sym):
    """Fix R-exported dots back to HGNC hyphens (e.g. MT.CO2 -> MT-CO2, HLA.DRA -> HLA-DRA)."""
    g = sym.strip().upper()
    g = re.sub(r"^(MT|HLA|NKX2|SLC6A1|RP\d+|LINC\d+)\.", r"\1-", g)
    return g


def download_if_missing(url, dest):
    if not os.path.exists(dest):
        print(f"Downloading {url} ...", flush=True)
        urllib.request.urlretrieve(url, dest)
        print(f"  {os.path.getsize(dest) / 1e6:.2f} MB", flush=True)


def load_individual_cells():
    download_if_missing(META_URL, META_FILE)
    download_if_missing(EXPR_URL, EXPR_FILE)

    with gzip.open(META_FILE, "rt", errors="ignore") as f:
        header = f.readline().strip().replace('"', "").split("\t")
        cell_col = next((i for i, c in enumerate(header) if c.lower() in ("detected", "cell", "barcode", "id", "row.names")), 0)
        type_col = next((i for i, c in enumerate(header) if c.lower() == "celltypes"), None)
        cond_col = next((i for i, c in enumerate(header) if c.lower() == "condition"), None)

        ms_opc_ids, ctr_opc_ids = [], []
        ms_mic_ids, ctr_mic_ids = [], []
        type_counts = {}
        for line in f:
            parts = line.strip().replace('"', "").split("\t")
            if len(parts) <= max(cell_col, type_col, cond_col):
                continue
            cid, ct, cond = parts[cell_col], parts[type_col], parts[cond_col]
            type_counts[ct] = type_counts.get(ct, 0) + 1
            ctl, condl = ct.lower(), cond.lower()
            is_ms = "ms" in condl
            is_ctr = "ctr" in condl or "control" in condl
            if "opc" in ctl or "cop" in ctl:
                if is_ms:
                    ms_opc_ids.append(cid)
                elif is_ctr:
                    ctr_opc_ids.append(cid)
            elif "mic" in ctl or "mac" in ctl or "immune" in ctl:
                if is_ms:
                    ms_mic_ids.append(cid)
                elif is_ctr:
                    ctr_mic_ids.append(cid)

    print(f"Celltypes: {sorted(type_counts.items(), key=lambda x: -x[1])}", flush=True)
    print(f"Available MS OPC/COP={len(ms_opc_ids)} Ctr OPC/COP={len(ctr_opc_ids)} | MS Mic={len(ms_mic_ids)} Ctr Mic={len(ctr_mic_ids)}", flush=True)

    # Read expression matrix only for selected cells
    def norm(s):
        return s.replace(".", "-")

    sel_ms_opc = set(norm(x) for x in ms_opc_ids[:80])
    sel_ctr_opc = set(norm(x) for x in ctr_opc_ids[:80])
    sel_ms_mic = set(norm(x) for x in ms_mic_ids[:80])
    sel_ctr_mic = set(norm(x) for x in ctr_mic_ids[:80])

    genes = []
    ms_opc_mat, ctr_opc_mat = [], []
    ms_mic_mat, ctr_mic_mat = [], []

    with gzip.open(EXPR_FILE, "rt", errors="ignore") as f:
        hdr_line = f.readline().strip().replace('"', "")
        delim = "\t" if "\t" in hdr_line else " "
        cols = hdr_line.split(delim)
        first_row = f.readline().strip().replace('"', "").split(delim)
        offset = 1 if len(first_row) == len(cols) + 1 else 0

        idx_ms_opc = [i + offset for i, c in enumerate(cols) if norm(c) in sel_ms_opc]
        idx_ctr_opc = [i + offset for i, c in enumerate(cols) if norm(c) in sel_ctr_opc]
        idx_ms_mic = [i + offset for i, c in enumerate(cols) if norm(c) in sel_ms_mic]
        idx_ctr_mic = [i + offset for i, c in enumerate(cols) if norm(c) in sel_ctr_mic]
        print(f"Mapped matrix -> MS OPC={len(idx_ms_opc)} Ctr OPC={len(idx_ctr_opc)} | MS Mic={len(idx_ms_mic)} Ctr Mic={len(idx_ctr_mic)}", flush=True)

        def handle_row(parts):
            g = normalize_hgnc(parts[0])
            if not g or g.startswith("ENSG"):
                return
            genes.append(g)
            ms_opc_mat.append([float(parts[i]) for i in idx_ms_opc])
            ctr_opc_mat.append([float(parts[i]) for i in idx_ctr_opc])
            ms_mic_mat.append([float(parts[i]) for i in idx_ms_mic])
            ctr_mic_mat.append([float(parts[i]) for i in idx_ctr_mic])

        handle_row(first_row)
        for line in f:
            parts = line.strip().replace('"', "").split(delim)
            if len(parts) >= len(cols) + offset:
                handle_row(parts)

    genes = np.array(genes)
    ms_opc_arr = np.array(ms_opc_mat, dtype=np.float32)
    ctr_opc_arr = np.array(ctr_opc_mat, dtype=np.float32)
    ms_mic_arr = np.array(ms_mic_mat, dtype=np.float32)
    ctr_mic_arr = np.array(ctr_mic_mat, dtype=np.float32)

    def make_mean_global(ms_a, ctr_a):
        mm, cm = ms_a.mean(axis=1), ctr_a.mean(axis=1)
        lfc = np.log2((mm + 0.05) / (cm + 0.05))
        ok = np.where((mm + cm) >= 0.05)[0]
        order = ok[np.argsort(-lfc[ok])]
        mg = []
        for u, d in zip(order[:20], order[-20:][::-1]):
            mg.append(f"+{genes[u]}")
            mg.append(f"-{genes[d]}")
        return mg

    def pick_top_cells(arr, k):
        # Pick highest-library-depth cells so each single-cell profile is rich
        depths = (arr > 0).sum(axis=0)
        top_c = np.argsort(-depths)[:k]
        profiles = []
        for ci in top_c:
            vals = arr[:, ci]
            top_g = np.argsort(-vals)[:700]
            profiles.append([str(genes[gi]) for gi in top_g if vals[gi] > 0][:700])
        return profiles

    opc_profiles = pick_top_cells(ms_opc_arr, N_OPC_CELLS)
    mic_profiles = pick_top_cells(ms_mic_arr, N_MIC_CELLS)
    opc_mg = make_mean_global(ms_opc_arr, ctr_opc_arr)
    mic_mg = make_mean_global(ms_mic_arr, ctr_mic_arr)
    print(f"Prepared {len(opc_profiles)} rich MS OPCs (avg {np.mean([len(p) for p in opc_profiles]):.0f} genes) and {len(mic_profiles)} MS Microglia (avg {np.mean([len(p) for p in mic_profiles]):.0f} genes)", flush=True)
    return opc_profiles, opc_mg, mic_profiles, mic_mg


def build_prompt(cell_label, pert_desc, source_genes, mean_global_genes):
    body = (
        "Predict the residual differentially expressed genes (+GENE for upregulated, "
        "-GENE for downregulated) relative to the dataset-wide mean-shift baseline "
        f"for the following human {cell_label} perturbation.\n"
        f"Perturbation: {pert_desc}\n"
        f"Source: {' '.join(source_genes)}\n"
        f"Mean Global prediction: {' '.join(mean_global_genes)}\n"
        "Target: "
    )
    return f"{LT}|turn{GT}user\n{body}{LT}turn|{GT}\n{LT}|turn{GT}model\n"


def parse_gene_list(output_text):
    clean = output_text.split(f"{LT}turn|{GT}")[0]
    tokens = clean.strip().split()
    up, down, su, sd = [], [], set(), set()
    for t in tokens:
        if t.startswith("+") and len(t) > 1:
            g = normalize_hgnc(t[1:].strip(",.;:"))
            if g and g not in su:
                su.add(g); up.append(g)
        elif t.startswith("-") and len(t) > 1:
            g = normalize_hgnc(t[1:].strip(",.;:"))
            if g and g not in sd:
                sd.add(g); down.append(g)
    return up, down


def score_panel(up, down, panel_genes):
    panel = set(panel_genes)
    sc = 0.0
    for idx, g in enumerate(up):
        if g in panel:
            sc += 1.0 / np.log2(idx + 2)
    for idx, g in enumerate(down):
        if g in panel:
            sc -= 1.0 / np.log2(idx + 2)
    return float(sc)


def run_cell_group(model, tokenizer, cell_label, profiles, mg, perts, panels, composite_fn):
    first_dev = next(iter(model.parameters())).device
    results = {}
    for pname, pdesc in perts:
        per_cell = []
        print(f"--- [{cell_label}] Perturbation: {pname} ({len(profiles)} replicates) ---", flush=True)
        for ci, src in enumerate(profiles):
            prompt = build_prompt(cell_label, pdesc, src, mg)
            inp = tokenizer(prompt, return_tensors="pt")
            inp = {k: v.to(first_dev) for k, v in inp.items()}
            in_len = inp["input_ids"].shape[1]
            with torch.inference_mode():
                gen = model.generate(
                    **inp, max_new_tokens=MAX_NEW_TOKENS,
                    do_sample=True, top_p=0.95, top_k=64, temperature=0.5,
                    eos_token_id=tokenizer.eos_token_id,
                )
            txt = tokenizer.decode(gen[0][in_len:], skip_special_tokens=False)
            up, down = parse_gene_list(txt)
            row = {k: score_panel(up, down, v) for k, v in panels.items()}
            row["composite"] = composite_fn(row)
            row["n_up"] = len(up)
            row["n_down"] = len(down)
            per_cell.append(row)
        # Aggregate mean, SD, SEM
        agg = {"n_cells": len(per_cell), "per_cell": per_cell}
        for k in list(panels.keys()) + ["composite"]:
            vals = np.array([r[k] for r in per_cell])
            agg[f"{k}_mean"] = round(float(vals.mean()), 4)
            agg[f"{k}_std"] = round(float(vals.std(ddof=1)) if len(vals) > 1 else 0.0, 4)
            agg[f"{k}_sem"] = round(float(vals.std(ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0, 4)
            agg[f"{k}_pct_pos"] = round(float(100.0 * np.mean(vals > 0)), 1)
        results[pname] = agg
        print(
            f"   => composite = {agg['composite_mean']:+.3f} ± {agg['composite_sem']:.3f} SEM "
            f"({agg['composite_pct_pos']:.0f}% positive)",
            flush=True,
        )
    return results


def main():
    opc_profiles, opc_mg, mic_profiles, mic_mg = load_individual_cells()

    print(f"=== Loading {MODEL_ID} across 2x T4 GPUs ===", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID, device_map="auto", dtype=torch.bfloat16
    ).eval()

    opc_res = run_cell_group(
        model, tokenizer, "oligodendrocyte progenitor cell",
        opc_profiles, opc_mg, OPC_PERTS, OPC_PANELS,
        lambda r: r["myelination"] - 1.2 * r["pyroptosis_inflam"] - 0.3 * r["ox_stress"],
    )
    mic_res = run_cell_group(
        model, tokenizer, "microglia",
        mic_profiles, mic_mg, MIC_PERTS, MIC_PANELS,
        lambda r: r["debris_clearance"] - 1.2 * r["pro_inflam"],
    )

    out = {"opc_replicates": opc_res, "microglia_replicates": mic_res}
    with open(os.path.join(OUT_DIR, "exp2c_replicates.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Error-bar summary plot (mean ± SEM) for BOTH OPCs and Microglia!
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.3, 1.0]})

    opc_sorted = sorted(opc_res.items(), key=lambda kv: -kv[1]["composite_mean"])
    o_labels = [k for k, _ in opc_sorted]
    o_means = [v["composite_mean"] for _, v in opc_sorted]
    o_sems = [v["composite_sem"] for _, v in opc_sorted]
    o_cols = ["#0d9488" if m >= 0 else "#dc2626" for m in o_means]
    ax1.barh(range(len(o_labels)), o_means, xerr=o_sems, color=o_cols, capsize=4, height=0.6)
    ax1.set_yticks(range(len(o_labels)))
    ax1.set_yticklabels(o_labels, fontsize=9.5, fontweight="bold")
    ax1.invert_yaxis()
    ax1.axvline(0, color="#334155", lw=1)
    ax1.set_xlabel("Composite Score (mean ± SEM, n=8 real MS OPCs)", fontsize=9.5)
    ax1.set_title("Part A: Real MS OPC Replicates\n(Myelin − 1.2·Pyroptosis − 0.3·OxStress)", fontsize=10.5, fontweight="bold")
    ax1.grid(axis="x", alpha=0.25)

    mic_sorted = sorted(mic_res.items(), key=lambda kv: -kv[1]["composite_mean"])
    m_labels = [k for k, _ in mic_sorted]
    m_means = [v["composite_mean"] for _, v in mic_sorted]
    m_sems = [v["composite_sem"] for _, v in mic_sorted]
    m_cols = ["#2563eb" if m >= 0 else "#dc2626" for m in m_means]
    ax2.barh(range(len(m_labels)), m_means, xerr=m_sems, color=m_cols, capsize=4, height=0.55)
    ax2.set_yticks(range(len(m_labels)))
    ax2.set_yticklabels(m_labels, fontsize=9.5, fontweight="bold")
    ax2.invert_yaxis()
    ax2.axvline(0, color="#334155", lw=1)
    ax2.set_xlabel("Composite Score (mean ± SEM, n=6 real MS Microglia)", fontsize=9.5)
    ax2.set_title("Part B: Real MS Microglia Replicates\n(Debris Clearance − 1.2·Pro-Inflammatory)", fontsize=10.5, fontweight="bold")
    ax2.grid(axis="x", alpha=0.25)

    plt.suptitle("Experiment 2c: Statistical CellGemma Replicates on Real Human MS Nuclei (GSE118257)", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "exp2c_replicates.png"), dpi=160)
    plt.close(fig)
    print("=== Experiment 2c COMPLETE! ===", flush=True)


if __name__ == "__main__":
    main()
