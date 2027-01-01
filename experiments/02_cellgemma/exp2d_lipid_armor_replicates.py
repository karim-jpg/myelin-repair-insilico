"""
Experiment 2d: "Lipid Armor" Test on REAL Human MS Nuclei (GSE118257)
Tests the top Experiment 3b CNS-penetrant winners (LXR-623, Edaravone, Liproxstatin-1)
and the dual-duty combo (LXR-623 + Liproxstatin-1) against Exp 2c benchmark GW3965
and IFNG negative control.

Runs:
  - Part A: 8 individual real MS Microglia nuclei x 5 perturbations (40 runs)
      1. LXR-623 (clinical LXRb-biased, BBB=0.97)
      2. GW3965 (Exp 2c #1 benchmark, BBB=0.35)
      3. Edaravone (approved CNS radical scavenger, CNS=87.3)
      4. Liproxstatin-1 (ferroptosis brake, CNS=79.7)
      5. Combo: LXR-623 + Liproxstatin-1 ("Lipid Armor")
  - Part B: 6 individual real MS OPC nuclei x 3 perturbations (18 runs)
      1. Edaravone
      2. Liproxstatin-1
      3. IFNG (negative control calibration)

NOTE: Exploratory in silico research only — not clinical advice.
"""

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

N_MIC_CELLS = 8
N_OPC_CELLS = 6
MAX_NEW_TOKENS = 240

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
    "anti_ferroptosis": [
        "GPX4", "SLC7A11", "NFE2L2", "HMOX1", "NQO1", "PRDX1", "PRDX6",
        "SOD2", "FTH1", "FTL", "GCLC", "GCLM",
    ],
}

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

MIC_PERTS = [
    ("LXR-623 (BBB+ LXRb)", "Small molecule drug treatment: LXR-623 (1 uM, 24h), a brain-penetrant clinical LXR beta-biased agonist promoting ABCA1/ABCG1/APOE cholesterol efflux and myelin debris clearance in human microglia."),
    ("GW3965 (Exp2c ref.)", "Small molecule drug treatment: GW3965 (1 uM, 24h), an LXR agonist promoting cholesterol efflux and myelin debris clearance in human microglia."),
    ("Edaravone", "Small molecule drug treatment: Edaravone (1 uM, 24h), a brain-penetrant radical scavenger protecting lipids from peroxidation and oxidative stress."),
    ("Liproxstatin-1", "Small molecule drug treatment: Liproxstatin-1 (500 nM, 24h), a potent ferroptosis inhibitor that halts membrane lipid peroxidation."),
    ("Combo: LXR-623 + Liproxstatin-1", "Combinatorial small molecule drug treatment: LXR-623 (1 uM, brain-penetrant LXR beta agonist) combined with Liproxstatin-1 (500 nM, ferroptosis inhibitor) for 24h in human MS lesion microglia to promote lipid debris clearance while preventing oxidized-lipid toxicity."),
]

OPC_PERTS = [
    ("Edaravone", "Small molecule drug treatment: Edaravone (1 uM, 24h), a brain-penetrant radical scavenger protecting myelin-forming cells from lipid peroxidation."),
    ("Liproxstatin-1", "Small molecule drug treatment: Liproxstatin-1 (500 nM, 24h), a potent ferroptosis inhibitor protecting oligodendrocyte progenitor cells from oxidative membrane damage."),
    ("IFNG (neg. ctrl)", "Cytokine treatment: Interferon gamma (IFNG, 10 ng/mL, 24h), a pro-inflammatory cytokine that suppresses remyelination."),
]

LT, GT = chr(60), chr(62)


def normalize_hgnc(sym):
    g = sym.strip().upper()
    return re.sub(r"^(MT|HLA|NKX2|SLC6A1|RP\d+|LINC\d+)\.", r"\1-", g)


def download_if_missing(url, dest):
    if not os.path.exists(dest):
        print(f"Downloading {url} ...", flush=True)
        urllib.request.urlretrieve(url, dest)
        print(f"  {os.path.getsize(dest) / 1e6:.2f} MB", flush=True)


def load_cells():
    download_if_missing(META_URL, META_FILE)
    download_if_missing(EXPR_URL, EXPR_FILE)

    with gzip.open(META_FILE, "rt", errors="ignore") as f:
        header = f.readline().strip().replace('"', "").split("\t")
        cell_col = next((i for i, c in enumerate(header) if c.lower() in ("detected", "cell", "barcode", "id", "row.names")), 0)
        type_col = next((i for i, c in enumerate(header) if c.lower() == "celltypes"), None)
        cond_col = next((i for i, c in enumerate(header) if c.lower() == "condition"), None)

        ms_opc_ids, ctr_opc_ids = [], []
        ms_mic_ids, ctr_mic_ids = [], []
        for line in f:
            parts = line.strip().replace('"', "").split("\t")
            if len(parts) <= max(cell_col, type_col, cond_col):
                continue
            cid, ct, cond = parts[cell_col], parts[type_col], parts[cond_col]
            ctl, condl = ct.lower(), cond.lower()
            is_ms = "ms" in condl
            is_ctr = "ctr" in condl or "control" in condl
            if "opc" in ctl or "cop" in ctl:
                (ms_opc_ids if is_ms else ctr_opc_ids if is_ctr else []).append(cid)
            elif "mic" in ctl or "mac" in ctl or "immune" in ctl:
                (ms_mic_ids if is_ms else ctr_mic_ids if is_ctr else []).append(cid)

    def norm(s):
        return s.replace(".", "-")

    sel_ms_opc = set(norm(x) for x in ms_opc_ids[:80])
    sel_ctr_opc = set(norm(x) for x in ctr_opc_ids[:80])
    sel_ms_mic = set(norm(x) for x in ms_mic_ids[:80])
    sel_ctr_mic = set(norm(x) for x in ctr_mic_ids[:80])

    genes, ms_opc_mat, ctr_opc_mat, ms_mic_mat, ctr_mic_mat = [], [], [], [], []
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

        def handle(parts):
            g = normalize_hgnc(parts[0])
            if not g or g.startswith("ENSG"):
                return
            genes.append(g)
            ms_opc_mat.append([float(parts[i]) for i in idx_ms_opc])
            ctr_opc_mat.append([float(parts[i]) for i in idx_ctr_opc])
            ms_mic_mat.append([float(parts[i]) for i in idx_ms_mic])
            ctr_mic_mat.append([float(parts[i]) for i in idx_ctr_mic])

        handle(first_row)
        for line in f:
            parts = line.strip().replace('"', "").split(delim)
            if len(parts) >= len(cols) + offset:
                handle(parts)

    genes = np.array(genes)
    def make_mg(ms_a, ctr_a):
        mm, cm = ms_a.mean(axis=1), ctr_a.mean(axis=1)
        lfc = np.log2((mm + 0.05) / (cm + 0.05))
        ok = np.where((mm + cm) >= 0.05)[0]
        order = ok[np.argsort(-lfc[ok])]
        mg = []
        for u, d in zip(order[:20], order[-20:][::-1]):
            mg.extend([f"+{genes[u]}", f"-{genes[d]}"])
        return mg

    def pick_cells(arr, k):
        depths = (arr > 0).sum(axis=0)
        top_c = np.argsort(-depths)[:k]
        out = []
        for ci in top_c:
            vals = arr[:, ci]
            top_g = np.argsort(-vals)[:700]
            out.append([str(genes[gi]) for gi in top_g if vals[gi] > 0][:700])
        return out

    ms_mic_arr = np.array(ms_mic_mat, dtype=np.float32)
    ctr_mic_arr = np.array(ctr_mic_mat, dtype=np.float32)
    ms_opc_arr = np.array(ms_opc_mat, dtype=np.float32)
    ctr_opc_arr = np.array(ctr_opc_mat, dtype=np.float32)
    return (
        pick_cells(ms_mic_arr, N_MIC_CELLS), make_mg(ms_mic_arr, ctr_mic_arr),
        pick_cells(ms_opc_arr, N_OPC_CELLS), make_mg(ms_opc_arr, ctr_opc_arr),
    )


def build_prompt(cell_label, pert_desc, source_genes, mg_genes):
    body = (
        "Predict the residual differentially expressed genes (+GENE for upregulated, "
        "-GENE for downregulated) relative to the dataset-wide mean-shift baseline "
        f"for the following human {cell_label} perturbation.\n"
        f"Perturbation: {pert_desc}\n"
        f"Source: {' '.join(source_genes)}\n"
        f"Mean Global prediction: {' '.join(mg_genes)}\n"
        "Target: "
    )
    return f"{LT}|turn{GT}user\n{body}{LT}turn|{GT}\n{LT}|turn{GT}model\n"


def parse_genes(txt):
    clean = txt.split(f"{LT}turn|{GT}")[0]
    up, down, su, sd = [], [], set(), set()
    for t in clean.strip().split():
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


def run_group(model, tokenizer, cell_label, profiles, mg, perts, panels, comp_fn):
    dev = next(iter(model.parameters())).device
    res = {}
    for pname, pdesc in perts:
        per_cell = []
        print(f"--- [{cell_label}] {pname} (n={len(profiles)}) ---", flush=True)
        for src in profiles:
            inp = tokenizer(build_prompt(cell_label, pdesc, src, mg), return_tensors="pt")
            inp = {k: v.to(dev) for k, v in inp.items()}
            in_len = inp["input_ids"].shape[1]
            with torch.inference_mode():
                gen = model.generate(
                    **inp, max_new_tokens=MAX_NEW_TOKENS,
                    do_sample=True, top_p=0.95, top_k=64, temperature=0.5,
                    eos_token_id=tokenizer.eos_token_id,
                )
            up, down = parse_genes(tokenizer.decode(gen[0][in_len:], skip_special_tokens=False))
            row = {k: score_panel(up, down, v) for k, v in panels.items()}
            row["composite"] = comp_fn(row)
            row["n_up"], row["n_down"] = len(up), len(down)
            per_cell.append(row)
        agg = {"n_cells": len(per_cell), "per_cell": per_cell}
        for k in list(panels.keys()) + ["composite"]:
            vals = np.array([r[k] for r in per_cell])
            agg[f"{k}_mean"] = round(float(vals.mean()), 4)
            agg[f"{k}_sem"] = round(float(vals.std(ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0, 4)
            agg[f"{k}_pct_pos"] = round(float(100.0 * np.mean(vals > 0)), 1)
        res[pname] = agg
        print(f"   => comp={agg['composite_mean']:+.3f} ± {agg['composite_sem']:.3f} ({agg['composite_pct_pos']:.0f}% pos)", flush=True)
    return res


def main():
    mic_p, mic_mg, opc_p, opc_mg = load_cells()
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(MODEL_ID, device_map="auto", dtype=torch.bfloat16).eval()

    mic_res = run_group(
        model, tokenizer, "microglia", mic_p, mic_mg, MIC_PERTS, MIC_PANELS,
        lambda r: r["debris_clearance"] + 0.4 * r["anti_ferroptosis"] - 1.2 * r["pro_inflam"],
    )
    opc_res = run_group(
        model, tokenizer, "oligodendrocyte progenitor cell", opc_p, opc_mg, OPC_PERTS, OPC_PANELS,
        lambda r: r["myelination"] - 1.2 * r["pyroptosis_inflam"] - 0.3 * r["ox_stress"],
    )

    with open(os.path.join(OUT_DIR, "exp2d_replicates.json"), "w") as f:
        json.dump({"microglia_replicates": mic_res, "opc_replicates": opc_res}, f, indent=2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.35, 1.0]})
    mic_s = sorted(mic_res.items(), key=lambda kv: -kv[1]["composite_mean"])
    ax1.barh(range(len(mic_s)), [v["composite_mean"] for _, v in mic_s],
             xerr=[v["composite_sem"] for _, v in mic_s],
             color=["#2563eb" if v["composite_mean"] >= 0 else "#dc2626" for _, v in mic_s], capsize=4, height=0.6)
    ax1.set_yticks(range(len(mic_s)))
    ax1.set_yticklabels([k for k, _ in mic_s], fontsize=9.2, fontweight="bold")
    ax1.invert_yaxis(); ax1.axvline(0, color="#334155", lw=1); ax1.grid(axis="x", alpha=0.25)
    ax1.set_xlabel("Composite (Debris + 0.4·AntiFerro − 1.2·Inflam, n=8 MS Microglia)", fontsize=9)
    ax1.set_title("Part A: Lipid Armor in Real MS Microglia", fontsize=10.5, fontweight="bold")

    opc_s = sorted(opc_res.items(), key=lambda kv: -kv[1]["composite_mean"])
    ax2.barh(range(len(opc_s)), [v["composite_mean"] for _, v in opc_s],
             xerr=[v["composite_sem"] for _, v in opc_s],
             color=["#0d9488" if v["composite_mean"] >= 0 else "#dc2626" for _, v in opc_s], capsize=4, height=0.55)
    ax2.set_yticks(range(len(opc_s)))
    ax2.set_yticklabels([k for k, _ in opc_s], fontsize=9.2, fontweight="bold")
    ax2.invert_yaxis(); ax2.axvline(0, color="#334155", lw=1); ax2.grid(axis="x", alpha=0.25)
    ax2.set_xlabel("Composite (Myelin − 1.2·Pyro − 0.3·Ox, n=6 MS OPCs)", fontsize=9)
    ax2.set_title("Part B: Lipid Brakes in Real MS OPCs", fontsize=10.5, fontweight="bold")

    plt.suptitle("Experiment 2d: Lipid Armor (LXR-623 + Liproxstatin-1 / Edaravone) on Real MS Nuclei", fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "exp2d_lipid_armor.png"), dpi=160)
    plt.close(fig)
    print("=== Experiment 2d COMPLETE! ===", flush=True)


if __name__ == "__main__":
    main()
