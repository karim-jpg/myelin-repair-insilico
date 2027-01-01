"""
Experiment 2e: DONOR-LEVEL re-analysis of the "Lipid Armor" CellGemma screen (GSE118257)

Fixes the three statistical problems of Exp 2c/2d:
  1. Pseudoreplication  -> one pseudobulk profile per MS DONOR (n = donors, not nuclei).
  2. No controls        -> vehicle + inert decoys (decoy band), IFNG negative control,
                           GW3965 (LXR) / Clemastine (OPC differentiation) positive controls.
  3. Arbitrary panels   -> panel-permutation null (random gene panels of identical size).

Also: cells are sampled at random per donor (Exp 2d took the deepest cells among the first 80
listed, which can come from one or two donors), expression is CP10K-normalised, and every
donor x perturbation is generated with several sampling seeds (technical replicates) that are
averaged BEFORE any across-donor statistics.

Statistics: donors are the unit of replication. Reported are donor-level means with t-based
95% CIs (df = n_donors - 1; with 4 donors the CI is wide by design), paired differences
(same donor, perturbation minus vehicle) and the count of donors with a positive difference.
Nothing here is a p-value for biological efficacy; the permutation p only asks whether a
result is specific to the curated gene panels.

Usage
  Kaggle / GPU:   python exp2e_donor_level.py
  Logic test:     SELFTEST=1 python exp2e_donor_level.py    (synthetic data + mock generator, no GPU)

Environment variables (all optional)
  MYELIN_OUT_DIR   output directory (default ".")
  DONOR_COL        metadata column holding the donor id (lower/upper case ignored)
  DONOR_REGEX      regex with ONE capture group that collapses sample ids to donor ids
                   (defaults to r'^(MS\\d+)' for GSE118257 Sample column: MS121_A2 -> MS121)
  N_SEEDS          sampling seeds per donor x perturbation (default 3)
  N_NULL           permutation-null draws (default 500)
  INSTALL_DEPS     set to 0 to skip the pip install line

NOTE: exploratory in silico research only - not clinical advice.
"""

import csv
import gzip
import json
import math
import os
import random
import re
import subprocess
import sys
import urllib.request
import zlib
from collections import defaultdict

SELFTEST = os.environ.get("SELFTEST", "0") == "1"

if not SELFTEST and os.environ.get("INSTALL_DEPS", "1") == "1":
    print("=== Installing/updating transformers & accelerate ===", flush=True)
    subprocess.check_call(
        [sys.executable, "-m", "pip", "install", "-U", "-q", "transformers", "accelerate", "sentencepiece"]
    )

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------------------
OUT_DIR = os.environ.get("MYELIN_OUT_DIR", "./exp2e_selftest_out" if SELFTEST else ".")
os.makedirs(OUT_DIR, exist_ok=True)

MODEL_ID = "google/cellgemma-e4b"
EXPR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118257/suppl/GSE118257_MSCtr_snRNA_ExpressionMatrix_R.txt.gz"
META_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118257/suppl/GSE118257_MSCtr_snRNA_FinalAnnotationTable.txt.gz"
EXPR_FILE = "/tmp/gse118257_expr.txt.gz"
META_FILE = "/tmp/gse118257_meta.txt.gz"

MAX_CELLS_PER_DONOR = 60   # nuclei aggregated into one donor pseudobulk
MIN_CELLS_PER_DONOR = 10   # donors with fewer nuclei of a cell type are skipped (and reported)
N_SOURCE_GENES = 700
MAX_NEW_TOKENS = 240
SEEDS = tuple(range(int(os.environ.get("N_SEEDS", "3"))))
N_NULL = int(os.environ.get("N_NULL", "100" if SELFTEST else "500"))
RNG_SEED = 1234
DONOR_CANDIDATES = ["patient", "donor", "subject", "individual", "case", "sample"]
DEFAULT_DONOR_REGEX = r"^(MS\d+)"  # GSE118257 Sample column: MS121_A2 -> MS121; CO14/SD48/16 unchanged

T975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262}

LT, GT = chr(60), chr(62)

# Gene panels and composite weights are IDENTICAL to Exp 2d so results stay comparable.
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

PANELS = {"microglia": MIC_PANELS, "opc": OPC_PANELS}
COMPOSITES = {
    "microglia": lambda r: r["debris_clearance"] + 0.4 * r["anti_ferroptosis"] - 1.2 * r["pro_inflam"],
    "opc": lambda r: r["myelination"] - 1.2 * r["pyroptosis_inflam"] - 0.3 * r["ox_stress"],
}

# (name, role, description).  role in: test | positive | negative | decoy | reference
N_VEH = "Vehicle (0.1% DMSO)"
N_SUC = "Sucrose (inert decoy)"
N_LXR = "LXR-623 (BBB+ LXRb)"
N_GW = "GW3965 (LXR positive ctrl)"
N_EDA = "Edaravone"
N_LIP = "Liproxstatin-1"
N_COMBO = "Combo: LXR-623 + Liproxstatin-1"
N_IFNG = "IFNG (negative ctrl)"
N_CLEM = "Clemastine (OPC positive ctrl)"

MIC_PERTS = [
    (N_VEH, "decoy", "Vehicle control treatment: 0.1% DMSO (24h), a solvent-only control with no pharmacological activity."),
    (N_SUC, "decoy", "Small molecule treatment: Sucrose (1 uM, 24h), a pharmacologically inert sugar used as a negative control."),
    (N_IFNG, "negative", "Cytokine treatment: Interferon gamma (IFNG, 10 ng/mL, 24h), a pro-inflammatory cytokine that activates microglia."),
    (N_GW, "positive", "Small molecule drug treatment: GW3965 (1 uM, 24h), an LXR agonist promoting cholesterol efflux and myelin debris clearance in human microglia."),
    (N_LXR, "test", "Small molecule drug treatment: LXR-623 (1 uM, 24h), a brain-penetrant clinical LXR beta-biased agonist promoting ABCA1/ABCG1/APOE cholesterol efflux and myelin debris clearance in human microglia."),
    (N_EDA, "test", "Small molecule drug treatment: Edaravone (1 uM, 24h), a brain-penetrant radical scavenger protecting lipids from peroxidation and oxidative stress."),
    (N_LIP, "test", "Small molecule drug treatment: Liproxstatin-1 (500 nM, 24h), a potent ferroptosis inhibitor that halts membrane lipid peroxidation."),
    (N_COMBO, "test", "Combinatorial small molecule drug treatment: LXR-623 (1 uM, brain-penetrant LXR beta agonist) combined with Liproxstatin-1 (500 nM, ferroptosis inhibitor) for 24h in human MS lesion microglia to promote lipid debris clearance while preventing oxidized-lipid toxicity."),
]

OPC_PERTS = [
    (N_VEH, "decoy", "Vehicle control treatment: 0.1% DMSO (24h), a solvent-only control with no pharmacological activity."),
    (N_SUC, "decoy", "Small molecule treatment: Sucrose (1 uM, 24h), a pharmacologically inert sugar used as a negative control."),
    (N_IFNG, "negative", "Cytokine treatment: Interferon gamma (IFNG, 10 ng/mL, 24h), a pro-inflammatory cytokine that suppresses remyelination."),
    (N_CLEM, "positive", "Small molecule drug treatment: Clemastine (1 uM, 24h), a muscarinic antagonist that promotes oligodendrocyte progenitor cell differentiation and myelination."),
    (N_EDA, "test", "Small molecule drug treatment: Edaravone (1 uM, 24h), a brain-penetrant radical scavenger protecting myelin-forming cells from lipid peroxidation."),
    (N_LIP, "test", "Small molecule drug treatment: Liproxstatin-1 (500 nM, 24h), a potent ferroptosis inhibitor protecting oligodendrocyte progenitor cells from oxidative membrane damage."),
]

GROUPS = [
    ("microglia", "microglia", MIC_PERTS),
    ("opc", "oligodendrocyte progenitor cell", OPC_PERTS),
]

# Extra paired contrasts (a - b) on top of "every perturbation vs vehicle".
EXTRA_CONTRASTS = {
    "microglia": [(N_COMBO, N_LXR), (N_COMBO, N_LIP), (N_COMBO, N_EDA), (N_LXR, N_GW)],
    "opc": [(N_EDA, N_LIP), (N_EDA, N_CLEM)],
}

LXR_TARGETS = ["ABCA1", "ABCG1"]  # canonical LXR targets: sanity check for the LXR agonists


# --------------------------------------------------------------------------------------
# Gene-name / prompt helpers
# --------------------------------------------------------------------------------------
def normalize_hgnc(sym):
    g = sym.strip().upper()
    return re.sub(r"^(MT|HLA|NKX2|SLC6A1|RP\d+|LINC\d+)\.", r"\1-", g)


def norm_cell(s):
    return s.replace(".", "-")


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
                su.add(g)
                up.append(g)
        elif t.startswith("-") and len(t) > 1:
            g = normalize_hgnc(t[1:].strip(",.;:"))
            if g and g not in sd:
                sd.add(g)
                down.append(g)
    return up, down


# --------------------------------------------------------------------------------------
# Data loading: donor-level pseudobulk profiles
# --------------------------------------------------------------------------------------
def download_if_missing(url, dest):
    if not os.path.exists(dest):
        print(f"Downloading {url} ...", flush=True)
        urllib.request.urlretrieve(url, dest)
        print(f"  {os.path.getsize(dest) / 1e6:.2f} MB", flush=True)


def classify_celltype(ct):
    c = ct.lower()
    if "opc" in c or "cop" in c:
        return "opc"
    if "mic" in c or "mac" in c or "immune" in c:
        return "microglia"
    return None


def classify_condition(cond):
    c = cond.lower()
    if "ms" in c:
        return "MS"
    if "ctr" in c or "control" in c:
        return "CTR"
    return None


def read_expression_columns(expr_file):
    with gzip.open(expr_file, "rt", errors="ignore") as f:
        hdr_line = f.readline().strip().replace('"', "")
    delim = "\t" if "\t" in hdr_line else " "
    return hdr_line.split(delim), delim


def load_metadata(meta_file, valid_cells, rng):
    """Return {(ctype, cond, donor): [normalised cell ids present in the expression matrix]}."""
    with gzip.open(meta_file, "rt", errors="ignore") as f:
        header = f.readline().strip().replace('"', "").split("\t")
        low = [h.lower() for h in header]
        print(f"Metadata columns: {header}", flush=True)

        def col(names, required=True):
            for n in names:
                if n in low:
                    return low.index(n)
            if required:
                raise RuntimeError(f"None of {names} found in metadata columns {header}")
            return None

        cell_col = col(["detected", "cell", "barcode", "id", "row.names"], required=False)
        cell_col = 0 if cell_col is None else cell_col
        type_col = col(["celltypes", "celltype", "cell_type"])
        cond_col = col(["condition"])
        donor_env = os.environ.get("DONOR_COL")
        if donor_env:
            donor_col = col([donor_env.lower()])
        else:
            donor_col = col(DONOR_CANDIDATES)
        donor_regex = os.environ.get("DONOR_REGEX", DEFAULT_DONOR_REGEX)
        print(f"Using donor column: '{header[donor_col]}' | DONOR_REGEX='{donor_regex}'", flush=True)

        groups = defaultdict(list)
        offset = None
        for line in f:
            parts = line.rstrip("\n").replace('"', "").split("\t")
            if offset is None:
                offset = 1 if len(parts) == len(header) + 1 else 0
            need = max(cell_col, type_col, cond_col, donor_col) + offset
            if len(parts) <= need:
                continue
            ct = classify_celltype(parts[type_col + offset])
            cond = classify_condition(parts[cond_col + offset])
            if ct is None or cond is None:
                continue
            donor = parts[donor_col + offset]
            if donor_regex:
                m = re.search(donor_regex, donor)
                donor = m.group(1) if m else donor
            cid = norm_cell(parts[cell_col + offset])
            if cid in valid_cells:
                groups[(ct, cond, donor)].append(cid)

    selected = {}
    for key in sorted(groups):
        ids = sorted(set(groups[key]))
        if len(ids) < MIN_CELLS_PER_DONOR:
            print(f"  skip {key}: only {len(ids)} nuclei (< {MIN_CELLS_PER_DONOR})", flush=True)
            continue
        rng.shuffle(ids)
        selected[key] = ids[:MAX_CELLS_PER_DONOR]
    print("Selected donor groups (cell type, condition, donor -> nuclei):", flush=True)
    for key, ids in selected.items():
        print(f"  {key}: {len(ids)}", flush=True)
    return selected


def make_mg(ms_vecs, ctr_vecs, genes):
    mm, cm = np.mean(ms_vecs, axis=0), np.mean(ctr_vecs, axis=0)
    lfc = np.log2((mm + 0.05) / (cm + 0.05))
    ok = np.where((mm + cm) >= 0.05)[0]
    order = ok[np.argsort(-lfc[ok])]
    mg = []
    for u, d in zip(order[:20], order[-20:][::-1]):
        mg.extend([f"+{genes[u]}", f"-{genes[d]}"])
    return mg


def top_source_genes(vec, genes, n):
    out, seen = [], set()
    for gi in np.argsort(-vec)[: n * 3]:
        if vec[gi] <= 0:
            break
        g = str(genes[gi])
        if g not in seen:
            seen.add(g)
            out.append(g)
        if len(out) >= n:
            break
    return out


def load_donor_profiles(expr_file, meta_file, rng):
    cols, delim = read_expression_columns(expr_file)
    col_index = {norm_cell(c): i for i, c in enumerate(cols)}
    selected = load_metadata(meta_file, set(col_index), rng)

    sel_cells, cell_pos = [], {}
    for ids in selected.values():
        for cid in ids:
            if cid not in cell_pos:
                cell_pos[cid] = len(sel_cells)
                sel_cells.append(cid)

    genes, rows = [], []
    with gzip.open(expr_file, "rt", errors="ignore") as f:
        f.readline()
        first = f.readline().rstrip("\n").replace('"', "").split(delim)
        offset = 1 if len(first) == len(cols) + 1 else 0
        colpos = [col_index[c] + offset for c in sel_cells]

        def handle(parts):
            if len(parts) <= max(colpos):
                return
            g = normalize_hgnc(parts[0])
            if not g or g.startswith("ENSG"):
                return
            genes.append(g)
            rows.append(np.array([parts[i] for i in colpos], dtype=np.float32))

        handle(first)
        for line in f:
            handle(line.rstrip("\n").replace('"', "").split(delim))

    genes = np.array(genes)
    mat = np.vstack(rows)
    totals = mat.sum(axis=0)
    totals[totals == 0] = 1.0
    cpm = mat / totals * 1e4  # CP10K
    print(f"Expression matrix: {mat.shape[0]} genes x {mat.shape[1]} selected nuclei", flush=True)

    vecs = {}
    for key, ids in selected.items():
        vecs[key] = cpm[:, [cell_pos[c] for c in ids]].mean(axis=1)

    profiles = {}
    for ctype in ("microglia", "opc"):
        ms = {d: v for (ct, cond, d), v in vecs.items() if ct == ctype and cond == "MS"}
        ctr = {d: v for (ct, cond, d), v in vecs.items() if ct == ctype and cond == "CTR"}
        if not ms or not ctr:
            raise RuntimeError(f"{ctype}: need >=1 MS and >=1 control donor (have {len(ms)} MS, {len(ctr)} CTR)")
        profiles[ctype] = {
            "mg": make_mg(list(ms.values()), list(ctr.values()), genes),
            "sources": {d: top_source_genes(v, genes, N_SOURCE_GENES) for d, v in sorted(ms.items())},
            "n_ms_donors": len(ms),
            "n_ctr_donors": len(ctr),
        }
        print(f"{ctype}: {len(ms)} MS donors {sorted(ms)} | {len(ctr)} control donors {sorted(ctr)}", flush=True)
    return profiles


# --------------------------------------------------------------------------------------
# Generators (real model and mock for the self-test)
# --------------------------------------------------------------------------------------
def build_model_generator():
    import torch
    from transformers import AutoTokenizer, AutoModelForCausalLM

    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(MODEL_ID, device_map="auto", dtype=torch.bfloat16).eval()
    dev = next(iter(model.parameters())).device

    def generate(prompt, seed):
        torch.manual_seed(int(seed))
        inp = tokenizer(prompt, return_tensors="pt")
        inp = {k: v.to(dev) for k, v in inp.items()}
        n_in = inp["input_ids"].shape[1]
        with torch.inference_mode():
            out = model.generate(
                **inp, max_new_tokens=MAX_NEW_TOKENS,
                do_sample=True, top_p=0.95, top_k=64, temperature=0.5,
                eos_token_id=tokenizer.eos_token_id,
            )
        return tokenizer.decode(out[0][n_in:], skip_special_tokens=False)

    return generate


def make_mock_generator(universe):
    """Self-test only: random gene lists with a small, known planted signal."""
    universe = sorted(universe)

    def generate(prompt, seed):
        r = random.Random(seed * 7919 + zlib.crc32(prompt.encode()))
        pert_line = next((l for l in prompt.split("\n") if l.startswith("Perturbation:")), "")
        up = r.sample(universe, 60)
        down = r.sample(universe, 60)
        if "LXR" in pert_line or "GW3965" in pert_line:
            up = r.sample(MIC_PANELS["debris_clearance"], 6) + ["ABCA1"] + up
        if "Interferon" in pert_line:
            up = r.sample(MIC_PANELS["pro_inflam"], 8) + up
        if "Clemastine" in pert_line:
            up = r.sample(OPC_PANELS["myelination"], 6) + up
        return " ".join(["+" + g for g in up] + ["-" + g for g in down]) + f" {LT}turn|{GT}"

    return generate


def write_synthetic_geo(dir_):
    """Tiny GSE118257-shaped files so the loader is exercised in the self-test."""
    os.makedirs(dir_, exist_ok=True)
    nrng = np.random.default_rng(1)
    panel_genes = sorted(set(sum(MIC_PANELS.values(), []) + sum(OPC_PANELS.values(), [])))
    genes = panel_genes + [f"GENE{i}" for i in range(500)] + ["MT.CO2"]
    cells = []
    for cond, donors in (("MS", [f"MS{i}" for i in range(1, 5)]), ("Ctr", [f"Ctr{i}" for i in range(1, 6)])):
        for d in donors:
            for ctype in ("Microglia", "OPCs", "Astrocytes"):
                for k in range(25):
                    cells.append((f"{d}_{ctype}_{k}.1", d, cond, ctype))
    meta_path = os.path.join(dir_, "meta.txt.gz")
    expr_path = os.path.join(dir_, "expr.txt.gz")
    with gzip.open(meta_path, "wt") as f:
        f.write('"Detected"\t"Sample"\t"Condition"\t"CellTypes"\n')
        for cid, d, cond, ct in cells:
            f.write(f'"{cid}"\t"{d}"\t"{cond}"\t"{ct}"\n')
    with gzip.open(expr_path, "wt") as f:
        f.write("\t".join(f'"{c[0]}"' for c in cells) + "\n")
        scale = nrng.uniform(0.5, 2.0, size=len(cells))
        for g in genes:
            vals = nrng.poisson(2.0, size=len(cells)) * scale
            f.write(f'"{g}"\t' + "\t".join(f"{v:.3f}" for v in vals) + "\n")
    return expr_path, meta_path


# --------------------------------------------------------------------------------------
# Generation loop with checkpoint/resume
# --------------------------------------------------------------------------------------
def run_generation(profiles, generate, runs_path):
    runs = []
    if os.path.exists(runs_path):
        with open(runs_path) as f:
            runs = json.load(f)
        print(f"Resuming: {len(runs)} runs already in {runs_path}", flush=True)
    done = {(r["group"], r["donor"], r["pert"], r["seed"]) for r in runs}
    total = sum(len(profiles[g]["sources"]) * len(p) * len(SEEDS) for g, _, p in GROUPS)
    for group, label, perts in GROUPS:
        prof = profiles[group]
        for donor, src in prof["sources"].items():
            for name, role, desc in perts:
                for seed in SEEDS:
                    if (group, donor, name, seed) in done:
                        continue
                    text = generate(build_prompt(label, desc, src, prof["mg"]), seed)
                    up, down = parse_genes(text)
                    runs.append({"group": group, "donor": donor, "pert": name, "role": role,
                                 "seed": int(seed), "up": up, "down": down})
                    if len(runs) % 10 == 0:
                        print(f"  generated {len(runs)}/{total}", flush=True)
            with open(runs_path, "w") as f:
                json.dump(runs, f)
    with open(runs_path, "w") as f:
        json.dump(runs, f)
    return runs


# --------------------------------------------------------------------------------------
# Scoring and statistics
# --------------------------------------------------------------------------------------
def rank_weights(up, down):
    wu = {g: 1.0 / math.log2(i + 2) for i, g in enumerate(up)}
    wd = {g: 1.0 / math.log2(i + 2) for i, g in enumerate(down)}
    return wu, wd


def panel_score(wu, wd, panel):
    return sum(wu.get(g, 0.0) for g in panel) - sum(wd.get(g, 0.0) for g in panel)


def score_run(run, panels, comp_fn):
    wu, wd = rank_weights(run["up"], run["down"])
    sc = {k: panel_score(wu, wd, set(v)) for k, v in panels.items()}
    sc["composite"] = comp_fn(sc)
    return sc


def mean_ci(vals):
    v = np.asarray(vals, dtype=float)
    n = len(v)
    if n == 0:
        return float("nan"), float("nan"), 0
    m = float(v.mean())
    if n < 2:
        return m, float("nan"), n
    t = T975.get(n - 1, 1.96)
    return m, float(t * v.std(ddof=1) / math.sqrt(n)), n


def paired(donor_vals, a, b):
    donors = sorted(set(donor_vals[a]) & set(donor_vals[b]))
    diffs = [donor_vals[a][d]["composite"] - donor_vals[b][d]["composite"] for d in donors]
    m, ci, n = mean_ci(diffs)
    return {
        "a": a, "b": b, "n_donors": n,
        "mean_diff": round(m, 4), "ci95": round(ci, 4) if not math.isnan(ci) else None,
        "n_donors_positive": int(sum(1 for x in diffs if x > 0)),
        "ci_excludes_0": bool(not math.isnan(ci) and (m - ci > 0 or m + ci < 0)),
        "per_donor_diff": {d: round(x, 4) for d, x in zip(donors, diffs)},
    }


def null_test(runs_g, panels, comp_fn, rng):
    universe = sorted({g for r in runs_g for g in r["up"] + r["down"]})
    sizes = {k: len(v) for k, v in panels.items()}
    pre = [(r["donor"], r["pert"]) + rank_weights(r["up"], r["down"]) for r in runs_g]
    null = defaultdict(list)
    for _ in range(N_NULL):
        rp = {k: rng.sample(universe, min(s, len(universe))) for k, s in sizes.items()}
        acc = defaultdict(lambda: defaultdict(list))
        for donor, pert, wu, wd in pre:
            sc = {k: panel_score(wu, wd, rp[k]) for k in rp}
            acc[pert][donor].append(comp_fn(sc))
        for pert, dd in acc.items():
            null[pert].append(float(np.mean([np.mean(v) for v in dd.values()])))
    return null


def analyse(runs, profiles):
    rng = random.Random(RNG_SEED)
    result = {"config": {
        "max_cells_per_donor": MAX_CELLS_PER_DONOR, "seeds": list(SEEDS), "n_null": N_NULL,
        "model": MODEL_ID, "normalisation": "CP10K", "cell_sampling": "random per donor (seeded)",
        "donor_regex": os.environ.get("DONOR_REGEX", DEFAULT_DONOR_REGEX),
    }, "groups": {}}
    plot_data = {}

    for group, _, perts in GROUPS:
        panels, comp_fn = PANELS[group], COMPOSITES[group]
        roles = {n: r for n, r, _ in perts}
        runs_g = [r for r in runs if r["group"] == group]

        acc = defaultdict(lambda: defaultdict(list))
        for r in runs_g:
            acc[r["pert"]][r["donor"]].append(score_run(r, panels, comp_fn))
        donor_vals = {}
        seed_sd = {}
        for pert, dd in acc.items():
            donor_vals[pert] = {d: {k: float(np.mean([s[k] for s in lst])) for k in lst[0]} for d, lst in dd.items()}
            sds = [np.std([s["composite"] for s in lst], ddof=1) for lst in dd.values() if len(lst) > 1]
            seed_sd[pert] = float(np.mean(sds)) if sds else float("nan")

        null = null_test(runs_g, panels, comp_fn, rng)

        stats = {}
        for pert, dv in donor_vals.items():
            comp = [v["composite"] for v in dv.values()]
            m, ci, n = mean_ci(comp)
            arr = np.array(null[pert])
            p_emp = (1 + int(np.sum(np.abs(arr) >= abs(m)))) / (len(arr) + 1)
            stats[pert] = {
                "role": roles[pert], "n_donors": n, "mean": round(m, 4),
                "ci95": None if math.isnan(ci) else round(ci, 4),
                "donor_values": {d: round(v["composite"], 4) for d, v in dv.items()},
                "components_mean": {k: round(float(np.mean([v[k] for v in dv.values()])), 4) for k in panels},
                "n_donors_positive": int(sum(1 for x in comp if x > 0)),
                "seed_sd_within_donor": round(seed_sd[pert], 4) if not math.isnan(seed_sd[pert]) else None,
                "panel_null_mean": round(float(arr.mean()), 4), "panel_null_sd": round(float(arr.std()), 4),
                "panel_null_p_two_sided": round(p_emp, 4),
            }

        decoy_means = [stats[p]["mean"] for p, r in roles.items() if r == "decoy" and p in stats]
        contrasts = [paired(donor_vals, p, N_VEH) for p in donor_vals if p != N_VEH and N_VEH in donor_vals]
        contrasts += [paired(donor_vals, a, b) for a, b in EXTRA_CONTRASTS[group] if a in donor_vals and b in donor_vals]

        extra = {}
        if group == "microglia":
            hit = defaultdict(list)
            for r in runs_g:
                hit[r["pert"]].append(any(g in r["up"] for g in LXR_TARGETS))
            extra["lxr_target_hit_rate"] = {p: round(float(np.mean(v)), 3) for p, v in hit.items()}

        result["groups"][group] = {
            "n_ms_donors_used": profiles[group]["n_ms_donors"],
            "n_ctr_donors_in_baseline": profiles[group]["n_ctr_donors"],
            "decoy_range_of_donor_means": [round(min(decoy_means), 4), round(max(decoy_means), 4)] if decoy_means else None,
            "perturbations": stats, "paired_contrasts": contrasts, **extra,
        }
        plot_data[group] = stats

        print(f"\n===== {group.upper()} (unit of replication = MS donor, n={profiles[group]['n_ms_donors']}) =====")
        print(f"{'perturbation':36s} {'role':9s} {'mean':>8s} {'±CI95':>8s} {'donors+':>8s} {'null p':>7s}")
        for pert, s in sorted(stats.items(), key=lambda kv: -kv[1]["mean"]):
            ci = "  n/a" if s["ci95"] is None else f"{s['ci95']:8.3f}"
            print(f"{pert:36s} {s['role']:9s} {s['mean']:+8.3f} {ci:>8s} {s['n_donors_positive']:>4d}/{s['n_donors']:<3d} {s['panel_null_p_two_sided']:7.3f}")
        if decoy_means:
            print(f"decoy band (donor-mean composite): {min(decoy_means):+.3f} .. {max(decoy_means):+.3f}")
        print("paired contrasts (donor-matched differences):")
        for c in contrasts:
            ci = "n/a" if c["ci95"] is None else f"{c['ci95']:.3f}"
            flag = "CI excludes 0" if c["ci_excludes_0"] else "CI includes 0"
            print(f"  {c['a'][:34]:34s} - {c['b'][:22]:22s} {c['mean_diff']:+.3f} ±{ci}  "
                  f"{c['n_donors_positive']}/{c['n_donors']} donors positive  [{flag}]")
        if "lxr_target_hit_rate" in extra:
            print(f"LXR target (ABCA1/ABCG1 up) hit rate per perturbation: {extra['lxr_target_hit_rate']}")

    return result, plot_data


def plot_results(plot_data, path):
    colors = {"test": "#2563eb", "positive": "#16a34a", "negative": "#dc2626", "decoy": "#6b7280", "reference": "#f59e0b"}
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.2))
    for ax, (group, title) in zip(axes, [("microglia", "Microglia (debris + 0.4 anti-ferro - 1.2 inflam)"),
                                         ("opc", "OPC (myelination - 1.2 pyroptosis - 0.3 ox-stress)")]):
        stats = plot_data[group]
        rows = sorted(stats.items(), key=lambda kv: -kv[1]["mean"])
        for y, (pert, s) in enumerate(rows):
            vals = list(s["donor_values"].values())
            ax.scatter(vals, [y] * len(vals), s=30, color=colors[s["role"]], alpha=0.55, zorder=3)
            ax.errorbar(s["mean"], y, xerr=s["ci95"] if s["ci95"] is not None else 0, fmt="D",
                        color="black", ecolor="black", capsize=4, ms=5, zorder=4)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([f"{p} [{s['role']}]" for p, s in rows], fontsize=8.5)
        ax.invert_yaxis()
        ax.axvline(0, color="#334155", lw=1)
        if N_VEH in stats:
            ax.axvline(stats[N_VEH]["mean"], color="#6b7280", lw=1, ls="--")
        ax.grid(axis="x", alpha=0.25)
        ax.set_xlabel("Composite per MS donor (dots) and mean ± 95% t-CI (diamond)", fontsize=9)
        ax.set_title(title, fontsize=10, fontweight="bold")
    fig.suptitle("Experiment 2e: donor-level CellGemma predictions with decoys and positive/negative controls",
                 fontsize=12, fontweight="bold")
    plt.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def write_csv(runs, path):
    rows = []
    for group, _, perts in GROUPS:
        panels, comp_fn = PANELS[group], COMPOSITES[group]
        roles = {n: r for n, r, _ in perts}
        acc = defaultdict(list)
        for r in runs:
            if r["group"] == group:
                acc[(r["pert"], r["donor"])].append(score_run(r, panels, comp_fn))
        for (pert, donor), lst in sorted(acc.items()):
            row = {"group": group, "perturbation": pert, "role": roles[pert], "donor": donor, "n_seeds": len(lst)}
            for k in list(panels) + ["composite"]:
                row[k] = round(float(np.mean([s[k] for s in lst])), 4)
            rows.append(row)
    fields = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("group", "perturbation", "role", "donor"), k))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    rng = random.Random(RNG_SEED)
    if SELFTEST:
        print("=== SELFTEST: synthetic GEO files + mock generator (no GPU, no model) ===", flush=True)
        expr_file, meta_file = write_synthetic_geo(os.path.join(OUT_DIR, "synthetic_geo"))
        profiles = load_donor_profiles(expr_file, meta_file, rng)
        universe = set(sum(MIC_PANELS.values(), []) + sum(OPC_PANELS.values(), []) + [f"GENE{i}" for i in range(500)])
        generate = make_mock_generator(universe)
    else:
        download_if_missing(META_URL, META_FILE)
        download_if_missing(EXPR_URL, EXPR_FILE)
        profiles = load_donor_profiles(EXPR_FILE, META_FILE, rng)
        generate = build_model_generator()

    runs = run_generation(profiles, generate, os.path.join(OUT_DIR, "exp2e_runs_raw.json"))
    result, plot_data = analyse(runs, profiles)
    with open(os.path.join(OUT_DIR, "exp2e_donor_level.json"), "w") as f:
        json.dump(result, f, indent=2)
    write_csv(runs, os.path.join(OUT_DIR, "exp2e_donor_table.csv"))
    plot_results(plot_data, os.path.join(OUT_DIR, "exp2e_donor_level.png"))
    print(f"\n=== Experiment 2e COMPLETE. Outputs in {os.path.abspath(OUT_DIR)} ===", flush=True)


if __name__ == "__main__":
    main()
