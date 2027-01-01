"""
Cell-type audit for GSE118257: what exactly is behind the "microglia" and "opc" groups?

Exp 2e/2f select cells whose annotation label contains "mic", "mac" or "immune" (microglia group)
and "opc" or "cop" (OPC group). The top predicted genes of the Exp 2f runs (NKG7, FGFBP2, CST7,
PLAC8, S100A8/S100A9, ribosomal genes) look more like a mixed immune population than like pure
microglia. This script checks that directly.

It prints, for every annotation label:
  - number of nuclei (MS / control), and which analysis group (if any) the label feeds
  - mean raw expression of marker genes for microglia, macrophage/monocyte, T/NK, B cell,
    neutrophil-like and oligodendrocyte-lineage cells (up to 200 nuclei per label)
and writes celltype_audit.json.

Usage
  python inspect_celltypes.py                      (downloads the two GEO files to /tmp)
  META_FILE=... EXPR_FILE=... python inspect_celltypes.py   (use local copies)

Read-only audit. It changes nothing in the repository.
"""

import gzip
import json
import os
import random
import re
import urllib.request
from collections import Counter, defaultdict

import numpy as np

EXPR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118257/suppl/GSE118257_MSCtr_snRNA_ExpressionMatrix_R.txt.gz"
META_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118257/suppl/GSE118257_MSCtr_snRNA_FinalAnnotationTable.txt.gz"
EXPR_FILE = os.environ.get("EXPR_FILE", "/tmp/gse118257_expr.txt.gz")
META_FILE = os.environ.get("META_FILE", "/tmp/gse118257_meta.txt.gz")
OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
MAX_PER_LABEL = 200
MIN_PER_LABEL = 10

MARKERS = {
    "microglia": ["P2RY12", "CX3CR1", "TMEM119", "CSF1R", "AIF1", "C1QA", "TREM2"],
    "macrophage_monocyte": ["CD163", "MRC1", "LYZ", "CD14", "MS4A7"],
    "T_NK": ["CD3E", "CD2", "NKG7", "GZMA", "CCL5", "FGFBP2", "CST7"],
    "B_plasma": ["MS4A1", "CD79A", "IGKC"],
    "neutrophil_like": ["S100A8", "S100A9", "FCGR3B"],
    "oligodendrocyte_lineage": ["PLP1", "MBP", "MOBP", "PDGFRA", "VCAN"],
    "astrocyte_neuron": ["GFAP", "AQP4", "SNAP25", "SLC17A7"],
}
ALL_MARKERS = sorted({g for v in MARKERS.values() for g in v})


def group_of(label):
    c = label.lower()
    if "opc" in c or "cop" in c:
        return "opc"
    if "mic" in c or "mac" in c or "immune" in c:
        return "microglia"
    return "-"


def cond_of(cond):
    c = cond.lower()
    if "ms" in c:
        return "MS"
    if "ctr" in c or "control" in c:
        return "CTR"
    return "?"


def download_if_missing(url, dest):
    if not os.path.exists(dest):
        print(f"Downloading {url} ...", flush=True)
        urllib.request.urlretrieve(url, dest)


def main():
    rng = random.Random(7)
    download_if_missing(META_URL, META_FILE)
    download_if_missing(EXPR_URL, EXPR_FILE)

    with gzip.open(EXPR_FILE, "rt", errors="ignore") as f:
        hdr = f.readline().strip().replace('"', "")
    delim = "\t" if "\t" in hdr else " "
    cols = hdr.split(delim)
    col_index = {c.replace(".", "-"): i for i, c in enumerate(cols)}

    by_label = defaultdict(list)
    counts = Counter()
    with gzip.open(META_FILE, "rt", errors="ignore") as f:
        header = f.readline().strip().replace('"', "").split("\t")
        low = [h.lower() for h in header]
        print("Metadata columns:", header, flush=True)

        def col(names):
            for n in names:
                if n in low:
                    return low.index(n)
            raise RuntimeError(f"none of {names} in {header}")

        cell_col = next((low.index(n) for n in ("detected", "cell", "barcode", "id", "row.names") if n in low), 0)
        type_col = col(["celltypes", "celltype", "cell_type"])
        cond_col = col(["condition"])
        offset = None
        for line in f:
            parts = line.rstrip("\n").replace('"', "").split("\t")
            if offset is None:
                offset = 1 if len(parts) == len(header) + 1 else 0
            if len(parts) <= max(cell_col, type_col, cond_col) + offset:
                continue
            label = parts[type_col + offset]
            cond = cond_of(parts[cond_col + offset])
            cid = parts[cell_col + offset].replace(".", "-")
            counts[(label, cond)] += 1
            if cid in col_index:
                by_label[label].append(cid)

    labels = sorted({l for l, _ in counts})
    print("\n=== Annotation labels (nuclei MS / CTR) and the analysis group each label feeds ===")
    for l in labels:
        print(f"  {l:32s} MS={counts[(l, 'MS')]:5d} CTR={counts[(l, 'CTR')]:5d}  -> group: {group_of(l)}")

    sampled = {}
    for l, ids in by_label.items():
        ids = sorted(set(ids))
        if len(ids) >= MIN_PER_LABEL:
            rng.shuffle(ids)
            sampled[l] = ids[:MAX_PER_LABEL]
    pos = {}
    for l, ids in sampled.items():
        for cid in ids:
            pos[(l, cid)] = col_index[cid]

    sums = {l: defaultdict(float) for l in sampled}
    ncell = {l: len(v) for l, v in sampled.items()}
    marker_set = set(ALL_MARKERS)
    with gzip.open(EXPR_FILE, "rt", errors="ignore") as f:
        f.readline()
        first = f.readline().rstrip("\n").replace('"', "").split(delim)
        offset = 1 if len(first) == len(cols) + 1 else 0

        def handle(parts):
            g = parts[0].strip().upper().replace(".", "-")
            if g not in marker_set:
                return
            for l, ids in sampled.items():
                vals = [float(parts[col_index[c] + offset]) for c in ids]
                sums[l][g] += float(np.mean(vals))

        handle(first)
        for line in f:
            head = line.split(delim, 1)[0].replace('"', "").strip().upper().replace(".", "-")
            if head in marker_set:
                handle(line.rstrip("\n").replace('"', "").split(delim))

    audit = {}
    print("\n=== Mean raw expression of marker genes per annotation label (<=200 nuclei each) ===")
    print(f"{'label':30s} {'n':>4s} " + " ".join(f"{k[:10]:>10s}" for k in MARKERS))
    for l in sorted(sampled):
        row = {}
        for k, genes in MARKERS.items():
            row[k] = round(float(np.mean([sums[l].get(g, 0.0) for g in genes])), 4)
        audit[l] = {"n_sampled": ncell[l], "group": group_of(l), "marker_means": row,
                    "per_gene": {g: round(sums[l].get(g, 0.0), 4) for g in ALL_MARKERS}}
        print(f"{l:30s} {ncell[l]:4d} " + " ".join(f"{row[k]:10.3f}" for k in MARKERS) + f"   [{group_of(l)}]")

    flags = []
    for l, a in audit.items():
        if a["group"] == "microglia":
            m = a["marker_means"]
            if m["T_NK"] > m["microglia"] or m["neutrophil_like"] > m["microglia"]:
                flags.append(f"'{l}' feeds the microglia group but T/NK or neutrophil-like markers "
                             f"exceed microglial markers ({m['T_NK']:.3f} / {m['neutrophil_like']:.3f} "
                             f"vs {m['microglia']:.3f}).")
    print("\n=== FLAGS ===")
    print("\n".join(flags) if flags else "None: every label in the microglia group has microglial markers >= T/NK and neutrophil-like markers.")

    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, "celltype_audit.json"), "w") as f:
        json.dump({"labels": {f"{l}|{c}": n for (l, c), n in counts.items()}, "audit": audit, "flags": flags}, f, indent=2)
    print(f"\nWrote {os.path.join(OUT_DIR, 'celltype_audit.json')}")


if __name__ == "__main__":
    main()
