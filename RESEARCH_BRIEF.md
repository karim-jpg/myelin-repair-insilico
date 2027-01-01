# Next-Generation Myelin Repair & Synthetic Neural Insulation — In Silico Research Brief (v2.0.0)

**Date:** January 1, 2027  
**Authors:** Dr. Abdelkarim Hamdani, MD (Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118) | Dr. Sirine Khiari, MD (Tunisia) · [ORCID](https://orcid.org/0009-0008-0502-3021)  
**DOI:** https://doi.org/10.5281/zenodo.25868023  
**Disclaimer:** Exploratory *in silico* simulations and hypotheses for wet-lab prioritization only — **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Executive Summary: What Survived & What Did Not

1. **Supported (as simulations of the stated 1D cable model) — Complementary `NodeLock` collar + local `4-AP` (`Exp 1–1d`):**  
   At the strict threshold **`≥ 50%` of healthy velocity** (`d ∈ [20, 800] nm`, `initial seal ∈ [0.0, 1.0]`, `εr = 2.5`), neither intervention dominates alone (`4-AP` alone beat collar alone: `34.5%` vs `30.9%` CNS; `33.6%` vs `20.9%` PNS). Combining `collar_boost = 0.35` + localized `85%` `4-AP` reached **`50.0%` CNS** and **`49.1%` PNS/GBS** (`+15.5 pp` over `4-AP`). **`Exp 1d` sensitivity sweep** indicates a collar must recover **≥ ~35% of the seal deficit** to add substantial benefit (`0.10` added only `+1.0 pp` CNS / `+3.7 pp` PNS). Secondary `CV > 0`: `44.5% → 90.9%` (CNS), `40.9% → 100.0%` (PNS). Systemic `4-AP` carries seizure risk, so `85%` block assumes localized delivery.

2. **Not supported (negative methodological result) — `CellGemma-E4B` microglia screen (`Exp 2–2f` + cell-type audit):**  
   A donor-level zero-shot screen (`GSE118257`, 4 MS donor baselines, 3 seeds) did **not** discriminate drug-specific effects from matched decoys:
   - **`Exp 2f` text ablation (pre-specified `0.5` rule):** `Combo` full `+1.526` (`1.00`), **blinded `+1.046` (`0.686`)**, **names-only `+0.601` (`0.394`)**, **length-matched glucose decoy `+0.569` (`0.373`)**. `ABCA1`/`ABCG1` were `0/12` across all arms.
   - **Cell-type audit (`inspect_celltypes.py` → `results/celltype_audit.json`):** `Immune_cells` (`423` MS / `0` CTR; B/plasma `0.512`, T/NK `0.211`) and `Macrophages` (`367` MS / `1` CTR; macrophage `0.740`, neutrophil-like `0.190`) contaminated the "microglia" group, leaving only `Microglia_Macrophages` (`350` MS / `78` CTR) microglia-enriched (`0.326`). The MS-vs-control `Mean Global` baseline therefore largely encoded cell-type composition.
   - **Safety note:** `LXR-623` was halted in Phase 1 due to CNS adverse events (Katz et al., 2009; `10.1177/0091270009335768`); `Liproxstatin-1` is preclinical only.

3. **Preliminary — CNS ADMET screen (`Exp 3, 3b`, 19 unique compounds, `google/txgemma-2b-predict` + RDKit):**  
   Approved ALS antioxidant **`Edaravone`** ranked #1 (`87.3 / 100`, `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`) on `CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))`. **Pending external cross-check** (`SwissADME` / `pkCSM` / `admetSAR`).

---

## Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.
