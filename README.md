# In Silico Myelin Repair & Synthetic Neural Insulation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25868023.svg)](https://doi.org/10.5281/zenodo.25868023)
**Authors:** Dr. Abdelkarim Hamdani, MD (General Practitioner, Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118)  
**Co-author:** Dr. Sirine Khiari, MD (General Practitioner, Tunisia) · [ORCID](https://orcid.org/0009-0008-0502-3021)

> Exploratory, reproducible computational study combining **biophysics (implicit Hines double-cable theory)**, **single-cell transcriptomics ([`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) on human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET ([`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) + RDKit)** for demyelinating diseases including **Multiple Sclerosis (MS)** and **Guillain-Barré Syndrome (GBS)**.

> **Disclaimer:** All results are **exploratory *in silico* simulations and hypotheses**, not clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md) for the complete methodological audit.

---

## Summary: What Survived & What Did Not

| Component | Status | Bottom Line |
| :--- | :--- | :--- |
| **Collar + `4-AP` cable simulations (`Exp 1–1d`)** | **Supported (as simulations of the stated model)** | Complementary; neither dominates at `≥ 50%` healthy velocity. Combining `collar_boost = 0.35` + localized `85%` `4-AP` adds **`+15.5 pp`** over `4-AP` alone (`50.0%` CNS, `49.1%` PNS/GBS). |
| **ADMET / BBB screen (`Exp 3, 3b`, 19 compounds)** | **Preliminary** | `Edaravone` ranked #1 (`87.3 / 100`) on a custom heuristic `CNS_Index` using `TxGemma-2B-Predict` + RDKit; **pending external cross-check** (`SwissADME` / `pkCSM` / `admetSAR`). |
| **`CellGemma-E4B` microglia screen (`Exp 2–2f`)** | **Not supported (negative methodological result)** | Text-ablation (`Exp 2f`) showed the score is driven by **description keywords** (blinded `68.6%`, names-only `39.4%`, length-matched glucose decoy `37.3%`), and a cell-type audit (`inspect_celltypes.py`) revealed **mixed immune populations** (`Immune_cells`, `Macrophages`) inside the "microglia" group. |

---

## Key Simulation Results (`Exp 1–1d`: Synthetic Myelin & Localized `4-AP`)

Within the sampled parameter box (`thickness d ∈ [20, 800] nm`, `initial seal_factor ∈ [0.0, 1.0]`, `εr = 2.5`), leading with the **strict threshold `≥ 50%` of healthy velocity** (`CV > 0` secondary):

- **CNS / MS model (4 µm axon, 400 µm internode, healthy `22.62 m/s`):**
  - Baseline: **`21.8%`** (`≥ 50%`) · `44.5%` (`CV > 0`)
  - `NodeLock` collar alone (`boost = 0.35`): **`30.9%`** (`≥ 50%`) · `70.9%` (`CV > 0`)
  - `4-AP` alone (`85%` `Kv1` block): **`34.5%`** (`≥ 50%`) · `63.6%` (`CV > 0`)
  - **Combined (`0.35` collar + `85%` `4-AP`):** **`50.0%`** (`≥ 50%`, **`+15.5 pp` over `4-AP` alone**) · `90.9%` (`CV > 0`)
- **Peripheral / GBS model (8 µm axon, 800 µm internode, healthy `39.18 m/s`):**
  - Baseline: **`14.5%`** (`≥ 50%`) · `40.9%` (`CV > 0`)
  - `NodeLock` collar alone (`boost = 0.35`): **`20.9%`** (`≥ 50%`) · `58.2%` (`CV > 0`)
  - `4-AP` alone (`85%` `Kv1` block): **`33.6%`** (`≥ 50%`) · `71.8%` (`CV > 0`)
  - **Combined (`0.35` collar + `85%` `4-AP`):** **`49.1%`** (`≥ 50%`, **`+15.5 pp` over `4-AP` alone**) · `100.0%` (`CV > 0`)
- **Design target from `Exp 1d` sensitivity sweep:** A collar must recover **at least ~35% of the seal deficit (`collar_boost ≥ 0.35`)** to add meaningful benefit over `4-AP` alone (`0.10` adds only `+1.0 pp` CNS / `+3.7 pp` PNS; `0.35–0.50` adds `+15.5 to +29.1 pp` CNS / `+15.5 to +23.7 pp` PNS). At `initial seal = 0.0`, `eff_seal = seal + 0.35·(1 - seal) = 0.35`. Because systemic `4-AP` carries seizure risk, `85%` block assumes **localized** delivery.

![Sensitivity sweep over collar boost and 4-AP Kv1 block](figures/exp1d_sensitivity_sweep.png)

---

## Negative Methodological Result: `CellGemma-E4B` Screen (`Exp 2–2f` + Cell-Type Audit)

> A donor-level zero-shot `CellGemma-E4B` screen (`GSE118257`, 4 MS donor baselines, 3 sampling seeds) did **not** discriminate drug-specific effects from matched decoys, and a cell-type audit revealed mixed immune populations inside the "microglia" group. We therefore **do not** interpret the `"Lipid Armor"` ranking as drug-specific biology.

1. **Text-ablation controls (`Exp 2f`, pre-specified retention rule `0.5`):**
   - `Combo (LXR-623 + Liproxstatin-1)` full prompt: `+1.526` (`1.00`)
   - `Combo (drug names blinded)`: **`+1.046` (`0.686` — ≥ `0.5`, fired pre-specified keyword rule)**
   - `Combo (names only)`: **`+0.601` (`0.394` — < `0.5`)**
   - `Glucose decoy (length-matched)`: **`+0.569` (`0.373`)** — nearly equal to `LXR-623` alone (`+0.585`) and `Combo (names only)` (`+0.601`).
   - *Diagnostic:* Canonical LXR targets (`ABCA1`, `ABCG1`) were `0/12` across all arms (at ~60 up / 60 down tokens), and `Combo`'s score over vehicle was driven mainly by generic myeloid/innate-immune genes (`TYROBP`, `IL18`, `HLA-DRA`, `CD74`, `S100A8/A9`, `NKG7`).
2. **Cell-type audit (`experiments/02_cellgemma/inspect_celltypes.py` → `results/celltype_audit.json`):**
   - Only **`Microglia_Macrophages`** (`350` MS / `78` CTR) was microglia-enriched (`0.326` microglia vs `0.001` T/NK, `0.003` neutrophil-like).
   - **`Immune_cells`** (`423` MS / `0` CTR) was dominated by **B/plasma (`0.512`) and T/NK (`0.211`)** markers (`0.009` microglia).
   - **`Macrophages`** (`367` MS / `1` CTR) was dominated by **macrophage/monocyte (`0.740`) and neutrophil-like (`0.190`)** markers (`0.076` microglia).
   - Consequently, the MS-vs-control `Mean Global` prompt baseline largely encoded **cell-type composition**, not MS pathology.

![Exp 2f text-ablation arms on MS donor baselines](figures/exp2f_text_ablation.png)

*(Note: **`LXR-623`** was also discontinued in Phase 1 due to CNS adverse events — Katz et al., 2009, DOI: [`10.1177/0091270009335768`](https://doi.org/10.1177/0091270009335768) — and **`Liproxstatin-1`** is preclinical only.)*

---

## Preliminary ADMET Screen (`Exp 3, 3b`: `TxGemma-2B-Predict` + RDKit)

Across **19 unique compounds** (two 12-compound screens with 5 overlaps), using the custom heuristic `CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))` (`safety = 1 - mean(hERG, DILI, AMES, ClinTox)`): approved ALS radical scavenger **`Edaravone`** ranked #1 (`87.3 / 100`: `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`), followed by `4-AP` (`85.9`), `Metformin` (`81.4`), and `Liproxstatin-1` (`79.7`). Pending external cross-check (`SwissADME` / `pkCSM` / `admetSAR`).

![TxGemma LXR and ferroptosis CNS screen](figures/exp3b_lxr_ferroptosis_screen.png)

---

## Experiment Ledger

| Exp | Script | Kaggle Kernel | Status / Summary |
| :--- | :--- | :--- | :--- |
| **1** | [`exp1_myelin_cable_sim.py`](experiments/01_biophysics/exp1_myelin_cable_sim.py) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | Healthy `22.62 m/s`; bare lesion **BLOCKED**; 200 nm sealed `15.21 m/s`; leaky **BLOCKED**. |
| **1b** | [`exp1b_edge_fixes.py`](experiments/01_biophysics/exp1b_edge_fixes.py) | Local (CPU) | CNS `≥50%` healthy: base `21.8%` · collar `30.9%` · `4-AP` `34.5%` · **Combined `50.0%`**. |
| **1c** | [`exp1c_pns_gbs_sim.py`](experiments/01_biophysics/exp1c_pns_gbs_sim.py) | Local (CPU) | PNS/GBS `≥50%` healthy: base `14.5%` · collar `20.9%` · `4-AP` `33.6%` · **Combined `49.1%`**. |
| **1d** | [`exp1d_sensitivity_sweep.py`](experiments/01_biophysics/exp1d_sensitivity_sweep.py) | Local (CPU) | Collar `≥0.35` needed to add meaningful gain over `4-AP` alone (`+15.5 to +29.1 pp` CNS). |
| **2–2d** | [`experiments/02_cellgemma/`](experiments/02_cellgemma/) | [Exp 2](https://www.kaggle.com/code/showpsps/cellgemma-myelin-screen) · [2b](https://www.kaggle.com/code/showpsps/cellgemma-real-ms-exp2b) · [2c](https://www.kaggle.com/code/showpsps/cellgemma-ms-replicates-exp2c) · [2d](https://www.kaggle.com/code/showpsps/cellgemma-lipid-armor-exp2d) | Exploratory iterations superseded by `Exp 2e`/`2f` and cell-type audit. |
| **2e** | [`exp2e_donor_level.py`](experiments/02_cellgemma/exp2e_donor_level.py) | [cellgemma-donor-level-exp2e](https://www.kaggle.com/code/showpsps/cellgemma-donor-level-exp2e) | Donor-level pseudobulk (`n=4` Mic, `n=3` OPC); OPC null; `ABCA1/ABCG1` `0/12`. |
| **2f** | [`exp2f_text_ablation.py`](experiments/02_cellgemma/exp2f_text_ablation.py) | [cellgemma-text-ablation-exp2f](https://www.kaggle.com/code/showpsps/cellgemma-text-ablation-exp2f) | **Negative result:** blinded `68.6%`, names-only `39.4%`, glucose decoy `37.3%`. |
| **Audit** | [`inspect_celltypes.py`](experiments/02_cellgemma/inspect_celltypes.py) | Local (CPU) | Flagged `Immune_cells` (B/T/NK) & `Macrophages` contaminating the "microglia" group. |
| **3 / 3b** | [`exp3_txgemma_cns_screen.py`](experiments/03_txgemma/exp3_txgemma_cns_screen.py) · [`exp3b`](experiments/03_txgemma/exp3b_lxr_ferroptosis_screen.py) | [Exp 3](https://www.kaggle.com/code/showpsps/txgemma-myelin-cns-screen) · [Exp 3b](https://www.kaggle.com/code/showpsps/txgemma-lxr-ferroptosis-exp3b) | 19 unique compounds; `Edaravone` #1 (`87.3`); pending external ADMET cross-check. |

---

## Models, Licenses & Data Provenance

- **Repository code & docs:** [MIT License](LICENSE) *(does not cover upstream model weights).*
- **Single-cell perturbation model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Gemma 4 E4B) — **Apache 2.0**.
- **ADMET/BBB model:** [`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) (Gemma 2 fine-tune) — **Health AI Developer Foundations (HAI-DEF) terms of use**.
- **Human MS dataset:** NCBI GEO **`GSE118257`** (Jäkel et al., *Nature* 2019; DOI: [`10.1038/s41586-019-0903-2`](https://doi.org/10.1038/s41586-019-0903-2)).

---

## Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.

## Citation

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for citation metadata.
