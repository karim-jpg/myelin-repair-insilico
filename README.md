# In Silico Myelin Repair & Synthetic Neural Insulation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25868023.svg)](https://doi.org/10.5281/zenodo.25868023)
**Authors:** Dr. Abdelkarim Hamdani, MD (General Practitioner, Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118)  
**Co-author:** Dr. Sirine Khiari, MD (General Practitioner, Tunisia) — *conceptual ideation & brainstorming*

> Exploratory, reproducible computational pipeline combining **biophysics (implicit Hines double-cable theory)**, **single-cell transcriptomics ([`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) on human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET ([`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) + RDKit)** for demyelinating diseases including **Multiple Sclerosis (MS)** and **Guillain-Barré Syndrome (GBS)**.

> **Disclaimer:** All results are **model-predicted, unvalidated *in silico* hypotheses** intended solely to prioritize wet-lab experiments and biomaterials engineering. They are **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md) for full caveats (including pseudoreplication, parameter-box sensitivity, and `LXR-623` clinical safety history).

---

## Key Model-Predicted Results (Exploratory, Unvalidated)

1. **Paranodal edge-sealing dominates synthetic “myelin tape” sensitivity in simulation (Exp 1, 1b, 1c).**  
   Within the swept parameter box (`thickness d ∈ [20, 800] nm`, `initial seal_factor ∈ [0.0, 1.0]`, `εr = 2.5`; rescue threshold = propagated spike `V_peak ≥ 0 mV` at post-lesion node 13), adding a simulated sealing collar (`NodeLock`, `eff_seal = seal + 0.35·(1 - seal)`) **plus** local `4-AP` (`85%` internodal `Kv1` block) outperformed **`4-AP` alone**:
   - **CNS / MS model (4 µm axon, 400 µm internode, healthy `22.62 m/s`):**
     - Baseline: `44.5%` (`CV > 0`) | `21.8%` (`≥ 50%` healthy CV)
     - `4-AP` alone: `63.6%` (`CV > 0`) | `34.5%` (`≥ 50%` healthy CV)
     - `NodeLock` collar alone: `70.9%` (`CV > 0`) | `30.9%` (`≥ 50%` healthy CV)
     - **Combined (`Collar + 4-AP`):** **`90.9%`** (`CV > 0`, **`+27.3 pp` over `4-AP` alone**) | **`50.0%`** (`≥ 50%` healthy CV, **`+15.5 pp`**)
   - **Peripheral / GBS model (8 µm axon, 800 µm internode, healthy `39.18 m/s`):**
     - Baseline: `40.9%` (`CV > 0`) | `14.5%` (`≥ 50%` healthy CV)
     - `4-AP` alone: `71.8%` (`CV > 0`) | `33.6%` (`≥ 50%` healthy CV)
     - `NodeLock` collar alone: `58.2%` (`CV > 0`) | `20.9%` (`≥ 50%` healthy CV)
     - **Combined (`Collar + 4-AP`):** **`100.0%`** (`CV > 0`, **`+28.2 pp` over `4-AP` alone**) | **`49.1%`** (`≥ 50%` healthy CV, **`+15.5 pp`**)
   - *Parametrization note:* At `initial seal_factor = 0.0`, the collar sets **effective seal = `0.35`** (it does not propagate with a truly zero effective seal). Percentages describe the sampled parameter grid, **not** clinical efficacy.

2. **Model-predicted “Lipid Armor” ranking in MS microglia nuclei (Exp 2c, 2d — *mechanism only, not drug lead*).**  
   Querying zero-shot `CellGemma-E4B` on individual nuclei from `GSE118257` (**4 progressive MS donors / 5 control donors — nuclei are correlated pseudoreplicates, not independent donors**), using the composite metric `debris_clearance + 0.4·anti_ferroptosis - 1.2·pro_inflam`:
   - `GW3965` ranked #1 in raw model score (`+0.609`, nucleus-level pseudoreplicate mean `n=8`) but had low `TxGemma` BBB probability (`0.35`).
   - `LXR-623` alone scored `+0.164` (`BBB = 0.97`); combining `LXR-623 + Liproxstatin-1` yielded a model-predicted composite of **`+0.437`** (`+166%` on this custom weighted metric; raw `debris_clearance = +0.514`, `pro_inflam = +0.029`).
   - **Translational caveat:** **`LXR-623` was discontinued in Phase 1 (Katz et al., *J. Clin. Pharmacol.* 2009) due to CNS adverse events at higher doses**, and **`Liproxstatin-1` is preclinical only**. This result should be read strictly as a *hypothesis about combining LXR/cholesterol-efflux activation with anti-ferroptosis protection* — not a clinical drug candidate.

3. **`Edaravone` ranked highest among tested scaffolds in `TxGemma-2B-Predict` CNS/ADMET screen (Exp 3b, 2d).**  
   Across **19 unique compounds** (two 12-compound screens with 5 overlaps), approved ALS radical scavenger `Edaravone` ranked #1 on the custom CNS drugability index (`87.3 / 100`: `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`), #2 in `CellGemma` MS microglia pseudoreplicates (`+0.453`, `pro_inflam = -0.104`), and lower on `IFNG`-level pyroptosis in OPCs (`-0.052` vs `-0.352` `IFNG` control). `TxGemma-2B-Predict` is a small (2B) benchmark model and requires cross-checking with external ADMET tools (`SwissADME`/`pkCSM`/`admetSAR`) and wet-lab assays.

---

## Visual Summary

### 1. Synthetic Myelin Edge-Sealing Rescue — CNS (MS) vs. Peripheral (GBS)
![CNS edge-sealing rescue](figures/exp1b_cns_edge_fixes.png)
![Peripheral/GBS edge-sealing rescue](figures/exp1c_pns_gbs_edge_fixes.png)

### 2. Real Human MS Microglia & OPC Zero-Shot Predictions (`CellGemma-E4B`, `GSE118257` pseudoreplicates)
![Lipid Armor model predictions on MS nuclei](figures/exp2d_lipid_armor.png)

### 3. CNS Permeability & Safety Predictions (`TxGemma-2B-Predict` + RDKit)
![TxGemma LXR and ferroptosis CNS screen](figures/exp3b_lxr_ferroptosis_screen.png)

---

## Experiment Ledger

| Exp | Script | Kaggle Kernel | Model-Predicted Summary |
| :--- | :--- | :--- | :--- |
| **1** | [`exp1_myelin_cable_sim.py`](experiments/01_biophysics/exp1_myelin_cable_sim.py) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | Healthy `22.62 m/s`; bare lesion **BLOCKED**; 200 nm sealed `15.21 m/s`; leaky **BLOCKED**. |
| **1b** | [`exp1b_edge_fixes.py`](experiments/01_biophysics/exp1b_edge_fixes.py) | Local (CPU) | CNS `CV>0`: base `44.5%` → `4-AP` `63.6%` → `Collar` `70.9%` → **Combined `90.9%`** (`+27.3 pp` vs `4-AP`). |
| **1c** | [`exp1c_pns_gbs_sim.py`](experiments/01_biophysics/exp1c_pns_gbs_sim.py) | Local (CPU) | PNS/GBS `CV>0`: base `40.9%` → `Collar` `58.2%` → `4-AP` `71.8%` → **Combined `100.0%`** (`+28.2 pp` vs `4-AP`). |
| **2** | [`exp2_cellgemma_screen.py`](experiments/02_cellgemma/exp2_cellgemma_screen.py) | [cellgemma-myelin-screen](https://www.kaggle.com/code/showpsps/cellgemma-myelin-screen) | Synthetic OPC screen; predicted `Clemastine` `+IL18/+HLA-DRA/+CD74` & mito drop. |
| **2b** | [`exp2b_cellgemma_real_ms.py`](experiments/02_cellgemma/exp2b_cellgemma_real_ms.py) | [cellgemma-real-ms-exp2b](https://www.kaggle.com/code/showpsps/cellgemma-real-ms-exp2b) | `GSE118257` pseudobulk (`294` MS vs `507` ctrl OPCs); `Sob-AM2` ranked highest (`+0.08`). |
| **2c** | [`exp2c_cellgemma_replicates.py`](experiments/02_cellgemma/exp2c_cellgemma_replicates.py) | [cellgemma-ms-replicates-exp2c](https://www.kaggle.com/code/showpsps/cellgemma-ms-replicates-exp2c) | `MT-CO2` fixed; `IFNG` neg. ctrl ranked last (`-0.184`); `GW3965` ranked #1 microglia (`+0.399`). |
| **2d** | [`exp2d_lipid_armor_replicates.py`](experiments/02_cellgemma/exp2d_lipid_armor_replicates.py) | [cellgemma-lipid-armor-exp2d](https://www.kaggle.com/code/showpsps/cellgemma-lipid-armor-exp2d) | Pseudoreplicates (`n=8` Mic, `n=6` OPC): `GW3965` `+0.609`; `Edaravone` `+0.453`; `LXR-623 + Liproxstatin-1` `+0.437` vs `LXR-623` `+0.164`. |
| **3** | [`exp3_txgemma_cns_screen.py`](experiments/03_txgemma/exp3_txgemma_cns_screen.py) | [txgemma-myelin-cns-screen](https://www.kaggle.com/code/showpsps/txgemma-myelin-cns-screen) | `4-AP` (`85.9`), `Metformin` (`81.4`), `Dimemorfan` (`69.7`), `JNJ-54175446` (`66.1`), `Sob-AM2` (`60.0`). |
| **3b** | [`exp3b_lxr_ferroptosis_screen.py`](experiments/03_txgemma/exp3b_lxr_ferroptosis_screen.py) | [txgemma-lxr-ferroptosis-exp3b](https://www.kaggle.com/code/showpsps/txgemma-lxr-ferroptosis-exp3b) | `Edaravone` (`87.3`), `Liproxstatin-1` (`79.7`), `LXR-623` (`63.6`) vs `GW3965` (`40.5`). |

Full synthesis: [`RESEARCH_BRIEF.md`](RESEARCH_BRIEF.md) · Detailed caveats & sensitivity audit: [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Models & Data Provenance

- **Single-cell perturbation model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Gemma 4 E4B backbone, Apache 2.0) loaded via Hugging Face `transformers` + `accelerate` (`bfloat16`).
- **ADMET/BBB model:** [`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) (TDC binary prompt templates, `tdc_prompts.json`) paired with RDKit physicochemical descriptors (`CNS-MPO` core, `QED`, `PAINS`).
- **Human MS dataset:** NCBI GEO **`GSE118257`** (Jäkel et al., *Nature* 2019 — 4 progressive MS donors, 5 control donors).

---

## Recommended First Wet-Lab Validation Tests

1. **Peripheral-first biomaterials assay (no BBB required):** Electrospun microfibers (≥ 0.4 µm) + human iPSC oligodendrocytes / Schwann cells, comparing bare wraps vs. `NodeLock` peptide-ring edges ± local `4-AP`.
2. **Human microglia “Lipid Armor” mechanism assay:** iPSC microglia fed oxidized myelin debris testing LXR activation ± ferroptosis inhibition vs. `Edaravone` (measuring phagocytosis, `ABCA1`/`APOE`, `IL1B`/`GSDMD`, and 4-HNE lipid peroxidation).

---

## Limitations (Summary)

- **Pseudoreplication:** `GSE118257` nuclei (`n=6–8`) are drawn from only 4 MS / 5 control donors; donor-level pseudobulk (`v2.0.0`) is needed for statistical inference.
- **No external wet-lab or decoy controls:** Zero-shot `CellGemma` ranks and `TxGemma-2B` probabilities are unvalidated; external cross-checks (`SwissADME`, `pkCSM`, `admetSAR`) are planned.
- **Translational status:** `LXR-623` was stopped in Phase 1 due to CNS adverse events (Katz et al., 2009); `Liproxstatin-1` is preclinical only.
- **1D cable simplification:** Omits 3D ephaptic coupling, periaxonal `K+` accumulation, and axonal lactate/MCT1 metabolism.

See [`LIMITATIONS.md`](LIMITATIONS.md) for the complete review.

## AI Assistance

Initial concept brainstorming, script scaffolding, debugging, documentation drafting, and peer-style review were assisted by large language models (ChatGPT, Claude, and Antigravity / Gemini). All simulations and model-inference runs were executed on local CPU or Kaggle GPUs (`showpsps`), and reported numbers derive directly from the committed files in `results/`.

## License & Citation

Released under the [MIT License](LICENSE). See [`CITATION.cff`](CITATION.cff) for citation details.
