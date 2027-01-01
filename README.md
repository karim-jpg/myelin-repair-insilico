# In Silico Myelin Repair & Synthetic Neural Insulation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25868023.svg)](https://doi.org/10.5281/zenodo.25868023)
**Authors:** Dr. Abdelkarim Hamdani, MD (General Practitioner, Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118)  
**Co-author:** Dr. Sirine Khiari, MD (General Practitioner, Tunisia) — *conceptual ideation & brainstorming*

> Exploratory, reproducible computational pipeline combining **biophysics (implicit Hines double-cable theory)**, **single-cell transcriptomics ([`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) on human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET ([`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) + RDKit)** for demyelinating diseases including **Multiple Sclerosis (MS)** and **Guillain-Barré Syndrome (GBS)**.

> **Disclaimer:** All results are **model-predicted, unvalidated *in silico* hypotheses** intended solely to prioritize wet-lab experiments and biomaterials engineering. They are **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md) for full caveats (including pseudoreplication, parameter-box sensitivity, `4-AP` seizure risk, and `LXR-623` Phase 1 history).

---

## Key Model-Predicted Results (Exploratory, Unvalidated)

1. **Combining a paranodal sealing collar (`NodeLock`) with local `4-AP` outperforms either alone in simulation (Exp 1, 1b, 1c, 1d).**  
   Within the swept parameter box (`thickness d ∈ [20, 800] nm`, `initial seal_factor ∈ [0.0, 1.0]`, `εr = 2.5`), leading with the **strict threshold (`≥ 50%` of healthy velocity)** and reporting `CV > 0` (`V_peak ≥ 0 mV` at post-lesion node 13) as secondary:
   - **CNS / MS model (4 µm axon, 400 µm internode, healthy `22.62 m/s`):**
     - Baseline: **`21.8%`** (`≥ 50%` healthy) | `44.5%` (`CV > 0`)
     - `NodeLock` collar alone (`boost = 0.35`): **`30.9%`** (`≥ 50%`) | `70.9%` (`CV > 0`)
     - `4-AP` alone (`85%` `Kv1` block): **`34.5%`** (`≥ 50%`) | `63.6%` (`CV > 0`)
     - **Combined (`0.35` collar + `85%` `4-AP`):** **`50.0%`** (`≥ 50%`, **`+15.5 pp` over `4-AP` alone**) | `90.9%` (`CV > 0`, `+27.3 pp`)
   - **Peripheral / GBS model (8 µm axon, 800 µm internode, healthy `39.18 m/s`):**
     - Baseline: **`14.5%`** (`≥ 50%` healthy) | `40.9%` (`CV > 0`)
     - `NodeLock` collar alone (`boost = 0.35`): **`20.9%`** (`≥ 50%`) | `58.2%` (`CV > 0`)
     - `4-AP` alone (`85%` `Kv1` block): **`33.6%`** (`≥ 50%`) | `71.8%` (`CV > 0`)
     - **Combined (`0.35` collar + `85%` `4-AP`):** **`49.1%`** (`≥ 50%`, **`+15.5 pp` over `4-AP` alone**) | `100.0%` (`CV > 0`, `+28.2 pp`)
   - **Parameter sensitivity (Exp 1d, `≥ 50%` healthy CV):** Because `collar_boost` and `kv_block_frac` are assumed inputs, we swept `collar_boost ∈ {0.0, 0.1, 0.2, 0.35, 0.5}` × `kv_block_frac ∈ {0.0, 0.5, 0.7, 0.85}`. A weak collar (`0.10`) adds little over `4-AP` alone (`+1.0 pp` CNS, `+3.7 pp` PNS at `0.85` block), whereas `0.35–0.50` adds `+15.5 to +29.1 pp` (CNS) and `+15.5 to +23.7 pp` (PNS). *Note:* At `initial seal_factor = 0.0`, `eff_seal = seal + 0.35·(1 - seal) = 0.35`. Because systemic `4-AP` carries seizure risk, `85%` block assumes **localized** delivery.

2. **Model-predicted “Lipid Armor” ranking in MS microglia nuclei (Exp 2c, 2d; donor-level `Exp 2e` running).**  
   Querying zero-shot `CellGemma-E4B` on individual nuclei from `GSE118257` (**4 progressive MS donors / 5 control donors — correlated pseudoreplicates, not independent donors**), using the custom composite `debris_clearance + 0.4·anti_ferroptosis - 1.2·pro_inflam`:
   - `GW3965`: `+0.609` (nucleus-level pseudoreplicate mean `n=8`; low `TxGemma` `BBB = 0.35`).
   - `LXR-623` alone: `+0.164` (`BBB = 0.97`); combining `LXR-623 + Liproxstatin-1` yielded a model-predicted composite of **`+0.437`** (`+166%` on this custom weighted metric; raw `debris_clearance = +0.514`, `pro_inflam = +0.029`).
   - **Translational caveat:** **`LXR-623` was discontinued in Phase 1 (Katz et al., 2009; DOI: [`10.1177/0091270009335768`](https://doi.org/10.1177/0091270009335768)) due to CNS adverse events**, and **`Liproxstatin-1` is preclinical only**. Treat strictly as a *pathway-combination hypothesis*.
   - **Ongoing fix (`Exp 2e`):** Donor-level pseudobulk (`n = 4` MS microglia donors, `n = 3` MS OPC donors passing `≥ 10` nuclei) with `Vehicle (0.1% DMSO)` + `Sucrose` decoys, `IFNG` negative control, `GW3965`/`Clemastine` positive controls, and a 500-draw panel-permutation null is currently running on Kaggle GPU ([`cellgemma-donor-level-exp2e`](https://www.kaggle.com/code/showpsps/cellgemma-donor-level-exp2e)).

3. **`Edaravone` ranked highest among 19 unique compounds in `TxGemma-2B-Predict` CNS/ADMET screen (Exp 3b, 2d).**  
   Using the custom heuristic `CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))` where `safety = 1 - mean(hERG, DILI, AMES, ClinTox)`:
   - Approved ALS radical scavenger `Edaravone` ranked #1 (`87.3 / 100`: `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`), #2 in MS microglia pseudoreplicates (`+0.453`, `pro_inflam = -0.104`).
   - On the `Exp 2d` OPC **`pyroptosis_inflam` panel** (nucleus-level pseudoreplicates, `n = 6`), `Edaravone` (`+0.0294`) and `Liproxstatin-1` (`+0.0282`) were lower than the `IFNG` negative control (`+0.2934`).
   - `TxGemma-2B-Predict` is a small (2B) benchmark model and requires cross-checking with external ADMET tools (`SwissADME` / `pkCSM` / `admetSAR`) and wet-lab assays.

---

## Visual Summary

### 1. Synthetic Myelin Parameter Sensitivity Sweep (Assumed Collar Boost × `4-AP` Block)
![Sensitivity sweep over collar boost and 4-AP Kv1 block](figures/exp1d_sensitivity_sweep.png)

### 2. Edge-Sealing Rescue Grids — CNS (MS) vs. Peripheral (GBS)
![CNS edge-sealing rescue](figures/exp1b_cns_edge_fixes.png)
![Peripheral/GBS edge-sealing rescue](figures/exp1c_pns_gbs_edge_fixes.png)

### 3. Real Human MS Microglia & OPC Zero-Shot Predictions (`CellGemma-E4B`, `GSE118257` pseudoreplicates)
![Lipid Armor model predictions on MS nuclei](figures/exp2d_lipid_armor.png)

### 4. CNS Permeability & Safety Predictions (`TxGemma-2B-Predict` + RDKit)
![TxGemma LXR and ferroptosis CNS screen](figures/exp3b_lxr_ferroptosis_screen.png)

---

## Experiment Ledger

| Exp | Script | Kaggle Kernel | Model-Predicted Summary |
| :--- | :--- | :--- | :--- |
| **1** | [`exp1_myelin_cable_sim.py`](experiments/01_biophysics/exp1_myelin_cable_sim.py) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | Healthy `22.62 m/s`; bare lesion **BLOCKED**; 200 nm sealed `15.21 m/s`; leaky **BLOCKED**. |
| **1b** | [`exp1b_edge_fixes.py`](experiments/01_biophysics/exp1b_edge_fixes.py) | Local (CPU) | CNS `≥50%` healthy: base `21.8%` · collar `30.9%` · `4-AP` `34.5%` · **Combined `50.0%`**. |
| **1c** | [`exp1c_pns_gbs_sim.py`](experiments/01_biophysics/exp1c_pns_gbs_sim.py) | Local (CPU) | PNS/GBS `≥50%` healthy: base `14.5%` · collar `20.9%` · `4-AP` `33.6%` · **Combined `49.1%`**. |
| **1d** | [`exp1d_sensitivity_sweep.py`](experiments/01_biophysics/exp1d_sensitivity_sweep.py) | Local (CPU) | Sweeps `collar_boost ∈ [0, 0.5]` × `kv_block ∈ [0, 0.85]`; `+1.0 pp` at `0.10` → `+29.1 pp` at `0.50` (CNS). |
| **2** | [`exp2_cellgemma_screen.py`](experiments/02_cellgemma/exp2_cellgemma_screen.py) | [cellgemma-myelin-screen](https://www.kaggle.com/code/showpsps/cellgemma-myelin-screen) | Synthetic OPC screen; predicted `Clemastine` `+IL18/+HLA-DRA/+CD74` & mito drop. |
| **2b** | [`exp2b_cellgemma_real_ms.py`](experiments/02_cellgemma/exp2b_cellgemma_real_ms.py) | [cellgemma-real-ms-exp2b](https://www.kaggle.com/code/showpsps/cellgemma-real-ms-exp2b) | `GSE118257` pseudobulk (`294` MS vs `507` ctrl OPCs); `Sob-AM2` ranked highest (`+0.08`). |
| **2c** | [`exp2c_cellgemma_replicates.py`](experiments/02_cellgemma/exp2c_cellgemma_replicates.py) | [cellgemma-ms-replicates-exp2c](https://www.kaggle.com/code/showpsps/cellgemma-ms-replicates-exp2c) | `MT-CO2` fixed; `IFNG` neg. ctrl ranked last (`-0.184`); `GW3965` ranked #1 microglia (`+0.399`). |
| **2d** | [`exp2d_lipid_armor_replicates.py`](experiments/02_cellgemma/exp2d_lipid_armor_replicates.py) | [cellgemma-lipid-armor-exp2d](https://www.kaggle.com/code/showpsps/cellgemma-lipid-armor-exp2d) | Pseudoreplicates (`n=8` Mic, `n=6` OPC): `GW3965` `+0.609`; `Edaravone` `+0.453`; `LXR-623 + Liproxstatin-1` `+0.437`. |
| **2e** | [`exp2e_donor_level.py`](experiments/02_cellgemma/exp2e_donor_level.py) | [cellgemma-donor-level-exp2e](https://www.kaggle.com/code/showpsps/cellgemma-donor-level-exp2e) | *Running:* donor-level CP10K pseudobulk + `Vehicle`/`Sucrose` decoys + controls + 500-draw panel null. |
| **3** | [`exp3_txgemma_cns_screen.py`](experiments/03_txgemma/exp3_txgemma_cns_screen.py) | [txgemma-myelin-cns-screen](https://www.kaggle.com/code/showpsps/txgemma-myelin-cns-screen) | `4-AP` (`85.9`), `Metformin` (`81.4`), `Dimemorfan` (`69.7`), `JNJ-54175446` (`66.1`), `Sob-AM2` (`60.0`). |
| **3b** | [`exp3b_lxr_ferroptosis_screen.py`](experiments/03_txgemma/exp3b_lxr_ferroptosis_screen.py) | [txgemma-lxr-ferroptosis-exp3b](https://www.kaggle.com/code/showpsps/txgemma-lxr-ferroptosis-exp3b) | `Edaravone` (`87.3`), `Liproxstatin-1` (`79.7`), `LXR-623` (`63.6`) vs `GW3965` (`40.5`). |

Full synthesis: [`RESEARCH_BRIEF.md`](RESEARCH_BRIEF.md) · Detailed caveats & references: [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Models, Licenses & Data Provenance

- **Repository code & docs:** [MIT License](LICENSE) *(does not cover upstream model weights).*
- **Single-cell perturbation model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Gemma 4 E4B) — **Apache 2.0**.
- **ADMET/BBB model:** [`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) (Gemma 2 fine-tune) — **Health AI Developer Foundations (HAI-DEF) terms of use**.
- **Human MS dataset:** NCBI GEO **`GSE118257`** (Jäkel et al., *Nature* 2019; DOI: [`10.1038/s41586-019-0903-2`](https://doi.org/10.1038/s41586-019-0903-2) — 4 progressive MS donors, 5 control donors).

---

## AI Assistance

Initial concept brainstorming originated from **Dr. Abdelkarim Hamdani, MD** and **Dr. Sirine Khiari, MD**. Afterward, large language models (**ChatGPT, Claude, and Antigravity / Gemini**) were used to research related literature, develop and refine experimental ideas, scaffold and debug scripts, perform peer-style critique, and draft documentation. AI tools are **not** listed as authors. All simulations and model-inference runs were executed on local CPU or Kaggle GPUs (`showpsps`), and reported numbers derive directly from the committed files in `results/`.

## Citation

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for citation metadata.
