# In Silico Myelin Repair & Synthetic Neural Insulation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25868023.svg)](https://doi.org/10.5281/zenodo.25868023)
**Authors:** Dr. Abdelkarim Hamdani, MD (General Practitioner, Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118)  
**Co-author:** Dr. Sirine Khiari, MD (General Practitioner, Tunisia) · [ORCID](https://orcid.org/0009-0008-0502-3021) — *conceptual ideation & brainstorming*

> Exploratory, reproducible computational pipeline combining **biophysics (implicit Hines double-cable theory)**, **donor-level single-cell transcriptomics ([`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) on human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET ([`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) + RDKit)** for demyelinating diseases including **Multiple Sclerosis (MS)** and **Guillain-Barré Syndrome (GBS)**.

> **Disclaimer:** All results are **model-predicted, unvalidated *in silico* hypotheses** intended solely to prioritize wet-lab experiments and biomaterials engineering. They are **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md) for full caveats (including low donor count, prompt-keyword risk, top-driver gene audit, parameter-box sensitivity, `4-AP` seizure risk, and `LXR-623` Phase 1 history).

---

## Key Model-Predicted Results (Exploratory, Unvalidated)

1. **Donor-level `CellGemma-E4B` results in MS microglia vs. OPCs (`Exp 2e`, `GSE118257` CP10K pseudobulk).**  
   *"Donor-level" here measures stability of the model's output across donor baseline profiles; no drug was applied to any donor or patient.* Aggregating random nuclei per donor (`3` sampling seeds averaged per donor × perturbation before across-donor stats), with **`Vehicle (0.1% DMSO)`** and **`Sucrose`** decoys, **`IFNG`** negative control, **`GW3965`/`Clemastine`** positive controls, and a **500-draw random panel-permutation null**:
   - **MS Microglia (`n = 4` MS donor baselines: `MS121`, `MS122`, `MS176`, `MS242`; composite `debris_clearance + 0.4·anti_ferroptosis - 1.2·pro_inflam`):**
     - Decoy point estimates: **`+0.046 ± 1.002`** (`Vehicle`, panel-null `p = 0.818`) and **`+0.096 ± 1.270`** (`Sucrose`, `p = 0.629`).
     - All 5 active arms had higher point estimates than the decoys and passed the panel-permutation null (floor `1/501`; `p = 0.002` means `0/500` draws reached the observed value). However, **decoy donor-level CIs were `±1.0–1.3`, so only `Combo` (and, more weakly, `Edaravone`) separate clearly from decoy noise:**
       - **`Combo: LXR-623 + Liproxstatin-1`:** **`+1.526 ± 1.047`** (`4/4` donor baselines positive; panel-null `p = 0.002`; `debris = +0.993`, `pro_inflam = -0.448`).
       - **`Edaravone`:** **`+0.988 ± 0.579`** (`4/4` positive; panel-null `p = 0.006`; `debris = +0.526`, `pro_inflam = -0.402`).
       - **`GW3965` (LXR positive ctrl):** `+0.762 ± 0.778` (`4/4` positive; `p = 0.012`).
       - **`Liproxstatin-1`:** `+0.721 ± 1.041` (`3/4` positive; `p = 0.030`).
       - **`LXR-623` alone:** `+0.585 ± 0.655` (`4/4` positive; `p = 0.040`).
     - **Paired contrasts (11 tested, uncorrected for multiplicity):**
       - **`Combo − Vehicle`:** **`+1.479 ± 1.658`** (`4/4` positive: `+0.76, +2.48, +2.26, +0.42`; **95% `t`-CI includes 0**).
       - **`Combo − LXR-623 alone`:** **`+0.941 ± 0.660`** (`4/4` positive: `+0.38, +0.93, +1.36, +1.10`; **sole paired contrast whose uncorrected 95% `t`-CI excluded 0**).
       - All other paired contrasts had wide 95% `t`-CIs overlapping zero (`n = 4`, low power).
     - **Critical sanity checks (why this is hypothesis-generating only):**
       - `IFNG` did **not** score below vehicle in microglia (`+0.113 ± 0.390`, `p = 0.599`).
       - **Canonical LXR targets (`ABCA1`/`ABCG1`) were `0/12` (up or down) across every perturbation** (at ~`60` up / `60` down tokens per run).
       - **Top genes driving `Combo` (top-40 upregulated across 12 runs):** `TYROBP` (`12/12`, in our debris panel), **`S100A9` (`12/12`), `S100A8` (`12/12`), `IFITM2` (`12/12`), `NKG7` (`11/12`), `FCER1G` (`11/12`), `AIF1` (`11/12`), `GZMA` (`10/12`)**, and ribosomal genes (`RPL26`, `RPS15A`, `RPLP1`, `RPS25`, `RPS24`) — a generic myeloid/innate-immune signature rather than selective LXR nuclear-receptor induction.
       - **Prompt-keyword risk:** The `Combo` prompt explicitly mentions *"promote lipid debris clearance while preventing oxidized-lipid toxicity"*; a length-matched decoy + blinded/names-only ablation is recommended for `v2.1`.
   - **MS OPCs (`n = 3` MS donor baselines passing `≥ 10` nuclei; `MS242` skipped):** **No signal separated from decoys** (decoy band `-0.106` to `+0.010`; all `panel_null p ≥ 0.126`; all paired CIs included zero; `Clemastine` positive ctrl `-0.238 ± 0.735`, `IFNG` `-0.110 ± 0.383`, `Edaravone` `-0.090 ± 0.341`, `Liproxstatin-1` `+0.034 ± 0.411`).
   - **Translational caveat:** **`LXR-623` was discontinued in Phase 1 (Katz et al., 2009; DOI: [`10.1177/0091270009335768`](https://doi.org/10.1177/0091270009335768)) due to CNS adverse events**, and **`Liproxstatin-1` is preclinical only**. Treat strictly as a *pathway-combination hypothesis*.

2. **Combining a paranodal sealing collar (`NodeLock`) with local `4-AP` outperforms either alone in simulation (Exp 1, 1b, 1c, 1d).**  
   Within `d ∈ [20, 800] nm`, `initial seal_factor ∈ [0.0, 1.0]`, `εr = 2.5`, leading with the **strict threshold `≥ 50%` of healthy velocity** (`CV > 0` secondary):
   - **CNS / MS model (4 µm, 400 µm internode, healthy `22.62 m/s`):** base `21.8%` · collar alone `30.9%` · `4-AP` alone `34.5%` · **Combined (`0.35` collar + `85%` `4-AP`): `50.0%` (`+15.5 pp` over `4-AP` alone)** *(secondary `CV > 0`: `44.5% → 90.9%`)*.
   - **PNS / GBS model (8 µm, 800 µm internode, healthy `39.18 m/s`):** base `14.5%` · collar alone `20.9%` · `4-AP` alone `33.6%` · **Combined: `49.1%` (`+15.5 pp` over `4-AP` alone)** *(secondary `CV > 0`: `40.9% → 100.0%`)*.
   - **Design target from `Exp 1d` sensitivity sweep:** A collar must recover **at least ~35% of the seal deficit (`collar_boost ≥ 0.35`)** to add meaningful benefit over `4-AP` alone (`0.10` adds only `+1.0 pp` CNS / `+3.7 pp` PNS at `0.85` block; `0.35–0.50` adds `+15.5 to +29.1 pp` CNS / `+15.5 to +23.7 pp` PNS). At `initial seal = 0.0`, `eff_seal = seal + 0.35·(1 - seal) = 0.35`. Because systemic `4-AP` carries seizure risk, `85%` block assumes **localized** delivery.

3. **`Edaravone` ranked highest among 19 unique compounds in `TxGemma-2B-Predict` CNS/ADMET screen (Exp 3, 3b).**  
   Custom heuristic `CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))` (`safety = 1 - mean(hERG, DILI, AMES, ClinTox)`): approved ALS radical scavenger `Edaravone` ranked #1 (`87.3 / 100`: `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`). `TxGemma-2B-Predict` is a small (2B) benchmark model pending external cross-check (`SwissADME` / `pkCSM` / `admetSAR`).

---

## Visual Summary

### 1. Donor-Level `CellGemma-E4B` Predictions with Decoys & Controls (`Exp 2e`, `GSE118257`)
![Donor-level CellGemma predictions on real MS donors](figures/exp2e_donor_level.png)

### 2. Synthetic Myelin Parameter Sensitivity Sweep (`Exp 1d`: Collar Boost × `4-AP` Block)
![Sensitivity sweep over collar boost and 4-AP Kv1 block](figures/exp1d_sensitivity_sweep.png)

### 3. Edge-Sealing Rescue Grids — CNS (MS) vs. Peripheral (GBS)
![CNS edge-sealing rescue](figures/exp1b_cns_edge_fixes.png)
![Peripheral/GBS edge-sealing rescue](figures/exp1c_pns_gbs_edge_fixes.png)

### 4. CNS Permeability & Safety Predictions (`TxGemma-2B-Predict` + RDKit)
![TxGemma LXR and ferroptosis CNS screen](figures/exp3b_lxr_ferroptosis_screen.png)

---

## Experiment Ledger

| Exp | Script | Kaggle Kernel | Model-Predicted Summary |
| :--- | :--- | :--- | :--- |
| **1** | [`exp1_myelin_cable_sim.py`](experiments/01_biophysics/exp1_myelin_cable_sim.py) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | Healthy `22.62 m/s`; bare lesion **BLOCKED**; 200 nm sealed `15.21 m/s`; leaky **BLOCKED**. |
| **1b** | [`exp1b_edge_fixes.py`](experiments/01_biophysics/exp1b_edge_fixes.py) | Local (CPU) | CNS `≥50%` healthy: base `21.8%` · collar `30.9%` · `4-AP` `34.5%` · **Combined `50.0%`**. |
| **1c** | [`exp1c_pns_gbs_sim.py`](experiments/01_biophysics/exp1c_pns_gbs_sim.py) | Local (CPU) | PNS/GBS `≥50%` healthy: base `14.5%` · collar `20.9%` · `4-AP` `33.6%` · **Combined `49.1%`**. |
| **1d** | [`exp1d_sensitivity_sweep.py`](experiments/01_biophysics/exp1d_sensitivity_sweep.py) | Local (CPU) | `collar_boost ∈ [0, 0.5]` × `kv_block ∈ [0, 0.85]`: `+1.0 pp` at `0.10` → `+29.1 pp` at `0.50` (CNS). |
| **2** | [`exp2_cellgemma_screen.py`](experiments/02_cellgemma/exp2_cellgemma_screen.py) | [cellgemma-myelin-screen](https://www.kaggle.com/code/showpsps/cellgemma-myelin-screen) | Synthetic OPC screen; flagged `Clemastine` `+IL18/+HLA-DRA/+CD74` & mito drop. |
| **2b** | [`exp2b_cellgemma_real_ms.py`](experiments/02_cellgemma/exp2b_cellgemma_real_ms.py) | [cellgemma-real-ms-exp2b](https://www.kaggle.com/code/showpsps/cellgemma-real-ms-exp2b) | `GSE118257` pseudobulk (`294` MS vs `507` ctrl OPCs); `Sob-AM2` highest (`+0.08`). |
| **2c** | [`exp2c_cellgemma_replicates.py`](experiments/02_cellgemma/exp2c_cellgemma_replicates.py) | [cellgemma-ms-replicates-exp2c](https://www.kaggle.com/code/showpsps/cellgemma-ms-replicates-exp2c) | Pseudoreplicates (`n=8` OPC, `n=6` Mic); `MT-CO2` fixed; `GW3965` #1 Mic (`+0.399`). |
| **2d** | [`exp2d_lipid_armor_replicates.py`](experiments/02_cellgemma/exp2d_lipid_armor_replicates.py) | [cellgemma-lipid-armor-exp2d](https://www.kaggle.com/code/showpsps/cellgemma-lipid-armor-exp2d) | Pseudoreplicates (`n=8` Mic, `n=6` OPC): `GW3965` `+0.609`; `Edaravone` `+0.453`; `Combo` `+0.437`. |
| **2e** | [`exp2e_donor_level.py`](experiments/02_cellgemma/exp2e_donor_level.py) | [cellgemma-donor-level-exp2e](https://www.kaggle.com/code/showpsps/cellgemma-donor-level-exp2e) | **Donor-level (`n=4` MS Mic, `n=3` MS OPC):** Mic `Combo` `+1.526`, `Edaravone` `+0.988`, `Combo − LXR-623 = +0.941 ± 0.660` (uncorrected); `Combo − Vehicle = +1.479 ± 1.658` (CI includes 0); OPC null; `ABCA1/ABCG1` `0/12`. |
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

The research question and direction were set by the authors (**Dr. Abdelkarim Hamdani, MD** and **Dr. Sirine Khiari, MD**). The initial candidate concepts (including the `NanoWrap` / `NodeLock` / `BioShield` designs) were generated by **ChatGPT** from the authors' prompt; the authors then selected them and, with **Claude** and **Gemini (Antigravity)**, critiqued, implemented, and tested them. AI tools are **not** authors. All simulations and model-inference runs were executed on local CPU or Kaggle GPUs (`showpsps`), and reported numbers derive directly from the committed files in `results/`.

## Citation

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for citation metadata.
