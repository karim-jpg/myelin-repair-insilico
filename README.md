# In Silico Myelin Repair & Synthetic Neural Insulation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25868023.svg)](https://doi.org/10.5281/zenodo.25868023)
**Authors:** Dr. Abdelkarim Hamdani, MD (General Practitioner, Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118)  
**Co-author:** Dr. Sirine Khiari, MD (General Practitioner, Tunisia) — *conceptual ideation & brainstorming*

> Reproducible computational screening across **biophysics (implicit cable theory)**, **single-cell transcriptomics (`CellGemma-E4B` / Gemma 4 on real human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET (`TxGemma-2B-Predict` + RDKit)** for demyelinating diseases including **Multiple Sclerosis (MS)** and **Guillain-Barré Syndrome (GBS)**.

> **Disclaimer:** All results in this repository are **exploratory *in silico* hypotheses** intended to prioritize wet-lab experiments and biomaterials engineering. They are **not** clinical evidence, medical advice, or a validated cure.

---

## Key Findings at a Glance

1. **Paranodal edge-sealing dominates synthetic “myelin tape” design (Exp 1, 1b, 1c).**  
   In an implicit Hines double-cable axon simulator, wrap thickness and dielectric constant are forgiving—**edge sealing is a hard phase transition**. Below seal quality `~0.55–0.60`, even an 800 nm wrap fails completely. Pairing a thin wrap with a **paranodal sealing collar (`NodeLock`) + local `4-AP` (`Kv1` channel block)** rescued:
   - **CNS / MS axon (4 µm, 400 µm internode):** `44.5%` → **`90.9%`** viable design space (`14.23 m/s` at leaky seal `0.50`).
   - **Peripheral / GBS motor axon (8 µm, 800 µm internode):** `40.9%` → **`100.0%`** viable design space (`22.32 m/s` at seal `0.50`, even `seal = 0.0` propagated).

2. **“Lipid Armor” rescues brain-penetrant LXR debris clearance in real MS microglia (Exp 2c, 2d).**  
   On real individual human MS microglia nuclei (`GSE118257`, `MT-CO2` HGNC-normalized), `GW3965` led raw debris clearance (`+0.609 ± 0.141`, 100% positive) but failed predicted CNS entry (`BBB = 0.35`, `Pgp = 0.97`). Combining brain-penetrant **`LXR-623` (`BBB = 0.97`)** with the ferroptosis brake **`Liproxstatin-1` (`BBB = 1.00`, `CNS = 79.7`)** jumped composite performance **+166%** (`+0.164` → **`+0.437 ± 0.191`**), matching `GW3965`'s debris clearance (`+0.514`) while slashing inflammation (`+0.107` → `+0.029`).

3. **`Edaravone` emerged as the top brain-penetrant all-rounder (Exp 3b, 2d).**  
   Approved as a CNS radical scavenger (for ALS), `Edaravone` ranked **#1 in CNS drugability (`87.3`, `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`)**, **#2 in real MS microglia (`+0.453 ± 0.172`, strongest anti-inflammatory shift `−0.104`)**, and showed **10× lower pyroptosis** than `IFNG` in real MS OPCs.

---

## Visual Summary

### 1. Synthetic Myelin Edge-Sealing Rescue — CNS (MS) vs. Peripheral (GBS)
![CNS edge-sealing rescue](figures/exp1b_cns_edge_fixes.png)
![Peripheral/GBS edge-sealing rescue](figures/exp1c_pns_gbs_edge_fixes.png)

### 2. Real Human MS Microglia & OPC Replicates (`CellGemma-E4B`, `GSE118257`)
![Lipid Armor replicates on real MS nuclei](figures/exp2d_lipid_armor.png)

### 3. CNS Permeability & Safety Screen (`TxGemma-2B-Predict` + RDKit)
![TxGemma LXR and ferroptosis CNS screen](figures/exp3b_lxr_ferroptosis_screen.png)

---

## Experiment Ledger

| Exp | Script | Kaggle Kernel | Result Summary |
| :--- | :--- | :--- | :--- |
| **1** | [`exp1_myelin_cable_sim.py`](experiments/01_biophysics/exp1_myelin_cable_sim.py) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | Healthy `22.62 m/s`; bare lesion **BLOCKED**; 200 nm sealed `15.21 m/s`; leaky **BLOCKED**. |
| **1b** | [`exp1b_edge_fixes.py`](experiments/01_biophysics/exp1b_edge_fixes.py) | Local (CPU) | CNS viable space: baseline `44.5%` → `+4-AP` `63.6%` → `+Collar` `70.9%` → **Combined `90.9%`**. |
| **1c** | [`exp1c_pns_gbs_sim.py`](experiments/01_biophysics/exp1c_pns_gbs_sim.py) | Local (CPU) | PNS/GBS viable space: baseline `40.9%` → `+Collar` `58.2%` → `+4-AP` `71.8%` → **Combined `100.0%`**. |
| **2** | [`exp2_cellgemma_screen.py`](experiments/02_cellgemma/exp2_cellgemma_screen.py) | [cellgemma-myelin-screen](https://www.kaggle.com/code/showpsps/cellgemma-myelin-screen) | Synthetic OPC screen; flagged `Clemastine` `+IL18/+HLA-DRA/+CD74` & mito downregulation. |
| **2b** | [`exp2b_cellgemma_real_ms.py`](experiments/02_cellgemma/exp2b_cellgemma_real_ms.py) | [cellgemma-real-ms-exp2b](https://www.kaggle.com/code/showpsps/cellgemma-real-ms-exp2b) | Real `GSE118257` pseudobulk (`294` MS vs `507` ctrl OPCs); `Sob-AM2` cleanest (`+0.08`). |
| **2c** | [`exp2c_cellgemma_replicates.py`](experiments/02_cellgemma/exp2c_cellgemma_replicates.py) | [cellgemma-ms-replicates-exp2c](https://www.kaggle.com/code/showpsps/cellgemma-ms-replicates-exp2c) | `MT-CO2` fixed; `IFNG` calibrated dead last (`−0.184`); `GW3965` led microglia (`+0.399`). |
| **2d** | [`exp2d_lipid_armor_replicates.py`](experiments/02_cellgemma/exp2d_lipid_armor_replicates.py) | [cellgemma-lipid-armor-exp2d](https://www.kaggle.com/code/showpsps/cellgemma-lipid-armor-exp2d) | `GW3965` `+0.609`; `Edaravone` `+0.453`; **`LXR-623 + Liproxstatin-1`** `+0.437` (**+166%** vs `LXR-623`). |
| **3** | [`exp3_txgemma_cns_screen.py`](experiments/03_txgemma/exp3_txgemma_cns_screen.py) | [txgemma-myelin-cns-screen](https://www.kaggle.com/code/showpsps/txgemma-myelin-cns-screen) | `4-AP` (`85.9`), `Metformin` (`81.4`), `Dimemorfan` (`69.7`), `JNJ-54175446` (`66.1`), `Sob-AM2` (`60.0`). |
| **3b** | [`exp3b_lxr_ferroptosis_screen.py`](experiments/03_txgemma/exp3b_lxr_ferroptosis_screen.py) | [txgemma-lxr-ferroptosis-exp3b](https://www.kaggle.com/code/showpsps/txgemma-lxr-ferroptosis-exp3b) | **`Edaravone` (`87.3`)**, `Liproxstatin-1` (`79.7`), `LXR-623` (`63.6`) vs `GW3965` (`40.5`). |

Full synthesis: [`RESEARCH_BRIEF.md`](RESEARCH_BRIEF.md).

---

## Repository Structure

```text
myelin-repair-insilico/
├── experiments/
│   ├── 01_biophysics/      # Exp 1, 1b, 1c (implicit Hines cable-theory sims)
│   ├── 02_cellgemma/       # Exp 2, 2b, 2c, 2d (Gemma 4 CellGemma on GSE118257)
│   └── 03_txgemma/         # Exp 3, 3b (TxGemma-2B-Predict + RDKit ADMET)
├── figures/                # All generated PNG plots
├── results/                # Machine-readable JSON & CSV outputs
├── RESEARCH_BRIEF.md       # 1-page shareable summary & wet-lab test plan
├── CITATION.cff            # Citation metadata for Zenodo / GitHub
├── requirements.txt
└── LICENSE                 # MIT License
```

---

## Reproducing Locally or on Kaggle

### Local biophysics runs (CPU only, ~2 min each)
```bash
pip install -r requirements.txt
python experiments/01_biophysics/exp1_myelin_cable_sim.py
```

### GPU transcriptomics & ADMET runs (Kaggle 2× Tesla T4)
- **CellGemma (`Exp 2–2d`):** Loads `google/cellgemma-e4b` via Hugging Face `transformers` + `accelerate` (`device_map="auto"`, `bfloat16`) and streams human MS white-matter snRNA-seq directly from NCBI GEO (`GSE118257`, Jäkel et al., *Nature* 2019).
- **TxGemma (`Exp 3, 3b`):** Uses `txgemma-2b-predict` with exact TDC binary prompt templates (`tdc_prompts.json`) and RDKit physicochemical descriptors (`CNS-MPO`, `QED`, `PAINS`).

---

## Recommended First Wet-Lab Validation Tests

1. **Peripheral-first biomaterials assay (no BBB required):** Electrospun microfibers (≥ 0.4 µm) + human iPSC oligodendrocytes / Schwann cells, comparing bare wraps vs. `NodeLock` peptide-ring edges ± local `4-AP`.
2. **Human microglia “Lipid Armor” assay:** iPSC microglia fed oxidized myelin debris treated with `LXR-623` alone vs. **`LXR-623 + Liproxstatin-1`** vs. **`Edaravone`** (measuring phagocytosis, `ABCA1`/`APOE`, `IL1B`/`GSDMD`, and 4-HNE lipid peroxidation).

---

## Limitations

- The 1D double-cable model omits 3D ephaptic coupling and metabolic starvation (axonal lactate/MCT1 support).
- `CellGemma` predicts ranked RNA residual shifts from zero-shot perturbation prompts, not physical axon wrapping.
- `TxGemma-2B-Predict` scores are probabilistic TDC benchmarks; high `hERG` / `DILI` flags require direct experimental validation.

## License & Citation

Released under the [MIT License](LICENSE). See [`CITATION.cff`](CITATION.cff) for citation details.
