# Next-Generation Myelin Repair & Synthetic Neural Insulation — In Silico Research Brief

**Date:** January 1, 2027  
**Scope:** 8 reproducible computational experiments across **biophysics (implicit cable theory)**, **single-cell transcriptomics (`CellGemma-E4B` / Gemma 4 on real human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET (`TxGemma-2B-Predict` + RDKit)**.  
**Disclaimer:** Exploratory *in silico* research for hypothesis prioritization and wet-lab collaboration only — **not** clinical evidence or medical advice.

---

## Executive Summary

Across **8 reproducible experiments** targeting demyelinating diseases (**multiple sclerosis [MS]**, **Guillain-Barré syndrome [GBS]**, and related disorders), three practical design rules converged:

1. **Synthetic “myelin tape” engineering rule (Exp 1, 1b, 1c):** Thickness and dielectric constant are *not* the bottleneck—**paranodal edge-sealing is a hard phase transition**. Below seal quality `~0.55–0.60`, even an 800 nm wrap fails completely. Pairing a thin wrap with a **paranodal sealing collar (`NodeLock`) + local `4-AP` (`Kv1` block)** rescued:
   - **CNS / MS axon (4 µm, 400 µm internode):** `44.5%` → **`90.9%`** of design space (min. seal `0.60` → `0.10`, `14.23 m/s` @seal `0.5`).
   - **Peripheral / GBS motor axon (8 µm, 800 µm internode):** `40.9%` → **`100.0%`** of design space (`22.32 m/s` @seal `0.5`, even `seal = 0.0` propagated!).
2. **Real-MS Microglia “Lipid Armor” finding (Exp 2c, 2d):** On individual human MS microglia nuclei (`GSE118257`, `MT-CO2` HGNC fix), **`GW3965`** replicated as the top raw debris-clearance hit (`+0.609 ± 0.141`, 100% of cells positive), **but `TxGemma` flagged poor predicted brain entry (`BBB = 0.35`, `Pgp = 0.97`)**. Swapping to brain-penetrant **`LXR-623` (`BBB = 0.97`)** *plus* the ferroptosis brake **`Liproxstatin-1` (`BBB = 1.00`, `CNS = 79.7`)** jumped composite microglia performance from **`+0.164` → `+0.437` (+166%)**, matching `GW3965`'s debris clearance (`+0.514`) while slashing `LXR-623`'s inflammatory drift (`+0.107` → `+0.029`).
3. **Top brain-penetrant all-rounder (Exp 3, 3b, 2d):** **`Edaravone`** (already approved as a CNS radical scavenger) ranked **#1 overall in CNS drugability (`87.3`, `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`)**, **#2 in real MS microglia (`+0.453 ± 0.172`, strongest anti-inflammatory shift `−0.104`)**, and protected real MS OPCs from `IFNG`-level pyroptosis (`−0.052` vs. `−0.352` control).

---

## Complete 8-Experiment Ledger

| Exp | Method / Platform | Link / Artifact | Headline Result |
| :--- | :--- | :--- | :--- |
| **1** | Implicit Hines double-cable sim (CNS 4 µm) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | Healthy `22.62 m/s`; Bare lesion **BLOCKED**; 200 nm sealed `15.21 m/s`; 200 nm leaky **BLOCKED**. |
| **1b** | CNS leaky-edge rescue sweep | [exp1b_fixes_comparison.png](myelin-lab-exp1b/out_local/exp1b_fixes_comparison.png) | Baseline `44.5%` → `+4-AP` `63.6%` → `+Collar` `70.9%` → **Combined `90.9%`**. |
| **1c** | **PNS / GBS motor axon (8 µm)** rescue sweep | [exp1c_pns_gbs_comparison.png](myelin-lab-exp1c/out_local/exp1c_pns_gbs_comparison.png) | Healthy `39.18 m/s`; Baseline `40.9%` → `+Collar` `58.2%` → `+4-AP` **`71.8%`** → **Combined `100.0%`**. |
| **2** | `CellGemma-E4B` synthetic OPC screen (n=1) | [cellgemma-myelin-screen](https://www.kaggle.com/code/showpsps/cellgemma-myelin-screen) | Flagged `Clemastine` `+IL18/+HLA-DRA/+CD74` & mito drop (echoes TRAP-MS `JCI` 2025). |
| **2b** | `CellGemma-E4B` real MS `GSE118257` pseudobulk | [cellgemma-real-ms-exp2b](https://www.kaggle.com/code/showpsps/cellgemma-real-ms-exp2b) | `294` MS vs `507` ctrl OPCs; `Sob-AM2` cleanest (`+0.08`); `Clemastine` dual myelin+pyroptosis. |
| **2c** | `CellGemma-E4B` real MS replicates (`n=8` OPC, `n=6` Mic) | [cellgemma-ms-replicates-exp2c](https://www.kaggle.com/code/showpsps/cellgemma-ms-replicates-exp2c) | `IFNG` calibrated dead last (`−0.184`); **`GW3965`** led microglia (`+0.399 ± 0.285`). |
| **2d** | **`CellGemma-E4B` Lipid Armor replicates (`n=8` Mic, `n=6` OPC)** | [cellgemma-lipid-armor-exp2d](https://www.kaggle.com/code/showpsps/cellgemma-lipid-armor-exp2d) | `GW3965` `+0.609` (100% pos); **`Edaravone`** `+0.453` (`inflam −0.104`); **`LXR-623 + Liproxstatin-1`** `+0.437` (**+166% over `LXR-623` alone**); `IFNG` OPC ctrl `−0.352`. |
| **3 / 3b** | `TxGemma-2B-Predict` + RDKit (24 compounds) | [Exp 3](https://www.kaggle.com/code/showpsps/txgemma-myelin-cns-screen) · [Exp 3b](https://www.kaggle.com/code/showpsps/txgemma-lxr-ferroptosis-exp3b) | Top CNS Index: **`Edaravone` (`87.3`)**, **`4-AP` (`85.9`)**, `Metformin` (`81.4`), **`Liproxstatin-1` (`79.7`)**, `Dimemorfan` (`69.7`), `JNJ-54175446` (`66.1`), **`LXR-623` (`63.6`)** vs `GW3965` (`40.5`). |

---

## Integrated 4-Step Therapeutic & Engineering Blueprint

> **Clean → Shield → Bridge/Seal → Rebuild**
>
> 1. **Shield lipids & calm microglia:** **`Edaravone`** (approved, `CNS = 87.3`, `inflam = −0.104`) or **`Liproxstatin-1`** (`BBB = 1.00`, `QED = 0.92`), preventing oxidized-lipid toxicity.
> 2. **Clear myelin debris (CNS-penetrant LXR):** Pair **`LXR-623` (`BBB = 0.97`) + `Liproxstatin-1`** instead of `GW3965` (`BBB = 0.35`).
> 3. **Bridge conduction & seal edges (GBS/peripheral-first!):** Local **`4-AP`** + **`NodeLock` sealing collar** (NF155/Caspr-mimetic edge ring) — achieves **`100%`** viable parameter space in peripheral motor axons with **no BBB barrier**.
> 4. **Rebuild myelin safely:** Time-pulsed wrapping/maturation (`Sob-AM2` watched closely for `DILI = 0.97`, or rapid `SOX10`/`OLIG2` cell/mRNA-LNP repair), paired with `P2RX7` protection against ATP-rich lesion pyroptosis.

---

## Key Limitations & Recommended First Wet-Lab Tests

- **Limitations:** 1D cable model omits 3D ephaptic coupling & axonal metabolic starvation (lactate/MCT1); `CellGemma` predicts RNA ranks (not physical wrapping) on zero-shot drug descriptions; `TxGemma-2B` ADMET scores are probabilistic TDC benchmarks (high `hERG`/`DILI` flags warrant direct experimental assays).
- **Cheapest real-world validation experiments:**
  1. **Peripheral-first biomaterials bench test:** Electrospun microfibers (≥ 0.4 µm) + human iPSC oligodendrocytes / Schwann cells, comparing bare vs. `NodeLock` peptide-ring edges ± local `4-AP`.
  2. **Microglia “Lipid Armor” dish assay:** Human iPSC microglia fed oxidized myelin debris treated with `LXR-623` alone vs. **`LXR-623 + Liproxstatin-1`** vs. **`Edaravone`** (readouts: phagocytic clearance, `ABCA1`/`APOE`, `IL1B`/`GSDMD`, 4-HNE lipid peroxidation).

---

*Key local figures ready for sharing:*
- [exp1b_fixes_comparison.png](myelin-lab-exp1b/out_local/exp1b_fixes_comparison.png) (CNS edge-sealing rescue)
- [exp1c_pns_gbs_comparison.png](myelin-lab-exp1c/out_local/exp1c_pns_gbs_comparison.png) (GBS / peripheral nerve 100% rescue)
- [exp2d_lipid_armor.png](myelin-lab-exp2d/out_kaggle/exp2d_lipid_armor.png) (Lipid Armor on real human MS nuclei)
- [exp3b_lxr_ferroptosis_screen.png](myelin-lab-exp3b/out_kaggle/exp3b_lxr_ferroptosis_screen.png) (TxGemma CNS/BBB & safety heatmap)
