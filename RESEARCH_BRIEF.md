# Next-Generation Myelin Repair & Synthetic Neural Insulation — In Silico Research Brief (v1.2.0)

**Date:** January 1, 2027  
**Authors:** Dr. Abdelkarim Hamdani, MD (Morocco) · Dr. Sirine Khiari, MD (Tunisia)  
**DOI:** https://doi.org/10.5281/zenodo.25868023  
**Disclaimer:** Exploratory, **model-predicted** *in silico* hypotheses for wet-lab prioritization only — **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Executive Summary (Model-Predicted Results)

1. **Complementary sealing collar + local `4-AP` (Exp 1, 1b, 1c, 1d — implicit Hines double-cable model):**  
   Leading with the strict threshold **`≥ 50%` of healthy velocity** (`d ∈ [20, 800] nm`, `initial seal ∈ [0.0, 1.0]`, `εr = 2.5`), neither intervention dominates alone: `4-AP` alone outperformed the collar alone (`34.5%` vs `30.9%` CNS; `33.6%` vs `20.9%` PNS), and **combining both** (`collar = 0.35`, `block = 0.85`) reached **`50.0%` CNS** (`+15.5 pp` over `4-AP`) and **`49.1%` PNS/GBS** (`+15.5 pp`).  
   In **`Exp 1d` sensitivity sweep**, a weak collar (`0.10`) added only `+1.0 pp` (CNS) / `+3.7 pp` (PNS) over `4-AP` alone at `0.85` block, whereas `0.35–0.50` added `+15.5 to +29.1 pp` (CNS) and `+15.5 to +23.7 pp` (PNS). Secondary `CV > 0` values: `44.5% → 90.9%` (CNS), `40.9% → 100.0%` (PNS). Because systemic `4-AP` carries seizure risk, `85%` block assumes localized delivery.

2. **Microglia “Lipid Armor” pathway hypothesis (Exp 2c, 2d; `Exp 2e` donor-level running):**  
   On `GSE118257` nuclei (**4 MS donors / 5 control donors — correlated pseudoreplicates**), `LXR-623 + Liproxstatin-1` scored `+0.437` vs `LXR-623` `+0.164` (`GW3965` `+0.609`, low `BBB = 0.35`). **`LXR-623` was discontinued in Phase 1 (Katz et al., 2009; `10.1177/0091270009335768`) due to CNS adverse events**, and **`Liproxstatin-1` is preclinical only**. `Exp 2e` (donor-level pseudobulk + `Vehicle`/`Sucrose` decoys + controls + 500-draw permutation null) is running on Kaggle GPU.

3. **CNS ADMET screen across 19 unique compounds (Exp 3, 3b — `google/txgemma-2b-predict` + RDKit):**  
   Custom heuristic `CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))`: **`Edaravone`** ranked #1 (`87.3`, `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`), followed by `4-AP` (`85.9`), `Metformin` (`81.4`), `Liproxstatin-1` (`79.7`), `Dimemorfan` (`69.7`), `JNJ-54175446` (`66.1`), `LXR-623` (`63.6`), `Sob-AM2` (`60.0`, `DILI = 0.97`). On `Exp 2d` OPC **`pyroptosis_inflam` panel** (pseudoreplicates, `n = 6`), `Edaravone` (`+0.0294`) and `Liproxstatin-1` (`+0.0282`) were below `IFNG` (`+0.2934`). Pending external ADMET cross-check (`SwissADME` / `pkCSM` / `admetSAR`).

---

## AI Assistance & Next Steps

- **AI assistance:** Initial concept brainstorming originated from **Dr. Abdelkarim Hamdani, MD** and **Dr. Sirine Khiari, MD**; AI tools (ChatGPT, Claude, Antigravity / Gemini) assisted afterward in literature research, idea development, scripting, debugging, critique, and drafting. AI tools are not authors.
- **Next steps:** Wait for `Exp 2e` donor-level Kaggle run to finish, cross-check `TxGemma-2B` scores externally, and pursue peripheral-first microfiber + microglia dish validation.
