# Next-Generation Myelin Repair & Synthetic Neural Insulation — In Silico Research Brief (v1.1.0)

**Date:** January 1, 2027  
**Authors:** Dr. Abdelkarim Hamdani, MD (Morocco) · Dr. Sirine Khiari, MD (Tunisia)  
**DOI:** https://doi.org/10.5281/zenodo.25868023  
**Disclaimer:** Exploratory, **model-predicted** *in silico* hypotheses for wet-lab prioritization only — **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Executive Summary (Model-Predicted Results)

1. **Synthetic “myelin tape” sensitivity (Exp 1, 1b, 1c — implicit Hines double-cable model):**  
   Across the sampled box (`d ∈ [20, 800] nm`, `initial seal_factor ∈ [0.0, 1.0]`, `εr = 2.5`; rescue = `V_peak ≥ 0 mV` at post-lesion node 13), **paranodal sealing + local `4-AP` (`85%` internodal `Kv1` block)** outperformed **`4-AP` alone**:
   - **CNS / MS model (4 µm, 400 µm internode, healthy `22.62 m/s`):** `4-AP` alone = `63.6%` (`CV>0`), `34.5%` (`≥50%` healthy) → **Combined (`Collar + 4-AP`) = `90.9%` (`+27.3 pp`), `50.0%` (`+15.5 pp`)**.
   - **PNS / GBS model (8 µm, 800 µm internode, healthy `39.18 m/s`):** `4-AP` alone = `71.8%` (`CV>0`), `33.6%` (`≥50%` healthy) → **Combined (`Collar + 4-AP`) = `100.0%` (`+28.2 pp`), `49.1%` (`+15.5 pp`)**.
   - Inside the mid-range sub-box (`d ∈ [100, 400] nm`, `seal ∈ [0.2, 0.8]`), `≥50%` healthy CV rose from `45.7% → 77.1%` (CNS) and `42.9% → 68.6%` (PNS).  
   - *Note:* The collar applies `eff_seal = min(1.0, seal + 0.35·(1 - seal))`, so `initial seal = 0.0` corresponds to `eff_seal = 0.35`.

2. **Microglia “Lipid Armor” mechanism hypothesis (Exp 2c, 2d — [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b), `GSE118257`):**  
   On individual MS nuclei (**4 MS donors / 5 control donors — correlated pseudoreplicates, not independent donors**), using the custom composite `debris_clearance + 0.4·anti_ferroptosis - 1.2·pro_inflam`:
   - `GW3965`: `+0.609` (low `TxGemma` `BBB = 0.35`).
   - `LXR-623` alone: `+0.164` (`BBB = 0.97`) vs **`LXR-623 + Liproxstatin-1`: `+0.437`** (`+166%` on this custom metric; `debris = +0.514`, `pro_inflam = +0.029`).
   - **Safety caveat:** `LXR-623` was halted in Phase 1 due to CNS adverse events (Katz et al., *J. Clin. Pharmacol.* 2009); `Liproxstatin-1` is preclinical only. Treat as a **pathway-combination hypothesis**, not a drug candidate.

3. **CNS ADMET screen across 19 unique compounds (Exp 3, 3b — [`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) + RDKit):**  
   Approved ALS radical scavenger **`Edaravone`** ranked #1 (`87.3 / 100`, `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`), followed by `4-AP` (`85.9`), `Metformin` (`81.4`), `Liproxstatin-1` (`79.7`), `Dimemorfan` (`69.7`), `JNJ-54175446` (`66.1`), `LXR-623` (`63.6`), and `Sob-AM2` (`60.0`, `DILI = 0.97`). `TxGemma-2B` is a small benchmark model pending external cross-check (`SwissADME` / `pkCSM` / `admetSAR`).

---

## AI Assistance & Next Validation Steps

- **AI assistance:** Concept brainstorming, scripting, debugging, documentation drafting, and review were assisted by LLMs (ChatGPT, Claude, Antigravity / Gemini); all simulations and inference jobs ran on local CPU or Kaggle GPUs (`showpsps`).
- **Priority v2.0.0 computational upgrades:** (1) donor-level pseudobulk (`n = 4` MS donors in `GSE118257`), (2) positive/negative/decoy compound controls, and (3) external ADMET cross-checking.
- **Cheapest wet-lab tests:** (1) electrospun microfibers + iPSC OLs/Schwann cells comparing `NodeLock` edges ± local `4-AP`; (2) iPSC microglia fed oxidized myelin debris testing LXR activation ± ferroptosis inhibition vs `Edaravone`.
