# Next-Generation Myelin Repair & Synthetic Neural Insulation — Final In Silico Brief (v2.3.0)

**Date:** January 2, 2027  
**Authors:** Dr. Abdelkarim Hamdani, MD (Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118) | Dr. Sirine Khiari, MD (Tunisia) · [ORCID](https://orcid.org/0009-0008-0502-3021)  
**Software DOI (`v2.3.0`):** https://doi.org/10.5281/zenodo.25885092 · **Methods Preprint DOI (`v3`):** https://doi.org/10.5281/zenodo.25887261  
**Disclaimer:** Exploratory *in silico* simulations and hypotheses for wet-lab prioritization only — **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Final Scorecard

1. **Qualitatively reproduced in a second implementation (NEURON) — Complementary `NodeLock` collar + local `4-AP` (`Exp 1–1g`):**  
   At **`≥ 50%` of healthy velocity** (`d ∈ [20, 800] nm`, `initial seal ∈ [0.0, 1.0]`, `εr = 2.5`), neither dominates alone (`4-AP` alone beat collar alone). In our Hines model (`Exp 1b–1d`), combining `collar_boost = 0.35` + localized `85%` `4-AP` reached **`50.0%` CNS** and **`49.1%` PNS/GBS** (`+15.5 pp` over `4-AP`; `collar_boost ≥ ~0.35` needed). **Second implementation in NEURON 9.0.2 (`Exp 1g`, AI-assistant sandbox, `celsius = 16.3` matching `q10 = 3.0`, zero fitting):** **R1** healthy CV within `±12%` (`25.05 vs 22.62` CNS; `34.59 vs 39.18` PNS); **R2** block-map agreement **`76.6%` CNS** *(just above `75%`; `collar_alone` `56.4%`, near chance)* / **`81.6%` PNS**; **R3** complementarity **SUPPORTED** (`7/9` CNS: `+32.7 pp`, `6/6` PNS: `+19.1 pp`); **R4** `4-AP` ≥ collar. *Key caveats:* magnitudes differ across implementations; internodal potassium-channel (`Kv1`/`gK`) density (`0.005–0.05 S/cm²`) strongly governs how much `4-AP` matters; lesion length was baseline-matched (`3` CNS / `8` PNS); Hursh slope `4.41 m/s/µm` is slightly below `4.5–6.0`; and Hill `4-AP` (`IC50 = 200 µM`, `n = 1`) puts `85%` block at `~1.13 mM` local (*likely toxic/pro-convulsant*).

2. **Closed negative methodological result — Zero-shot `CellGemma-E4B` on `GSE118257` (`Exp 2–2g`):**  
   After auditing cell-type contamination (`Immune_cells` and `Macrophages` inside `Exp 2e/2f`), the **pre-specified clean re-run on pure `Microglia_Macrophages` only (`Exp 2g`, time-stamped commit `3e9c99d` before running)** dropped `Combo` from `+1.526` → **`+0.494 ± 0.150`** and **failed both pre-specified stop-rule criteria**:
   - `Combo − Glucose decoy = +0.361 ± 0.658` (`3/4` positive; **95% `t`-CI includes `0`**).
   - `Combo (names only)` retained only **`14.5%`** (`+0.072`), whereas **`Combo (drug names blinded)` retained `92.4%`** (`+0.456`).
   - **`IFNG` did not fall below `Vehicle` (`+0.338` vs `+0.137`, within CI)**, and `ABCG1` remained `0.0%` across all 13 arms.
   - **Verdict:** **`FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`** — *no support for drug-specific signal (n = 4 donors, low power; baseline built from only 2 control donors).* (`LXR-623` was also discontinued in Phase 1 due to CNS adverse events — Katz et al., 2009; `Liproxstatin-1` is preclinical only.)

3. **Cross-checked preliminary ADMET (`Exp 3, 3b, 3c`, 19 unique compounds):**  
   `TxGemma-2B-Predict` vs deterministic **BOILED-Egg** agreed on **`12/19 (63.2%)`** BBB calls (`Spearman ρ = 0.384`, `p = 0.105`). **Consensus BBB+ top scaffolds (both agree):** **`Edaravone`**, **`Dalfampridine (4-AP)`**, and **`Liproxstatin-1`**. Ready for optional SwissADME web check via `results/unique_19_compounds.smi`.

---

## Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.
