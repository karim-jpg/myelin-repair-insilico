# Next-Generation Myelin Repair & Synthetic Neural Insulation — Final In Silico Brief (v2.2.0)

**Date:** January 2, 2027  
**Authors:** Dr. Abdelkarim Hamdani, MD (Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118) | Dr. Sirine Khiari, MD (Tunisia) · [ORCID](https://orcid.org/0009-0008-0502-3021)  
**Software DOI (`v2.2.0`):** https://doi.org/10.5281/zenodo.25884722 · **Methods Preprint DOI:** https://doi.org/10.5281/zenodo.25885478  
**Disclaimer:** Exploratory *in silico* simulations and hypotheses for wet-lab prioritization only — **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Final Scorecard

1. **Supported & validated (as 1D cable model) — Complementary `NodeLock` collar + local `4-AP` (`Exp 1–1f`):**  
   At **`≥ 50%` of healthy velocity** (`d ∈ [20, 800] nm`, `initial seal ∈ [0.0, 1.0]`, `εr = 2.5`), neither dominates alone (`4-AP` alone beat collar alone: `34.5%` vs `30.9%` CNS; `33.6%` vs `20.9%` PNS). Combining `collar_boost = 0.35` + localized `85%` `4-AP` reached **`50.0%` CNS** and **`49.1%` PNS/GBS** (`+15.5 pp` over `4-AP`; `Exp 1d` indicates `collar_boost ≥ ~0.35` is needed). **Textbook validation (`Exp 1e`):** Hursh slope **`4.408 m/s/µm` (`R² = 0.9996`)**, Rushton optimal **`g = 0.70`**, and complete block at `≥ 1` bare internode. **Hill-equation `4-AP` (`IC50 = 200 µM`, `n = 1`):** systemic oral CSF (`~0.25 µM`) yields only `~0.12%` block (`0.0 pp` gain); `85%` block requires `~1.13 mM` local concentration (`~4,500×` systemic CSF). **NEURON cross-check (`Exp 1f`):** matched PNS/CNS velocity ratio within **`1.9%`** (`1.699×` vs `1.732×`), while NEURON's absolute velocities are `+66–70%` faster due to `q10 = 3^((37−6.3)/10) ≈ 29.2` vs our fixed `q10 = 3.0` (`proto.py` squid `g_Na` sweep: `18/18` blocked).

2. **Closed negative methodological result — Zero-shot `CellGemma-E4B` on `GSE118257` (`Exp 2–2g`):**  
   After auditing cell-type contamination (`Immune_cells` and `Macrophages` inside `Exp 2e/2f`), the **pre-registered clean re-run on pure `Microglia_Macrophages` only (`Exp 2g`, committed at `3e9c99d` before running)** dropped `Combo` from `+1.526` → **`+0.494 ± 0.150`** and **failed both pre-specified stop-rule criteria**:
   - `Combo − Glucose decoy = +0.361 ± 0.658` (`3/4` positive; **95% `t`-CI includes `0`**).
   - `Combo (names only)` retained only **`14.5%`** (`+0.072`), whereas **`Combo (drug names blinded)` retained `92.4%`** (`+0.456`).
   - The screen also **failed its own negative control** (`IFNG` scored `+0.338`, above `Vehicle` `+0.137`), and `ABCG1` remained `0.0%` across all 13 arms.
   - **Verdict:** **`FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`** — *no support for drug-specific signal (n = 4 donors, low power; baseline built from only 2 control donors).* (`LXR-623` was also discontinued in Phase 1 due to CNS adverse events — Katz et al., 2009; `Liproxstatin-1` is preclinical only.)

3. **Cross-checked preliminary ADMET (`Exp 3, 3b, 3c`, 19 unique compounds):**  
   `TxGemma-2B-Predict` vs deterministic **BOILED-Egg** agreed on **`12/19 (63.2%)`** BBB calls (`Spearman ρ = 0.384`, `p = 0.105`). **Consensus BBB+ top scaffolds (both agree):** **`Edaravone`**, **`Dalfampridine (4-AP)`**, and **`Liproxstatin-1`**. Ready for optional SwissADME web check via `results/unique_19_compounds.smi`.

---

## Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.
