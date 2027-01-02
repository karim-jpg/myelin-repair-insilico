# In Silico Myelin Repair & Synthetic Neural Insulation

[![Software DOI (v2.3.0)](https://zenodo.org/badge/DOI/10.5281/zenodo.25885092.svg)](https://doi.org/10.5281/zenodo.25885092)
[![Preprint DOI (v3)](https://zenodo.org/badge/DOI/10.5281/zenodo.25887261.svg)](https://doi.org/10.5281/zenodo.25887261)
**Authors:** Dr. Abdelkarim Hamdani, MD (General Practitioner, Morocco) · [ORCID](https://orcid.org/0009-0007-5552-4118)  
**Co-author:** Dr. Sirine Khiari, MD (General Practitioner, Tunisia) · [ORCID](https://orcid.org/0009-0008-0502-3021)

> Finalized, reproducible computational study (`v2.3.0`) combining **biophysics (implicit Hines double-cable theory + textbook benchmarks + independent NEURON 9.0.2 lesion cross-check)**, **single-cell transcriptomics ([`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) on human MS snRNA-seq `GSE118257`)**, and **CNS chemistry/ADMET ([`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) + non-LLM BOILED-Egg cross-check)** for demyelinating diseases including **Multiple Sclerosis (MS)** and **Guillain-Barré Syndrome (GBS)**.

> **Disclaimer:** All results are **exploratory *in silico* simulations and hypotheses**, not clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md) for the complete methodological audit.

---

## Final Scorecard: What Survived & What Did Not

| Component | Status | Bottom Line |
| :--- | :--- | :--- |
| **Collar + `4-AP` cable simulations (`Exp 1–1g`)** | **Qualitatively reproduced in a second implementation (NEURON)** | Complementarity holds in both Hines and **NEURON 9.0.2** (`Exp 1g`, `celsius = 16.3` matching `q10 = 3.0`, zero velocity fitting), though magnitudes differ (`+15.5 pp` Hines vs `+19 to +33 pp` NEURON): **R1** healthy CV within `±12%` (`25.05 vs 22.62` CNS; `34.59 vs 39.18` PNS); **R2** block-map agreement **`76.6%` CNS** *(just above `75%` threshold; `collar_alone` `56.4%`, near chance)* / **`81.6%` PNS**; **R3** combined beats best single (`7/9` CNS, `6/6` PNS); **R4** `4-AP` ≥ collar. *Key caveats:* depends strongly on internodal potassium-channel (`Kv1` / `gK`) density (`0.005–0.05 S/cm²`), baseline-matched lesion length (`3` CNS / `8` PNS), and `~1.13 mM` Hill-model local `4-AP` (likely toxic/pro-convulsant). |
| **ADMET / BBB screen (`Exp 3, 3b, 3c`, 19 unique compounds)** | **Cross-checked (moderate agreement)** | `TxGemma-2B-Predict` vs deterministic **BOILED-Egg** agreed on **`12/19 (63.2%)`** BBB calls (`Spearman ρ = 0.384`, `p = 0.105`). **Both methods agree** that **`Edaravone`**, **`Dalfampridine (4-AP)`**, and **`Liproxstatin-1`** are BBB+; polar/ionizable outliers disagreed. |
| **`CellGemma-E4B` microglia screen (`Exp 2–2g`)** | **Closed — negative methodological result** | Even after removing `Immune_cells` and `Macrophages` (`Exp 2g`, pure `Microglia_Macrophages` only; `4` MS / `2` CTR baselines), **no support for drug-specific signal (n = 4 donors, low power)**. Both pre-specified stop-rule criteria failed (`Combo − Glucose decoy = +0.361 ± 0.658`, CI includes `0`; `names-only` retained `14.5%` vs `92.4%` blinded), and `IFNG` did not fall below `Vehicle` (`+0.338` vs `+0.137`, within CI). |

---

## 1. Supported Simulation Result (`Exp 1–1d`: Synthetic Myelin & Localized `4-AP`)

Within the sampled parameter box (`thickness d ∈ [20, 800] nm`, `initial seal_factor ∈ [0.0, 1.0]`, `εr = 2.5`), leading with the **strict threshold `≥ 50%` of healthy velocity** (`CV > 0` secondary):

- **CNS / MS model (4 µm axon, 400 µm internode, healthy `22.62 m/s`):** base **`21.8%`** · collar alone **`30.9%`** · `4-AP` alone **`34.5%`** · **Combined (`0.35` collar + `85%` `4-AP`): `50.0%` (`+15.5 pp` over `4-AP`)** *(secondary `CV > 0`: `44.5% → 90.9%`)*.
- **Peripheral / GBS model (8 µm axon, 800 µm internode, healthy `39.18 m/s`):** base **`14.5%`** · collar alone **`20.9%`** · `4-AP` alone **`33.6%`** · **Combined (`0.35` collar + `85%` `4-AP`): `49.1%` (`+15.5 pp` over `4-AP`)** *(secondary `CV > 0`: `40.9% → 100.0%`)*.
- **Design target (`Exp 1d`):** Weak collar (`0.10`) adds little over `4-AP` alone (`+1.0 pp` CNS / `+3.7 pp` PNS); `0.35–0.50` adds `+15.5 to +29.1 pp` (CNS) and `+15.5 to +23.7 pp` (PNS). At `initial seal = 0.0`, `eff_seal = seal + 0.35·(1 - seal) = 0.35`. Because systemic `4-AP` carries seizure risk, `85%` block assumes **localized** delivery.

![Sensitivity sweep over collar boost and 4-AP Kv1 block](figures/exp1d_sensitivity_sweep.png)

### Independent Physics Validation (`Exp 1e` & `Exp 1f`)

- **Textbook benchmarks (`Exp 1e`, local CPU → [`results/exp1e_validation.json`](results/exp1e_validation.json)):**
  - **Hursh (1939) scaling** (`g = 0.7`, `L_int = 100·d`, `D ∈ [2, 12] µm`): slope **`4.408 m/s/µm`**, **`R² = 0.9996`** *(slightly below the `4.5–6.0 m/s/µm` reference range)*.
  - **Rushton (1951) optimal `g`-ratio** (fixed `D = 8.0 µm`): peak at **`g = 0.70`** (`31.657 m/s`; *reference: `0.60–0.70`*).
  - **Lesion-length block threshold** (CNS 4 µm): `0` bare internodes propagates (`22.621 m/s`); **`≥ 1` bare internode blocks (`0.0 m/s`)** *(qualitative; depends on having no Na⁺ channel redistribution)*.
- **Hill-equation local `[4-AP]` model (`Exp 1e`, `IC50 = 200 µM`, `n_Hill = 1.0`):**
  - Systemic oral dalfampridine CSF (`~0.25 µM`) gives only **`0.12%` block** and **`0.0 pp` gain** over `0 µM` across all collar strengths (`21.8% / 26.4% / 30.9% / 40.0%`). Because dalfampridine does help patients clinically at `~0.25 µM`, this simple Hill model either **underestimates real channel sensitivity** or misses **another clinical mechanism**.
  - Achieving the `Exp 1b` `85%` block requires **`~1.13 mM`** local concentration (`~4,500×` systemic CSF) — a concentration **likely toxic / pro-convulsant**, representing a major feasibility barrier rather than simply a delivery requirement.
- **Independent NEURON comparison (`Exp 1f`, Kaggle CPU → [`results/exp1f_neuron_crosscheck.json`](results/exp1f_neuron_crosscheck.json)):**
  - Healthy-axon check only: reproduces diameter scaling but ran `~66–70%` faster (**`38.40 vs 22.62 m/s`** CNS; **`65.21 vs 39.18 m/s`** PNS) because NEURON `hh` at `celsius = 37 °C` applies `q10 = 3^((37 − 6.3)/10) ≈ 29.2` vs our fixed `q10 = 3.0`, and required `10×` default squid `g_Na` to propagate. *(Lesion, collar, and `4-AP` were subsequently cross-checked in `Exp 1g` below.)*
  - User `proto.py` sweep (`gnabar_hh = 0.12 * gna_scale`): all `18/18` CNS/PNS runs failed to propagate (`CV = 0.00 m/s`).

- **Second implementation in NEURON 9.0.2 (`Exp 1g`, [`results/exp1g_neuron_lesion_crosscheck.json`](results/exp1g_neuron_lesion_crosscheck.json) · [`results/exp1g_r2_blockmap.json`](results/exp1g_r2_blockmap.json)):**
  - *Provenance:* Executed in an AI-assistant sandbox (Python 3.12, NEURON 9.0.2); `R2` was computed separately from the saved `matrices_ms` arrays in [`results/exp1g_r2_blockmap.json`](results/exp1g_r2_blockmap.json). Because this model takes its parameters and baseline-matched lesion length from the same repo and shares the internodal `gK` assumption, treat it as a **second implementation** rather than a fully independent validation.
  - Setting `celsius = 16.3` in NEURON matches the Hines solver's fixed `q10 = 3.0` (`3^((16.3−6.3)/10) = 3.0`), removing the ~`70%` speed offset seen in `Exp 1f` with **zero velocity fitting**.
  - **R1 (healthy CV, `±25%`):** CNS **`25.05 vs 22.62 m/s (+10.7%)`**, PNS **`34.59 vs 39.18 m/s (−11.7%)`** — **PASS**.
  - **R2 (block-map agreement, `≥ 0.75`, 440 cells each):** CNS **`0.766` (`76.6%`)** *(just above the `0.75` threshold; `collar_alone` is `56.4%`, near chance, with `38%` CV>0 in NEURON vs `71%` in Hines)*; PNS **`0.816` (`81.6%`)**. *(For reference only, Spearman ρ on cells where both models propagate is `0.993` CNS / `0.989` PNS — expected for physically sensible cable models, not independent validation.)*
  - **R3 (complementarity at `≥ 50%` healthy CV):** **SUPPORTED** — `7/9` CNS configs (`91.8% vs 59.1%`, `+32.7 pp`) and `6/6` PNS configs (`55.5% vs 36.4%`, `+19.1 pp`).
  - **R4 (`4-AP` ≥ collar alone):** **Yes** (`59.1% vs 27.3%` CNS; `36.4% vs 26.4%` PNS).
  - *Three open caveats:* (1) at the lowest tested internodal potassium-channel (`Kv1` / `gK`) density (`0.005 S/cm²`), `4-AP` does almost nothing and the collar dominates (the 2 failed CNS configs are at `gK = 0.005`); (2) lesion length was matched on the **baseline only** (`3` CNS internodes hitting `21.8%`; `8` PNS internodes at the edge of the scan); (3) magnitudes differ across implementations (`+15.5 pp` Hines vs `+19 to +33 pp` NEURON).

![Exp 1g NEURON 9.0.2 vs Hines lesion cross-check](figures/exp1g_neuron_lesion_crosscheck.png)

![Exp 1e textbook biophysical benchmarks and Hill-equation 4-AP model](figures/exp1e_validation.png)

---

## 2. Closed Negative Result (`Exp 2–2g`: Zero-Shot `CellGemma-E4B` on `GSE118257`)

1. **Cell-type audit (`inspect_celltypes.py` → `results/celltype_audit.json`):** `Exp 2e`/`2f` inadvertently included `Immune_cells` (`423` MS / `0` CTR; B/plasma `0.512`, T/NK `0.211`) and `Macrophages` (`367` MS / `1` CTR; macrophage `0.740`, neutrophil-like `0.190`) alongside `Microglia_Macrophages` (`350` MS / `78` CTR; microglia `0.326`).
2. **Pre-specified clean re-run (`Exp 2g`, time-stamped commit `3e9c99d` before running, pure `Microglia_Macrophages` only):**
   - `Combo` donor mean dropped from `+1.526` (`Exp 2e`) to **`+0.494 ± 0.150`** (`n = 4` MS donor baselines).
   - **Criterion 1 (`Combo − Glucose decoy` 95% `t`-CI excludes `0`):** **FAILED** (`+0.361 ± 0.658`, `3/4` positive).
   - **Criterion 2 (`names-only` retains `≥ 0.50` of `Combo`):** **FAILED** (**`0.145`**, i.e., `14.5%`).
   - Meanwhile **`Combo (drug names blinded)` retained `0.924` (`92.4%`)**, showing the score comes almost entirely from **prompt mechanism keywords**, not drug-specific knowledge. **`IFNG` did not fall below `Vehicle` (`+0.338` vs `+0.137`, within CI)**, and `ABCG1` remained **`0.0%`** across all 13 arms.
   - **Verdict:** **`FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`** — *no support for drug-specific signal (n = 4 donors, low power; baseline built from only 2 control donors — not proof of a null).* We report this transparently as a cautionary methodological finding for zero-shot LLM perturbation screening.

![Exp 2g clean Microglia_Macrophages text ablation](figures/exp2g_clean_microglia.png)

*(Note: **`LXR-623`** was discontinued in Phase 1 due to CNS adverse events — Katz et al., 2009, DOI: [`10.1177/0091270009335768`](https://doi.org/10.1177/0091270009335768) — and **`Liproxstatin-1`** is preclinical only.)*

---

## 3. Cross-Checked ADMET Screen (`Exp 3, 3b, 3c`: 19 Unique Compounds)

Comparing `TxGemma-2B-Predict` (`CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))`) against a deterministic **BOILED-Egg BBB ellipse + CNS-MPO + QED** model (`Exp 3c`):
- **Binary BBB agreement:** **`12/19 (63.2%)`** (`11/18 = 61.1%` excluding `D2-Linoleic acid` SMILES artifact); **`Spearman ρ = 0.384` (`p = 0.105`)**.
- **Consensus BBB+ top scaffolds (both methods agree):** **`Edaravone`**, **`Dalfampridine (4-AP)`**, and **`Liproxstatin-1`**.
- **SMILES file for SwissADME UI verification:** [`results/unique_19_compounds.smi`](results/unique_19_compounds.smi).

![Exp 3c BOILED-Egg vs TxGemma cross-check](figures/exp3c_boiled_egg_crosscheck.png)

---

## Experiment Ledger

| Exp | Script | Kaggle Kernel | Status / Summary |
| :--- | :--- | :--- | :--- |
| **1–1c** | [`01_biophysics/`](experiments/01_biophysics/) | [myelin-tape-cable-sim](https://www.kaggle.com/code/showpsps/myelin-tape-cable-sim) | CNS `≥50%`: `4-AP` `34.5%` · collar `30.9%` · **Combined `50.0%`**. PNS: `33.6%` · `20.9%` · **`49.1%`**. |
| **1d** | [`exp1d_sensitivity_sweep.py`](experiments/01_biophysics/exp1d_sensitivity_sweep.py) | Local (CPU) | Collar `≥0.35` needed for substantial added gain over `4-AP` alone (`+15.5 to +29.1 pp` CNS). |
| **1e** | [`exp1e_validation_and_hill4ap.py`](experiments/01_biophysics/exp1e_validation_and_hill4ap.py) | Local (CPU) | Hursh `4.41 m/s/µm` (`R²=0.9996`), Rushton `g=0.70`, block `≥1` bare internode, Hill `4-AP` (`0.25 µM = 0.12%` block). |
| **1f** | [`exp1f_neuron_crosscheck.py`](experiments/01_biophysics/exp1f_neuron_crosscheck.py) | [myelin-neuron-crosscheck-exp1f](https://www.kaggle.com/code/showpsps/myelin-neuron-crosscheck-exp1f) | NEURON healthy-axon check: `proto.py` 18/18 blocked; `q10=29.2` vs `3.0` caused ~70% offset. |
| **1g** | [`exp1g_neuron_lesion_crosscheck.py`](experiments/01_biophysics/exp1g_neuron_lesion_crosscheck.py) | NEURON 9.0.2 (CPU) | **PASS R1–R4** (`celsius=16.3`): healthy CV `±12%`, block-map **`76.6%` CNS / `81.6%` PNS** (`ρ = 0.993 / 0.989`), complementarity `7/9` CNS & `6/6` PNS. |
| **2–2f** | [`02_cellgemma/`](experiments/02_cellgemma/) | [Exp 2e](https://www.kaggle.com/code/showpsps/cellgemma-donor-level-exp2e) · [Exp 2f](https://www.kaggle.com/code/showpsps/cellgemma-text-ablation-exp2f) | Superseded iterations; `Exp 2f` fired keyword rule (`68.6%` blinded vs `39.4%` names-only). |
| **Audit** | [`inspect_celltypes.py`](experiments/02_cellgemma/inspect_celltypes.py) | Local (CPU) | Identified `Immune_cells` & `Macrophages` contaminating the MS "microglia" group. |
| **2g** | [`exp2g_clean_microglia.py`](experiments/02_cellgemma/exp2g_clean_microglia.py) | [cellgemma-clean-microglia-exp2g](https://www.kaggle.com/code/showpsps/cellgemma-clean-microglia-exp2g) | **Final clean re-run (`Microglia_Macrophages` only): `FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`** (blinded `92.4%`, names-only `14.5%`, `Combo − Glucose` CI includes `0`). |
| **3 / 3b** | [`exp3`](experiments/03_txgemma/exp3_txgemma_cns_screen.py) · [`exp3b`](experiments/03_txgemma/exp3b_lxr_ferroptosis_screen.py) | [Exp 3](https://www.kaggle.com/code/showpsps/txgemma-myelin-cns-screen) · [Exp 3b](https://www.kaggle.com/code/showpsps/txgemma-lxr-ferroptosis-exp3b) | 19 unique compounds scored via `TxGemma-2B-Predict` + RDKit. |
| **3c** | [`exp3c_admet_crosscheck.py`](experiments/03_txgemma/exp3c_admet_crosscheck.py) | Local (CPU) | BOILED-Egg cross-check: `12/19` BBB match (`ρ = 0.384`); consensus BBB+ top 3 = `Edaravone`, `4-AP`, `Liproxstatin-1`. |

---

## Models, Licenses & Data Provenance

- **Repository code & docs:** [MIT License](LICENSE) *(does not cover upstream model weights).*
- **Single-cell perturbation model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Gemma 4 E4B) — **Apache 2.0**.
- **ADMET/BBB model:** [`google/txgemma-2b-predict`](https://huggingface.co/google/txgemma-2b-predict) (Gemma 2 fine-tune) — **Health AI Developer Foundations (HAI-DEF) terms of use**.
- **Human MS dataset:** NCBI GEO **`GSE118257`** (Jäkel et al., *Nature* 2019; DOI: [`10.1038/s41586-019-0903-2`](https://doi.org/10.1038/s41586-019-0903-2)).

## Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.

## Methods Preprint

A concise 4-page cautionary methods preprint documenting the `Exp 2f`–`2g` prompt-keyword ablations, decoy sensitivity, and `GSE118257` cell-type audit is available on Zenodo (**DOI: [`10.5281/zenodo.25887261`](https://doi.org/10.5281/zenodo.25887261)**, v3) and in this repository: [`preprint/methods_preprint_cellgemma_audit.pdf`](preprint/methods_preprint_cellgemma_audit.pdf) · [Markdown source](preprint/methods_preprint_cellgemma_audit.md).

## Citation

See [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) for citation metadata.
