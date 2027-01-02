# Limitations, Methodological Caveats, and Audit Notes (v2.3.0)

This document transparently lists the methodological, biological, and translational limitations of the *in silico* experiments in this repository, addressing an LLM-assisted internal critique.

---

## 1. Transcriptomics (`Exp 2–2e`, `CellGemma-E4B` on `GSE118257`)

- **Pseudoreplication in `Exp 2c` and `Exp 2d` (fixed in `Exp 2e`):**  
  `GSE118257` (Jäkel et al., *Nature* 2019; DOI: [`10.1038/s41586-019-0903-2`](https://doi.org/10.1038/s41586-019-0903-2)) contains tissue from **4 progressive MS donors** (`MS121`, `MS122`, `MS176`, `MS242`) and **5 non-neurological control donors** (`CO14`, `CO25`, `CO28`, `CO39`, `SD48/16`). In `Exp 2c` and `Exp 2d`, individual nuclei (`n = 8` microglia, `n = 6` or `8` OPCs) were queried separately: **`±` values in `Exp 2c/2d` reflect nucleus-to-nucleus and prompt variation, NOT confidence intervals across independent donors**.  
  `Exp 2e` (`experiments/02_cellgemma/exp2e_donor_level.py`, completed; results in `results/exp2e_donor_level.json`) aggregates CP10K-normalized donor-level pseudobulk profiles (`n = 4` MS microglia donor baselines; `n = 3` MS OPC donor baselines passing `MIN_CELLS_PER_DONOR = 10`, with `MS242` skipped due to 6 OPC/COP nuclei), adding `Vehicle (0.1% DMSO)` + `Sucrose` decoys, `IFNG` negative control, `GW3965`/`Clemastine` positive controls, and a 500-draw random panel-permutation null (floor `1/501`). Note: *"donor-level" measures stability of model output across donor baseline profiles; no drug was applied to any donor.* Key honest findings from `Exp 2e`: (a) in **OPCs (`n = 3`)**, no perturbation separated from decoys (all `panel_null p ≥ 0.126`, all CIs included zero); (b) in **microglia (`n = 4`)**, all 5 active arms had higher point estimates than the decoys (`+0.046 ± 1.002`, `+0.096 ± 1.270`) and passed the panel null (`p = 0.002–0.040`), **but decoy CIs were `±1.0–1.3`**, so only `Combo` (and more weakly `Edaravone`) separate clearly from decoy noise; (c) across **11 uncorrected paired contrasts**, `Combo − Vehicle = +1.479 ± 1.658` overlapped zero, and `Combo − LXR-623 = +0.941 ± 0.660` was the sole contrast whose uncorrected 95% `t`-CI excluded zero (`4/4` donor baselines positive); (d) `IFNG` did not drop below vehicle in microglia (`+0.113 ± 0.390`); and (e) **canonical LXR targets (`ABCA1`/`ABCG1`) were `0/12` (up or down) across all arms** (mean ~`60` up / `60` down tokens), while top `Combo` upregulated genes (`TYROBP` 12/12, `S100A9` 12/12, `S100A8` 12/12, `IFITM2` 12/12, `NKG7` 11/12, `FCER1G` 11/12, `AIF1` 11/12, `GZMA` 10/12, plus ribosomal genes) reflect a broad myeloid/innate-immune signature rather than selective LXR nuclear-receptor induction.
- **Prompt-keyword sensitivity (`Exp 2f`, negative methodological result):** Running the pre-specified text-ablation controls (`experiments/02_cellgemma/exp2f_text_ablation.py`, committed before running at `642b7d4`) fired the description-keyword rule: `Combo (drug names blinded)` retained `0.686` (`≥ 0.5`), `Combo (names only)` retained `0.394` (`< 0.5`), and the length-matched `Glucose decoy` retained `0.373` (`+0.569`, nearly matching `LXR-623` alone `+0.585`).
- **Cell-type contamination (`inspect_celltypes.py` → `results/celltype_audit.json`):** Auditing the `GSE118257` labels feeding the "microglia" group revealed that only `Microglia_Macrophages` (`350` MS / `78` CTR) is microglia-enriched (`0.326` microglia vs `0.001` T/NK, `0.003` neutrophil-like). Both `Immune_cells` (`423` MS / `0` CTR; B/plasma `0.512`, T/NK `0.211`, microglia `0.009`) and `Macrophages` (`367` MS / `1` CTR; macrophage/monocyte `0.740`, neutrophil-like `0.190`, microglia `0.076`) contaminated the MS side, so the MS-vs-control `Mean Global` baseline largely encoded **cell-type composition** rather than MS pathology.
- **Final clean re-run (`Exp 2g`, `experiments/02_cellgemma/exp2g_clean_microglia.py`, pre-specified at time-stamped commit `3e9c99d`):** Restricting strictly to `Microglia_Macrophages` (`4` MS / `2` CTR baselines) dropped `Combo` from `+1.526` to **`+0.494 ± 0.150`** and **failed both pre-specified stop-rule criteria** (`verdict: FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`): `Combo − Glucose decoy = +0.361 ± 0.658` (95% `t`-CI includes `0`) and `names-only` retained only **`0.145` (`14.5%`)** vs **`0.924` (`92.4%`)** for `drug-names-blinded`. **`IFNG` did not fall below `Vehicle` (`+0.338` vs `+0.137`, within CI)**, and `ABCG1` was `0.0%` across all 13 arms. The zero-shot `CellGemma` transcriptomic chapter is therefore closed with **no support for drug-specific signal (`n = 4` donors, low power; baseline built from only `2` control donors — not proof of a null)**.
- **Zero-shot prediction without ground-truth benchmarking:**  
  `CellGemma-E4B` (`google/cellgemma-e4b`) generates ranked differential gene expression tokens (`+GENE` / `-GENE`) from free-text perturbation descriptions. Without wet-lab positive-control calibration across the specific cell types and doses, model ranks should not be treated as measured biological effect sizes.
- **Custom composite score weights:**  
  Relative percentages such as `"+166%"` (`LXR-623 + Liproxstatin-1` vs `LXR-623` alone in `Exp 2d`) compare a **user-defined weighted linear combination**, **not** a measured biological effect:
  - Microglia (`Exp 2d`, `2e`): `Composite = debris_clearance + 0.4 * anti_ferroptosis - 1.2 * pro_inflam`
  - OPCs (`Exp 2c`, `2d`, `2e`): `Composite = myelination - 1.2 * pyroptosis_inflam - 0.3 * ox_stress`
  - Per-gene contribution: `±1 / log2(rank + 2)` for upregulated (`+`) or downregulated (`-`) hits in each curated panel.
- **Exact `pyroptosis_inflam` panel values in `Exp 2d` OPCs (nucleus-level pseudoreplicates, `n = 6`):**  
  - `Edaravone`: `pyroptosis_inflam = +0.0294` (variation `±0.0294`), `ox_stress = +0.0556`, `composite = -0.0519`  
  - `Liproxstatin-1`: `pyroptosis_inflam = +0.0282` (variation `±0.0282`), `ox_stress = +0.0401`, `composite = -0.0459`  
  - `IFNG` (negative control): `pyroptosis_inflam = +0.2934` (variation `±0.1964`), `ox_stress = -0.0018`, `composite = -0.3516`
- **Baseline & naming sensitivity:**  
  `Dimemorfan` flipped from #1 on a synthetic ~125-gene OPC prompt (`Exp 2`) to #9 on real `GSE118257` pseudobulk OPCs (`Exp 2b`). R-exported mitochondrial dots (`MT.CO2` → `MT-CO2`) were normalized starting in `Exp 2c`.

---

## 2. Biophysics Cable-Theory Model (`Exp 1–1g`)

- **Parameter-box dependence:**  
  Grid percentages measure the fraction of sampled points inside `thickness d ∈ [20, 40, 70, 100, 150, 200, 300, 400, 600, 800] nm`, `initial seal_factor ∈ [0.0, 0.1, …, 1.0]`, `εr = 2.5`. We lead with the **strict threshold `CV ≥ 50%` of healthy velocity** (`22.62 m/s` CNS; `39.18 m/s` PNS/GBS) and report `CV > 0` (any propagated spike `V_peak ≥ 0 mV` at post-lesion node 13) as secondary.
- **Neither intervention alone dominates at `≥ 50%` healthy CV:**  
  At the strict `≥ 50%` threshold, **`4-AP` alone outperformed the `NodeLock` collar alone** (`34.5%` vs `30.9%` CNS; `33.6%` vs `20.9%` PNS/GBS). The defensible finding is that **the two are complementary**, with combining both adding **`+15.5 pp` over `4-AP` alone** (`50.0%` CNS, `49.1%` PNS/GBS) at the reference parameters (`collar_boost = 0.35`, `kv_block_frac = 0.85`).
- **Assumed collar strength & `initial seal = 0.0` parametrization:**  
  `eff_seal = min(1.0, seal_factor + collar_boost * (1.0 - seal_factor))`. At `initial seal_factor = 0.0` with `collar_boost = 0.35`, **effective seal is `0.35`** (reducing log-interpolated paranodal shunt conductance `G_SEAL_LEAKY = 1.5e-4 mS` → `G_SEAL_HEALTHY = 1.0e-7 mS` by ~`12.9×`). `Exp 1d` (`experiments/01_biophysics/exp1d_sensitivity_sweep.py`, results in `results/exp1d_sensitivity.json`) swept `collar_boost ∈ {0.0, 0.1, 0.2, 0.35, 0.5}` × `kv_block_frac ∈ {0.0, 0.5, 0.7, 0.85}`, showing weak collars (`0.10`) add only `+1.0 pp` (CNS) / `+3.7 pp` (PNS) over `4-AP` alone at `0.85` block, whereas `0.35–0.50` add `+15.5 to +29.1 pp` (CNS) and `+15.5 to +23.7 pp` (PNS) at `≥ 50%` healthy CV.
- **`4-AP` toxicity & Hill-equation pharmacodynamic caveat (`Exp 1e`):**  
  Systemic `4-aminopyridine` (`dalfampridine`) carries a well-documented **dose-dependent seizure risk**, preventing high systemic plasma levels. Using a simple Hill model (`IC50 = 200 µM`, midpoint of recombinant human `Kv1.1` `170–242 µM` and `Kv1.2` `230–399 µM`, `n_Hill = 1.0`), **systemic oral CSF (`~0.25 µM`) yields only `~0.12%` block (`0.0 pp` gain over `0 µM`)**, yet dalfampridine does benefit patients clinically at that level — so either the model **underestimates real channel sensitivity** or clinical benefit acts via **another mechanism**. Conversely, **`85%` block requires `~1.13 mM`** local concentration (`~4,500×` systemic CSF), which is **likely toxic / pro-convulsant** and represents a real feasibility barrier rather than simply a delivery target.
- **Second implementation in NEURON 9.0.2 (`Exp 1g`, `results/exp1g_neuron_lesion_crosscheck.json`, `results/exp1g_r2_blockmap.json`):**  
  *Provenance:* Executed in an AI-assistant sandbox (Python 3.12, NEURON 9.0.2); `R2` was computed separately from the saved `matrices_ms` arrays in `results/exp1g_r2_blockmap.json`. Because this model draws its parameters and baseline-matched lesion length from the same repo and shares the internodal `gK` assumption, treat it as a **second implementation** rather than a fully independent validation. Matching temperature scaling (`celsius = 16.3` gives `q10 = 3.0`) removed the `Exp 1f` speed offset without fitting: **R1** healthy CV within `±12%` (`25.05 vs 22.62` CNS; `34.59 vs 39.18` PNS); **R2** block-map agreement **`76.6%` CNS** *(just above the `75%` threshold; `collar_alone` is `56.4%`, near chance, with `38%` CV>0 in NEURON vs `71%` in Hines)* / **`81.6%` PNS** *(Spearman ρ `0.993`/`0.989` on dual-propagating cells reflects expected cable scaling, not independent validation)*; **R3** complementarity holds qualitatively (`7/9` CNS: `+32.7 pp`, `6/6` PNS: `+19.1 pp`, vs `+15.5 pp` Hines); **R4** `4-AP` alone ≥ collar alone. **Key remaining uncertainties:** (a) the size of the `4-AP` effect depends strongly on assumed internodal potassium-channel (`Kv1`/`gK`) density (`0.005–0.05 S/cm²` — at `0.005`, `4-AP` does almost nothing and the collar dominates); (b) lesion length was matched on the baseline only (`3` CNS internodes; `8` PNS internodes at the edge of the scan range).
- **Textbook benchmarks (`Exp 1e`):** Hursh (1939) scaling fit gives slope `4.408 m/s/µm` (`R² = 0.9996`, **slightly below** the `4.5–6.0 m/s/µm` reference range), Rushton (1951) `g`-ratio peaks at `g = 0.70` (ref `0.60–0.70`), and the 4 µm CNS axon blocks at `≥ 1` bare demyelinated internode (*qualitative; depends on having no Na⁺ channel redistribution*).
- **Omitted biological realism:**  
  This 1D implicit Hines model omits 3D ephaptic coupling, periaxonal `K+` accumulation, axonal metabolic starvation (lactate/MCT1 transport), mechanical wrapping pressure, and active `Kv1` mislocalization beyond `0.85 * (1 - eff_seal) * (1 - kv_block_frac)`.

---

## 3. Chemistry & ADMET Screening (`Exp 3, 3b`, `TxGemma-2B-Predict`)

- **Compound count:**  
  `Exp 3` (12 entries) and `Exp 3b` (12 entries) overlap on 5 items (`Dalfampridine (4-AP)`, `Dimemorfan`, `JNJ-54175446`, `Sob-AM2`, and `Linoleic acid` under two labels) → **19 unique compounds**.
- **Exact `CNS_Index` formula (custom heuristic, 0–100 scale):**  
  ```text
  safety    = 1.0 - mean(hERG, DILI, AMES, ClinTox)
  CNS_Index = 100.0 * (0.40 * BBB_Martins
                     + 0.15 * (1.0 - Pgp_Broccatelli)
                     + 0.25 * safety
                     + 0.20 * (CNS_MPO / 6.0))
  ```
  where `CNS_MPO` is a simplified 4-component RDKit core (`MW`, `cLogP`, `TPSA`, `HBD`) rescaled to `0–6`. Rankings depend directly on these chosen weights.
- **External cross-check (`Exp 3c`, `results/exp3c_admet_crosscheck.json`):** Comparing `TxGemma-2B-Predict` against a deterministic BOILED-Egg BBB ellipse (`Daina & Zoete, 2016`) + CNS-MPO + QED model showed moderate agreement: **`12/19 (63.2%)`** binary BBB match (`Spearman ρ = 0.384`, `p = 0.105`). Both agreed on **`Edaravone`**, **`Dalfampridine (4-AP)`**, and **`Liproxstatin-1`** as BBB+; polar/ionizable outliers disagreed (`Metformin`, `Tolebrutinib`, and carboxylic acids `Bexarotene`, `GW3965`, `Sobetirome`). High predicted `hERG` (`Dimemorfan = 0.96`, `LXR-623 = 0.98`) and `DILI` (`Sob-AM2 = 0.97`, `Tolebrutinib = 0.87`) flags still require direct experimental testing.
- **Isotope SMILES artifact:**  
  In `Exp 3`, stripping deuterium isotopes for `D2-Linoleic acid` altered RDKit's canonical double-bond ordering relative to plain `Linoleic acid`, causing an artifactual `BBB_Martins` drop (`0.593 → 0.269`).

---

## 4. Clinical & Translational Plausibility of Scaffolds

- **`LXR-623` (WAY-252623):** Discontinued after Phase 1 single ascending-dose study (Katz et al., *J. Clin. Pharmacol.* 2009; DOI: [`10.1177/0091270009335768`](https://doi.org/10.1177/0091270009335768)) due to mild-to-moderate **CNS adverse events** at 150 mg and 300 mg (all participants at 300 mg). Treat strictly as a **mechanistic tool compound**, not a clinical MS lead.
- **`Liproxstatin-1`:** **Preclinical only**; lacks human safety or pharmacokinetic data.
- **`Edaravone`:** Approved CNS radical scavenger for ALS (human safety data exist), but **unvalidated** for MS/GBS remyelination or microglial debris clearance.
- **`Sob-AM2`:** Preclinical CNS-penetrant prodrug of `Sobetirome`; flagged with high predicted `DILI` (`0.971`).

---

## 5. Model Licenses vs. Repository License

The **MIT License** in [`LICENSE`](LICENSE) applies **only to this repository's code and documentation**, not to external model weights:
- **`google/cellgemma-e4b`** ([model card](https://huggingface.co/google/cellgemma-e4b)): **Apache 2.0** (Gemma 4 E4B architecture).
- **`google/txgemma-2b-predict`** ([model card](https://huggingface.co/google/txgemma-2b-predict)): **Health AI Developer Foundations (HAI-DEF) terms of use** (built on Gemma 2; gated acceptance required on Hugging Face).

---

## 6. Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.

---

## 7. Primary References (Checked `2027-01-01`)

- Jäkel S. et al. (2019). *Altered human oligodendrocyte heterogeneity in multiple sclerosis.* *Nature* 566, 543–547. DOI: [`10.1038/s41586-019-0903-2`](https://doi.org/10.1038/s41586-019-0903-2) — GEO `GSE118257` (4 progressive MS donors, 5 control donors). Checked `2027-01-01`.
- Katz A. et al. (2009). *Safety, pharmacokinetics, and pharmacodynamics of single doses of LXR-623, a novel liver X-receptor agonist, in healthy participants.* *J. Clin. Pharmacol.* 49(6), 643–649. DOI: [`10.1177/0091270009335768`](https://doi.org/10.1177/0091270009335768) — Phase 1 CNS adverse events. Checked `2027-01-01`.
- Kocot J. et al. (2025). *Clemastine fumarate accelerates accumulation of disability in progressive multiple sclerosis by enhancing pyroptosis.* *J. Clin. Invest.* DOI: [`10.1172/JCI183941`](https://doi.org/10.1172/JCI183941) — TRAP-MS early halt. Checked `2027-01-01`.
- *Efficient generation of human oligodendrocyte grafts that restore myelin in adult human brain tissue.* *npj Regenerative Medicine* (Dec 11, 2026). DOI: [`10.1038/s41536-026-00531-5`](https://doi.org/10.1038/s41536-026-00531-5) — rapid `SOX10`/`OLIG2` human oligodendrocyte differentiation *ex vivo*. Checked `2027-01-01`.
