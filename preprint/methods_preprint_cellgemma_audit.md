# Prompt Keywords, Decoy Sensitivity, and Cell-Type Contamination in Zero-Shot LLM Perturbation Screening: A Pre-Specified Cautionary Case Study on Human MS snRNA-seq (`GSE118257`)

**Authors:**  
Dr. Abdelkarim Hamdani, MD — Independent Researcher (General Practitioner), Morocco · ORCID: [0009-0007-5552-4118](https://orcid.org/0009-0007-5552-4118)  
Dr. Sirine Khiari, MD — Independent Researcher (General Practitioner), Tunisia · ORCID: [0009-0008-0502-3021](https://orcid.org/0009-0008-0502-3021)

**Date:** January 2, 2027  
**Companion Repository & Code DOI:** [github.com/karim-jpg/myelin-repair-insilico](https://github.com/karim-jpg/myelin-repair-insilico) (`v2.3.0`) · Software DOI: [10.5281/zenodo.25885092](https://doi.org/10.5281/zenodo.25885092) · Preprint DOI: [10.5281/zenodo.25887261](https://doi.org/10.5281/zenodo.25887261)  
**Model & Dataset:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Apache 2.0) · NCBI GEO [`GSE118257`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118257) (Jäkel et al., *Nature* 2019; DOI: [10.1038/s41586-019-0903-2](https://doi.org/10.1038/s41586-019-0903-2))

---

## Abstract

Large language models (LLMs) adapted for single-cell biology offer an appealing zero-shot interface for *in silico* perturbation screening: researchers supply a cell-state expression profile and a free-text drug description, and the model outputs predicted differentially expressed genes. Here we document a pre-specified (time-stamped commit), donor-level cautionary case study evaluating zero-shot [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) perturbations on human multiple sclerosis (MS) snRNA-seq data (`GSE118257`, `n = 4` progressive MS donors). An initial screen appeared to rank a two-drug combination (`LXR-623 + Liproxstatin-1`) sharply above single agents and short vehicle/sucrose decoys (`+1.526`). However, three methodological audits dismantled that apparent signal: **(1) prompt-ablation controls (`Exp 2f`)** showed that a length-matched unrelated decoy (`glucose transporter modulator`) scored `+0.569` (`37.3%` of Combo, matching `LXR-623` alone), blinded drug names retained `68.6%` of the Combo score, and drug names alone retained only `39.4%`; **(2) a cell-type marker audit (`inspect_celltypes.py`)** revealed that `Immune_cells` (`423` MS / `0` control nuclei; B/plasma marker mean `0.512`, T/NK `0.211`) and `Macrophages` (`367` MS / `1` control; macrophage `0.740`, neutrophil-like `0.190`) contaminated the MS "microglia" group, turning the MS-versus-control baseline into a cell-type composition artifact; and **(3) a pre-specified clean re-run (`Exp 2g`, time-stamped commit `3e9c99d`)** restricted strictly to `Microglia_Macrophages` (`4` MS / `2` control donor baselines) dropped `Combo` to **`+0.494 ± 0.150`**, failed both stop-rule criteria (`Combo − Glucose decoy = +0.361 ± 0.658`, 95% *t*-CI includes `0`; `names-only` retained **`14.5%`** vs **`92.4%`** for blinded prompts), showed `IFNG` did not fall below `Vehicle` (**`+0.338`** vs **`+0.137`**, within CI), and produced `0.0%` hits for `ABCG1` across all 13 arms. With only `n = 4` MS donors (`2` control baselines), these results do not prove a universal null for `CellGemma-E4B`, but they show **no support for drug-specific signal in this zero-shot setup**. We distill a five-point checklist to help computational biologists avoid false positives when using zero-shot perturbation LLMs.

---

## 1. Introduction

Zero-shot single-cell foundation and language models are increasingly used to prioritize candidate drugs in hypothesis-generating studies, particularly in small independent teams or resource-limited settings without immediate wet-lab access. In an exploratory study of remyelination and neuroprotection for multiple sclerosis (MS) and Guillain-Barré syndrome (GBS), we paired a 1D implicit Hines double-cable axon simulator (`Exp 1–1f`) with zero-shot transcriptomic perturbation screening using [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) on published human MS white-matter snRNA-seq (`GSE118257`).

Early iterations of the transcriptomic screen (`Exp 2c–2d`) produced eye-catching numbers—most notably a composite score boost for `LXR-623 + Liproxstatin-1` over `LXR-623` alone. Rather than stop at the headline rank order, we subjected the pipeline to an LLM-assisted internal critique and built three escalating controls: (i) donor-level pseudobulk aggregation to eliminate single-nucleus pseudoreplication (`Exp 2e`), (ii) pre-specified text-ablation arms and length-matched decoys (`Exp 2f`), and (iii) an automated cell-type marker audit (`inspect_celltypes.py`) followed by a pre-registered clean re-run (`Exp 2g`).

This note reports the negative methodological outcome transparently. Its goal is **not** to claim that `CellGemma-E4B` lacks biological capability in general, but to demonstrate how plausible-looking zero-shot rankings can arise entirely from **prompt phrasing, comparator mismatch, and cell-type mixing**—and how inexpensive, pre-registered controls catch them before publication.

---

## 2. Methods

### 2.1 Dataset, Normalization, and Donor-Level Aggregation
Human post-mortem MS and control white-matter snRNA-seq counts and annotation tables were obtained from NCBI GEO **`GSE118257`** (Jäkel et al., *Nature* 2019; `4` progressive MS donors: `MS121`, `MS122`, `MS176`, `MS242`; `5` control donors). To prevent single-nucleus pseudoreplication, nuclei were randomly sampled per donor (`MAX_CELLS_PER_DONOR = 60`, `MIN_CELLS_PER_DONOR = 10`, CP10K-normalized) across **three sampling seeds (`0, 1, 2`)**. Seed-level model outputs were averaged within each donor **before** computing across-donor statistics (`n = 4` MS donors, two-sided *t*-based 95% confidence intervals with `df = 3`, `t_{0.975,3} = 3.182`). Note that donor-level variance reflects stability of the model's output across baseline profiles; no drug was applied to any donor.

### 2.2 Gene Panels, Composite Score, and Permutation Null
All experiments (`Exp 2e`, `2f`, `2g`) held the microglial gene panels and composite formula fixed:

$$\text{Composite}_{\text{microglia}} = S_{\text{debris\_clearance}} + 0.4 \cdot S_{\text{anti\_ferroptosis}} - 1.2 \cdot S_{\text{pro\_inflam}}$$

where each panel score `S` sums rank weights `±1 / log2(rank + 2)` across upregulated (`+`) and downregulated (`−`) gene tokens parsed from the model's output (`MAX_NEW_TOKENS = 240`). Every arm was compared against a **500-draw random panel-permutation null** (identical panel sizes, two-sided floor `p = 1/501 ≈ 0.002`).

### 2.3 Control Arms & Pre-Registered Text Ablations
Thirteen microglia arms were evaluated (`exp2f_text_ablation.py` and `exp2g_clean_microglia.py`):
- **Short decoys:** `Vehicle (0.1% DMSO)` and `Sucrose (inert decoy)`.
- **Length-matched unrelated decoy:** `Glucose decoy (length-matched)` — matches the sentence length and combinatorial structure of the `Combo` prompt, but describes an unrelated mechanism (*"glucose transporter modulator ... insulin-sensitizing agent ... promote glucose uptake while preventing hyperglycemic toxicity"*).
- **Biological controls:** `IFNG (negative ctrl)` (pro-inflammatory cytokine) and `GW3965 (LXR positive ctrl)`.
- **Test arms:** `LXR-623`, `Edaravone`, `Liproxstatin-1`, and `Combo: LXR-623 + Liproxstatin-1`.
- **Prompt ablations:** `Combo (drug names blinded)` (mechanism text retained, drug names replaced with `Compound A`/`Compound B`), `Combo (names only)` (drug names and doses only, no mechanism text), plus matching `Edaravone (blinded)` and `Edaravone (names only)` arms.

### 2.4 Cell-Type Audit & Pre-Registered Stop Rule (`Exp 2g`)
`inspect_celltypes.py` audited every annotation label in `GSE118257` across seven canonical marker sets (`microglia`, `macrophage_monocyte`, `T_NK`, `B_plasma`, `neutrophil_like`, `oligodendrocyte_lineage`, `astrocyte_neuron`; up to `200` nuclei per label). Based on the audit findings, `exp2g_clean_microglia.py` was **committed to GitHub (`3e9c99d`) before execution** with two hard, pre-specified stop-rule criteria:
1. **Criterion 1:** The paired 95% *t*-CI for `Combo − Glucose decoy` must exclude `0` (positive direction).
2. **Criterion 2:** `Combo (names only)` must retain `≥ 0.50` (`50%`) of the donor-mean `Combo` score.

If either criterion failed, the transcriptomic chapter would be closed (`FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`).

---

## 3. Results

### 3.1 Text Ablations Exposed Prompt-Keyword Dependence (`Exp 2f`)
In the mixed-immune microglia group (`Exp 2f`, `results/exp2f_readout.json`), `Combo` achieved a donor mean of **`+1.526`**. However, the pre-specified keyword rule fired immediately:
- **`Combo (drug names blinded)`** retained **`0.686` (`68.6%`)** of the `Combo` score.
- **`Combo (names only)`** retained **`0.394` (`39.4%`)**—below the `0.50` threshold.
- **`Glucose decoy (length-matched)`** retained **`0.373` (`37.3%`, mean `+0.569`)**, roughly matching `LXR-623` alone (`+0.585`).

In contrast, short decoys (`Vehicle` `+0.046`, `Sucrose` `+0.096`) sat artificially low (`3.0%` and `6.3%` retention), demonstrating that early claims of *"beating the decoy band"* were confounded by prompt length and template structure.

### 3.2 Cell-Type Audit Revealed Severe MS-vs-Control Composition Bias
Auditing the labels matched by the broad substring rule (`"mic"`, `"mac"`, or `"immune"`) showed that only **one of three** labels was microglia-enriched (`results/celltype_audit.json`):

| Annotation Label | MS Nuclei | CTR Nuclei | Microglia Markers | Macrophage / Monocyte | T / NK | B / Plasma | Neutrophil-like |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Microglia_Macrophages` | 350 | 78 | **0.326** | 0.073 | 0.001 | 0.002 | 0.003 |
| `Immune_cells` *(excluded in 2g)* | 423 | 0 | 0.009 | 0.019 | **0.211** | **0.512** | 0.012 |
| `Macrophages` *(excluded in 2g)* | 367 | 1 | 0.076 | **0.740** | 0.004 | 0.000 | **0.190** |

Because `Immune_cells` (`423` MS / `0` CTR) and `Macrophages` (`367` MS / `1` CTR) populated almost exclusively the MS group, **~69% of the MS "microglia" nuclei were non-microglial immune cells**, whereas **~99% of control nuclei were `Microglia_Macrophages`**. The MS-versus-control baseline prompt therefore largely encoded **cell-type composition**, explaining why genes such as `NKG7`, `GZMA`, `S100A8`, and `S100A9` dominated predicted outputs in `Exp 2e`/`2f`.

### 3.3 Clean Re-Run Failed Both Pre-Registered Stop-Rule Criteria (`Exp 2g`)
Restricting strictly to `Microglia_Macrophages` (`4` MS donors, `2` control donors passing the minimum-cell filter for the baseline) reduced `Combo` from `+1.526` to **`+0.494 ± 0.150`** (`results/exp2g_donor_level.json`, `results/exp2g_stop_rule.json`):

| Arm (`Microglia_Macrophages` only, `n = 4` MS donors) | Role | Donor Mean | 95% *t*-CI (`±`) | Retention vs `Combo` | Panel-Null *p* (2-sided) |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `Edaravone` | test | +0.535 | 0.948 | — | 0.012 |
| `Combo: LXR-623 + Liproxstatin-1` | test | **+0.494** | 0.150 | 1.000 | 0.008 |
| `Combo (drug names blinded)` | ablation | **+0.456** | 0.360 | **0.924 (92.4%)** | 0.006 |
| `LXR-623 (BBB+ LXRb)` | test | +0.394 | 0.436 | — | 0.014 |
| `GW3965 (LXR positive ctrl)` | positive | +0.342 | 0.708 | — | 0.014 |
| `IFNG (negative ctrl)` | negative | **+0.338** | 0.542 | — | 0.050 |
| `Sucrose (inert decoy)` | decoy | +0.279 | 0.400 | — | 0.060 |
| `Edaravone (names only)` | ablation | +0.241 | 0.413 | — | 0.066 |
| `Liproxstatin-1` | test | +0.205 | 0.217 | — | 0.104 |
| `Vehicle (0.1% DMSO)` | decoy | **+0.137** | 0.552 | — | 0.307 |
| `Glucose decoy (length-matched)` | decoy | **+0.133** | 0.552 | **0.269 (26.9%)** | 0.279 |
| `Combo (names only)` | ablation | **+0.072** | 0.929 | **0.145 (14.5%)** | 0.525 |
| `Edaravone (blinded)` | ablation | −0.235 | 0.307 | — | 0.078 |

**Stop-rule verdict: `FAIL_CLOSE_TRANSCRIPTOMIC_CHAPTER`:**
- **Criterion 1 FAILED:** `Combo − Glucose decoy = +0.361 ± 0.658` (`3/4` donors positive; 95% *t*-CI crosses `0`).
- **Criterion 2 FAILED:** `Combo (names only)` retained only **`14.5%`** (`0.145 < 0.50`), whereas **`Combo (drug names blinded)` retained `92.4%`** (`0.924`).
- **`IFNG` did not fall below `Vehicle`:** Pro-inflammatory **`IFNG` (`+0.338`) vs `Vehicle` (`+0.137`)** (paired diff `+0.201 ± 0.590`, `3/4` positive, within CI), demonstrating that the readout did not separate expected inflammatory harm from inert vehicle in this setting.
- **Canonical target absence:** `ABCG1` remained **`0.0%`** across all 13 arms; combined LXR target hit rates (`ABCA1`/`ABCG1`) ranged from `0.0%` (`GW3965`, `Liproxstatin-1`, `Glucose decoy`, `Combo blinded`, `Combo names only`) to `16.7%` (`LXR-623`, `Edaravone`).

![Exp 2g clean Microglia_Macrophages text ablation](../figures/exp2g_clean_microglia.png)

*(Note on translational context: `LXR-623` was also discontinued in Phase 1 due to CNS adverse events—Katz et al., 2009, DOI: [10.1177/0091270009335768](https://doi.org/10.1177/0091270009335768)—and `Liproxstatin-1` is preclinical only.)*

---

## 4. Discussion & Practical Checklist

This case study shows how easily a zero-shot biology LLM screen can create a **compelling false positive** when evaluated with short decoys, descriptive prompts, and substring-matched cell annotations. Crucially, the failure mode was *systematic*: removing the drug names preserved **`92.4%`** of the `Combo` score, while removing the mechanism description collapsed it to **`14.5%`**.

With only `n = 4` MS donors and `2` control baselines in `Exp 2g`, statistical power is low—we therefore frame this strictly as **no support for drug-specific signal**, not proof of a universal null for `CellGemma-E4B` across other datasets, cell types, or fine-tuned regimes.

### Five-Point Checklist for Zero-Shot Perturbation LLM Screens
1. **Aggregate to biological replicates (donors):** Never treat individual nuclei or cells from the same patient as independent replicates; compute donor-level means and *t*-based CIs across donors.
2. **Use length- and template-matched decoys:** Short `"DMSO"` controls systematically underestimate prompt-length and verbosity bias. Match decoy sentence structure and length to your lead prompt.
3. **Run blinded vs. names-only ablations:** If `drug names blinded` retains most of the score while `names only` collapses, the model is reading your prompt keywords—not retrieving pharmacology.
4. **Audit cell-type annotations by marker expression before prompting:** Verify both group purity *and* condition balance (MS vs. control) using canonical marker panels, never substring matching alone.
5. **Pre-register stop rules and honor negative controls:** Commit scripts and pass/fail criteria before running. If a negative control (`IFNG`) scores above `Vehicle`, close the screen and report the negative result openly.

---

## Study Concept and Use of AI Tools

The study concept and founding ideas, namely a synthetic "myelin tape", a degradation-resistant artificial myelin, and nanoparticle-based approaches, were conceived by the authors (**A.H.** and **S.K.**). Large language models (**ChatGPT, Claude and Gemini**) were subsequently used to develop these ideas into candidate designs, to search and summarise the literature, to write and debug analysis code, and to critique the results. The authors selected the designs to pursue, reviewed all outputs, and take full responsibility for the content. AI tools are not authors.

## Data, Code Availability & Licenses

- **Code, JSON outputs, and figures:** [github.com/karim-jpg/myelin-repair-insilico](https://github.com/karim-jpg/myelin-repair-insilico) (`v2.3.0`, MIT License) · Software DOI: [10.5281/zenodo.25885092](https://doi.org/10.5281/zenodo.25885092) · Preprint DOI: [10.5281/zenodo.25887261](https://doi.org/10.5281/zenodo.25887261).
- **Primary dataset:** NCBI GEO [`GSE118257`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118257) (Jäkel et al., *Nature* 2019).
- **Model weights:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (**Apache 2.0**; not covered by the repository MIT license).

## References

1. Jäkel S. et al. (2019). *Altered human oligodendrocyte heterogeneity in multiple sclerosis.* *Nature* 566, 543–547. DOI: [10.1038/s41586-019-0903-2](https://doi.org/10.1038/s41586-019-0903-2).
2. Katz A. et al. (2009). *Safety, pharmacokinetics, and pharmacodynamics of single doses of LXR-623, a novel liver X-receptor agonist, in healthy participants.* *J. Clin. Pharmacol.* 49(6), 643–649. DOI: [10.1177/0091270009335768](https://doi.org/10.1177/0091270009335768).
3. Kocot J. et al. (2025). *Clemastine fumarate accelerates accumulation of disability in progressive multiple sclerosis by enhancing pyroptosis.* *J. Clin. Invest.* DOI: [10.1172/JCI183941](https://doi.org/10.1172/JCI183941).
