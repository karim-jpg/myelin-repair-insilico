# Limitations, Methodological Caveats, and Audit Notes (v1.1.0)

This document transparently lists the known methodological, biological, and translational limitations of the *in silico* experiments in this repository, including issues surfaced during independent peer-style review.

---

## 1. Transcriptomics (`Exp 2–2d`, `CellGemma-E4B` on `GSE118257`)

- **Pseudoreplication (major statistical caveat):**  
  `GSE118257` (Jäkel et al., *Nature* 2019) contains tissue from **4 progressive MS donors** and **5 non-neurological control donors**. In `Exp 2c` and `Exp 2d`, individual nuclei (`n = 8` microglia, `n = 6` or `8` OPCs) were queried separately to measure **prompt-to-prompt / nucleus-to-nucleus variance**, **not** independent biological donors. Nuclei from the same donor are correlated; reported `mean ± SEM` and `% positive` values must **not** be interpreted as donor-level inferential statistics or p-values. A planned next step (`v2.0.0`) is donor-level pseudobulk aggregation (`n = 4` MS donors).
- **Zero-shot prediction without ground-truth benchmarking:**  
  `CellGemma-E4B` (`google/cellgemma-e4b`) generates ranked differential gene expression tokens (`+GENE` / `-GENE`) from free-text perturbation descriptions. No wet-lab positive-control drug dataset was run to calibrate whether model ranks correlate with actual physical remyelination or phagocytosis in MS microglia/OPCs. The `IFNG` negative control was separated cleanly in `Exp 2c` (`-0.184`) and `Exp 2d` (`-0.352`), which checks basic directionality for a well-known cytokine, but does **not** validate zero-shot small-molecule rankings.
- **Arbitrary composite score weights:**  
  Headlines like `"+166%"` compare a **user-defined weighted linear combination** of rank-weighted gene-panel scores, **not** a measured biological effect size:
  - Microglia (`Exp 2d`): `Composite = debris_clearance + 0.4 * anti_ferroptosis - 1.2 * pro_inflam`
  - OPCs (`Exp 2c/2d`): `Composite = myelination - 1.2 * pyroptosis_inflam - 0.3 * ox_stress`
  - Per-gene contribution: `±1 / log2(rank + 2)` for upregulated (`+`) or downregulated (`-`) hits in each curated gene panel.
  Changing panel membership or weights changes the relative percentage difference. Lead interpretations should rely on the **raw per-panel components and rank order**, not percentage ratios.
- **Baseline & naming sensitivity:**  
  `Dimemorfan` flipped from rank #1 on a synthetic ~125-gene OPC prompt (`Exp 2`) to rank #9 on real `GSE118257` pseudobulk OPCs (`Exp 2b`), highlighting strong prompt/baseline sensitivity. R-exported mitochondrial dots (`MT.CO2` → `MT-CO2`) were normalized starting in `Exp 2c`.

---

## 2. Biophysics Cable-Theory Model (`Exp 1, 1b, 1c`)

- **Parameter-box dependence of “viable design space”:**  
  Percentages such as `44.5% → 90.9%` (CNS) and `40.9% → 100.0%` (PNS/GBS) measure the **fraction of sampled grid points** inside a specific box (`thickness d ∈ [20, 40, 70, 100, 150, 200, 300, 400, 600, 800] nm`, `seal_factor ∈ [0.0, 0.1, …, 1.0]`, `εr = 2.5`) meeting the binary propagation threshold (`V_peak ≥ 0 mV` at post-lesion node 13). They are **not** real-world clinical efficacy rates.
- **Parametrization of `NodeLock` collar at `initial seal = 0.0`:**  
  In `exp1b_edge_fixes.py` and `exp1c_pns_gbs_sim.py`, the collar boost is implemented as:
  `eff_seal = min(1.0, seal_factor + collar_boost * (1.0 - seal_factor))` with `collar_boost = 0.35`.  
  Therefore, when **initial unassisted `seal_factor = 0.0`**, the **effective seal is `0.35`** (not zero). Starting from `seal_factor = 0.0`, this reduces the log-interpolated paranodal shunt conductance (`G_SEAL_LEAKY = 1.5e-4 mS` to `G_SEAL_HEALTHY = 1.0e-7 mS`) by ~`12.9×` (smaller multiplier as `seal_factor → 1.0`). The earlier wording “even `seal = 0.0` propagated” referred strictly to *initial unassisted* seal before applying the collar.
- **Incremental benefit beyond `4-AP` alone:**  
  `4-AP` alone already rescues conduction across substantial portions of the grid (`63.6%` CNS, `71.8%` PNS/GBS at `CV > 0`). The **incremental** simulated gain of adding `NodeLock` (`collar_boost = 0.35`) on top of `4-AP` is **`+27.3 pp` (CNS)** and **`+28.2 pp` (PNS/GBS)** for `CV > 0`, and **`+15.5 pp`** in both models at the stricter **`≥ 50% of healthy CV`** threshold.
- **Omitted biological realism:**  
  This 1D implicit Hines model omits 3D ephaptic coupling, periaxonal space ion accumulation (`K+` buffering), axonal metabolic starvation (lactate/MCT1 transport), mechanical wrapping pressure, and active mislocalization of nodal/juxtaparanodal `Kv1` channels beyond a uniform exposure factor (`0.85 * (1 - eff_seal) * (1 - kv_block_frac)`).

---

## 3. Chemistry & ADMET Screening (`Exp 3, 3b`, `TxGemma-2B-Predict`)

- **Compound count correction:**  
  `Exp 3` (12 entries) and `Exp 3b` (12 entries) share 5 overlaps (`Dalfampridine (4-AP)`, `Dimemorfan`, `JNJ-54175446`, `Sob-AM2`, and `Linoleic acid` under two label strings), giving **19 unique compounds** total (not 24).
- **Small-model uncertainty & missing external cross-check:**  
  `TxGemma-2B-Predict` (`google/txgemma-2b-predict`) is a 2B-parameter model predicting TDC benchmark probabilities (`BBB_Martins`, `Pgp_Broccatelli`, `hERG`, `DILI`, `AMES`, `ClinTox`). Predictions have **not** yet been cross-checked against external tools (`SwissADME`, `pkCSM`, `admetSAR`) or experimental assays; high predicted `hERG` (`Dimemorfan = 0.96`, `LXR-623 = 0.98`) and `DILI` (`Sob-AM2 = 0.97`, `Tolebrutinib = 0.87`) flags highlight the need for wet-lab testing.
- **Isotope SMILES artifact:**  
  In `Exp 3`, stripping deuterium isotopes for `D2-Linoleic acid` shifted RDKit's canonical double-bond representation relative to plain `Linoleic acid`, producing an artifactual drop in predicted `BBB_Martins` (`0.593 → 0.269`).

---

## 4. Clinical & Translational Plausibility of Mentioned Scaffolds

- **`LXR-623` (WAY-252623):** In the Phase 1 single ascending-dose trial (Katz et al., *J. Clin. Pharmacol.* 2009), `LXR-623` showed target engagement (`ABCA1`/`ABCG1`) and crossed the BBB, **but produced mild-to-moderate CNS adverse events at the two highest doses (150 mg and 300 mg; all subjects at 300 mg)**, leading to **discontinuation of clinical development** for atherosclerosis. It should be viewed strictly as a **mechanistic tool compound**, not a ready-to-use MS drug lead.
- **`Liproxstatin-1`:** **Preclinical only**; lacks human safety or pharmacokinetic data.
- **`Edaravone`:** Has established human safety data (approved CNS radical scavenger for ALS), though **not** validated for MS/GBS remyelination or microglial debris clearance.
- **`Sob-AM2`:** Preclinical CNS-penetrant prodrug of `Sobetirome`; flagged with high predicted `DILI` (`0.971`).

---

## 5. AI Assistance Disclosure & Citation Verification

- **AI assistance:** Initial brainstorming, script scaffolding, debugging, documentation drafting, and peer-style critique used large language models (ChatGPT, Claude, and Antigravity / Gemini). All simulations and model-inference runs were executed on local CPU or Kaggle GPUs (`showpsps`), and numerical outputs reported in `results/` come directly from those executed runs.
- **Reference note:** Every biological citation should be verified against primary literature. Key verified sources referenced here:
  - Jäkel et al. (2019), *Nature* — `GSE118257` (4 MS donors, 5 control donors).
  - Katz et al. (2009), *J. Clin. Pharmacol.* — `LXR-623` Phase 1 CNS adverse events.
  - *JCI* (2025) — TRAP-MS clemastine arm early halt & P2RX7/pyroptosis signature.
  - *npj Regenerative Medicine* (Dec 11, 2026; `10.1038/s41536-026-00531-5`) — rapid `SOX10`/`OLIG2` human oligodendrocyte grafts *ex vivo*.
