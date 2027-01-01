# Next-Generation Myelin Repair & Synthetic Neural Insulation — In Silico Research Brief (v2.0.0)

**Date:** January 1, 2027  
**Authors:** Dr. Abdelkarim Hamdani, MD (Morocco) · Dr. Sirine Khiari, MD (Tunisia)  
**DOI:** https://doi.org/10.5281/zenodo.25868023  
**Disclaimer:** Exploratory, **model-predicted** *in silico* hypotheses for wet-lab prioritization only — **not** clinical evidence, medical advice, or validated therapies. See [`LIMITATIONS.md`](LIMITATIONS.md).

---

## Executive Summary (v2.0.0)

1. **Donor-level `CellGemma-E4B` results (`Exp 2e`, `GSE118257`, CP10K pseudobulk, 3 seeds/donor, 500-draw panel null):**
   - **MS Microglia (`n = 4` MS donors: `MS121`, `MS122`, `MS176`, `MS242`):** Decoy band (`Vehicle`/`Sucrose`) = **`+0.046..+0.096`** (`null p = 0.818 / 0.629`). All 5 active arms beat the decoy band and passed the panel-permutation null: **`Combo: LXR-623 + Liproxstatin-1`** (`+1.526 ± 1.047`, `4/4` pos, `p = 0.002`), **`Edaravone`** (`+0.988 ± 0.579`, `4/4` pos, `p = 0.006`), `GW3965` (`+0.762 ± 0.778`, `4/4` pos, `p = 0.012`), `Liproxstatin-1` (`+0.721 ± 1.041`, `p = 0.030`), `LXR-623` (`+0.585 ± 0.655`, `4/4` pos, `p = 0.040`).
   - **Paired contrast:** **`Combo − LXR-623 = +0.941 ± 0.660`** (`4/4` donors positive; **95% `t`-CI excluded zero**). All contrasts vs `Vehicle` had wide CIs overlapping zero (`n = 4`, low power).
   - **Honest negative/sanity checks:** **`IFNG`** did not separate below vehicle in microglia (`+0.113 ± 0.390`, `p = 0.599`), and **canonical LXR targets (`ABCA1`/`ABCG1` up) were `0.0%` across all arms** — indicating broad class-level prompt conditioning rather than single-gene nuclear-receptor fidelity.
   - **MS OPCs (`n = 3` MS donors passing `≥ 10` nuclei):** **No signal separated from decoys** (all `null p ≥ 0.126`, all paired CIs included zero).
   - **Safety note:** `LXR-623` was halted in Phase 1 due to CNS adverse events (Katz et al., 2009; `10.1177/0091270009335768`); `Liproxstatin-1` is preclinical only.

2. **Complementary sealing collar + local `4-AP` (`Exp 1–1d`, implicit Hines double-cable model):**  
   Leading with **`≥ 50%` of healthy CV** (`d ∈ [20, 800] nm`, `initial seal ∈ [0.0, 1.0]`, `εr = 2.5`): neither dominates alone (`4-AP` alone beat collar alone: `34.5%` vs `30.9%` CNS; `33.6%` vs `20.9%` PNS). Combining `collar = 0.35` + `85%` `4-AP` reached **`50.0%` CNS** and **`49.1%` PNS/GBS** (`+15.5 pp` over `4-AP`). In **`Exp 1d`**, a weak collar (`0.10`) added only `+1.0 pp` (CNS) / `+3.7 pp` (PNS), whereas `0.35–0.50` added `+15.5 to +29.1 pp` (CNS) and `+15.5 to +23.7 pp` (PNS). Secondary `CV > 0`: `44.5% → 90.9%` (CNS), `40.9% → 100.0%` (PNS). Because systemic `4-AP` carries seizure risk, `85%` block assumes localized delivery.

3. **CNS ADMET screen (`Exp 3, 3b`, 19 unique compounds, `google/txgemma-2b-predict` + RDKit):**  
   Approved ALS antioxidant **`Edaravone`** ranked #1 (`87.3 / 100`, `BBB = 0.99`, `Pgp = 0.01`, `hERG = 0.15`) on `CNS_Index = 100·(0.40·BBB + 0.15·(1 - Pgp) + 0.25·safety + 0.20·(CNS_MPO/6))`. Pending external cross-check (`SwissADME` / `pkCSM` / `admetSAR`).

---

## AI Assistance & Recommended First Wet-Lab Tests

- **AI assistance:** Initial concept brainstorming originated from **Dr. Abdelkarim Hamdani, MD** and **Dr. Sirine Khiari, MD**; AI tools (ChatGPT, Claude, Antigravity / Gemini) assisted afterward in literature research, idea development, scripting, debugging, critique, and drafting. AI tools are not authors.
- **Wet-lab priorities:** (1) peripheral-first electrospun microfibers + iPSC OLs/Schwann cells comparing `NodeLock` edge rings ± local `4-AP`; (2) human iPSC microglia fed oxidized myelin debris testing LXR activation ± ferroptosis inhibition vs `Edaravone` (measuring `ABCA1`/`ABCG1`/`APOE`, phagocytosis, `IL1B`/`GSDMD`, 4-HNE).
