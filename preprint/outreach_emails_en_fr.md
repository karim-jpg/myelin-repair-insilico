# Researcher Outreach Emails (English & French)

Replace `[Name]`, `[Institution]`, and `[Email]` before sending. Keep emails short—researchers read 5-sentence notes and skip 2-page pitches.

---

## 1. MS / GBS / Neural Engineering Researcher — **English**

**Subject:** Open-source *in silico* study (`v2.2.0`): cable-theory NodeLock + local 4-AP validation & CellGemma negative result

Dear Dr. [Last Name],

I am an independent general practitioner in Morocco (collaborating with Dr. Sirine Khiari, MD, Tunisia), and we recently released a small, fully reproducible computational study (`v2.2.0`, MIT code + Zenodo DOI) exploring synthetic paranodal sealing collars paired with localized 4-AP for demyelinating lesions in MS and GBS:

- **GitHub (`v2.2.0` release):** https://github.com/karim-jpg/myelin-repair-insilico/releases/tag/v2.2.0
- **Software DOI (`v2.2.0`):** https://doi.org/10.5281/zenodo.25884722
- **Methods Preprint DOI:** https://doi.org/10.5281/zenodo.25885478

Two findings may be useful to your work:
1. **Validated 1D cable model (`Exp 1–1f`):** At ≥50% healthy velocity, neither a sealing collar nor 4-AP dominates alone; combining them adds **+15.5 pp** over 4-AP alone (requiring `collar_boost ≥ ~0.35`). The model reproduces Hursh scaling (`4.41 m/s/µm`, `R² = 0.9996`) and Rushton's optimal *g*-ratio (`0.70`), and a Hill-equation 4-AP model (`IC50 = 200 µM`) highlights why systemic oral CSF (`~0.25 µM`, `0.12%` block) falls far short of `85%` block (`~1.13 mM` local). Independent NEURON cross-checking matches the PNS/CNS velocity ratio within `1.9%`.
2. **Pre-registered negative result (`Exp 2g`):** On human MS snRNA-seq (`GSE118257`), zero-shot `CellGemma-E4B` failed both stop-rule criteria against a length-matched decoy (`+0.361 ± 0.658`, CI crosses 0; blinded prompts kept `92.4%` vs `14.5%` names-only) after a marker audit exposed non-microglial contamination.

Everything is exploratory and *in silico* only, and we would deeply appreciate any brief feedback on whether this collar-plus-local-4-AP framing is worth prioritizing for *ex vivo* or *in vitro* testing.

Warm regards,  
Dr. Abdelkarim Hamdani, MD  
General Practitioner · Independent Researcher, Morocco  
ORCID: https://orcid.org/0009-0007-5552-4118  
With Dr. Sirine Khiari, MD (Tunisia · ORCID: https://orcid.org/0009-0008-0502-3021)

---

## 2. Chercheur SEP / GBS / Neuro-ingénierie — **Français**

**Objet :** Étude *in silico* ouverte (`v2.2.0`) : modèle de câble (collier + 4-AP local) validé & résultat négatif CellGemma

Cher(e) Dr / Pr [Nom],

Je suis médecin généraliste indépendant au Maroc (en collaboration avec la Dr Sirine Khiari, médecin généraliste en Tunisie). Nous venons de publier une étude computationnelle reproductible en accès libre (`v2.2.0`, code MIT + DOI Zenodo) sur les maladies démyélinisantes (SEP et syndrome de Guillain-Barré) :

- **GitHub (release `v2.2.0`) :** https://github.com/karim-jpg/myelin-repair-insilico/releases/tag/v2.2.0
- **DOI Logiciel (`v2.2.0`) :** https://doi.org/10.5281/zenodo.25884722
- **DOI Prépublication (méthodes) :** https://doi.org/10.5281/zenodo.25885478

Deux éléments pourraient vous intéresser :
1. **Modèle biophysique validé (`Exp 1–1f`) :** Au seuil strict ≥50 % de la vitesse saine, ni le collier de scellement paranodal ni la 4-AP ne dominent seuls ; leur combinaison ajoute **+15,5 pts** par rapport à la 4-AP seule (cible `collar_boost ≥ ~0,35`). Le modèle reproduit la loi de Hursh (`4,41 m/s/µm`, `R² = 0,9996`) et le *g*-ratio optimal de Rushton (`0,70`). Un modèle de Hill (`IC50 = 200 µM`) montre que le LCR systémique (`~0,25 µM`, blocage `0,12 %`) est très loin des `85 %` (`~1,13 mM` local). La vérification indépendante sous **NEURON** retrouve le ratio de vitesse SNP/SNC à `1,9 %` près.
2. **Résultat négatif pré-enregistré (`Exp 2g`) :** Sur le dataset humain SEP `GSE118257`, `CellGemma-E4B` en *zero-shot* a échoué à nos deux critères pré-spécifiés face à un leurre de même longueur (prompt aveuglé : `92,4 %` conservé vs `14,5 %` noms seuls), après qu'un audit cellulaire a révélé une contamination immunitaire du groupe « microglie ».

Ces travaux sont strictement exploratoires et *in silico*. Tout retour rapide de votre part sur la pertinence d'un test expérimental (*in vitro* / *ex vivo*) serait très précieux.

Bien cordialement,  
Dr Abdelkarim Hamdani, MD  
Médecin généraliste · Chercheur indépendant, Maroc  
ORCID : https://orcid.org/0009-0007-5552-4118  
Avec la Dr Sirine Khiari, MD (Tunisie · ORCID : https://orcid.org/0009-0008-0502-3021)

---

## 3. Bio-AI / Single-Cell LLM Researcher — **English**

**Subject:** Cautionary case study: zero-shot `CellGemma-E4B` keyword dependence & cell-type audit on `GSE118257`

Dear Dr. [Last Name],

We recently ran a pre-registered, donor-level evaluation of zero-shot [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) perturbation prompts on human MS snRNA-seq (`GSE118257`, `n = 4` MS donors / `2` control baselines) and wanted to share a concise cautionary finding that may interest your group:

- **Length-matched decoy & prompt ablations:** Removing drug names kept **`92.4%`** of the `Combo` score, while keeping only drug names dropped it to **`14.5%`**, and `Combo − Glucose decoy` crossed zero (`+0.361 ± 0.658`).
- **Control & audit catches:** `IFNG` (negative control) scored above `Vehicle` (`+0.338` vs `+0.137`), `ABCG1` hit `0.0%` across all 13 arms, and a marker audit revealed that `Immune_cells` (`423` MS / `0` CTR) and `Macrophages` (`367` MS / `1` CTR) had contaminated the MS microglia baseline in earlier runs.

All code, raw JSON outputs, and our short methods preprint are openly available under MIT at https://github.com/karim-jpg/myelin-repair-insilico/releases/tag/v2.2.0 (Software DOI: https://doi.org/10.5281/zenodo.25884722 · Preprint DOI: https://doi.org/10.5281/zenodo.25885478). Feedback or critique is always welcome.

Best regards,  
Dr. Abdelkarim Hamdani, MD (ORCID: https://orcid.org/0009-0007-5552-4118)  
Dr. Sirine Khiari, MD (ORCID: https://orcid.org/0009-0008-0502-3021)
