# Disease-Specific Microbial Signatures: Psoriasis × Arthritis

## Big Question

Different diseases produce surprisingly similar dysbiotic signatures in the microbiome, making them hard to distinguish. **Can we identify disease-specific microbial markers that persist even when another disease is present?**

Starting case: **Psoriasis** (Pso) + **Psoriatic Arthritis** (PsA).

---

## Dataset: TettAJ_2016

| Field | Value |
|-------|-------|
| **Citation** | Tett A et al., *npj Biofilms Microbiomes* 3:14 (2017). DOI: [10.1038/s41522-017-0022-5](https://doi.org/10.1038/s41522-017-0022-5), PMID: 28649415 |
| **NCBI SRA** | SRP057859 / PRJNA281366 |
| **Source** | `curatedMetagenomicData::curatedMetagenomicData("TettAJ_2016.relative_abundance")` |
| **Platform** | Illumina HiSeq, MetaPhlAn2 species-level profiles |
| **Body sites** | Ear (retroauricular crease), Elbow (olecranon skin area), left & right |

### Subjects & Samples

| Group | Subjects | Samples |
|-------|----------|---------|
| **Psoriasis only** (no arthritis) | 21 | 69 |
| **Psoriasis + Arthritis** (comorbid) | 7 | 20 |
| **Total** | **28** | **89** |

Each subject contributes 2–4 samples across body sites. Lesional samples show visible psoriatic plaques; non-lesional samples are from unaffected skin.

### Supplementary Metadata

From the paper's Supplementary Table S2 (`41522_2017_22_MOESM1_ESM.xlsx`): PASI score, BSA (%), age, sex, antibiotic use (last 3 months), arthritis status per patient. Merged by matching Patient_ID + bodysite → CMS subject_id + body_subsite.

### Data Pipeline Outputs

Processed inputs and Phase 1 objects are stored under `data/TettAJ_ps_arthritis/`; current Phase 2/3 results are under `results/matched_reanalysis/`.

| File | Description |
|------|-------------|
| `_phyloseq.rds` | Phyloseq object (71 taxa × 89 samples) |
| `_subj_abund.rds` | Subject-aggregated abundance matrix (28 subjects × 71 taxa) |
| `_filtered_abundance.csv` | Taxon abundances, samples × taxa |
| `_metadata_all.csv` | Full sample-level metadata with supplement merge |

Full field descriptions and quality notes: see `data/DATA_DESCRIPTION.md`.

---

## Analysis Strategy

### Study Design

No pure "arthritis-only" group exists in this dataset. We work with a nested/comorbid design:

```
Patient cohort (n=28):
├── Psoriasis-only     (arthritis=no)   → 21 subjects, 69 samples
└── Psoriasis+Arthritis (arthritis=yes)  →  7 subjects, 20 samples

Within each patient: paired lesional vs non-lesional samples
```

The core question: **Does arthritis comorbidity mask or alter the psoriasis skin microbiome signature?** Can we decompose into shared vs arthritis-specific components?

### Pipeline overview

![Pipeline](figures/pipeline_overview.jpg)

[Open the editable draw.io source](figures/pipeline_overview.drawio).

### Nine Comparison Groups (subject-level abundance profiles)

Each row is a distinct skin swab, not a technical replicate. Lesion-status tests now use only explicit left/right contralateral pairs from the same participant and body site. There are 13 pairs from 10 participants (5 ear, 8 elbow); A_All averages each participant's matched site-pair values so no participant contributes more than once.

| Code | Comparison | Subjects | Test design |
|------|-----------|----------|-------------|
| **A_All** | Lesional vs non-lesional, all sites | 10 participants with ≥1 matched site pair | Paired; average across that participant's matched sites |
| **B_Ear** | Lesional vs non-lesional, ear | 5 matched pairs | Paired |
| **C_Elbow** | Lesional vs non-lesional, elbow | 8 matched pairs | Paired |
| **D_Grp** | Pso-only vs Pso+Arthritis, all sites, non-lesional | 20 vs 5 | Independent groups |
| **E_Grp_E** | Pso-only vs Pso+Arthritis, ear, non-lesional | 17 vs 5 | Independent groups |
| **F_Grp_L** | Pso-only vs Pso+Arthritis, elbow, non-lesional | 9 vs 2 | Independent groups |
| **G_Grp_Lesional** | Pso-only vs Pso+Arthritis, all sites, lesional | 17 vs 7 | Independent groups |
| **H_Grp_Lesional_E** | Pso-only vs Pso+Arthritis, ear, lesional | 6 vs 3 | Independent groups |
| **I_Grp_Lesional_L** | Pso-only vs Pso+Arthritis, elbow, lesional | 17 vs 5 | Independent groups |

`is_paired=TRUE` marks the within-subject lesion-status contrasts (A-C). `is_paired=FALSE` marks disease-group comparisons (D-I); these compare subject-level profiles between groups.

### Statistical Methods

| Analysis | Method | Formula / Test |
|----------|--------|----------------|
| Alpha diversity | Gini-Simpson + species richness | W = 1 - Σpᵢ²; rarefaction-free |
| Paired alpha and abundance tests | Wilcoxon signed-rank on exact contralateral pairs | Ear n=5 pairs; elbow n=8 pairs; A_All averages site deltas per participant |
| Beta diversity | Bray–Curtis PCoA via cmdscale | BC(i,j) = Σ\|yᵢₖ−yⱼₖ\| / Σ(yᵢₖ+yⱼₖ); classical MDS for variance explained |
| PERMANOVA | adonis2 on matched samples, site-adjusted | Lesion-status permutations restricted within participant; 999 permutations |
| Differential abundance | Paired Wilcoxon signed-rank for A-C; Wilcoxon rank-sum for D-I, per taxon on subject-level profiles | BH/FDR correction separately within each comparison (71 taxa per comparison) |
| Beta pair distances | Bray–Curtis distance within each contralateral pair | Descriptive only; no test treating pairwise distances as independent |

### Software Versions

| Package | Version |
|---------|---------|
| curatedMetagenomicData | 3.23.0 (Bioconductor) |
| phyloseq | 1.28.0 (Bioconductor) |
| vegan | 2.7.8 |
| dplyr | 1.2.1 |
| ggplot2 | 4.0.4 |
| patchwork | 1.3.2 |
| R | 4.5.3 |

---

## Results

### Phase 2: Diversity — matched analysis, not a strict paper replication

**Aim:** test whether lesion status is associated with within-sample diversity and community composition when comparing contralateral sites from the same participant. The input is the curatedMetagenomicData TettAJ_2016 MetaPhlAn 2 species-level relative-abundance profile; we used these profiles for Phase 2. Phase 1 filters the 384 input taxa to 71 for the saved analysis object. Thus, the taxonomic source is aligned with the paper, but the 71-taxon filter, diversity metrics/tests, and absence of pair-specific rarefaction mean this is not a strict replication of the paper's alpha/beta analyses.

| Metric | Range | Mean ± SD |
|--------|-------|-----------|
| Species richness | 1 – 58 | 14.3 ± 11.8 |
| Gini-Simpson index | 0 – 0.92 | 0.52 ± 0.26 |

**Alpha-diversity aim:** quantify richness and evenness within each sample, then test whether these measures shift between matched lesional and non-lesional sides at each body site.

For the alpha figure, each point is one swab in an exact left/right, same-site pair; each line joins the lesional sample to its non-lesional contralateral sample. Richness counts nonzero taxa in the filtered table; Gini-Simpson is `1 − Σp²`. Boxes show medians and IQRs. The tests use the within-pair differences, not the unpaired point distributions.

| Site | Metric | Pairs | Median lesion − non-lesion | Raw p | BH-adjusted p |
|---|---|---:|---:|---:|---:|
| Ear | Richness | 5 | −3.000 | 0.892 | 0.892 |
| Ear | Gini-Simpson | 5 | −0.083 | 0.787 | 0.892 |
| Elbow | Richness | 8 | −11.000 | 0.107 | 0.429 |
| Elbow | Gini-Simpson | 8 | −0.117 | 0.234 | 0.468 |

No alpha-diversity lesion contrast passed BH adjustment across the four site-by-metric tests. Richness is calculated only from the filtered 71-taxon table.

![Alpha diversity in exact contralateral pairs](figures/matched_reanalysis/phase2/fig02_alpha_matched_pairs.png)

*Matched richness and Gini-Simpson values; lines connect the two sides of each participant-site pair.*

**Beta-diversity aim:** assess whether overall community composition varies with lesion status after accounting for body site, with permutations restricted within participant. The PCoA of all 89 samples is descriptive; the matched-pair PERMANOVA uses 26 samples from the 13 pairs.

- PERMANOVA: lesion status F=0.51, *p*=0.497; body site F=2.20, *p*=0.025.

![Bray-Curtis PCoA of all samples](figures/matched_reanalysis/phase2/fig03_beta_pcoa_main.png)

*PCoA is descriptive; inferential lesion-status testing uses only matched samples.*

**Pair-distance aim:** describe how dissimilar the two community profiles are within each matched pair; this distance alone does not test a directional lesion effect.

Each dot below is the Bray–Curtis distance between the two taxonomic profiles in one contralateral pair. Bray–Curtis ranges from 0 (identical profiles) to 1 (maximally dissimilar); it describes the amount of compositional difference, not its direction or which taxa changed. The median pair distance was 0.390 for ear (IQR 0.380–0.551; n=5) and 0.389 for elbow (IQR 0.233–0.583; n=8). These distances are descriptive, not an independent-samples significance test. The matched PERMANOVA is the formal lesion-status test and did not find a significant lesion effect (*p*=0.497).

![Bray-Curtis distances within contralateral pairs](figures/matched_reanalysis/phase2/fig04_beta_matched_pairs.png)

### Phase 3: Differential Abundance (639 tests: 9 comparisons × 71 taxa)

The comparisons are organized into **three analysis families**, each containing three comparisons:

1. **A - lesion status:** A_All, B_Ear, C_Elbow (paired participants across the cohort). **Aim:** identify taxa whose abundance differs between each participant's lesional and contralateral non-lesional skin.
2. **B - arthritis in non-lesional skin:** D_Grp, E_Grp_E, F_Grp_L (Pso-only vs Pso+Arthritis). **Aim:** assess whether arthritis status is associated with taxa in unaffected skin, at the same site/stratum.
3. **C - arthritis in lesional skin:** G_Grp_Lesional, H_Grp_Lesional_E, I_Grp_Lesional_L (Pso-only vs Pso+Arthritis). **Aim:** assess whether arthritis status is associated with taxa within plaques, at the same site/stratum.

A-C use explicit contralateral pairs; A_All first averages matched site-pair values within each participant. D-I compare independent participant-level profiles within the specified lesion/site stratum. BH/FDR correction is performed **separately for each comparison** across its 71 taxa. Revised CSVs are in `results/matched_reanalysis/phase3/`, with one file per comparison in `separate_analyses/`. Revised figures are in `figures/matched_reanalysis/phase3/`.

**Result:** no taxa pass BH/FDR < 0.05 in the matched reanalysis. Use `results/matched_reanalysis/phase3/diff_abundance_results.csv` as the current result. Superseded differential-abundance tables were removed from the active data directory and archived under `.pi-backups/20261201_154845_cleanup_rf/`.

![Differential abundance volcano plots](figures/matched_reanalysis/phase3/fig04_volcano_all.png)

*Each panel is a separate comparison; BH adjustment is within that comparison.*

The earlier sample-level hits (including *Corynebacterium pseudogenitalium*, *S. epidermidis*, *M. restricta*, and *C. granulosum*) should not be reported as confirmed findings. The arthritis groups are small, especially the ear and elbow strata; lack of FDR-significant taxa is not evidence that there is no biological effect.

### Arthritis effect modification of the lesion signature

**Aim:** test whether the within-person lesion-associated CLR shift differs between Pso-only and Pso+Arthritis participants (effect modification), rather than only asking whether the groups differ at one lesion state. The Phase 3 script estimates this at subject level and within body site. For each subject with both lesional and non-lesional samples at a site, it calculates `delta_CLR = mean(CLR_lesional) - mean(CLR_non-lesional)`, then compares those deltas between Pso-only and Pso+Arthritis subjects. This is an effect-modification / lesion-by-arthritis interaction analysis, not a causal estimate. There are 5 complete ear pairs (3 Pso-only, 2 Pso+Arthritis) and 8 elbow pairs (7 Pso-only, 1 Pso+Arthritis). The elbow interaction is not tested because only one PsA subject has a complete pair; the ear test is highly underpowered. No tested interaction passes FDR < 0.05.

The interaction analysis remains exploratory. Revised output: `results/matched_reanalysis/phase3/arthritis_lesion_interaction_results.csv` and `figures/matched_reanalysis/phase3/fig07_arthritis_lesion_interaction.png`.

![Arthritis modification of lesion-associated taxon shifts](figures/matched_reanalysis/phase3/fig07_arthritis_lesion_interaction.png)

### Revised matched-reanalysis outputs

The revised outputs are separated from the superseded files:

- `results/matched_reanalysis/phase2/alpha_matched_pair_differences.csv`: each exact pair's richness and Gini-Simpson differences.
- `alpha_matched_pair_tests.csv`: the four paired tests and BH-adjusted p-values.
- `beta_permanova_matched.csv`: site-adjusted, participant-blocked PERMANOVA on the matched samples.
- `beta_dispersion_matched.csv`: sample distances to group centroids for descriptive dispersion checking.
- `beta_matched_pair_distances.csv`: one Bray–Curtis distance per contralateral pair.
- `results/matched_reanalysis/phase3/`: the matched taxon tests, pair map, and arthritis interaction results; `separate_analyses/` contains one 71-taxon table per comparison.
- Figures for these analyses are under `figures/matched_reanalysis/phase2/` and `figures/matched_reanalysis/phase3/`.

Superseded root-level plots and pre-matched CSVs were archived under `.pi-backups/20261201_154845_cleanup_rf/`.

### Arthritis-status Random Forest

**Aim:** explore whether non-lesional ear microbiome profiles can distinguish Pso-only from Pso+Arthritis participants. `scripts/05_arthritis_random_forest.R` uses one mean non-lesional-ear profile per participant (17 vs 5 participants; 71 taxa). Leave-one-subject-out validation holds out each participant in turn. AUC=0.571 means the model ranks a randomly selected PsA participant above a randomly selected Pso-only participant only about 57% of the time—close to chance. At the 0.5 threshold it predicted every participant as Pso-only: sensitivity=0, specificity=1, and balanced accuracy=0.50. The raw accuracy of 0.773 is misleading because the groups are imbalanced. The model did not identify the PsA participants at this threshold; performance and feature importance are exploratory, not validated biomarkers.

`results/matched_reanalysis/arthritis_rf/loso_subject_predictions.csv` contains the held-out predictions; `performance_summary.csv` records metrics; `feature_importance.csv` gives descriptive fold-averaged importance; `report.md` summarizes the run. ROC and importance plots are in `figures/matched_reanalysis/arthritis_rf/`.

![Arthritis-status Random Forest ROC](figures/matched_reanalysis/arthritis_rf/roc_loso.png)

![Exploratory arthritis-status RF feature importance](figures/matched_reanalysis/arthritis_rf/feature_importance.png)

### Comparison with Tett et al.

**Aim:** contextualize our findings against the paper's design and reported outcomes; this is not a claim of exact methodological replication.

- **Richness:** Tett et al. reported lower richness in lesional ear skin (*p*=0.008). Our matched ear comparison also had a lower median richness in lesional skin (−3 taxa), but it was not significant (*p*=0.892; BH *padj*=0.892). Phase 2 uses the curatedMetagenomicData TettAJ_2016 MetaPhlAn 2 species-level relative-abundance profile. Phase 1 filters the 384 input taxa to 71, so our richness counts only retained taxa. The paper's paired taxonomic workflow also rarefied each pair to its lower sequencing depth; our current profile is not pair-rarefied. MOESM3 reports per-sample percentages of reads mapped by HUMAnN and MetaPhlAn 2, plus assembly statistics. Those mapping percentages are not the species-abundance profile; the supplement does not contain the full MetaPhlAn 2 abundance matrix.
- **Taxonomic biomarkers:** The paper used LEfSe and paired tests on selected abundant taxa. Our analysis tests all 71 retained taxa with Wilcoxon tests and BH correction per comparison; none passed FDR < 0.05.
- **Classification:** Our separate paper-aligned ear lesion classifier had leave-one-subject-out AUC=0.602. The arthritis classifier above had AUC=0.571 and predicts a different outcome. Neither AUC is directly comparable with the paper’s RF workflow, which used 50K-rarefied data, feature selection, and 10-fold cross-validation repeated 20 times.
- The separate paper-aligned branch also found lower within-participant than between-participant Bray-Curtis distances; these results are kept separate from the matched Phase 2/3 analyses.

![Paper-aligned intra- vs inter-participant beta diversity](figures/paper_aligned/beta_intra_vs_inter.png)

![Paper-aligned ear lesion RF feature importance](figures/paper_aligned/rf_ear_feature_importance.png)

See `scripts/` for full pipeline code.

---

## Repository Structure

```
.
├── README.md                          # This file
├── analysis_plan.md                   # Long-form analysis plan (shared/specific/interaction decomposition)
│
├── scripts/
│   ├── 01_load_and_clean.R            # Load CMS, merge supplement, filter taxa → phyloseq
│   ├── 02_alpha_beta_diversity.R      # Richness, Gini-Simpson, PCoA, PERMANOVA, boxplots
│   ├── 03_differential_abundance.R    # Matched lesion tests + subject-level arthritis tests
│   ├── 04_paper_aligned_analysis.R    # Preserved separate paper-aligned analysis
│   ├── 05_arthritis_random_forest.R   # LOSO RF for arthritis status
│   └── scan_candidates_fast.R         # Survey of other CMS datasets (standby)
│
├── data/
│   ├── DATA_DESCRIPTION.md            # Detailed metadata documentation
│   ├── TettAJ_ps_arthritis/
│   │   ├── _phyloseq.rds              # Main phyloseq object
│   │   ├── _subj_abund.rds            # Subject-level aggregated abundances
│   │   ├── _subj_metadata.rds         # Per-subject summary metadata
│   │   ├── _filtered_abundance.csv    # 89 samples × 71 taxa
│   │   └── _metadata_all.csv          # Full sample-level table
│
├── results/matched_reanalysis/        # Current Phase 2/3 and arthritis-RF outputs
├── figures/matched_reanalysis/        # Current reanalysis figures
├── results/paper_aligned/             # Preserved paper-aligned outputs
├── figures/paper_aligned/             # Preserved paper-aligned figures
├── TettAJ_analysis.Rmd                # Original exploration script (sections 1–5)
├── TettAJ_analysis.html               # Knitted output of original script
├── 41522_2017_Article_22.pdf           # Original paper PDF
├── 41522_2017_22_MOESM1_ESM.xlsx       # Supplementary Table S2 (patient metadata)
└── 41522_2017_22_MOESM3_ESM.xlsx       # Sequencing stats supplementary table
```

---

## Next Steps

| Priority | Task | Status |
|----------|------|--------|
| **High** | Validate arthritis-status classification in a larger independent cohort | Current RF is exploratory (5 PsA subjects in the selected stratum) |
| **High** | Decompose signatures: shared vs disease-specific vs interaction (ANOVA contrast approach) | Part of analysis plan §3 |

---

## References

- Tett AJ, Pasolli E, Farina S, et al. Unexplored diversity and strain-level structure of the skin microbiome associated with psoriasis. *npj Biofilms Microbiomes*. 2017;3:14. doi:[10.1038/s41522-017-0022-5](https://doi.org/10.1038/s41522-017-0022-5)
- Waldron Lab, curatedMetagenomicData: https://waldronlab.io/curatedMetagenomicData/
- NCBI BioProject: PRJNA281366 (SRP057859)
