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

All processed data saved under `data/TettAJ_ps_arthritis/`:

| File | Description |
|------|-------------|
| `_phyloseq.rds` | Phyloseq object (71 taxa × 89 samples) |
| `_subj_abund.rds` | Subject-aggregated abundance matrix (28 subjects × 71 taxa) |
| `_filtered_abundance.csv` | Taxon abundances, samples × taxa |
| `_metadata_all.csv` | Full sample-level metadata with supplement merge |
| `diff_abundance_results.csv` | Wilcoxon test results — 6 comparisons × 71 taxa = 426 tests |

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

## Key Findings

### Phase 2: Diversity

| Metric | Range | Mean ± SD |
|--------|-------|-----------|
| Species richness | 1 – 58 | 14.3 ± 11.8 |
| Gini-Simpson index | 0 – 0.92 | 0.52 ± 0.26 |

- **Matched-pair PERMANOVA** (26 samples from 13 site pairs, participant-blocked; adjusted for site): lesion status F=0.51, p=0.497; body site F=2.20, p=0.025. PCoA of all 89 samples remains descriptive.
- No alpha-diversity lesion contrast passed BH adjustment across the four site-by-metric tests. Richness is calculated only from the filtered 71-taxon table.

### Phase 3: Differential Abundance (639 tests: 9 comparisons × 71 taxa)

The comparisons are organized into **three analysis families**, each containing three comparisons:

1. **A - lesion status:** A_All, B_Ear, C_Elbow (paired participants across the cohort)
2. **B - arthritis in non-lesional skin:** D_Grp, E_Grp_E, F_Grp_L (Pso-only vs Pso+Arthritis)
3. **C - arthritis in lesional skin:** G_Grp_Lesional, H_Grp_Lesional_E, I_Grp_Lesional_L (Pso-only vs Pso+Arthritis)

A-C use explicit contralateral pairs; A_All first averages matched site-pair values within each participant. D-I compare independent participant-level profiles within the specified lesion/site stratum. BH/FDR correction is performed **separately for each comparison** across its 71 taxa. Revised CSVs are in `results/matched_reanalysis/phase3/`, with one file per comparison in `separate_analyses/`. Revised figures are in `figures/matched_reanalysis/phase3/`.

**Result:** no taxa pass BH/FDR < 0.05 in the matched reanalysis. Use `results/matched_reanalysis/phase3/diff_abundance_results.csv` as the current result; earlier outputs in `data/TettAJ_ps_arthritis/` and `figures/` are preserved legacy results and are superseded.

The earlier sample-level hits (including *Corynebacterium pseudogenitalium*, *S. epidermidis*, *M. restricta*, and *C. granulosum*) should not be reported as confirmed findings. The arthritis groups are small, especially the ear and elbow strata; lack of FDR-significant taxa is not evidence that there is no biological effect.

### Arthritis effect modification of the lesion signature

The Phase 3 script explicitly estimates this interaction at subject level and within body site. For each subject with both lesional and non-lesional samples at a site, it calculates `delta_CLR = mean(CLR_lesional) - mean(CLR_non-lesional)`, then compares those deltas between Pso-only and Pso+Arthritis subjects. This is an effect-modification / lesion-by-arthritis interaction analysis, not a causal estimate. There are 5 complete ear pairs (3 Pso-only, 2 Pso+Arthritis) and 8 elbow pairs (7 Pso-only, 1 Pso+Arthritis). The elbow interaction is not tested because only one PsA subject has a complete pair; the ear test is highly underpowered. No tested interaction passes FDR < 0.05.

The interaction analysis remains exploratory. Revised output: `results/matched_reanalysis/phase3/arthritis_lesion_interaction_results.csv` and `figures/matched_reanalysis/phase3/fig07_arthritis_lesion_interaction.png`.

### Revised matched-reanalysis outputs

Phase 2 tables are in `results/matched_reanalysis/phase2/` (`alpha_matched_pair_differences.csv`, `alpha_matched_pair_tests.csv`, `beta_permanova_matched.csv`, `beta_dispersion_matched.csv`, and `beta_matched_pair_distances.csv`). Phase 2 figures are in `figures/matched_reanalysis/phase2/`, including `fig02_alpha_matched_pairs.png` and `fig04_beta_matched_pairs.png`. The old root-level figures are retained as legacy outputs.

### Legacy root-level figures

| Figure | Description |
|--------|-------------|
| `fig02_alpha_diversity.png` | Boxplots of richness + Gini-Simpson, 3 panels (Ear / Elbow / All sites) |
| `fig02_alpha_richness_detail.png` | Detailed ear/elbow richness panels with jitter |
| `fig03_beta_pcoa_main.png` | PCoA colored by lesion status (PCoA1=XX%, PCoA2=XX%) |
| `fig03_beta_pcoa_faceted.png` | PCoA faceted by body site × lesion status |
| `fig04_volcano_all.png` | Combined volcano overview for all 9 differential-abundance comparisons |
| `fig04A_lesion_status_volcano.png` | Separate A-family volcano panels: lesion-status contrasts |
| `fig04B_arthritis_nonlesional_volcano.png` | Separate B-family volcano panels: arthritis contrasts in non-lesional skin |
| `fig04C_arthritis_lesional_volcano.png` | Separate C-family volcano panels: arthritis contrasts in lesional skin |
| `fig05A_lesion_status_taxa.png` | Top-taxon abundance boxplots for A-family comparisons |
| `fig05B_arthritis_nonlesional_taxa.png` | Top-taxon abundance boxplots for B-family comparisons |
| `fig05C_arthritis_lesional_taxa.png` | Top-taxon abundance boxplots for C-family comparisons |
| `fig07_arthritis_lesion_interaction.png` | Taxon-wise lesion-effect modification by arthritis status, by body site |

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
│   ├── 03_differential_abundance.R    # Subject-level Wilcoxon per taxon × 9 comparisons, volcano plots
│   └── scan_candidates_fast.R         # Survey of other CMS datasets (standby)
│
├── data/
│   ├── DATA_DESCRIPTION.md            # Detailed metadata documentation
│   ├── TettAJ_ps_arthritis/
│   │   ├── _phyloseq.rds              # Main phyloseq object
│   │   ├── _subj_abund.rds            # Subject-level aggregated abundances
│   │   ├── _subj_metadata.rds         # Per-subject summary metadata
│   │   ├── _filtered_abundance.csv    # 89 samples × 71 taxa
│   │   ├── _metadata_all.csv          # Full sample-level table
│   │   ├── diff_abundance_results.csv # 639 subject-level taxon tests (9 comparisons)
│   │   └── arthritis_lesion_interaction_results.csv # CLR lesion-delta interaction tests
│
├── figures/
│   ├── fig02_alpha_diversity.png
│   ├── fig02_alpha_richness_detail.png
│   ├── fig03_beta_pcoa_main.png
│   ├── fig03_beta_pcoa_faceted.png
│   ├── fig04_volcano_all.png
│   ├── fig05_taxa_abundance_patterns.png
│   ├── fig06_significance_heatmap.png
│   └── fig07_arthritis_lesion_interaction.png
│
├── TettAJ_analysis.Rmd                # Original exploration script (sections 1–5)
├── TettAJ_analysis.html               # Knitted output of original script
├── 41522_2017_Article_22.pdf          # Original paper PDF
├── 41522_2017_22_MOESM1_ESM.xlsx      # Supplementary Table S2 (patient metadata)
└── 41522_2017_22_MOESM3_ESM.xlsx      # Sequencing stats supplementary table
```

---

## Next Steps

| Priority | Task | Status |
|----------|------|--------|
| **High** | Build multi-label classification model (Random Forest + Elastic Net) predicting `(lesion)` × `(arthritis)` independently | Phase 4 not yet written |
| **High** | Decompose signatures: shared vs disease-specific vs interaction (ANOVA contrast approach) | Part of analysis plan §3 |
| Medium | Strain-level analysis: SPAdes + MetaMLST for S. epidermidis/P. acnes from FASTQ (SRP057859) | Requires raw FASTQ download |
| Medium | Extend framework to additional CMS cohorts (obesity twins, IBD subtypes, etc.) | See `scan_candidates_fast.R` |
| Low | External validation: cross-study transfer learning | Long-term |

---

## References

- Tett AJ, Pasolli E, Farina S, et al. Unexplored diversity and strain-level structure of the skin microbiome associated with psoriasis. *npj Biofilms Microbiomes*. 2017;3:14. doi:[10.1038/s41522-017-0022-5](https://doi.org/10.1038/s41522-017-0022-5)
- Waldron Lab, curatedMetagenomicData: https://waldronlab.io/curatedMetagenomicData/
- NCBI BioProject: PRJNA281366 (SRP057859)
