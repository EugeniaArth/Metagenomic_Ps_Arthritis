# TettAJ_2016 Psoriasis Skin Microbiome Data Description

## Dataset

The project analyzes the Tett et al. 2016 psoriasis skin microbiome cohort. The working phyloseq object is `data/TettAJ_ps_arthritis/_phyloseq.rds` and contains **89 biological swabs from 28 participants** and **71 retained taxa**. These are distinct samples from skin sides/sites, not technical replicates.

| Cohort feature | Count |
|---|---:|
| Psoriasis only (Pso-only) | 21 participants, 69 samples |
| Psoriasis with arthritis (Pso+Arthritis) | 7 participants, 20 samples |
| Ear samples | 48 |
| Elbow samples | 41 |
| Left ear / right ear | 22 / 26 |
| Left elbow / right elbow | 21 / 20 |
| Lesional / non-lesional | 41 / 48 |

The analyses below use the existing filtered 71-taxon object. Results—especially richness—are therefore not directly comparable to analyses using the full unfiltered MetaPhlAn feature table. These scripts do not recreate the paper's read-depth rarefaction. No antibiotic-exposure exclusion is applied in the current runs.

## Input and retained data files

| File | Description |
|---|---|
| `_phyloseq.rds` | Working phyloseq object: filtered taxa, abundance table and sample metadata |
| `_filtered_abundance.csv` | Sample-by-taxon abundance table (89 × 71) |
| `_metadata_all.csv` | Sample-level metadata with supplement merge |
| `_subj_abund.rds` | Previously generated subject abundance object; not the matched reanalysis input |
| `_subj_metadata.rds`, `_subj_metadata.csv` | Previously generated subject metadata summaries |

The cleaned matched-reanalysis outputs are kept separately from these inputs and from the preserved `paper_aligned` outputs.

## Phase 2: alpha and beta diversity

Script: `scripts/02_alpha_beta_diversity.R`

### Matched design

Samples are paired only when the same participant has left and right samples from the same body site and one side is lesional while the other is non-lesional. This yields **13 contralateral pairs from 10 participants**: 5 ear pairs and 8 elbow pairs. A participant may contribute one pair at each site.

### Alpha diversity

- Richness is the number of nonzero taxa in the retained 71-taxon table.
- Gini-Simpson diversity is calculated as `1 - sum(p^2)`.
- Lesional-minus-non-lesional differences are tested with two-sided paired Wilcoxon signed-rank tests, separately for ear/elbow and richness/Gini-Simpson. BH adjustment covers these four tests.

| Site | Metric | Pairs | Median lesion-minus-non-lesion | Raw p | BH-adjusted p |
|---|---|---:|---:|---:|---:|
| Ear | Richness | 5 | -3.000 | 0.892 | 0.892 |
| Ear | Gini-Simpson | 5 | -0.083 | 0.787 | 0.892 |
| Elbow | Richness | 8 | -11.000 | 0.107 | 0.429 |
| Elbow | Gini-Simpson | 8 | -0.117 | 0.234 | 0.468 |

No alpha-diversity contrast passes BH-adjusted p < 0.05. The estimates are exploratory given the small number of pairs.

### Beta diversity

Bray-Curtis PCoA of all 89 samples is descriptive. The lesion-status PERMANOVA uses the 26 samples in the 13 matched pairs, adjusts for body site, and restricts permutations within participant (999 permutations).

| Term | F | p |
|---|---:|---:|
| Lesion status | 0.506 | 0.497 |
| Body site | 2.197 | 0.025 |

Distances to group centroids are saved as a descriptive dispersion check; no unblocked dispersion p-value is reported. Bray-Curtis distances within matched contralateral pairs are also descriptive; the script does not test all pairwise distances as if they were independent.

### Phase 2 outputs

Results: `results/matched_reanalysis/phase2/`

- `alpha_matched_pair_differences.csv`
- `alpha_matched_pair_tests.csv`
- `beta_permanova_matched.csv`
- `beta_dispersion_matched.csv`
- `beta_matched_pair_distances.csv`

Figures: `figures/matched_reanalysis/phase2/`, including matched alpha plots, all-sample descriptive PCoA plots, and a matched-pair Bray-Curtis plot.

## Phase 3: differential abundance

Script: `scripts/03_differential_abundance.R`

All tests use the 71 taxa. BH adjustment is performed **separately within each comparison**, across its 71 taxon tests. The `padj` column is the BH-adjusted p-value used for the FDR < 0.05 threshold.

### A–C: lesion status

These comparisons use exact contralateral pairs. A_All averages a participant's matched site-specific profiles before testing, so each of the **10 eligible participants contributes once**. B_Ear uses 5 pairs; C_Elbow uses 8 pairs. Taxon tests are paired Wilcoxon signed-rank tests.

### D–I: arthritis status

Pso-only and Pso+Arthritis are independent participant groups. Multiple swabs are averaged within participant and the specified lesion/site stratum before testing; taxon tests use Wilcoxon rank-sum tests.

| Code | Comparison | Participants / pairs |
|---|---|---:|
| D_Grp | Pso-only vs Pso+Arthritis, all sites, non-lesional | 20 vs 5 |
| E_Grp_E | Pso-only vs Pso+Arthritis, ear, non-lesional | 17 vs 5 |
| F_Grp_L | Pso-only vs Pso+Arthritis, elbow, non-lesional | 9 vs 2 |
| G_Grp_Lesional | Pso-only vs Pso+Arthritis, all sites, lesional | 17 vs 7 |
| H_Grp_Lesional_E | Pso-only vs Pso+Arthritis, ear, lesional | 6 vs 3 |
| I_Grp_Lesional_L | Pso-only vs Pso+Arthritis, elbow, lesional | 17 vs 5 |

**Result:** 0 of 639 taxon-comparison tests pass BH-adjusted p < 0.05. Comparisons involving PsA are exploratory because the cohort contains only 7 PsA participants, with especially small site/lesion strata.

### Arthritis modification of lesion-associated shifts

The script also compares within-participant CLR lesion deltas between arthritis groups, separately by site. Complete matched subjects are ear: 3 Pso-only and 2 Pso+Arthritis; elbow: 7 Pso-only and 1 Pso+Arthritis. The elbow between-group test is not run with only one PsA participant. No testable interaction passes FDR < 0.05. This is an exploratory effect-modification analysis, not a causal estimate.

### Phase 3 outputs

Results: `results/matched_reanalysis/phase3/`

- `matched_contralateral_pairs.csv`
- `diff_abundance_results.csv` and nine comparison-specific files in `separate_analyses/`
- `arthritis_lesion_interaction_results.csv`

Figures: `figures/matched_reanalysis/phase3/` (combined and three-family volcano and abundance plots, significance summary, and interaction plot).

## Exploratory Random Forest: arthritis status

Script: `scripts/05_arthritis_random_forest.R`

The classifier uses one mean profile per participant, restricted to **non-lesional ear** samples, to avoid mixing lesion status or body site. It compares 17 Pso-only with 5 Pso+Arthritis participants using all 71 taxa and leave-one-subject-out validation (500 trees; `mtry = 8`).

Out-of-subject performance: **AUC = 0.571**, accuracy = 0.773, balanced accuracy = 0.500, sensitivity = 0.000, specificity = 1.000 at a 0.5 probability threshold. Thus, this model did not identify the PsA participants at that threshold. With only five PsA subjects, both performance and feature importance are highly uncertain; this is not a validated diagnostic classifier.

Results: `results/matched_reanalysis/arthritis_rf/` (predictions, performance summary, feature importance, and report). Figures: `figures/matched_reanalysis/arthritis_rf/`.

## Preserved paper-aligned analysis

The separate `results/paper_aligned/` and `figures/paper_aligned/` directories are retained. They use their own documented exploratory methods and should not be confused with the matched Phase 2/3 outputs above.
