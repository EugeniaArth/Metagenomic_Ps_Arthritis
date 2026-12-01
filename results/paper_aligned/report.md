# Paper-aligned TettAJ_2016 analysis

## Data and limitations
- 89 CMS samples, 28 psoriasis subjects; 21 Pso-only and 7 Pso+Arthritis.
- Uses the Phase 1 filtered 71-taxon table, so richness is within the filtered table, not the full MetaPhlAn feature set in the original paper.
- Unaffected skin from psoriasis patients is the control; this is not a healthy-control cohort.
- Recent antibiotic-exposed subjects were not excluded here; consider a sensitivity analysis if metadata allow.

## Alpha diversity
- Paired Wilcoxon results are in `alpha_diversity_paired_tests.csv`; matched counts: ear 5, elbow 8 subjects.
- Plot: `figures/paper_aligned/alpha_diversity_paired.png`.

## Beta diversity
- Bray-Curtis intra/inter comparisons use one subject-level mean distance per patient and type, avoiding treating every pairwise distance as independent.
- Tests and distance summaries: `beta_intra_inter_tests.csv` and `beta_intra_inter_subject_means.csv`.
- Plot: `figures/paper_aligned/beta_intra_vs_inter.png` (boxplots show median and Q1-Q3, with patient-level points).

## Taxonomic discrimination
- Ear lesion-status classifier used leave-one-subject-out validation; out-of-subject AUC = 0.630. This is exploratory with only 28 subjects.
- Predictions and feature importance: `rf_ear_loso_predictions.csv`, `rf_ear_feature_importance.csv`.
- Plots: `rf_ear_feature_importance.png` and `rf_ear_paired_taxa_scatter.png`; plot labels use species names only.

## Arthritis effect modification
- This cohort has only 7 PsA subjects. Same-site complete paired subjects: ear 3 Pso-only / 2 PsA; elbow 7 Pso-only / 1 PsA.
- The site-specific interaction is descriptive/low-powered; the elbow between-group interaction test is not run with only one PsA pair.

