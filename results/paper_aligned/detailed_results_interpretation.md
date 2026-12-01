# Detailed interpretation: paper-aligned TettAJ_2016 analysis

This report explains the outputs in `results/paper_aligned/`. It is a **partial methodological reproduction**, not an exact reproduction of Tett et al.: this project currently uses the Phase 1 filtered 71-taxon table and does not exclude the four recent-antibiotic subjects used in the paper's diversity/biomarker/RF analyses.

## Cohort and scope

- 89 curatedMetagenomicData samples from 28 people with psoriasis.
- 21 Pso-only and 7 Pso+Arthritis subjects.
- The `control`/unaffected skin samples are **non-lesional skin from psoriasis patients**, not healthy controls.
- Consequently, this cohort can assess lesion-associated differences and whether arthritis may modify them; it cannot provide a healthy-vs-disease comparison or a pure-arthritis group.

## 1. Alpha diversity

Alpha diversity is summarized per sample and then averaged within subject × body site × lesion status. Paired Wilcoxon tests compare lesion states among subjects with both states at the same site.

| Site | Matched subjects | Richness median: unaffected → lesion | Paired p (BH) | Gini-Simpson median: unaffected → lesion | Paired p (BH) |
|------|-----------------:|--------------------------------------:|--------------:|------------------------------------------:|--------------:|
| Ear | 5 | 14 → 17 | 0.892 (0.892) | 0.502 → 0.653 | 0.787 (0.892) |
| Elbow | 8 | 23 → 8 | 0.107 (0.429) | 0.687 → 0.620 | 0.234 (0.468) |

There is no significant alpha-diversity difference in this filtered-table, subject-paired analysis. The elbow richness medians differ, but the sample is small and the difference does not survive correction across the four tests. The paper reported lower richness in lesional ears (p=0.008); our result does **not** reproduce that finding. The 71-taxon filter, available sample subset, and antibiotic handling differ from the paper, so this is not a direct replication.

## 2. Beta diversity: intra-patient vs inter-patient

For each subject, the script calculates a mean Bray-Curtis distance among that subject's samples (intra-patient) and a mean distance from that subject's samples to samples from other subjects (inter-patient). The plotted boxes show the median and Q1-Q3; points are subject-level means.

| Site grouping | Subjects with both summaries | Median intra | Median inter | Paired p (BH) |
|---------------|-----------------------------:|-------------:|-------------:|--------------:|
| All sites | 26 | 0.624 | 0.763 | 4.83e-5 (7.25e-5) |
| Ear | 22 | 0.385 | 0.661 | 4.30e-5 (7.25e-5) |
| Elbow | 16 | 0.549 | 0.793 | 0.0105 (0.0105) |

The descriptive pattern is clear: samples from the same person are more similar than samples from different people, especially for ear samples. This matches the paper's emphasis on strong subject individuality. **Caution:** inter-patient means share pairwise distances across subjects, so the paired Wilcoxon p-values are exploratory and may be too optimistic. The boxplot pattern is more defensible than treating every pairwise distance as independent.

## 3. Random Forest: ear lesion-status discrimination

The classifier predicts lesional vs non-lesional status using ear samples and leave-one-subject-out validation: all samples from one person are held out together. This prevents direct subject leakage between training and test folds.

- Out-of-subject AUC: **0.602** — weak discrimination, only modestly above chance.
- Top permutation-importance taxa in this run: *Corynebacterium pseudogenitalium*, *Staphylococcus capitis*, *S. aureus*, *Cutibacterium acnes*, and *C. granulosum*.
- Importance is a property of this fitted classifier, **not** evidence that each taxon is significantly different in abundance. Correlated taxa can substitute for one another, and importance rankings can be unstable in a small cohort.

### Why does this RF differ from the paper?

The rankings and AUC are not a like-for-like comparison:

1. **Feature set:** this run uses 71 taxa after a prevalence/abundance filter. The paper profiled its broader taxonomic feature set and used an embedded feature-selection procedure.
2. **Validation:** this run uses leave-one-subject-out validation to keep each participant's samples together. The paper reports repeated 10-fold cross-validation (20 repeats).
3. **Importance:** this run averages permutation importance across LOSO fits. The paper ranked features with its RF feature-selection/importance procedure.
4. **Sample handling:** this run uses the 89 CMS profiles and does not apply the paper's recent-antibiotic exclusion. The paper's relevant RF analyses excluded antibiotic-exposed participants and used its specified 50k-read rarefied set.
5. **Task:** this run classifies ear lesion status; AUCs depend on the exact site, features, exclusions, and validation scheme.

The paper reports modest discrimination for all diseased vs unaffected samples (AUC around 0.63); our ear-only LOSO estimate (0.602) is in a similar weak range, but should not be presented as a direct replication. To compare more directly, we would need to reproduce the paper's feature set, exclusions, rarefaction/preprocessing, RF feature selection, and CV scheme.

## 4. Arthritis modification of lesion-associated shifts

The added interaction analysis first computes, for each subject with a lesional and non-lesional sample at the same site, a CLR difference per taxon:

`delta_CLR = mean(CLR lesional) - mean(CLR non-lesional)`

It then compares `delta_CLR` between Pso-only and Pso+Arthritis subjects. The estimated interaction effect is:

`mean(delta_CLR in Pso+Arthritis) - mean(delta_CLR in Pso-only)`

This is an observational effect-modification test, not a causal estimate.

- Ear: only **3 Pso-only and 2 Pso+Arthritis** complete site-matched pairs; 71 taxon tests were possible, but none passed BH/FDR < 0.05.
- Elbow: **7 Pso-only and 1 Pso+Arthritis** complete pairs. The script does not calculate between-group p-values when either group has fewer than two pairs; elbow estimates are descriptive only.

This is severely underpowered for an arthritis interaction. A null result here does not rule out a PsA-associated microbiome effect.

## What to take forward

1. The strongest paper-aligned observation is **within-person similarity**: intra-patient Bray-Curtis distances are lower than inter-patient distances.
2. Alpha diversity and RF ear classification are weak/non-significant in this filtered, small dataset.
3. No subject-level differential-abundance or arthritis-interaction taxa passed FDR < 0.05 in the current analysis.
4. Do not interpret the earlier exploratory sample-level differential-abundance hits as validated: they treated repeated samples as independent and were superseded by subject-level analysis.
5. For closer paper replication, next use the complete taxonomic profile (not only 71 filtered taxa), apply the paper's antibiotic exclusions and sequencing-depth handling, and reproduce its RF feature selection/CV. For reliable PsA-specific effects, a larger independent PsA cohort is needed.
