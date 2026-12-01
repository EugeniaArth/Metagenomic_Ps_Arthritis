# Exploratory Random Forest: Arthritis Status

## Design
- One mean abundance profile per participant, using non-lesional ear samples only.
- Leave-one-subject-out cross-validation; all samples from a participant are aggregated before model fitting.
- Cohort stratum: 22 subjects (17 Pso-only; 5 Pso+Arthritis), 71 taxa.
- Random Forest: 500 trees; mtry = 8.

## Out-of-subject performance
- AUC: 0.571; accuracy: 0.773; balanced accuracy: 0.5.
- Sensitivity: 0; specificity: 1.
- Only five PsA subjects are available in this stratum. Performance and feature rankings are highly uncertain and exploratory; external validation is required.
- Feature importance is descriptive, not evidence that a taxon is a validated biomarker.

Predictions, performance, and feature importance are in this directory.
