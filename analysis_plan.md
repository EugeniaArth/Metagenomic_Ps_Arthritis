# Analysis Plan: Psoriasis ↔ Arthritis Microbial Signatures

## Problem Statement

Different inflammatory diseases produce overlapping dysbiotic signatures in the
microbiome, making them hard to distinguish. **Goal: identify disease-specific
markers that persist even when another disease is present.**

Starting case: **Psoriasis (Pso)** + **Psoriatic Arthritis (PsA)**.

---

## 1. Current State

### What exists (working but incomplete):
| Section | Content | Gap |
|---------|---------|-----|
| Data loading | `curatedMetagenomicData`, MetaPhlAn2 table, metadata | ✅ Working |
| Sample/site distribution | bar charts per site, per subject | ✅ Done |
| Disease groups | Pso-only vs Pso+Arthritis counts | ✅ Done |
| Lesional/non-lesional paired design | summary tables | ✅ Done |
| Demographics | age boxplot, sex ratio | ✅ Done |
| **Alpha diversity** | — | ❌ Missing |
| **Beta diversity** | — | ❌ Missing |
| **Lesional vs non-lesional differential abundance** | — | ❌ Missing |
| **Strain-level analysis** | — | ❌ Missing |
| **Multi-label classification** | — | ❌ Missing |
| **Shared vs specific decomposition** | — | ❌ Missing |

### Dataset recap (Tett AJ et al., 2017, npj Biofilms Microbiomes):
- **N = 28 patients** plaque psoriasis, recruited Italy
- **Body sites:** olecranon (elbow) + retroauricular crease (ear), left & right
- **97 samples**, Illumina HiSeq 2x100 bp, MetaPhlAn2 species-level profiles
- **Disease:** 48 lesional, 49 non-lesional
- **Arthritis:** 12 patients have psoriatic arthritis, 16 do not (Table 1)
- **PASI:** range 2–35, mean 8.6; excluded 4 patients who had antibiotics in last 3 months for alpha/beta/diversity analyses
- **Study_condition:** `psoriasis` (lesional) vs `control` (non-lesional/unaffected)
- **Subject IDs** → `SK_CT10X...` mapped via Supplementary Table S2

### Key constraint:
There is **no pure arthritis-only group**. We cannot do a true 4-way design
(Healthy / Pso-only / PsA-only / Both). Instead we work with a **nested/comorbid** design:

```
Patient cohort (n=28):
├── Psoriasis-only    (arthritis=no)   → "Pso group"
├── Psoriasis+Arthritis (arthritis=yes) → "Comorbid group"
└── Healthy controls  (external, e.g., OhJ_2014 skin sites)
```

Within each patient, every one has **paired** lesional and non-lesional sites
at ear and elbow. This paired structure is our main analytical advantage.

---

## 2. Proposed Analysis Pipeline

### Phase 1 — Quality Check & Data Wrangling
**Objective:** clean, integrate metadata, prepare analyzable objects.

| # | Task | Detail |
|---|------|--------|
| 1.1 | Load curatedMetagenomicData | Species-level relative abundances (MetaPhlAn2) |
| 1.2 | Merge supplementary metadata | Arthritis status, PASI, antibiotic use, sex, age from MOESM1 |
| 1.3 | Create subject-level labels | Derive `disease_group`: *Pso-only*, *Pso+Arthritis*, and later *HC* |
| 1.4 | Create combined labels | `lesion_x_site_x_group` combinations (see §3 below) |
| 1.5 | Exclude antibiotic-exposed subjects | For diversity analyses (per paper Methods) |
| 1.6 | Filter low-abundance taxa | Keep taxa present in >5% of samples or mean >0.01% |

**New outputs:** `meta_clean`, `abund_clean`, merged metadata sheet.

---

### Phase 2 — Exploration & Descriptive Statistics
**Objective:** verify distributions, check confounders, replicate paper's key results.

| # | Analysis | Figure/Table | Statistical test |
|---|----------|--------------|------------------|
| 2.1 | **Alpha diversity** per group | Boxplots of Gini-Simpson index + species richness, facet by lesion × site | Welch t-test (ear); Wilcoxon (elbow); pairwise comparisons |
| 2.2 | **Beta diversity** | PCoA of Bray-Curtis distances, colored by group, shaped by lesion, faceted by site | PERMANOVA (adonis2) with lesion, group, site, and their interactions |
| 2.3 | **Composition overview** | Stacked bar: top-10 genera, grouped by lesion × group | Visual |
| 2.4 | **Confounder checks** | Age vs diversity (correlation); Sex ratios across groups; PASI vs diversity | Spearman ρ; χ² |

**Why:** establish baseline, confirm reproducibility of the paper's finding that
richness decreases in lesional ear (p=0.008), assess if arthritis modifies this.

---

### Phase 3 — Lesional vs Non-Lesional Differential Abundance
**This is the core of your request.** Three separate analyses, as boxplots.

#### Design matrix:

```
Group A: All sites pooled
  • Pso-only  lesional   (n ~ ~12 subjects, ~20 samples)
  • Pso-only  non-lesional (n ~ ~12 subjects, ~20 samples)
  
Group B: Ear only
  • Pso-only  lesional ear
  • Pso-only  non-lesional ear
  
Group C: Elbow only
  • Pso-only  lesional elbow
  • Pso-only  non-lesional elbow
```

For each group, also compare **comorbid** vs **pso-only**:

```
Group D: All sites (Pso-only vs Comorbid)
  • Pso-only      (all sites)
  • Pso+Arthritis (all sites)

Group E: Ear (Pso-only vs Comorbid)
Group F: Elbow (Pso-only vs Comorbid)
```

#### Statistical approach:
- **Paired tests:** Within-subject comparison (lesional − non-lesional Δ).
  Use paired Wilcoxon signed-rank test, or linear mixed models (`lme4`)
  with random intercept per subject.
- **Unpaired tests:** Between-group comparisons at each site.
  Wilcoxon rank-sum, or DESeq2-style negative binomial on count data.
- **Multiple testing correction:** Benjamini-Hochberg FDR < 0.05.

#### Taxa to highlight (from paper):
- **Staphylococcus epidermidis** — enriched in lesions
- **Staphylococcus caprae/capitis** — potentially decreased
- **Propionibacterium (Cutibacterium) acnes**
- **Micrococcus luteus**
- **Malassezia** spp. (eukaryotic)
- **S. aureus** — pathobiont

#### Plots for each group (boxplots as requested):
1. Alpha diversity (Gini-Simpson) — boxplot by group
2. Top 5–10 differential taxa — boxplots with jitter overlay
3. Heatmap of all significant taxa (FDR < 0.05) with log₂ fold-changes

---

### Phase 4 — Multi-Label Classification Framework
**Objective:** train classifiers that predict multiple conditions independently.

#### 4A. Two-label setup:
Labels: `(has_psoriasis_skin Lesion vs NonLesion)` × `(has_arthritis yes/no)`

Four classes (subject-level aggregated to avoid pseudo-replication):
1. Pso-only lesional
2. Pso-only non-lesional
3. Pso+Arthritis lesional
4. Pso+Arthritis non-lesional

**Models:**
- Random Forest (rf) — feature importance
- Elastic Net logistic regression (multi-class / one-vs-rest)
- Compare against single-label baselines: Pso vs HC, Pso vs Pso+Arth

#### 4B. Shared vs disease-specific signal:
Train classifier on **Pso-only data only** (lesion discrimination), then test
generalization to **comorbid subjects**:
- Does the "psoriasis skin signature" still work in comorbid patients?
- Are there features that improve prediction only in the comorbid group?

**Metrics:** AUC-ROC, balanced accuracy, PR-AUC for each label.

---

### Phase 5 — Decompose Signature: Shared vs Specific vs Interaction
**Objective:** formal decomposition matching the README vision.

#### Model:
```
Y = μ + α_shared + β_pso_specific + γ_arthritis_specific + δ_interaction + ε
```

where Y = CLR-transformed abundance of each taxon.

- **α_shared:** effect present in any diseased skin (lesional), regardless of arthritis
- **β_pso_specific:** lesional vs non-lesional within Pso-only subjects
- **γ_arthritis_specific:** difference between comorbid and pso-only (at non-lesional sites,
  controlling for host effects)
- **δ_interaction:** non-additive — does arthritis change the magnitude/direction
  of the lesional response compared to Pso-only?

#### Implementation options:
1. **Linear model** (edgeR/DESeq2-like): `~ group * lesion` with contrast decomposition
2. **NMF:** Non-negative matrix factorization with constraints on shared basis vectors
3. **Sparse CCA:** correlate community structure with multi-label phenotype

#### Output:
- Venn diagram of significant taxa across components
- Network plot of taxa edges that differ between shared and specific components

---

### Phase 6 — Strain-Level Analysis (bonus, future)
The paper used SPAdes + MetaMLST for strain typing of *S. epidermidis* and
*P. acnes*. Not directly reproducible from MetaPhlAn2 table alone, but we can:
- Re-assemble from FASTQ (if available from NCBI SRP057859)
- Track MLST Sequence Types across lesion/group
- Functional profiling of strains with PanPhlAn

---

### Phase 7 — External Validation (future, scaling beyond this pair)
As described in README: AD↔AD+AllergicRhinitis, CDI↔CD, IBD↔BD etc.

---

## 3. Figure Inventory (target publication-ready)

| Fig | Description | Type | Priority |
|-----|-------------|------|----------|
| **Fig 1** | Study design, patient flow chart, metadata overview | Flowchart + table | ★★★ |
| **Fig 2** | Alpha diversity: Gini-Simpson boxplots, facets = (all sites / ear / elbow), panels = lesion comparison AND group comparison | Boxplots × 6 panels | ★★★ |
| **Fig 3** | Beta diversity PCoA: Bray-Curtis, colored by lesion, shaped by arthritis status, faceted by site | PCoA × 3 panels | ★★★ |
| **Fig 4** | Differential abundance: volcano plots + taxon boxplots for each of 6 groups (A–F from Phase 3) | Volcano + boxplots × 6 panels | ★★★ |
| **Fig 5** | Top discriminative taxa heatmaps: clustered heatmap of significant features | Heatmap | ★★☆ |
| **Fig 6** | Multi-label classification performance: confusion matrices / ROC curves | ROC + accuracy bars | ★★☆ |
| **Fig 7** | Signature decomposition: Venn diagram / UpSet plot of shared vs specific taxa | Venn/UpSet | ★★☆ |
| **Fig 8** | Interaction component: taxa where arthritis modifies the lesion effect (significantly different Δ lesion-comorbid vs Δ lesion-Pso-only) | Slope plot / interaction plot | ★★☆ |
| **Supp Fig 1** | Composition overview (top genera stacked bars) | Stacked bar | ★☆☆ |
| **Supp Fig 2** | Confounder checks: age/PASI correlation with diversity | Scatter | ★☆☆ |
| **Supp Fig 3** | PERMANOVA result table | Table | ★☆☆ |
| **Supp Table 1** | Metadata after cleaning | Table | ★★★ |
| **Supp Table 2** | Full differential abundance results (taxa, logFC, FDR, p-val) | Table | ★★★ |

---

## 4. Files to Create

```
Metagenomic_Ps_Arthritis/
├── README.md                  ← updated
├── analysis_plan.md           ← THIS FILE
├── TettAJ_analysis.Rmd        ← existing (sections 1–5, keep as base)
│
├── data/
│   ├── meta_merged.csv        ← clean, merged metadata
│   ├── abund_filtered.csv     ← filtered abundance matrix
│   └── subject_agg.RDS        ← subject-level averaged data
│
├── figures/
│   ├── fig01_study_design.png
│   ├── fig02_alpha_diversity.png
│   ├── fig03_beta_diversity.png
│   ├── fig04_diff_abundance_volcano.png
│   ├── fig04_taxon_boxplots.png
│   ├── fig05_heatmap.png
│   ├── fig06_classification.png
│   ├── fig07_signature_decomposition.png
│   └── supp_*
│
├── scripts/
│   ├── 01_load_and_clean.R       ← Phase 1
│   ├── 02_alpha_beta_diversity.R  ← Phase 2
│   ├── 03_differential_abundance.R← Phase 3
│   ├── 04_multi_label_class.R     ← Phase 4
│   ├── 05_signature_decompose.R   ← Phase 5
│   └── 06_figures.R               ← assemble all publication figures
│
└── results/
    ├── diff_abundance_table.csv   ← all 6 group comparisons
    ├── class_perf.csv             ← classification metrics
    └── signature_decomp.csv       ← shared/specific/interaction taxon lists
```

---

## 5. Order of Execution (recommended)

1. **Phase 1** — load + merge metadata (1–2 hours)
2. **Phase 2** — alpha + beta diversity (2–3 hours)
3. **Phase 3** — differential abundance, all 6 group comparisons (3–4 hours)
4. **Phase 4** — multi-label classification (2–3 hours)
5. **Phase 5** — signature decomposition (2–3 hours)
6. **Phase 6–7** — strain level + external validation (future iterations)

Total: ~12–15 hours of focused analysis work, producing a coherent story.

---

## 6. Immediate Next Step

Shall I start implementing **Phase 1 (load + merge metadata)** as an R script?
Specifically:
- Write `scripts/01_load_and_clean.R`
- Merge `curatedMetagenomicData` abundance + metadata with MOESM1_esm arthritis/status info
- Create derived columns: `disease_group`, `lesion_site`, etc.
- Save cleaned data to `data/meta_merged.csv`

Or would you prefer a different starting point?
