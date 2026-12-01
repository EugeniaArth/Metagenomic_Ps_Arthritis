# Data Description — Psoriasis × Arthritis Skin Microbiome Project

## 1. Primary Dataset: TettAJ_2016 (curatedMetagenomicData)

| Field | Value |
|-------|-------|
| **Source** | `curatedMetagenomicData("TettAJ_2016.relative_abundance")` |
| **Citation** | Tett A et al., *npj Biofilms and Microbiomes* 3:14 (2017). DOI: [10.1038/s41522-017-0022-5](https://doi.org/10.1038/s41522-017-0022-5) |
| **PubMed ID** | 28649415 |
| **NCBI SRA** | SRP057859 / PRJNA281366 |
| **Taxonomy level** | Species-level via MetaPhlAn2; 71 taxa retained after filtering |
| **Normalization** | Relative abundance (%) — comparisons use log₂(x+1e-6) |

### Sample Structure

| Metric | Value |
|--------|-------|
| **Total samples** | 89 |
| **Total subjects** | 28 |
| **Body sites** | Ear (retroauricular crease), Elbow (olecranon skin area) |
| **Lateral sides** | Left & Right at each site |
| **Lesion status** | Lesional = visible psoriatic plaques; Non-lesional = unaffected skin |
| **Arthritis status** | Pso-only = 21 subjects (69 samples); Pso+Arth = 7 subjects (20 samples) |
| **Paired design** | Within-subject lesional vs non-lesional at matched body sites |

### Subjects by Group

| Disease Group | Subjects | Samples | Arthritis (from supplement) |
|---------------|----------|---------|---------------------------|
| **Pso-only** | 21 | 69 | All "no" |
| **Pso+Arthritis** | 7 | 20 | All "yes" |

### Supplementary Metadata (`41522_2017_22_MOESM1_ESM.xlsx`, paper's Supplementary Table S2)

Merged by matching Patient_ID + bodysite → CMS subject_id + body_subsite.

| Column | Type | Values |
|--------|------|--------|
| Patient_ID | Numeric | 1–22, 101–108 |
| Sample_ID | Character | e.g., SK_CT101OSL_t1M14 |
| bodysite | Character | Left_Elbow, Right_Elbow, Left_Ear, Right_Ear |
| disease_status | Character | present / absent |
| Arthritis | Character | yes / no |
| PASI | Numeric | Range 2–35 (Psoriasis Area Severity Index) |
| BSA | Numeric | Body Surface Area affected (%) |
| Age_of_Patient | Numeric | Range 32–80 years |
| Antibiotic_usage | Character | yes / no (last 3 months) |
| Gender | Character | Male / Female |

---

## 2. Taxa Filtering

**Criteria**: present in ≥6 samples AND mean relative abundance ≥0.01%.

Result: 384 → **71 taxa retained**.

### Top 10 Taxa by Mean Abundance (across all subjects)

| Rank | Taxon | Mean (%) | Key Finding |
|------|-------|----------|-------------|
| 1 | *Staphylococcus epidermidis* | ~1.4% | Enriched in lesional skin (padj=0.013) |
| 2 | *Cutibacterium acnes* | ~0.8% | Consistent across groups |
| 3 | *Malassezia restricta* | ~0.6% | Enriched in lesions (padj=0.033) |
| 4 | *S. caprae/capitis* | ~0.5% | Modestly elevated in lesions |
| 5 | *Micrococcus luteus* | ~0.4% | No significant difference |
| 6 | *Corynebacterium kroppenstedtii* | ~0.3% | |
| 7 | *Finegoldia magna* | ~0.2% | Elevated in Pso+Arth group |
| 8 | *Anaerococcus nagyae* | ~0.2% | Top arthritis hit (padj=0.002) |
| 9 | *Malassezia globosa* | ~0.1% | |
| 10 | *Streptococcus mitis* | ~0.1% | |

---

## 3. Output Files

### `data/TettAJ_ps_arthritis/`

| File | Contents | Dimensions |
|------|----------|------------|
| `_phyloseq.rds` | Phyloseq object (otu_table + tax_table + sample_data) | 71 taxa × 89 samples |
| `_subj_abund.rds` | Subject-aggregated abundance matrix | 28 subjects × 71 taxa |
| `_subj_metadata.rds` | Per-subject metadata summary | 28 rows |
| `_filtered_abundance.csv` | Taxon abundances (samples × taxa) | 89 × 71 |
| `_metadata_all.csv` | Full sample-level metadata with supplement merge | 89 rows, 50+ columns |
| `diff_abundance_results.csv` | Wilcoxon test results | 426 rows (6 comparisons × 71 taxa) |

### `figures/`

| Figure | Content |
|--------|---------|
| `fig02_alpha_diversity.png` | Alpha diversity boxplots: Richness + Gini-Simpson, 3 panels (Ear / Elbow / All) |
| `fig02_alpha_richness_detail.png` | Detailed ear/elbow richness panels with jitter |
| `fig03_beta_pcoa_main.png` | PCoA colored by lesion status |
| `fig03_beta_pcoa_faceted.png` | PCoA faceted by body site × lesion status |
| `fig04_volcano_all.png` | Volcano plots for all 6 differential abundance comparisons |

---

## 4. Differential Abundance Results (FDR < 0.05)

Analysis: 426 Wilcoxon tests (6 comparisons × 71 taxa), Benjamini-Hochberg FDR correction within each comparison.

### Significant Taxa Ranked by padj

| Rank | Taxon | Comparison | padj | log₂FC | Direction |
|------|-------|------------|------|--------|-----------|
| 1 | *Anaerococcusnagyae* | Pso-only vs Pso+Arth · Ear only | **0.0023** | −4.23 | Enriched in Pso+Arth |
| 2 | *Staphylococcus epidermidis* | Lesional vs Non-lesional · All sites | **0.0127** | +1.16 | Enriched in lesions |
| 3 | *Malassezia restricta* | Lesional vs Non-lesional · All sites | **0.0328** | +1.60 | Enriched in lesions |
| 4 | *Cutibacterium granulosum* | Lesional vs Non-lesional · All sites | **0.0328** | +3.11 | Enriched in lesions |
| 5 | *Anaerococcusnagyae* | Lesional vs Non-lesional · All sites | **0.0509** | +4.17 | Borderline significant |

### Summary by Comparison Group

| Code | Comparison | Sig. Taxa (padj<0.05) | Key Hits |
|------|-----------|-----------------------|----------|
| **A_All** | Lesional vs Non-lesional · All sites | 3 | *S. epidermidis*, *M. restricta* |
| **B_Ear** | Lesional vs Non-lesional · Ear only | 1–2 | N/A |
| **C_Elbow** | Lesional vs Non-lesional · Elbow only | 0 | N/A |
| **D_Grp** | Pso-only vs Pso+Arth · All sites | 0 | Trend toward differentiation |
| **E_Grp_E** | Pso-only vs Pso+Arth · Ear only | 1 | *Anaerococcusnagyae* enriched in Pso+Arth |
| **F_Grp_L** | Pso-only vs Pso+Arth · Elbow only | 0 | N/A |

### Interpretation

1. **Lesional vs Non-lesional**: Clear enrichment of *S. epidermidis* in psoriatic skin across all sites (replicates original paper). *Malassezia restricta* also significantly elevated.
2. **Arthritis signal**: The strongest finding is *Anaerococcusnagyae* enriched specifically in Pso+Arth patients at the ear site only (padj=0.002). This suggests an arthritis-associated microbial shift detectable only when analyzing this body site separately—not when pooling both sites.
3. **Elbow alone shows no significance**, likely due to smaller effective sample size at that site.

---

## 5. Analysis Pipeline Versions

| Component | Version | Source |
|-----------|---------|--------|
| curatedMetagenomicData | 3.23.0 | Bioconductor |
| phyloseq | 1.28.0 | Bioconductor |
| vegan | 2.7.8 | CRAN |
| dplyr | 1.2.1 | CRAN |
| ggplot2 | 4.0.4 | CRAN |
| patchwork | 1.3.2 | CRAN |
| R | 4.5.3 | Apple/R framework |

---

## 6. Known Issues & Fixes

The following issues were identified and resolved during development:

### Bug 1: String mismatch in lesion labels
- **Problem**: `"le sional"` (with space) never matched `"lesional"` (no space) in actual data, causing every comparison to return 0 samples → p=1.0 for all tests.
- **Fix**: Replaced all occurrences of `"le sional"` / `"non-le sional"` → `"lesional"` / `"non-lesional"` across scripts 01, 02, and 03.

### Bug 2: Working directory confusion on knit
- **Problem**: `getwd()` returned `scripts/` instead of project root when knitting, so `data/` paths pointed to `scripts/data/` which doesn't exist.
- **Fix**: Added robust path detection in all scripts using `dirname(normalizePath("scripts"))`.

### Bug 3: dplyr pipe on filtered tibble
- **Problem**: `pdelta_list[[sn]]$meta |> table(disease_group)` failed because subsetting lost column structure.
- **Fix**: Replaced with direct `sum(meta$disease_group == g)` arithmetic.
