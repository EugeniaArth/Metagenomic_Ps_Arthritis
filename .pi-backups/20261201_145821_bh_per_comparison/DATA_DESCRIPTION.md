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

Each subject contributes distinct biological swabs from different sides/sites; these are not duplicate or technical replicates. A sample's lesion status and body subsite are recorded individually. Multiple swabs from one person are correlated, so the updated differential analysis aggregates them within the relevant subject/lesion/site stratum before testing.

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
| `diff_abundance_results.csv` | Combined subject-level Wilcoxon results | 639 rows (9 comparisons × 71 taxa) |
| `separate_analyses/diff_abundance_A_lesion_status.csv` | A-family: lesion-status comparisons | 213 rows |
| `separate_analyses/diff_abundance_B_arthritis_nonlesional.csv` | B-family: arthritis in non-lesional skin | 213 rows |
| `separate_analyses/diff_abundance_C_arthritis_lesional.csv` | C-family: arthritis in lesional skin | 213 rows |
| `arthritis_lesion_interaction_results.csv` | Difference in subject-level lesion CLR deltas by arthritis status, ear/elbow | 142 rows (71 taxa × 2 sites)

### `figures/`

| Figure | Content |
|--------|---------|
| `fig02_alpha_diversity.png` | Alpha diversity boxplots: Richness + Gini-Simpson, 3 panels (Ear / Elbow / All) |
| `fig02_alpha_richness_detail.png` | Detailed ear/elbow richness panels with jitter |
| `fig03_beta_pcoa_main.png` | PCoA colored by lesion status |
| `fig03_beta_pcoa_faceted.png` | PCoA faceted by body site × lesion status |
| `fig04_volcano_all.png` | Combined volcano overview for all 9 comparisons |
| `fig04A_lesion_status_volcano.png` | Separate volcano plot for family A (lesion status) |
| `fig04B_arthritis_nonlesional_volcano.png` | Separate volcano plot for family B (arthritis in non-lesional skin) |
| `fig04C_arthritis_lesional_volcano.png` | Separate volcano plot for family C (arthritis in lesional skin) |
| `fig05A_lesion_status_taxa.png` | Taxon boxplots for family A |
| `fig05B_arthritis_nonlesional_taxa.png` | Taxon boxplots for family B |
| `fig05C_arthritis_lesional_taxa.png` | Taxon boxplots for family C |
| `fig07_arthritis_lesion_interaction.png` | Difference in lesion-associated CLR change between Pso-only and Pso+Arthritis, by site |

---

## 4. Differential Abundance Results: Subject-Level Analysis

The current analysis averages distinct swabs within subjects for each comparison stratum, then runs 9 comparisons × 71 taxa = **639 tests**. Results are divided into three prespecified families, with Benjamini-Hochberg correction separately within each family: A) lesion status (A_All/B_Ear/C_Elbow), B) arthritis in non-lesional skin (D_Grp/E_Grp_E/F_Grp_L), and C) arthritis in lesional skin (G_Grp_Lesional/H_Grp_Lesional_E/I_Grp_Lesional_L). Lesional/non-lesional tests are paired by subject; disease-group tests compare independent subject-level profiles.

**Current result: no taxa pass FDR < 0.05 in any of the three families.** Earlier exploratory sample-level results showed apparent hits, but treated repeated samples from the same subject as independent; those results are superseded and should not be interpreted as confirmed findings.

### Comparisons and analysis units

| Code | Comparison | Analysis units | Design |
|------|------------|----------------|--------|
| A_All | Lesional vs non-lesional - all sites | 21 matched subjects | Paired |
| B_Ear | Lesional vs non-lesional - ear | 5 matched subjects | Paired |
| C_Elbow | Lesional vs non-lesional - elbow | 8 matched subjects | Paired |
| D_Grp | Pso-only vs Pso+Arthritis - all sites - non-lesional | 20 vs 5 subjects | Independent |
| E_Grp_E | Pso-only vs Pso+Arthritis - ear - non-lesional | 17 vs 5 subjects | Independent |
| F_Grp_L | Pso-only vs Pso+Arthritis - elbow - non-lesional | 9 vs 2 subjects | Independent |
| G_Grp_Lesional | Pso-only vs Pso+Arthritis - all sites - lesional | 17 vs 7 subjects | Independent |
| H_Grp_Lesional_E | Pso-only vs Pso+Arthritis - ear - lesional | 6 vs 3 subjects | Independent |
| I_Grp_Lesional_L | Pso-only vs Pso+Arthritis - elbow - lesional | 17 vs 5 subjects | Independent |

In the CSV, `is_paired=TRUE` means a paired within-subject lesion-status comparison; `FALSE` means independent disease groups. `analysis_unit` and `group_sizes` explicitly report the unit and the number of subject-level profiles used (for example, `Pso_only=17, Pso_Arthritis=5 subjects`). These are subjects after aggregation, not raw sample counts.

### Arthritis effect modification of the lesion signature

For each subject and body site with both lesion states, the script calculates a taxon-wise CLR change:

`delta_CLR = mean(CLR lesional samples) - mean(CLR non-lesional samples)`

It then estimates the arthritis interaction contrast:

`interaction_effect = mean(delta_CLR in Pso+Arthritis) - mean(delta_CLR in Pso-only)`

This is an **effect-modification / lesion-status-by-arthritis interaction analysis**, not a causal difference-in-differences estimate. CLR uses a 1e-6 pseudocount before centering log abundances within each sample. Between-group tests use Wilcoxon rank-sum per taxon/site with BH correction across tested taxon-site results.

| Site | Complete paired subjects: Pso-only | Pso+Arthritis | Testable taxa |
|------|-----------------------------------:|--------------:|--------------:|
| Ear | 3 | 2 | 71 |
| Elbow | 7 | 1 | 0 (not tested: fewer than 2 PsA subjects) |

No interaction test passed FDR < 0.05. The ear analysis is extremely low-powered (3 vs 2 subjects); elbow interaction p-values are unavailable because only one PsA subject has a complete within-site lesion pair. Interpret effects descriptively only.

The comorbid group is small, especially in site-specific analyses. No FDR-significant taxa is not evidence that there is no biological effect; power is limited.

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
