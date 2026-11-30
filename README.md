# When diseases mask each other: disentangling overlapping microbiome signatures

Different diseases can produce surprisingly similar shifts in the microbiome, making their microbial signatures difficult to distinguish. Crohn's disease and colorectal cancer share dysbiotic features — but their biology is different. The goal is to build a model that recognises **disease-specific microbial signatures even when another disease is present.**

This project starts with a focused case: **Psoriasis** and **Psoriatic Arthritis**.

---

## Dataset: TettAJ_2016

| | Count |
|---|:-----:|
| **Psoriasis only** | 21 subjects (69 samples) |
| **Psoriasis + Arthritis** (comorbid) | 7 subjects (19 samples) |
| Body site | Skin (ear + elbow, left + right) |
| Sequencing | Illumina HiSeq, MetaPhlAn3 profiles |
| Source | [curatedMetagenomicData](https://waldronlab.io/curatedMetagenomicData/) |

> ⚠️ **Subject-level**, not sample-level. Each subject contributes multiple skin
> sites — these are averaged per subject before modelling to avoid
> pseudo-replication.

---

## Question

Does arthritis comorbidity **mask or alter** the psoriasis skin microbiome
signature? Can we decompose the signal into:

1. **Shared component** — microbial changes common to psoriasis with or
   without arthritis
2. **Arthritis-specific component** — changes only seen in comorbid patients
3. **Interaction component** — non-additive effects when both diseases
   coexist

---

## Approach

```
Psoriasis-only (21) ────────→ microbiome profile
                                │
Psoriasis+Arthritis (7)  ──────→ microbiome profile


```
---

## Repository structure

```
.
├── Project.Rmd          # Main notebook: data inventory, comorbidity search,
│                        # subject averaging, feasibility
├── Project.html         # Knitted output
├── Project.md           # Quick-reference summary
└── data/                # (future) processed abundance tables, models
```

---

## References

- Tett AJ et al. (2016) *Nat Commun.* PMID: [28649415](https://pubmed.ncbi.nlm.nih.gov/28649415)
- curatedMetagenomicData: [waldronlab.io](https://waldronlab.io/curatedMetagenomicData/)