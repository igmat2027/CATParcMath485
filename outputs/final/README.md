# CATParc paper materials

The reference is Yang, Ren, Zhou, Jia and Jernigan, *Model-Free Inference for Characterizing Protein Mutations through a Coevolutionary Lens*, [arXiv 2601.15566v1](https://arxiv.org/abs/2601.15566v1). Sections 4.1 and 5.2 here use alternative families. Section 5.1 covers six methods from Table 1. The ESM2 selection analysis and [sequence separation study](separation/README.md) are separate extensions.

## Inventory

Paths below are relative to `outputs/final/`. Each figure has a vector PDF and a 400 dpi PNG with the same stem. Tables with a TeX version are standalone tabular fragments for use inside a table environment. Use a small font or scale to the available line width. The CSVs retain precision beyond the typeset tables.

| Material | Files | What to use |
|---|---|---|
| Paper text | [Simulation results](section4.md) · [Contact results and captions](results.md) · [Methods](methods.md) | Findings, interpretation and reproducibility |
| Section 4 | [Mean AUC](tables/section4_auc.csv) · [TeX](tables/section4_auc.tex) · [Rejection rates](tables/section4_rates.csv) · [TeX](tables/section4_rates.tex) | PF01430 and PF02115 Cases 5–8. I and P denote Type I error and nominal power |
| Section 4 detail | [Summary](tables/section4_metrics.csv) · [Replicates](tables/section4_replicates.csv) | Means, medians, sample SDs, area under median ROC, seeds, denominators and times |
| Section 4 ROC | [PF01430](figures/section4_PF01430_roc.pdf) · [PF02115](figures/section4_PF02115_roc.pdf) | Four panels per family |
| Historical PF00502 simulations | [Mean AUC](tables/section4_historical.csv) · [TeX](tables/section4_historical.tex) · [ROC](figures/section4_PF00502_roc.pdf) | Supplement only. Different designs and sample sizes |
| Section 5.1 | [AUC](tables/section51_auc.csv) · [TeX](tables/section51_auc.tex) · [ROC](figures/section51_roc.pdf) | Six families including PF13560 |
| Section 5.1 detail | [Metrics](tables/section51_metrics.csv) · [ROC coordinates](tables/section51_roc.csv) | Coverage, contacts, paper AUC, signed differences, matched subsets and times |
| ESM2 extension | [Table](tables/esm2_extension.csv) · [TeX](tables/esm2_extension.tex) · [Figure](figures/esm2_extension.pdf) | First, median, oracle, quartiles, row IDs, coverage and common-pair sensitivity |
| Section 5.2 | [Top ten in TeX](tables/section52_top.tex) · [Heatmap](figures/section52_heatmap.pdf) · [Sankey](figures/section52_sankey.pdf) | PF00502 positions 82 and 102 |
| Section 5.2 detail | [Candidates](section52/eligible_contacts.csv) · [Audit](section52/audit.csv) · [All cells](section52/associations.csv) · [Group norms](section52/groups.csv) | Ranked contact set, validation, marginal and joint counts, signs, adjusted p-values and display flags |
| Matrices and provenance | [Z](section52/self_normalized.csv) · [Raw correlations](section52/rho.csv) · [Residuals](section52/pair_residuals.rds) · [Original runner](provenance/extended_before_queue_change.py) | One row per amino acid at 82 and one column per amino acid at 102 |
| Integrity | [Main checksums](SHA256SUMS) · [Separation checksums](separation/SHA256SUMS) | [Verify the two bundles](../../notes/reproduction.md#saved-results) independently before regeneration. |

The [joined contact scores](../extended/interim/contact/) allow inspection of individual pairs and ESM2 sequence selection. The tables listed above contain the complete study results. Read the [reproduction guide](../../notes/reproduction.md) before regenerating reports. The full working caches are excluded from Git.
