# Independent extension · Contact prediction by sequence separation

Start with [the paper text and suggested captions](results.md), [main LaTeX table](tables/main.tex) and [mean AUC figure](figures/mean_auc.pdf). This directory is independent of the original paper bundle. All paths below are relative to `outputs/final/separation/`.

## Inventory

Each table has a full-precision CSV and a formatted LaTeX fragment. The CSV contains additional numerical detail where space is limited in the printed version.

| Contents | CSV | LaTeX |
|---|---|---|
| Main table, equal-family means and class counts on common pairs | [main](tables/main.csv) | [main](tables/main.tex) |
| Family, bin, method, counts, AUC, matched CATParc and difference, common pairs | [detail_common](tables/detail_common.csv) | [detail_common](tables/detail_common.tex) |
| Same detail on each method's available pairs | [detail_available](tables/detail_available.csv) | [detail_available](tables/detail_available.tex) |
| Family AUC comparison, common pairs | [family_auc](tables/family_auc.csv) | [family_auc](tables/family_auc.tex) |
| Family CATParc advantages, common pairs | [family_differences](tables/family_differences.csv) | [family_differences](tables/family_differences.tex) |
| Family means and pooled raw-score AUCs, both sets | [mean_auc](tables/mean_auc.csv) | [mean_auc](tables/mean_auc.tex) |
| Mean and pooled CATParc differences, both sets | [catparc_differences](tables/catparc_differences.csv) | [catparc_differences](tables/catparc_differences.tex) |
| Structural group means, common pairs | [fold_auc](tables/fold_auc.csv) | [fold_auc](tables/fold_auc.tex) |
| Structural group differences, common pairs | [fold_differences](tables/fold_differences.csv) | [fold_differences](tables/fold_differences.tex) |
| Contact and noncontact counts on all and common pairs | [counts](tables/counts.csv) | [counts](tables/counts.tex) |
| Original columns, pairs changing bins and fixed ESM2 rows | [mapping](tables/mapping.csv) | [mapping](tables/mapping.tex) |
| Compressed minus original-coordinate AUC, affected families | [coordinate_sensitivity](tables/coordinate_sensitivity.csv) | [coordinate_sensitivity](tables/coordinate_sensitivity.tex) |
| Family means omitting sparse family–bin combinations | [sparse_sensitivity](tables/sparse_sensitivity.csv) | [sparse_sensitivity](tables/sparse_sensitivity.tex) |
| All-pair AUC split into same-bin and cross-bin comparisons | [decomposition](tables/decomposition.csv) | [decomposition](tables/decomposition.tex) |

Use `\usepackage{longtable}` and place the two detail tables and decomposition directly in a one-column document body. For other fragments use `\input{tables/main.tex}` inside a centered table float, replacing the path as appropriate. Scale wide tables to the available width with `graphicx` if needed. An example for a document in this directory follows.

```tex
\begin{table}[htbp]
\centering
\caption{Mean ROC AUC across six families on common residue pairs.}
\resizebox{\linewidth}{!}{\input{tables/main.tex}}
\par\smallskip
\footnotesize Pos. and Neg. count all contacts and noncontacts in the shared set.
ESM-O and ESM-F denote the fixed oracle and first eligible sequence.
$^{\dagger}$PF13560 has six medium-range contacts.
\end{table}
```

| Figure | Vector PDF | 400 dpi PNG |
|---|---|---|
| Mean AUC across four bins | [mean_auc](figures/mean_auc.pdf) | [mean_auc](figures/mean_auc.png) |
| Six family profiles | [family_auc](figures/family_auc.pdf) | [family_auc](figures/family_auc.png) |
| Long-range ROC curves by family | [long_range_roc](figures/long_range_roc.pdf) | [long_range_roc](figures/long_range_roc.png) |

## Reading the outputs

* **Coordinates.** We convert both zero-based reference distance indices to one-based TXT column IDs, then look up `packaged_i` for each endpoint in `outputs/contact/FAMILY/full/positions.csv`. The absolute difference of these original MSA positions defines the bin. The mapping preserves the six omitted PF01430 and three omitted PF02823 columns. No omitted column contributes a new pair. The supplied files do not identify a PDB chain or a native sequence with verified residue numbering. The result therefore measures separation in alignment positions. Gaps in the selected ESM2 rows affect score availability only.
* **Scores.** The methods are CATParc, L2, SUP, MI, PSICOV and ESM2. Oracle and first are two evaluations of ESM2. We use the saved Section 5.1 scores with larger values indicating stronger contact evidence. CATParc and L2 use (T − k)/√(2k) with the saved degrees of freedom k. SUP uses its original statistic, MI uses empirical mutual information including gaps, and PSICOV uses raw block scores without APC or sequence weighting. For ESM2 we use the stored float32 predictions from esm2_t33_650M_UR50D. The oracle maximized full-family AUC over rows with ≤1% gaps, breaking ties by first occurrence. Neither choice was optimized by separation. The reference labels are the supplied distances ≤4.5 Å.
* **Common** requires a finite score from all five alignment methods and both ESM2 rows. **Available** keeps each method's own eligible set. The latter preserves the original Section 5.1 method coverage. In each row `cat_same` is CATParc AUC on that method's pairs. The signed difference `delta` equals `cat_same` minus the listed method AUC. Positive values favor CATParc. On available ESM2 pairs, use the matched CATParc value to reproduce the difference.
* **Macro** averages family AUCs with equal weight. Structural group means use the two families in that group. **Pooled** combines raw scores before computing one ROC AUC per method and bin, allowing comparisons across families. No score transformation is added. Pair counts are totals. The decomposition instead partitions all contact–noncontact comparisons within a family. Its weights count comparisons, not pairs. Each positive–negative tie contributes half credit.
* **Support.** The analysis marks any cell with fewer than ten contacts or noncontacts as sparse (†), a descriptive warning threshold chosen for this extension. No cell lacks a class. A missing class would yield an undefined AUC. The only sparse original-coordinate stratum is PF13560 medium range. The summaries retain it for six-family comparability and indicate how many contributing families were sparse. The sensitivity table excludes that family from the medium bin for every method. Dagger markers on pooled results identify a sparse contributing family.

## Reproduction and validation

To inspect the saved results, [verify both checksum lists](../../../notes/reproduction.md#saved-results).
The Git checkout contains the tables, selected scores and audit. A rerun also
requires the Section 5.1 prediction databases and manifests excluded from Git.
Follow the [reproduction guide](../../../notes/reproduction.md#reports-and-checksums)
to prepare them. With the Python environment activated, run the following
from the repository root in a working copy.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="${TMPDIR:-/tmp}/catparc-mpl-$USER"
python outputs/final/separation/run.py
```

The original estimate was under 120 seconds. The final end-to-end analysis took **11.741 seconds** of wall time, including input validation, partitioning, AUC checks and rendering. This excludes development, writing and packaging. It required CPU only. No training, inference, simulation or refitting was performed.

[run.py](run.py) performs the analysis, [mapping.R](mapping.R) verifies the exact column mapping across all alignment rows in both directions, and [publication.py](publication.py) creates the tables and plots. The primary inputs are `data/SixProteinFamilies.rda`, `data/FAMILY.txt`, `data/distance_FAMILY.csv`, `outputs/contact/FAMILY/full/{positions,pairs}.csv`, `outputs/extended/interim/contact/FAMILY/pairs.csv`, `outputs/extended/full/contact/FAMILY/{mi.npz,psicov.npz,esm.sqlite}` and the CPU/GPU manifests there. The script reads SQLite in read-only mode and verifies both row choices against `outputs/final/tables/esm2_extension.csv`. The all-pair reference is `outputs/final/tables/section51_metrics.csv`.

| Validation record | Contents |
|---|---|
| [Run log](audit/run.json) | Versions, runtime, counts, boundary checks and maximum numerical errors |
| [Source hashes](audit/inputs.json) | SHA-256 fingerprints of inputs and selected SQLite vector bytes |
| [Mapping check](audit/mapping.txt) | Sequence counts and unique alignment embeddings |
| [Pair assignments](audit/pairs.csv.gz) | Both coordinate systems, labels, separation, bins and common-set membership |
| [Recovery check](audit/recovery.csv) | Original and recovered full-family AUCs and class counts for all 42 evaluations |
| [ROC points](audit/roc_points.csv.gz) | FPR and TPR coordinates for each long-range panel |
| [Delivery checksums](SHA256SUMS) | Integrity of this directory before regeneration, excluding the checksum list itself |

The input audit confirmed complete unique upper triangles and identical labels and distances across sources. Bin masks are nonoverlapping and exhaustive, with explicit boundary checks at 1, 5, 6, 11, 12, 23 and 24. All 65,620 input pairs (3,479 contacts) and all available method-specific pairs were recovered. The common subset includes 64,536 pairs (3,453 contacts). Recomputing full-family AUCs reproduced all 42 saved values. Across 956 AUC calculations, the maximum difference among rank-sum, integrated-ROC and scikit-learn estimates was 1.11 × 10⁻¹⁶. The scripts also verify the weighted AUC decomposition. No original Section 4, 5.1 or 5.2 artifact is written by this workflow.
