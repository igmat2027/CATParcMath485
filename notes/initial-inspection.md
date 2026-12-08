# Initial CATParc inspection

The supplied PDF is arXiv:2601.15566v1 by Yang et al. The fork baseline is `284911011fca56e5dfc1d9e0ff5542bab3ab2905`. Read the local PDF using pypdf in /tmp because pdftotext was unavailable. Reviewed README, DESCRIPTION, NAMESPACE, all four R sources and their help files, and the six families' packaged matrices, TXT/FASTA sequences, and distance CSVs.

R 4.6.2 on Ubuntu 22.04.5 WSL2 loaded CATParc 0.1.0, MSGLasso 2.1 (GitHub SHA `9ba6afb105a8831e13ac698a725167744c5f688c`), pracma 2.4.6, and coop 0.6-3. All four installed CATParc function bodies match the checkout. No R packages were installed.

## README smoke test

```bash
set -o pipefail
mkdir -p outputs/smoke
/usr/bin/time -f 'Wall time %e s | Peak RSS %M KiB' Rscript scripts/smoke_pf00502.R 2>&1 | tee outputs/smoke/run.log
```

PF00502 positions 1 and 2, with `A=2`, `C=0.07`, and `lam1=0`. This is a deterministic example with no random seed. The script uses a single TestLS call for both outputs. It checks finite standardized predictors, group dimensions, and `res = y - x %*% Beta`. CSV files contain statistics, p-values, group sizes, fit summaries, and timings. The RDS preserves fitted coefficients, residuals, penalties, test objects, and session information. A single pair has no ROC or AUC.

The package reports SUP p=0 from subtraction near 1. The same Gumbel formula evaluated with `-expm1(-exp(-T/2)/sqrt(8*pi))` gives about 1.41e-18. Keep the original result for the smoke test. The log records a WSL timedatectl warning from sessionInfo.

## Algorithm and implementation details

1. `OneHot_Protein` implements Section 1.1 before Algorithm 1. Amino-acid indicators at one position form one group. A gap-containing position drops the gap indicator. A gapless variable position drops the first observed amino acid as the reference. Single-category positions fail after matrix dimension dropping, as verified with toy inputs. Two-category positions produce one indicator. All six packaged MSAs contain gaps and more than one observed category at every position. PF01430 has one group of size one. Check singleton residual blocks separately because TestCCA uses dimension-dropping covariance subsetting, and the TestLS SUP normalization is non-finite when both groups have size one.
2. `ModFit` provides the group LASSO primitive for Step 1 and the Step 2.1(i) refits. It calls MSGLasso and returns coefficient blocks and residuals. Removing a predictor block whose coefficients are all zero restricts the convex objective to a subspace containing the optimum, preserving fitted values at convergence if all retained penalties are identical. In the one-versus-rest fit retain the pairwise `log(m-2)` term. Replacing it with `log(m-1)` changes the objective. Validate residuals and scores numerically for both skipped and refitted directions before scaling.
3. `TestCCA` implements Step 2.1(ii) and weighted calibration from Step 2.2(i). It centers residuals, applies covariance adjustments near singularity, uses squared canonical correlations capped at 0.99, and returns the statistic, estimated weights, and weighted chi-square p-value approximation. The README uses this calibration. Section 5.1 uses an ordinary chi-square reference. Use `p < 0.05` to reject the zero-partial-correlation null. The printed inequality in Algorithm 1 is reversed.
4. `TestLS` implements the Section 2.2.3 comparisons, with a weighted chi-square p-value for L2 and a Gumbel p-value for SUP. The package has no complete all-pairs driver or Algorithm 1 Step 2.2(ii) amino-acid inference driver.

Section 5.1 names standardized CATParc and L2 statistics and raw SUP, but gives no exact transformation. A candidate under the ordinary chi-square approximation is `(T - df)/sqrt(2*df)` with `df=d_i*d_j`. An inverse-normal transform of the chi-square CDF implements a different pair-dependent ranking. Treat the choice as unresolved and document it before comparing to Table 1.

## Dataset alignment and first benchmarks

| Family | Packaged MSA | Encoded columns | TXT/FASTA positions | Unique CSV pairs | CSV distances <4.5 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| PF00502 | 1,817 × 154 | 2,461 | 154 | 11,781 | 689 |
| PF01037 | 35,725 × 75 | 1,387 | 75 | 2,775 | 285 |
| PF01430 | 4,652 × 264 | 4,524 | 258 | 33,153 | 1,176 |
| PF02115 | 2,719 × 164 | 2,501 | 164 | 13,366 | 787 |
| PF02823 | 9,880 × 78 | 1,331 | 75 | 2,775 | 283 |
| PF13560 | 42,884 × 60 | 1,146 | 60 | 1,770 | 259 |

The CSVs are headerless and use zero-based position indices. All have complete unique upper triangles at their own widths, finite distances, and no ties at 4.5 Å. The TXT and FASTA sequences agree for all six families. PF01430 and PF02823 have fewer TXT/FASTA positions than the packaged MSAs. Resolve column mapping before analyzing them. Some adjacent distances are about 1.3 Å. Confirm the atom-level provenance if claiming independently verified C-beta distances. For reproducing the repository evaluation, use the supplied distance values as delivered.

Start with a few pairs from PF00502 and PF13560. PF00502 has the lowest sample count and a verified README fit. PF13560 has the fewest positions and pairs, but many more rows, so benchmark runtime and peak memory before choosing. The one measured PF00502 pair took 9.47 s for the two fits, roughly 31 hours if all pairs had that cost in a serial direct run. Measure sparsity and reuse rate on a subset first. PF00502 Table 1 AUCs are CATParc 0.859, L2 0.597, and SUP 0.597. PF13560 values are 0.912, 0.780, and 0.756 respectively.

## Simulation references

Cases 1–4 discretize continuous variables and Cases 9–10 draw from multinomial distributions. The local preprint defers their parameter settings to the supplementary material. Cases 5–8 permute position blocks of PF00188 after trimming rare categories. That alignment is absent. The public CATParc repository and preprint source bundle contain no simulation driver or supplementary settings. The [published supplement](https://doi.org/10.1214/26-AOAS2145SUPPA) download returned a publisher access page and the Europe PMC archive did not distribute it.

Start with a small, explicitly simplified multinomial simulation if the supplement remains unavailable. Generate independent blocks of two positions from a joint categorical table with positive probability in every cell and dependence within each pair. Encode one category as 0 (reference). Use at least three categories per position and a small number of blocks and replicates. Across-block pairs supply nulls and within-block pairs supply alternatives. Compare all three tests on the same replicates and report ROC/AUC, size and power at 0.05, and variability across replicates. Record each chosen parameter and the difference from the documented paper setup once available.
