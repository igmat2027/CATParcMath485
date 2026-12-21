# Validating the three R contact scores on PF00502

Use the [full workflow](reproduction.md#fresh-run) for the six-method comparison.
The commands below reproduce the earlier R validation. Run them at the
repository root after [installing CATParc](reproduction.md#first-run-with-r).
Use a working copy with any existing `outputs/contact/PF00502/` set aside.
The driver checks the Git revision and R version before resuming old fits.

The benchmark measures fit time and is optional. The small run uses the
complete MSA for each regression and scores selected residue pairs. The full
run scores every unordered pair, including adjacent residues. The figure
commands can also be run separately on saved `pairs.csv` files.

```bash
Rscript scripts/contact_inventory.R
Rscript scripts/benchmark_contact.R PF00502 PF02823 PF13560
Rscript scripts/contact.R PF00502 small
Rscript scripts/contact_figures.R PF00502 small
CONTACT_WORKERS=4 Rscript scripts/contact.R PF00502 full
Rscript scripts/contact_figures.R PF00502 full
```

The driver accepts any of the six family IDs. The first complete validation is on PF00502. R, the three CATParc imports, make and the system C compiler are used. The native experiment code compiles in R's temporary directory. The root package source and installed package are separate from this driver.

## What a score means

Each MSA row is a sequence. We use the authors' one-hot encoding and center and scale each retained indicator. One statistical group contains all indicators for one residue position. For a pair of positions, each multivariate regression predicts one position from all other positions outside the pair. The residuals carry the associations left after fitting those linear effects. Set the individual penalty to zero and the group penalty to the README formula with A=2, C=0.07 and log(m−2) for both types of fit.

CATParc combines the squared canonical correlations of the two residual blocks using minus N times the sum of log(1−r²). L2 sums squared self-normalized cross-covariances. SUP uses the largest squared entry with its dimension correction. The ordinary-score implementation evaluates the same statistics with matrix products. It retains TestCCA's small-eigenvalue adjustment and 0.99 cap. It uses the sample variance of the products for L2 and SUP as in TestLS. The small run also invokes the original package functions on direct residuals.

Section 5.1 uses an ordinary chi-square reference for real data. Our prespecified primary CATParc and L2 ranking subtracts the chi-square mean k and divides by its standard deviation sqrt(2k), where k is the product of the two group sizes. The paper gives no explicit Table 1 transformation. We therefore also report the AUC obtained by ranking on the negative ordinary log tail probability. This allows inspection of sensitivity to the score definition. Each SUP score already has a common Gumbel reference. The CSV retains original statistics and stable log probabilities. Weighted chi-square p-values belong to the general package inference procedure and are saved on the direct validation pairs. For an individual hypothesis test reject at p < 0.05. ROC evaluation varies a score threshold across all observed values.

## Residual reuse and computation

Algorithm 1 proposes reusing the one-versus-rest residual if the omitted predictor block has zero fitted coefficients. For an exact minimizer and identical retained penalties, removing an all-zero block preserves the fitted values. That final-block test failed empirically for the installed solver. On PF00502 positions 1 and 7 it changed the largest residual entry difference to 0.8893 and the CATParc statistic from 1285.80 to 1507.17. We found two implementation details relevant to deleting columns. Intermediate nonzero coordinates can affect later updates even when their final block is zero. Additionally, the MSGLasso C code uses 999 as the end marker in a list that also stores zero-based feature indices. Moving the feature at index 999 can change block thresholding. We preserve these upstream numerical conventions for comparability.

Our conservative rule reuses a residual only when the omitted block stayed zero throughout all coordinate updates and its removal leaves the sentinel behavior for retained groups unchanged. For designs with at least 1000 predictor features, only groups starting after zero-based index 999 qualify. Otherwise refit the direction with the other position excluded. For an eligible block every deleted coordinate update contributes zero, the retained update sequence is identical, and so is the maximum-change stopping rule.

For tractable direct refits the C helper specializes the installed MSGLasso coordinate updates to disjoint groups and lam1=0. A single Gram matrix stores inner products of standardized columns. When a coefficient changes, the helper updates predictor-residual inner products from that matrix. This is the algebraic form of updating sequence-level residuals and taking their dot products again. Changing floating-point summation order can introduce numerical differences. The helper keeps the upstream initialization, integer weight conversion in the coordinate update, separate end-of-sweep thresholding, sentinel behavior and stopping settings. The small configuration measures discrepancies in residuals and all three statistics against direct CATParc::ModFit, TestCCA and TestLS. It checks both reuse and refit paths. Baseline MSGLasso source is [Li et al.'s implementation at the installed commit](https://github.com/FanY4098/MSGLasso/blob/9ba6afb105a8831e13ac698a725167744c5f688c/src/MSGLassoV2.c).

## Structural ground truth and evaluation

The driver matches each TXT position to a packaged MSA column using every sequence and verifies that the order-preserving mapping is unique. All distance files contain exactly one finite entry for each unordered pair of TXT positions. CSV distance indices are zero-based, and output positions are one-based. We treat supplied distances at or below 4.5 Å as contacts. No file has a tie at the cutoff. These labels inherit the repository's distance measurements. For the two shorter TXT files the evaluated alignment is the matching subset of packaged columns, including for regression. PF00502 uses every packaged column.

The ROC curve counts true and false positives as the minimum score decreases, moving all pairs tied at a score together. AUC is the trapezoidal area, equivalent to the probability that a contact outranks a noncontact with half credit for ties. Original AUCs are transcribed by method name from Table 1 of the supplied arXiv version. The validation ROC uses deliberately selected pairs to exercise the code paths. Only the full-family AUC supports the Table 1 comparison.

## Files and resumption

Under outputs/contact/FAMILY/MODE, positions.csv records the mapping and group sizes. pairs.csv includes structural distance, label, both reuse flags, degrees of freedom, statistics and scores. The small run includes direct-fit comparisons. auc.csv contains the main and sensitivity AUCs, and roc.csv contains the plotted points. Both roc.pdf and roc.png are generated from pairs.csv. The fit phase is deterministic. parameters.rds contains settings, input and code checksums, the checkout commit, and package versions. run.log contains elapsed times and warnings. The same command resumes from atomically written one-versus-rest fit and pair-row checkpoints. A partial row is recomputed on restart.

## Completed PF00502 result

The six-pair validation took 57.97 seconds including direct package comparisons. Of 12 directional residuals, four were reused. The maximum absolute residual difference was 2.06e-12 and the maximum relative score difference was 1.90e-13. A second check selected five pairs with seed 485 independently of the structural labels. All three scores agreed with direct package results to within 4.9e-14 relative error.

The four-worker full calculation took 284.42 seconds. It scored 11,781 pairs with 689 structural contacts and 11,092 noncontacts, reusing 12,246 of the 23,562 directional residuals. We independently verified the ROC integration by computing AUC from the contact ranks.

| Method | Full-family AUC | Paper Table 1 | Difference | Ordinary tail ranking sensitivity |
| --- | ---: | ---: | ---: | ---: |
| CATParc | 0.8224 | 0.859 | −0.0366 | 0.8036 |
| L2 | 0.5424 | 0.597 | −0.0546 | 0.5361 |
| SUP | 0.5705 | 0.597 | −0.0265 | 0.5705 |

For this family, the primary CATParc score ranked a randomly chosen structural contact above a randomly chosen noncontact about 82% of the time. SUP and L2 achieved weaker discrimination. These results reproduce the paper's leading method and show quantitative differences for all three methods. The authors' complete execution script and exact Table 1 score transformation were unavailable. SUP also differs despite having an explicit score, so the unspecified CATParc/L2 standardization alone cannot explain the full discrepancy. The numerical validations establish agreement with the checked-in package on the tested pairs. They do not establish which residuals the authors used to produce Table 1.

After the full run, use `Rscript tests/contact_holdout.R PF00502` for the independent check. It writes `holdout_direct.csv` in the full output directory and prints the largest relative errors against `pairs.csv`. The seed applies only to validation-pair selection. The full analysis includes all pairs and requires no seed.
