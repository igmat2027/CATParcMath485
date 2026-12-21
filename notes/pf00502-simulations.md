# PF00502 historical permutation studies

The pilot (12 replicates) and larger profile (50) are complete. Their four-method comparisons include matched PSICOV scores in [the historical table](../outputs/final/tables/section4_historical.csv). The validation below concerns the original R fits.

## Section 4.1 permutation pilot

This experiment adapts the block-permutation design in Cases 5–8 of the local Yang et al. paper. The paper defers the configurations for Cases 1–4 and 9–10 to the supplement. The checkout has no `references/` directory or supplement, and PF00188 is absent. See [initial-inspection.md](initial-inspection.md) for the earlier supplement search.

The pilot takes positions 1–15 of the packaged PF00502 alignment in `data/SixProteinFamilies.rda`. For each selected position, compute symbol frequencies on the original 1,817 rows, including gaps so the reference category is covered. Delete any row containing a symbol with frequency below 1% at any selected position, in one pass across all selected positions. Of the 1,444 surviving rows, sample 1,000 without replacement with seed 485, once for all 12 replications. The 1% threshold and block size of five follow Case 7. The alignment, position range, sample size, replication count, gap treatment, and explicit row subsampling are choices for this adaptation.

Divide the positions into three adjacent blocks of five. In every replication draw a separate uniform row permutation for each block and apply it to every column in that block. This retains the empirical joint distribution within each block and breaks between-block associations in expectation over the permutations. The 75 between-block pairs are simulation nulls. The 30 within-block pairs are nominal alternatives, so empirical power is the rejection rate for that label. Pairs can share positions, and all replications use the same source subset. The rates describe this permutation design conditional on the selected alignment.

### Fitting, calibration, and validation

- `experiments/simulation.R` reuses the authors' one-hot encoding, the accelerated Gram-based group-LASSO solver, its conservative zero-block reuse rule, and the package tests from `experiments/contact.R`. A group in the regression contains the indicators for one position. The penalty uses `A = 2`, `C = 0.07`, `lam1 = 0` and the same `log(m - 2)` term for all fits.
- CATParc and L2 use the package's eigenvalue-weighted chi-square references with the Liu moment approximation. SUP uses the Section 2.2.3 Gumbel upper tail, evaluated with `expm1` for numerical stability. Lower upper-tail p-values give higher ranks. The rejection rule is `p < 0.05` per test. Section 5.1's ordinary chi-square standardization is omitted here.
- Every replication checks that applying each inverse permutation recovers its original encoded block. In the first replication, direct package fits of five pairs cover both outcome classes and the observed combinations of reused and refitted residuals. The largest residual, relative statistic, and absolute p-value differences are about 2.1e-13, 2.3e-13, and 5.7e-14, respectively. Every reused direction is checked for a zero fitted block. For example, CATParc on the null pair (10, 11) gives weighted p = 0.0721 and ordinary p = 0.00107 on the same statistic.
- Following Figure 3, the plotted FPR and TPR are componentwise medians across replications at each shared cutoff. The paper gives the aggregation rule. This implementation specifies cutoffs on the p-value scale using all observed p-values for each method and includes 0.05 explicitly. The marker is the median operating point at that cutoff. The summary also gives the area under the aggregate ROC and the mean, median, and SD of individual AUCs, Type I errors, powers, and runtimes. Individual AUCs agree with the rank formula with half credit for ties. The comparison includes CATParc, L2, and SUP.

### Pilot results

| Method | AUC of median ROC | Mean per-replication AUC | Mean Type I error | Mean power |
| --- | ---: | ---: | ---: | ---: |
| CATParc | 1.0000 | 1.0000 | 0.67% | 100.00% |
| L2 | 1.0000 | 0.9999 | 10.56% | 100.00% |
| SUP | 0.9987 | 0.9984 | 4.56% | 99.72% |

All three methods nearly separate the two labels. At the nominal 5% cutoff, CATParc is conservative, L2 exceeds the target, and SUP is closest. The near-ceiling power and AUC limit comparisons of discrimination. Within-block labels come from the synthetic design and may include pairs with weak or zero partial correlation. See the [main designs](../outputs/final/section4.md) for other windows and families. Exact reproduction of the paper's cases requires the original alignment or supplementary settings.

The saved pilot took 32.82 seconds wall time (mean 2.53 seconds and median 2.69 seconds per replication for permutation, fitting, and testing). Peak RSS was about 161 MiB with one worker and no test warnings. The solver reused 1,476 of 2,520 directional residuals. Restricting OpenMP and BLAS to one thread reproduced every pair-level statistic and p-value from the initial pilot exactly.

### Run and regenerate

Use the [R setup](reproduction.md#first-run-with-r) and run from the repository root on Linux or WSL. No Python, PSICOV or GPU is needed for these three-method results. The native helper builds in R's temporary directory.

The archived fits used R 4.6.2. For a quick pilot alongside the saved results, append `--output=outputs/simulation/my-pilot` to the fit command and pass `outputs/simulation/my-pilot` to the figure command. The default paths below are for a [fresh run](reproduction.md#fresh-run). The extended comparison expects those default paths.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript scripts/simulation.R pilot
Rscript scripts/simulation_figures.R outputs/simulation/pilot
```

The larger configuration uses 1,200 rows, positions 1–25, blocks of five, seed 485, 50 replications, and two worker processes. A three-replication smoke test finished in 22.80 seconds, verified the direct fits, and resumed a missing checkpoint with identical results. The [full results](../outputs/simulation/larger) include all 50 replicates. Single-threaded OpenMP and BLAS settings keep each worker from starting its own set of compute threads. The driver validates in a separate process before forking the other workers because loading the OpenMP thread pool in the parent caused the initial parallel check to hang. [Parallel validation log](../outputs/simulation/larger_smoke.log)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript scripts/simulation.R larger
Rscript scripts/simulation_figures.R outputs/simulation/larger
```

Override defaults with `--seed=N`, `--sequences=N`, `--positions=N`, `--group-size=N`, `--replications=N`, `--workers=N` and `--output=PATH`. Use one job per output directory. Repeat the same fit command to resume from completed replication checkpoints. Use a fresh output directory for different settings.

The completed pilot is under [outputs/simulation/pilot](../outputs/simulation/pilot). The two figures are `roc.pdf` and `rates.pdf` with matching 360 DPI PNGs. `summary.csv`, `per_replication.csv`, and `roc.csv` hold the reported metrics and plotted data. Runtime in the per-replication CSV covers permutation, fitting, and all three tests jointly, so it repeats across the three method rows. Validation and startup are timed separately. `parameters.rds` and `parameters.txt` save settings, package versions, and code and alignment hashes. `positions.csv` lists the block assignment and category counts. `design.rds` saves the selected rows and seeds. `results.rds` and the atomic checkpoints store the permutations, pair-level statistics, p-values, and reuse flags. `validation.csv`, `run.log`, and `resources.txt` record the numerical checks and runtime.
