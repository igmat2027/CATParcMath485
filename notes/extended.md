# Experimental settings and validation

See [reproduction](reproduction.md) for the complete workflow and [contact prediction](contact-prediction.md) for solver checks. The reference is [Yang et al.](https://arxiv.org/abs/2601.15566v1), Sections 2.3, 4.1, 5 and 6.

## Setup

Run in Bash at the repository root. Data for Sections 4 and 5.1 are already in
`data/` from the [authors' repository](https://github.com/FanY4098/CATParc/tree/main/data).
Use the checked-in versions together. No Pfam refresh or realignment is required.

### Software

Complete the [R installation](reproduction.md#first-run-with-r) first. The
queue also uses `flock` from util-linux. Create and activate a Python 3.12
environment with a `python` executable. The reference environment used
Python 3.12.3 and the following packages.

| Purpose | Installed versions |
|---|---|
| Tables and figures | numpy 2.5.5, pandas 3.1.2, matplotlib 3.11.2 |
| Statistical analysis | scipy 1.18.1, scikit-learn 1.10.0 |
| ESM2 | torch 2.9.1+cu128, fair-esm 2.0.0 |

Install all seven for the extended runs. Even the simulation runner records
the versions of torch and fair-esm in its manifest. The shell wrappers
prepend `~/.venvs/catparc-esm/bin` and `~/.local/bin` to `PATH`. If those
directories exist, check that they select the same tools you use directly.

Build [PSICOV 2.4](https://github.com/psipred/psicov/tree/b4e3613831b92d621c57d2634472831fcc7bb0bc)
with `make` in its `src/` directory and put the resulting `psicov` executable
on `PATH`. The original installation used `~/.local/bin/psicov`.
For the source audit only, set `PSICOV_SOURCE` to the absolute path of
`src/psicov2.c` if it differs from `~/software/psicov/src/psicov2.c`.

### ESM2 weights

Download both files in the relevant row to the Torch Hub `checkpoints/`
directory, normally `~/.cache/torch/hub/checkpoints/`. Keep the original
filenames. The runners check for the files before inference.

| Run | Model | Contact head |
|---|---|---|
| Full contact study, CUDA required | [esm2_t33_650M_UR50D.pt](https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t33_650M_UR50D.pt) | [esm2_t33_650M_UR50D-contact-regression.pt](https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t33_650M_UR50D-contact-regression.pt) |
| Optional small contact check, CPU or CUDA | [esm2_t6_8M_UR50D.pt](https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t6_8M_UR50D.pt) | [esm2_t6_8M_UR50D-contact-regression.pt](https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t6_8M_UR50D-contact-regression.pt) |

The GPU stage tests the **full** model on a PF01430 sequence before scoring
families. Only the separate small contact check uses the 8M model.
Allow about 2.6 GB for the full model download. If you set `TORCH_HOME`,
place the downloads in its `hub/checkpoints/` subdirectory. Compare
`sha256sum` output with the files used in the original runs.

| File | SHA-256 |
|---|---|
| Full model | `ea9d0522b335a8778dea6535a65301f10208dece28cd5865482b0b1fc446168c` |
| Full contact head | `8ffe6edbd4173dc8d45c2cd5cb27d43aad77ec26b4c768200c58ae1f96693575` |
| Small model | `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928` |
| Small contact head | `8f7a4557d57713b97ba0e484303007efb7230d25299c0ac47a0a1b12a87bbb9d` |

### Validation

The Python checks below need no weights or GPU. The R audit also requires
`outputs/contact/inventory.csv` and `design.rds` and `results.rds` in each
of `outputs/simulation/{pilot,larger}/`. For a [fresh run](reproduction.md#fresh-run),
do the R audit after generating those files.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CONTACT_WORKERS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/catparc-mpl-$USER"
python -m unittest discover -s tests -p extended.py
python tests/psicov_contact.py
Rscript tests/extended.R
```

The PSICOV audit builds an instrumented copy under a temporary
directory and removes it automatically. The production runs use the installed
binary. The flags in [extended.json](../configs/extended.json) set density
0.03, minimum separation 1, maximum gap fraction 1, raw scores without APC,
99.999 percent identity threshold and one thread. The earlier README example
leaves automatic sequence weighting active in this version. The optimized build rounded the nominal zero threshold for `-i 100` slightly
negative, triggering automatic weighting. At `-i 99.999` the positive fraction
multiplied by any alignment width here truncates to zero. Every sequence
has weight one. The probe now tests the sum of weights explicitly. Keep
these flags together. PSICOV prints only positive sums of absolute entries
over 20 by 20 non-gap blocks. Missing pairs get zero under these settings.
Empty output fails validation. The scores have no p-value interpretation.

## Section 4.1

These are extensions of the PF00188 design. PF00188 is absent. We kept
the paper's contiguous adjacent blocks and original lengths where possible.
For each target width we searched for the nearest feasible start to 25 or 35,
reducing width in increments of ten if necessary. Feasibility requires at
least three observed categories at every position after trimming for the
package tests. The longer and shorter windows need not be nested. The
[window configuration](../configs/windows.csv) uses one-based packaged
columns. PF01430 uses the original packaged width here, including columns
omitted from its contact TXT.

| Family and fold | Original rows × columns | Cases 5, 6 and retained rows | Cases 7, 8 and retained rows |
|---|---:|---:|---:|
| PF01430 mixed | 4,652 × 264 | 25–94, 2,782 | 57–106, 2,138 |
| PF13560 helical, window checks only | 42,884 × 60 | 1–60, 23,870 | 11–60, 14,631 |
| PF02115 sheet | 2,719 × 164 | 31–80, 1,912 | 35–84, 1,295 |
| PF00502 helical, window checks only | 1,817 × 154 | 8–77, 1,193 | 28–77, 1,053 |

Only PF01430 and PF02115 contribute full Cases 5–8. The extra window definitions support feasibility checks. Calculate each symbol's
frequency on all original rows at its position, including gaps as in the
repository pilot. Remove a row once if any selected symbol is below 0.005
(cases 5 and 6) or 0.01 (7 and 8). Use all survivors. Cases 5 and 7 use
five columns per block, 6 and 8 use ten. R uses seed 485, Mersenne-Twister,
Rejection sampling and 50 replicate seeds generated once per design.
Each block receives an independent permutation of all rows. The same
permutation acts on each column in that block, including its standardized
indicators. PSICOV gets the raw letters reconstructed from the very same
permutations, and each permutation is checked against its seed.

The original larger and pilot profiles use their archived selected rows,
groups, permutations, seeds, timings and three test results unchanged.
The pilot uses positions 1–15 and 1,000 rows. Larger uses 1–25 and 1,200
rows. Both use blocks of five and 1% trimming. PSICOV used those same saved permutations.

```bash
# Smoke runs use one replicate and two blocks after full-window trimming.
# Archived smoke runs keep the entire first saved replicate.
python scripts/extended.py simulation PF01430 --case 5
python scripts/extended.py simulation PF02115 --case 8
python scripts/extended.py simulation PF13560 --case 7
python scripts/extended.py simulation PF00502 --case larger
python scripts/extended.py simulation PF00502 --case pilot
```

For a new run in an isolated checkout with the two PF00502 R profiles available, use the following commands or the simulation lane in the reproduction guide.

```bash
python scripts/extended.py simulation PF00502 --case pilot --mode full
python scripts/extended.py simulation PF00502 --case larger --mode full
for family in PF01430 PF02115; do
  for case_id in 5 6 7 8; do
    python scripts/extended.py simulation "$family" --case "$case_id" --mode full || exit 1
  done
done
```

Under `outputs/extended/{smoke,full}/simulation/FAMILY/CASE/`, design.rds and
positions.csv identify rows, columns, seeds and blocks. New rep_*.rds files
contain the C-assisted R fits' pair results, permutations and smoke checks.
The txt, csv and npz files hold the PSICOV input, R export and PSICOV cache.
pairs_*.csv and roc_*.csv are joined scores and per-replicate curves.
per_replication.csv and summary.csv contain discrimination, calibration and
seconds. CATParc, L2 and SUP share a joint runtime. PSICOV is timed separately.
All three tests use the existing A=2, C=0.07, lam1=0 solver. CATParc and L2
use weighted chi-square tails with Liu approximation and SUP uses the stable
Gumbel tail. Rank by negative p or positive raw PSICOV score. Type I error is
the fraction with p < 0.05 among between-block nulls. Power is the same
fraction among nominal within-block alternatives. Those labels are synthetic
and do not verify structural contacts. PSICOV rate cells are blank.

roc.csv and roc.pdf show the componentwise medians of FPR and TPR at each
common threshold across replicates, including ties simultaneously. The ROC
uses score >= cutoff. The strict nominal test is computed separately.
The trapezoidal area of this curve can differ from mean or median individual
AUC. Standard deviations use the sample convention.

## Section 5.1

[Table 1](../configs/table1.csv) transcribes the six requested methods.
Distances are the repository's headerless zero-based CSVs. Convert indices
once to one-based TXT coordinates and require the complete upper triangle,
identical saved distances and labels, and distance at most 4.5 Å. There is
no sequence separation exclusion. The paper specifies C-beta atoms. The
supplied distances include values near 1.3 Å and their atom provenance has
not been independently verified. The audit verifies the unique TXT mapping
against packaged codes. PF01430 skips packaged columns 137, 139, 221, 223,
254 and 257. PF02823 skips 26, 34 and 62.

| Family | Evaluated positions | Pairs | Positive | Eligible ESM rows |
|---|---:|---:|---:|---:|
| PF01037 |75|2775|285|3023|
| PF01430 |258|33153|1176|1626|
| PF13560 |60|1770|259|8259|
| PF00502 |154|11781|689|942|
| PF02115 |164|13366|787|1282|
| PF02823 |75|2775|283|5074|

Reuse saved standardized CATParc and L2 and raw SUP scores. If absent,
the existing scripts/contact.R creates the full baseline with its own
checkpoints under outputs/contact/FAMILY/full. MI is empirical plug-in
mutual information in nats with gaps as a category. Larger scores always
mean stronger evidence. No new DCA variants are included.

The optional smoke command requires the PF00502 full R baseline
(`pairs.csv`, `positions.csv` and `run.log`) under
`outputs/contact/PF00502/full/`. It uses the cached esm2_t6_8M_UR50D and contact head.
It crops to 25 columns for MI, PSICOV and the first two eligible ESM rows
and subsets the previously fitted full baseline. This only checks integration.
Do not compare smoke AUCs to Table 1.

```bash
python scripts/extended.py contact PF00502
```

Full runs use esm2_t33_650M_UR50D and its contact head. The supplied paper does not identify the exact checkpoint. See [reproduction](reproduction.md) for the production commands.

Keep sequences with at most 1% gaps. Remove gaps before individual inference,
then map residue indices back via the cumulative count of non-gap letters.
Pairs touching gaps have missing scores. Compute AUC on valid pairs for
each sequence. The best observed AUC is a label-selected oracle, with first
row breaking ties. The first eligible sequence and median sequence AUC are
separate non-oracle summaries. The median has no single ROC. In auc.csv
the auc_on_ESM2_first and auc_on_ESM2_oracle columns evaluate methods on
the corresponding identical subsets. Missing values indicate incomplete
overlap. The primary baseline AUC uses every pair.

The production queue uses `scripts/contact_scores.py` for inference and
`scripts/interim.py` to join its caches with the R results. Look under
`outputs/extended/interim/contact/` for the joined per-family files and
`outputs/extended/interim/table1.csv` for the combined working report
after regeneration. Git includes the [final comparison](../outputs/final/tables/section51_auc.csv).
Use the queue for the separation analysis, which requires separate CPU and
GPU manifests.

For the standalone runner under `outputs/extended/{smoke,full}/contact/`, table1.csv combines completed
families. Each family has pairs.csv, auc.csv including coverage, timing
and published differences, roc.pdf, roc.csv, esm_sequences.csv with one-based
row numbers, and reusable mi.npz, psicov.npz and esm.sqlite. The database
stores one little-endian float32 vector per sequence in reference pair order.
Inference seconds include mapping and AUC but exclude model loading. Baseline
timing uses the first logged completion and is shared by three methods.
Resumed jobs can understate total wall time.

## Statistical fixtures

The Section 5.2 target is an 8,403 by 263 class A alignment. The local
datasets have no matching alignment, TEM reference row, verified mapping
of alignment positions 23 and 30 to a structure, or coordinate file. A
numbering offset cannot be inferred from dimensions. No Figure 4(b) was
produced. The Section 6 text attributes 5,397 single mutants and melting
temperatures to [Hopf et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5383098/).
The required response table could not be verified. [Stiffler et al.](https://ranganathanlab.org/wp-content/uploads/2018/03/Stiffler_Ranganathan.pdf)
report 4,997 substitutions measured under antibiotic selection. Even
263 × 19 gives at most 4,997 distinct standard single substitutions on
those columns. The larger count would require a different scope or other
explanation. Wild type, mutation annotations, experimental units and MSA
correspondence remain unverified. No response was substituted.

These examples are optional. The R check uses the [first-run residuals](reproduction.md#first-run-with-r).
The Python check creates synthetic data and needs no biological inputs.

```bash
Rscript scripts/residual_demo.R
python scripts/regression_demo.py
# Optional synthetic evaluation
python scripts/regression_demo.py --repeats 50
```

The R fixture uses only saved PF00502 position 1 and 2 residuals from
outputs/smoke/intermediates.rds. In Section 2.3 the numerator is the sum of
elementwise products. Divide by the product of residual vector lengths for
rho or by the Euclidean length of the product vector for the signed statistic.
Use two-sided standard normal tails. TestLS uses a different, sample-centered
product variance. The fixture independently checks both formulas. OneHot_Protein
drops unseen indicators then the first observed code (gap if present).
Missing or reference cells are NA. Undefined denominators are excluded.
The fixture requires nondegenerate observed cells for scalar validation.
Apply Benjamini-Hochberg only to tested cells. The eight groups are AG,
CIMLV, DENQ, FWY, H, KR, P and ST. Link width uses the largest singular
value of each available signed-statistic block, omitting empty blocks and
showing up to 23 positive links. Running this fixture writes outputs/extended/smoke/residuals with
amino.csv, ranked.csv ordered by absolute rho with sign, groups.csv,
heatmap.pdf and sankey.pdf.

The Python regression check uses 100 Gaussian rows of width 1,280 and two
different pairs of random columns, with a synthetic response. It exercises
the Table 2 evaluation design only. No biological prediction, ESM mutation
embeddings, CATParc or PSICOV mutation features, or Table 2 estimates are
included. Use seed 485 plus zero-based repetition, shared 80/20 splits and
three shuffled inner folds. Standardize within each training fold. Select
by Spearman correlation among k=3,7, RBF SVR C=1,10, and 32-tree RF minimum
leaf sizes 1,3. These are fixture choices. Store features, indices, checkpointed
predictions, selected settings, per-split correlations, means and sample SD
under outputs/extended/synthetic/2 or /50.

## Recorded integration checks

* All six mappings, eight trimming designs, 12 pilot and 50 larger permutation
  sets passed. The first larger replicate matched archived AUCs 1, 0.9972,
  0.99152 and all three rejection rates. PSICOV AUC was 1 on these 300 pairs.
* PF01430 case 5, PF13560 case 7 and PF02115 case 8 used 45, 45 and 190
  pairs. Joint R scoring took 6.96, 22.01 and 5.13 seconds. PSICOV took
  0.11, 1.54 and 0.52 seconds. The reduced runs checked accelerated fits
  against direct ModFit and package formulas. PF02115 case 7 resumed.
* The PF00502 contact smoke processed 300 pairs and two ESM rows on CPU,
  then resumed. Unit tests covered gapped indexing, MI, tied AUC and fixed
  cutoff medians. The temporary 210 by 210 precision probe passed symmetry
  and Cholesky checks. All 45 contact sums agreed within 4.96e-7 and
  the probe's stdout matched installed PSICOV exactly.
* The PF00502 residual check validated 56 cells and drew 16 links. The
  synthetic test produced 18 model evaluations and 360 held-out predictions.
