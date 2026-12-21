# Methods and reproducibility

The analysis follows the supplied Yang et al. paper, Sections 2.3, 4.1, 5.1 and 5.2, especially Figures 3 and 4 and Table 1. All paths in this document start at the repository root. Data and settings were held fixed during the queue revision.

## Simulation design

The repository lacks the paper's PF00188 alignment. We applied its block permutation procedure to two available families. In each position of the designated window, we estimated symbol frequencies before filtering, counting gaps as a symbol. We removed rows containing a symbol below the threshold at any selected position, then kept all survivors. The locally feasible windows use one-based columns of the packaged alignment, including the columns absent from the PF01430 contact analysis. The window search and software validation are described in [the experiment notes](../../notes/extended.md).

| Family | Cases | Positions | Trim | Rows | Block widths in case order |
|---|---|---|---|---|---|
| PF01430 | 5, 6 | 25–94 | 0.005 | 2,782 | 5, 10 |
| PF01430 | 7, 8 | 57–106 | 0.010 | 2,138 | 5, 10 |
| PF02115 | 5, 6 | 31–80 | 0.005 | 1,912 | 5, 10 |
| PF02115 | 7, 8 | 35–84 | 0.010 | 1,295 | 5, 10 |

For each design, R generated 50 replicate seeds from seed 485 with Mersenne-Twister and Rejection sampling. The seed sequence repeats across designs. Each replicate independently permuted rows within each contiguous block, using the same permutation for every column in a block. All methods saw the same permutations. Cross-block pairs are nulls. Within-block pairs are nominal alternatives, some of which can be weakly related or spatially distant. These labels measure recovery of the block design. They cannot establish contact-prediction accuracy in a native structure.

The archived PF00502 pilot (1,000 rows, positions 1–15, 12 replicates) and larger run (1,200 rows, 1–25, 50 replicates) used 1% trimming, sampled rows, blocks of five and their saved seeds. Their R results and matched PSICOV caches are kept separate from the eight main designs.

CATParc and L2 use negative weighted chi-square p-values with the Liu approximation. SUP uses negative Gumbel p-values. Higher scores are stronger. Raw PSICOV v2.4 scores sum absolute entries of non-gap blocks, without APC or reweighting. The 99.999% identity setting was validated to give unit weights at these alignment lengths. The earlier automatic-weighting runs in `outputs/extended/excluded-auto-weighting/` are excluded. PSICOV has no nominal test cutoff. Type I error and nominal power use strict p < 0.05 within the corresponding classes.

For each method the plotted ROC takes componentwise median FPR and TPR at each common score cutoff, including ties together (score ≥ cutoff). The markers use median rejection rates. Tables report arithmetic means of individual replicate AUCs and rates. The sample SD reflects variation across permutations. Integrating the median curve gives a distinct quantity, supplied separately. The validation script checks all replicate IDs and seeds for consistency, recomputes tie-aware AUCs by rank sums and checks strict rejection rates from the original scores. It integrates each displayed median curve separately. CATParc, L2 and SUP share a single fit time. Historical times and parallel wall times are unsuitable for direct speed comparisons.

## Contact prediction

We used all unordered pairs in each TXT alignment. The corresponding packaged columns were identified by unique order-preserving matching across all sequences. PF01430 omits packaged columns 137, 139, 221, 223, 254 and 257. PF02823 omits 26, 34 and 62. The other four families use all columns. Zero-based distance indices were incremented once. Contacts have supplied distance ≤ 4.5 Å, with no sequence-separation exclusion in Section 5.1. Yang et al. describe Cβ distances. The repository files contain some distances near 1.3 Å and lack independently verified atom provenance. All structural claims here use the supplied distance benchmark.

The CATParc group-lasso regressions use standardized indicators, A = 2, C = 0.07 and zero individual penalty. Each target is regressed on all positions outside the pair. The Gram solver reuses a full-fit residual only when dropping the other position cannot change the update path under the conservative test in [the contact notes](../../notes/contact-prediction.md). CATParc and L2 scores are (T − k)/√(2k), with k the product of the encoded dimensions. The paper specifies standardization without an exact transformation. SUP uses its original statistic. MI uses empirical frequencies including gaps, with natural logs. PSICOV uses the settings above. Four DCA variants in Table 1 were outside the evaluated set. Differences are observed minus the published rounded value. The implementation choices and alignment provenance limit exact numerical comparisons.

## Independent ESM2 extension

The implementation uses fair-esm `esm2_t33_650M_UR50D` and its contact head. The paper does not specify the exact checkpoint in the supplied main text. We retained sequences with ≤ 1% gaps, removed gaps before scoring each sequence, mapped scores back to alignment coordinates, and evaluated only pairs with both residues present. The Table 1 convention selects the maximum AUC within each family, breaking ties by earliest row. This oracle uses evaluation labels. The first eligible row is chosen without labels. The median summarizes the distribution of evaluated sequence AUCs and has no single ROC. The paired sensitivity compares the same oracle and first rows on their intersection of valid pairs, with no reselection. Unweighted family averages give equal weight to each of the six families.

The finalizer reads the two original float32 score vectors per family from SQLite, checks alignment with exported scores, validates both AUCs and integrates the six method curves. Coverage and subset-specific AUCs are retained. The non-ESM methods use all pairs in the main table. Empty subset cells indicate insufficient overlap.

## PF00502 adaptation of Figure 4

Using the completed Section 5.1 ranking, require supplied distance ≤ 4.5 Å and j − i ≥ 7, matching the separation of the paper's illustrative positions 23 and 30 as a minimum. This additional filter is our choice to exclude near neighbors from the illustration. Among 142 qualifying contacts, take the highest standardized CATParc score, breaking ties in ascending order of i then j. The selected pair (82, 102) has score 787.1743. The distance file entry (81, 101) is 3.3841 Å. These are alignment columns, with no asserted PDB residue mapping.

Neither cached one-versus-rest fit met the safe reuse criterion. Only the two required directions were refit with the other position excluded. The saved pair-specific residuals reproduce the three archived statistics within 2.75 × 10⁻¹⁵ maximum relative difference. For the residual columns a and b of two amino acids, the raw estimate and the Section 2.3 statistic are

$$
\widehat{\rho}=\frac{\sum_k a_k b_k}{\sqrt{\sum_k a_k^2\sum_k b_k^2}},
\qquad
Z=\frac{\sum_k a_k b_k}{\sqrt{\sum_k a_k^2 b_k^2}}.
$$

The denominator of Z uses uncentered products, distinct from the package TestLS sample-variance statistic. Scalar formulas were checked against the matrices. Both positions have gaps, so the dropped reference is the gap. All observed amino acids remain, giving 15 × 18 cells on 1,817 sequences. Rank by descending absolute Z, breaking ties alphabetically. The file also records rank by absolute raw correlation. Two-sided normal-reference p-values and Benjamini–Hochberg adjustments over 270 cells are exploratory. The adjustment is additional to the paper's illustration. It does not account for contact selection, common ancestry, dependence among tests or poor normal approximations for rare categories.

Following Figure 4 and Murphy, Wallqvist and Levy (2000), the eight groups are AG, CIMLV, DENQ, FWY, H, KR, P and ST. Each link has weight equal to the largest singular value of its signed Z block, checked against the matrix 2-norm. Only observed categories enter. KR and P are absent at position 82. The 16 empty blocks are unestimated and left blank. All 48 available norms are tabulated, and the 23 largest are displayed. Norms are nonnegative, depend on block size and cannot encode attraction, repulsion or causation.

## Rebuild and source files

Follow the [reproduction guide](../../notes/reproduction.md#reports-and-checksums) first. The commands below assume an activated Python environment, completed caches and a PSICOV installation matching the simulation manifests. Work on a copy with the separation directory set aside. The finalizer hashes every file under `outputs/final/` except files named `SHA256SUMS`. Including the separation reports here would invalidate the main checksum list when those reports change.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/catparc-mpl-$USER" PYTHONDONTWRITEBYTECODE=1
Rscript scripts/pf00502_pair.R
python scripts/finalize.py
(cd outputs/final && sha256sum -c SHA256SUMS)
```

* `configs/extended.json`, `configs/windows.csv` and `configs/table1.csv` contain parameters, windows and the published comparison. The original PF13560 window definitions remain for provenance. No full PF13560 simulation is in the revised plan.
* The simulation queue creates `outputs/extended/full/simulation/FAMILY/CASE/` locally with design.rds, positions.csv, manifest.json, rep_NNNN files, per_replication.csv and roc.csv. Historical R objects are bundled under `outputs/simulation/{pilot,larger}/`. R sources are `scripts/extended_sim.R`, `experiments/simulation.R`, `experiments/contact.R` and `experiments/contact_native/gram.c`.
* Git includes baseline parameters, pairs, position mappings and completion logs under `outputs/contact/FAMILY/full/`. Only PF00502 includes fit checkpoints. The contact and GPU queues create `outputs/extended/full/contact/FAMILY/` locally with mi.npz, psicov.npz, esm.sqlite and CPU/GPU manifests including weight hashes. The repository includes assembled pairs and esm_sequences.csv under `outputs/extended/interim/contact/FAMILY/` for all six families.
* `scripts/queue.sh`, `scripts/extended.py`, `scripts/contact_scores.py`, `scripts/interim.py` and `scripts/report_loop.sh` implement production and reporting. The original shell had parsed the old queue, so the revised runner also skips PF13560 full simulation calls before output creation. Its old wrapper may log START and DONE around a SKIPPED message. Those are empty calls. PF01430 Cases 7 and 8 used separate low-priority processes with per-case locks. They use the unchanged case definitions, solver and seeds.
* Earlier manifests, including PF01430 Case 6, record the original runner preserved at `outputs/final/provenance/extended_before_queue_change.py`. The finalizer checks that snapshot for the original hash. Cases 7 and 8 record the updated runner. For historical replay use the matching script as `scripts/extended.py` in an isolated copy with the recorded environment. Avoid launching old runners against live caches.
* On December 19 the original detached Bash process logged a syntax error after the last skipped invocation at 13:24 Eastern. The queue script had changed on disk during execution. The old wrapper therefore lacks its normal END line. Case 6 had already reported DONE at 13:23:52, Cases 7 and 8 had finished at 12:07:50 and 12:08:08 and the wrapper logged REUSED for each. All three logs contain exactly 50 matched replicates. The four PF13560 task logs explicitly say SKIPPED and there is no full PF13560 simulation directory. Both revised shell scripts pass Bash syntax checks. The separate reporting loop remained active through completion. The queue keeps working logs in `outputs/extended/logs/` locally. See the bundled [simulation status](../extended/interim/simulation_status.csv) for the final counts.
* The main simulations used R 4.3.3, CATParc 0.1.0, MSGLasso 2.1, coop 0.6.3 and pracma 2.4.6. PF00502 baseline metadata records R 4.6.2. The two new pair fits used R 4.3.3. Python 3.12.3, NumPy 2.5.5, pandas 3.1.2, scikit-learn 1.10.0, Matplotlib 3.11.2, torch 2.9.1+cu128 and fair-esm 2.0.0 are documented in the environment and manifests. The project checkout was bc3dbc95fc426c6ff9589705b6ac9d36c353e722 with local experiment files.
