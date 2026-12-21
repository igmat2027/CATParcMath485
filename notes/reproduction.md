# Reproducing the studies

Choose the shortest path that answers your question. Run commands in Bash
from the repository root on Linux or WSL. Keep the original line endings
when checking file hashes. The [preprint](https://arxiv.org/abs/2601.15566v1)
is background reading. The scripts do not read a local PDF.

| Goal | Where to start | Requirements |
|---|---|---|
| Inspect the reported numbers | [Saved results](#saved-results) | Markdown and CSV reader |
| Check the R installation | [First run with R](#first-run-with-r) | CPU and bundled data |
| Repeat the full analysis | [Fresh run](#fresh-run) | R, Python, PSICOV and CUDA for full ESM2 inference |
| Rebuild figures from existing fits | [Reports and checksums](#reports-and-checksums) | Complete caches and matching manifest inputs |

## Saved results

Start with the [main inventory](../outputs/final/README.md) and the
[separation inventory](../outputs/final/separation/README.md). Use the CSVs
for full precision. These are useful checks against a new run.

| Study | Expected result |
|---|---|
| [Block permutations](../outputs/final/tables/section4_auc.csv) | Eight designs × 50 replicates. CATParc leads in seven, PSICOV in PF02115 Case 8. Blank PSICOV rejection rates are intentional. |
| [Historical PF00502](../outputs/final/tables/section4_historical.csv) | 12 pilot and 50 larger replicates. Both use matched PSICOV permutations. |
| [Contacts](../outputs/final/tables/section51_auc.csv) | 65,620 pairs, 3,479 contacts and 20,206 eligible ESM2 rows across six families. PF00502 CATParc AUC rounds to 0.8224. |
| [PF00502 associations](../outputs/final/section52/audit.csv) | Columns 82 and 102, 270 tested cells, 34 below 0.05 after within-pair Benjamini–Hochberg adjustment. |
| [Separation](../outputs/final/separation/audit/run.json) | 64,536 common pairs, 3,453 contacts, 42 full-family AUCs recovered and status `PASS`. |

Verify both bundles **before** regeneration. The main manifest excludes the
independent `separation/` tree, which has its own manifest. Success is silent.
The recorded `run.json` describes the original analysis.

```bash
(cd outputs/final && sha256sum -c --quiet SHA256SUMS)
(cd outputs/final/separation && sha256sum -c --quiet SHA256SUMS)
cat outputs/final/separation/audit/run.json
```

## What Git includes

The repository contains all input alignments, structural distances, code,
configurations and final reports. No external archive of intermediate
results is needed to run the experiments from scratch.

| Available in a clone | Generated locally |
|---|---|
| [PF00502 simulations](../outputs/simulation/) and [all 462 replicate summaries](../outputs/final/tables/section4_replicates.csv) | The simulation queue creates the full per-replicate exports, PSICOV arrays, manifests and completion markers under `outputs/extended/full/simulation/`. |
| [R baseline results](../outputs/contact/), column mappings, completion logs and PF00502 checkpoints | The baseline queue rebuilds the other families' fit and row checkpoints when started with an empty `outputs/contact/`. |
| [Joined scores, per-sequence AUCs and status snapshots](../outputs/extended/interim/) | The contact and GPU queues create MI and PSICOV arrays, CPU/GPU manifests and ESM2 SQLite databases under `outputs/extended/full/contact/`. |
| [Main](../outputs/final/README.md) and [separation](../outputs/final/separation/README.md) reports with checksums | `interim.py` refreshes joined scores and working reports. The finalizer and separation runner require the full caches described below. |

The saved status CSVs document the completed experiments. They do not
describe which caches are on your machine. Running `interim.py` with
missing caches will overwrite those snapshots with incomplete results.
Use a separate checkout for any command that writes outputs.

For a quick verification in a clone, the [validation checks](extended.md#validation)
can use the bundled PF00502 profiles and inventory. The original ESM2 scores
for the first and oracle rows are in each family's `pairs.csv`. The
separation script also checks the original float32 vectors and all eligible
row IDs, so it still needs the regenerated SQLite files.

## First run with R

Install Git, R with development headers, GNU Make and GCC with OpenMP.
The main runs used R 4.3.3, system BLAS and GCC 13.3. Install `coop` 0.6-3
and `pracma` 2.4.6 from CRAN, then [MSGLasso 2.1 at the recorded
commit](https://github.com/FanY4098/MSGLasso/tree/9ba6afb105a8831e13ac698a725167744c5f688c).
Use a writable R package library. Run `R CMD INSTALL .` from the MSGLasso
source directory, then run it again from this repository's root to install
CATParc 0.1.0.
The drivers load the installed package, including its copy of the six MSAs.
R may warn that the same object names occur in multiple data calls because
the TXT alignments and the RDA share family names. The drivers request
`SixProteinFamilies` explicitly. The simulations also read
`data/SixProteinFamilies.rda` directly.

For a short CPU check, run this in a working copy. It writes to
`outputs/smoke/` and replaces any existing example outputs there.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
Rscript scripts/smoke_pf00502.R
```

Expect a 1,817 × 154 alignment and 2,461 encoded columns. The CATParc
statistic for positions 1 and 2 is about 2139.18. The [data audit](initial-inspection.md)
explains the printed SUP p-value of zero. For a small simulation using
only R, see the [PF00502 pilot](pf00502-simulations.md#run-and-regenerate).

## Fresh run

**Prepare the working copy first.** A clone already contains fitted
results. Keep a reference copy for comparison. In a separate Git checkout,
set aside any existing `outputs/contact/`, `outputs/simulation/`,
`outputs/extended/` and `outputs/final/` outside the working tree. Keep
the entire saved `final/` directory available. It contains three source
files needed later under `separation/`. Keep the Git metadata because the
contact driver records the current commit. Leave the bundled `data/` intact.

1. Complete the [R setup](#first-run-with-r). Follow the [Python, PSICOV and
   ESM2 setup](extended.md#setup) and activate the Python environment in the
   shell that will run the commands below. The simulation stage needs the
   Python packages and PSICOV. Download the [650M weights and contact head](extended.md#esm2-weights)
   for the GPU stage.
2. Build the inventory and the two PF00502 profiles. The four-method
   simulation runner reads their saved R objects from these default paths.
   The R audit needs all three outputs. Run the [Python and PSICOV checks](extended.md#validation)
   before committing time to the full queue.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 CONTACT_WORKERS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/catparc-mpl-$USER"
Rscript scripts/contact_inventory.R
Rscript scripts/simulation.R pilot
Rscript scripts/simulation.R larger
Rscript tests/extended.R
```

3. Run the four stages below. Allow several hours and several GB of free
   space in addition to the Python environment and weights. The original
   PF01430 Case 6 alone took about 4.6 hours. To
   reproduce only the block permutations, stop after `simulation` and read
   `outputs/extended/full/simulation/FAMILY/CASE/summary.csv`.

```bash
bash scripts/queue.sh simulation
bash scripts/queue.sh baseline
bash scripts/queue.sh contact
bash scripts/queue.sh gpu
python scripts/interim.py
cat outputs/extended/interim/{simulation_status,contact_status}.csv
```

| Stage | What it produces |
|---|---|
| `simulation` | Matched CATParc, L2, SUP and PSICOV results for ten designs |
| `baseline` | R fits, mappings and pairs for six families under `outputs/contact/FAMILY/full/` |
| `contact` | MI and PSICOV scores under `outputs/extended/full/contact/FAMILY/` |
| `gpu` | CUDA preflight followed by ESM2 scores in each family's `esm.sqlite` |
| `interim.py` | Status files and joined contact scores under `outputs/extended/interim/` |

4. Check that all ten simulation rows have `state=COMPLETE` with
   `matched=planned` and all six contact rows have `status=COMPLETE` with
   `esm_rows=esm_planned`. PF13560 contributes contacts only. Then proceed
   to the reports below.

**If a stage stops or looks idle**, inspect `outputs/extended/logs/` for
the stage and individual task logs. The queue redirects output there and
continues after individual job failures. A successful shell exit alone
cannot confirm completion. Repeat the affected stage with unchanged inputs
and rerun `interim.py`. Use one writer per stage. R saves individual fits,
pair rows and simulations. PSICOV saves score arrays and ESM2 commits each
sequence to SQLite. Preserve the empty `rep_*.ready` files with the
simulation caches. The reporter uses them to count completed exports.

## Reports and checksums

For a fresh run, continue below. For a **cache-only rebuild**, use the
[R](#first-run-with-r) and [Python](extended.md#software) environments
and work on a copy with all four output trees. If the large checkpoint
files are missing, follow the [fresh run](#fresh-run) instead.
Set aside `outputs/final/separation/`
first so the main manifest will exclude it. Keep the original
`outputs/final/provenance/`, the interim reports (including `report.lock`),
the PF00502 baseline checkpoints and all six SQLite databases.
The finalizer verifies the PSICOV executable at the **absolute path** in
each simulation manifest. A different installation on `PATH` alone cannot
satisfy the archived checks. Use the fresh workflow if those paths or
hashes differ. The report commands require no GPU inference. With the
completed interim tables in place, skip `interim.py`. It can automatically
launch the finalizer when `section52/audit.csv` exists and the main checksum
file is missing.

```bash
Rscript scripts/pf00502_pair.R
python scripts/finalize.py
(cd outputs/final && sha256sum -c --quiet SHA256SUMS)
```

The pair script reads both original fit checkpoints even when its own
residual cache is present. The finalizer checks replicate scores and
creates the tables, figures, `section4.md` and the main checksum file.
The narrative inventories, methods and contact discussion are maintained
separately. Compare numerical results against the reference copy. Timings,
paths and software metadata can vary between machines.

**Run separation last.** After the main checksum check passes, put
`run.py`, `mapping.R` and `publication.py` from the saved
`outputs/final/separation/` back at that path. Then run the CPU analysis.

```bash
python outputs/final/separation/run.py
cat outputs/final/separation/audit/run.json
```

The separation runner checks the main manifest before reading the scores.
It regenerates the audit, tables and figures. It does not write a new
separation checksum list. A new elapsed time alone changes the audit hash.
Use the numerical checks and `PASS` for a new run.

## Historical runs

- The PF00502 baseline and both historical simulations used R 4.6.2.
  R contact checkpoints also record the Git revision. Running the same
  command in a later checkout can reject old parameters or reuse completed
  summaries without fitting. Keep historical and fresh outputs separate.
- Earlier simulation manifests name a different hash for `scripts/extended.py`.
  The finalizer accepts the [archived runner](../outputs/final/provenance/extended_before_queue_change.py)
  for those manifests. Use the current runner for fresh work.
- The historical local baseline and simulation queue logs end with shell errors after
  the last requested jobs. The four PF13560 simulation calls were skipped.
  The saved [simulation](../outputs/extended/interim/simulation_status.csv)
  and [contact](../outputs/extended/interim/contact_status.csv) reports
  show the completed jobs.
- The first PSICOV weighting check gave an effective depth of 125.64 of
  1,817 for PF00502. The [validated settings](extended.md#setup) restored
  unit weights. The earlier automatic-weighting runs remain outside Git.
  Use `outputs/final/tables/` for reporting.
