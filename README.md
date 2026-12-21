# CATParc reproduction and extensions

This repository combines the CATParc R package with experiments based on
[Yang et al., arXiv 2601.15566v1](https://arxiv.org/abs/2601.15566v1).
We test whether residue positions remain associated after accounting for other
positions in a multiple sequence alignment (MSA). The simulations measure
recovery of permuted blocks. The contact study measures how well the scores
rank pairs labeled by the supplied structural distances.

## Start here

- **Read the results** in the [main inventory](outputs/final/README.md) and
  [sequence separation analysis](outputs/final/separation/results.md).
  The tables and figures can be read without installing the software. Both
  bundles have [checksum instructions](notes/reproduction.md#saved-results).
- **Try a small example** with [the R package and a PF00502 pair](notes/reproduction.md#first-run-with-r).
  This uses the bundled data and runs on CPU.
- **Rebuild the studies** with the [reproduction guide](notes/reproduction.md).
  Start in a separate Linux checkout with the bundled alignments and distances.
  Only fresh full ESM2 inference needs a CUDA GPU.

Git includes the [experimental configurations](configs/), final figures and
tables, archived PF00502 fits, [per-family contact scores](outputs/extended/interim/contact/)
and [validation tests](tests/). The full prediction databases, downloaded
weights and most intermediate fits stay local. See [what to regenerate](notes/reproduction.md#what-git-includes)
before running a reporting script.

## What we ran

| Study | Scope | Results |
|---|---|---|
| Block permutations | PF01430 and PF02115, Cases 5–8, plus two [PF00502 profiles](notes/pf00502-simulations.md) | [AUC and calibration](outputs/final/section4.md) |
| Contact prediction | Six families, six methods and ESM2 row selection | [Comparison](outputs/final/results.md) |
| Amino acid associations | PF00502 columns 82 and 102 | [Cell estimates](outputs/final/section52/associations.csv) |
| Sequence separation | Four ranges in original alignment coordinates | [Independent analysis](outputs/final/separation/README.md) |

Sections 4.1 and 5.2 use alternative families because the original PF00188
and β-lactamase alignments were unavailable. Section 5.1 covers six methods
from Table 1. The ESM2 oracle selects a sequence using the evaluation labels.
The first eligible sequence provides a comparison without that selection.
Section 6 is limited to a [synthetic evaluation check](notes/extended.md#statistical-fixtures).

The [data audit](notes/initial-inspection.md) explains the inputs and column
mapping. The [contact notes](notes/contact-prediction.md) explain the solver
checks. The [experimental settings](notes/extended.md) describe trimming,
scoring, calibration and optional validation runs.

## Upstream package

The following examples describe the original package. For the experiments
above, install the local source as described in the [guide](notes/reproduction.md#first-run-with-r).

### Installation

To install the upstream version separately, run this in R with `devtools` installed.
```
devtools::install_github('FanY4098/CATParc')
```

### Main functions

`OneHot_Protein` encodes each position as a group of standardized indicator
columns. `ModFit` fits a regularized regression and returns residuals.
`TestCCA` and `TestLS` use those residuals for the spectrum-based and L2/SUP
tests, respectively. Open the R help pages for details.
```
library(CATParc)
?OneHot_Protein
?ModFit
?TestCCA
?TestLS
```

### Application on PF00502

With `CATParc` loaded, test the null of zero partial correlation for PF00502
positions 1 and 2. A structural contact label comes separately from the
distance file.

```
data(SixProteinFamilies)

##data preprocessing
pre=OneHot_Protein(PF00502)
data=pre$data1hot
Gsz=pre$Gsz

##fit models to get residuals
Gnm=length(Gsz)
allend=cumsum(Gsz) #ending position for each group
allstart=allend+1
allstart=c(1,allstart[-Gnm]) #starting position for each group

y1=as.matrix(data[,allstart[1]:allend[1]])
y2=as.matrix(data[,allstart[2]:allend[2]])
x=data[,-c(allstart[1]:allend[1],allstart[2]:allend[2])]
xGsz=Gsz[-c(1,2)]


mod1=ModFit(y=y1,x=x,xGsz=xGsz,lam1=0,lamG=0.07*(sqrt(xGsz*dim(y1)[2]/dim(x)[1])+sqrt(2*log(length(xGsz))/dim(x)[1])))
res1=mod1$res
mod2=ModFit(y=y2,x=x,xGsz=xGsz,lam1=0,lamG=0.07*(sqrt(xGsz*dim(y2)[2]/dim(x)[1])+sqrt(2*log(length(xGsz))/dim(x)[1])))
res2=mod2$res

##get p-values from different tests
CCA=TestCCA(res1,res2)$pval
L2=TestLS(res1,res2)$pval_chisq
SUP=TestLS(res1,res2)$pval_sup
```
For a full ROC curve and area under the curve (AUC), follow the
[all-pairs workflow](notes/contact-prediction.md). It uses a different
calibration from this single-pair example.

## Upstream comparison examples

The following examples document the original package. For the reproduced
PSICOV configuration, use [the validated flags](configs/extended.json).
The upstream example can activate automatic weighting in v2.4. GREMLIN,
plmDCA, mfDCA and GaussDCA were outside the reproduced comparison.

These upstream commands assume PF01037 inputs in the working directory.
The repository stores them in `data/`. Adjust input, executable and output
paths for each tool, including after changing MATLAB directories. PSICOV
and GREMLIN use TXT alignments. The other examples use FASTA.

### PSICOV

PSICOV can be installed from the official GitHub repository at https://github.com/psipred/psicov. After installation, run the following command in the terminal to obtain the scores for each pair of positions:

```
./psicov -d 0.03 -j 1 -g 1 -l PF01037.txt > PF01037.psicov.result.txt
```

### GREMLIN

GREMLIN can be installed from the official GitHub repository at https://github.com/sokrypton/GREMLIN/tree/master. After installation, run the following command in MATLAB to obtain the scores for each pair of positions.

```
gremlin('./PF01037.txt', './PF01037.gremlin.result.txt', 'apc', 0, 'reweight', 0)
```

### plmDCA

plmDCA can be installed from the GitHub repository at https://github.com/debbiemarkslab/plmc. The current pipeline does not directly output coupling scores without APC correction. Therefore, we first save the estimated model parameters and then manually compute the coupling scores for each pair of positions.

After installation, run the following command in the terminal to save the estimated parameters to a .params file. Note that, to run plmDCA without sequence reweighting, we set -s to the total number of sequences in the MSA (e.g., 35725 sequences for PF01037).

```
./plmc -o ./PF01037.params -t 1 -s 35725 -m 100 ./PF01037.fasta
```

Then run the following commands in MATLAB to obtain the final coupling scores (saved as results.txt).

```
cd('./plmc-master/scripts')

params=read_params('./PF01037.params')

L = size(params.Jij, 1);    % number of positions
q = size(params.Jij, 3);    % number of amino acid states

results = [];  % to store [i, j, score]

for i = 1:L
    for j = i+1:L
        Jij = squeeze(params.Jij(i, j, :, :));  % q x q coupling matrix
        score = norm(Jij, 'fro');               % Frobenius norm
        results(end+1, :) = [i, j, score];      % append to result
    end
end

writematrix(results, './PF01037.plmdca.result.txt', 'Delimiter', 'tab')
```

### mfDCA

mfDCA can be installed from the GitHub repository at https://github.com/utdal/py-mfdca. After installation, run the following Python commands to obtain the desired results.

```
from dca.dca_class import dca
import numpy as np
import time



pf = dca('./PF01037.fasta')
pf.mean_field(theta=1)  # disable reweighting

L = pf.couplings.shape[0]         # number of positions
scores = []
for i in range(L):
    for j in range(i+1, L):
        Jij = pf.couplings[i, j, :, :]      # q × q coupling matrix
        score = np.linalg.norm(Jij, 'fro')   # Frobenius norm
        scores.append((i+1, j+1, score))     # 1-based indexing if desired
np.savetxt('./PF01037.mfdca.result.csv',scores, delimiter=",")
```

### GaussDCA

GaussDCA can be installed from the GitHub repository at https://github.com/carlobaldassi/GaussDCA.matlab. After installation, run the following MATLAB commands to obtain the desired results.

```
R= gDCA('./PF01037.fasta', 'max_gap_fraction', 1, 'score', 'frob', 'theta', 0, 'min_separation', 1, 'apply_apc', false)
T = array2table(R, 'VariableNames', {'i', 'j', 'score'})

writetable(T, './PF01037.gaussdca.result.csv')
```
