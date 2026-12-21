# Contact prediction by sequence separation

**CATParc's all-pair advantage did not persist over longer sequence separations.** CATParc had the highest local AUC in five of six families. At separations of 24 positions or more, both ESM2 selections outperformed CATParc in every family. The first eligible ESM2 sequence was chosen without looking at contact labels, so this finding also holds without oracle selection.

## Methods for the paper

We stratified the existing Section 5.1 predictions by absolute separation between the original, one-based alignment positions of each pair. We used the verified mapping from scored columns to the packaged alignment as a proxy for residue numbering. The four prespecified bins were local (1–5), short (6–11), medium (12–23) and long (≥24). We retained the original structural labels (supplied distance ≤4.5 Å) and score definitions. We held the original best-AUC ESM2 sequence and the first eligible sequence fixed within each family across all bins. Our primary analysis compared all methods on the intersection of scorable pairs and averaged family-specific ROC AUCs with equal weight. We also evaluated each method on all its available pairs and pooled raw scores across families within each bin. Differences subtract the comparator's AUC from CATParc's AUC on identical pairs. This is an independent stratified reanalysis of the existing predictions.

## Results for the paper

On the shared set of 64,536 pairs, CATParc had the highest mean local AUC (0.6864), ahead of PSICOV by 0.0532. The advantage reversed beyond five positions. At long range, CATParc averaged 0.6073, trailing PSICOV by 0.0623, first-eligible ESM2 by 0.3027 and oracle ESM2 by 0.3236. CATParc still exceeded L2, SUP and MI by 0.0747, 0.0421 and 0.0565, respectively. The differences are calculated before rounding. Performance did not decline monotonically with separation.

| Separation | Contacts | Noncontacts | CATParc | L2 | SUP | MI | PSICOV | ESM2 oracle | ESM2 first |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Local | 2,109 | 1,645 | **0.6864** | 0.5653 | 0.5655 | 0.5896 | 0.6332 | 0.5985 | 0.5744 |
| Short | 224 | 4,084 | 0.6071 | 0.5810 | 0.6137 | 0.6168 | 0.6932 | **0.9567** | 0.9483 |
| Medium† | 281 | 7,708 | 0.7055 | 0.6057 | 0.6283 | 0.6379 | 0.7476 | **0.9632** | 0.9553 |
| Long | 839 | 47,646 | 0.6073 | 0.5326 | 0.5652 | 0.5508 | 0.6696 | **0.9309** | 0.9101 |

Counts sum across families. AUCs give each family one vote. † PF13560 contributes six medium-range contacts and 504 noncontacts. Its unusually high CATParc AUC (0.9861) has little positive-class support. Omitting this family from the medium-range comparison lowers the CATParc mean to 0.6493, compared with 0.6982 for PSICOV and 0.9475 for first-eligible ESM2. This sensitivity uses the same five families for every method.

### Family and structural variation

| Structural group | Families | Local CATParc | Long CATParc | Long PSICOV | Long ESM2 first | Long ESM2 oracle |
|---|---|---:|---:|---:|---:|---:|
| α-helical | PF13560, PF00502 | 0.7074 | 0.6201 | 0.7162 | 0.9727 | 0.9675 |
| β-sheet | PF02115, PF02823 | 0.6821 | 0.6135 | 0.6205 | 0.8831 | 0.8959 |
| Mixed | PF01037, PF01430 | 0.6696 | 0.5884 | 0.6721 | 0.8743 | 0.9293 |

PF01430 was the exception to CATParc's local lead, with PSICOV at 0.7108 versus 0.6217. Long-range CATParc AUC varied from 0.5162 in PF01037 to 0.6609 in PF02115. PF02115 was the only family in which CATParc exceeded PSICOV at long range (0.6609 versus 0.5757). The two mixed families also differed sharply at long range (0.5162 and 0.6605). These within-group differences caution against attributing the results to fold type alone.

The first eligible ESM2 sequence exceeded the fixed oracle at long range in PF01037, PF13560 and PF02823. The oracle maximized AUC across **all** pairs in its family, so it need not win within any particular bin.

### Why the original and stratified rankings differ

An all-pair AUC compares a randomly chosen contact with a randomly chosen noncontact, awarding half credit to ties. A local contact and a long-range noncontact can be compared in that calculation. They cannot be compared in a single-bin ROC. Local contacts accounted for 2,109 of 3,453 shared contacts, whereas long-range pairs accounted for 47,646 of 61,083 shared noncontacts.

Averaged across families, **80.2% of contact–noncontact comparisons crossed bin boundaries**. We separated those comparisons from ones within the same bin and verified that their weighted sum recovered each family's overall AUC.

| Score | Overall AUC | Within the same bin | Across different bins |
|---|---:|---:|---:|
| CATParc | 0.8039 | 0.6416 | 0.8432 |
| PSICOV | 0.7103 | 0.6725 | 0.7219 |
| ESM2 first | 0.6379 | 0.8504 | 0.5873 |
| ESM2 oracle | 0.6732 | 0.8768 | 0.6224 |

These are equal-family means on common pairs. Within each family, the two conditional AUCs weight comparisons by their actual frequency. In particular, the same-bin value weights bin AUCs by contacts × noncontacts. CATParc's stronger cross-bin discrimination helps explain its overall lead. This decomposition does not establish which biological or statistical mechanism produced the score differences.

### Sensitivity and limitations

- **Pooling changes the question.** Concatenating common raw scores gives local AUCs of 0.6032 for CATParc, 0.6219 for PSICOV and 0.6237 for oracle ESM2. The local lead depends on giving families equal weight. Pooled long-range AUCs were 0.6182, 0.6856 and 0.9243, respectively, with first-eligible ESM2 at 0.8759. PF01430 alone supplied 26,968 of the 48,485 long-range pairs. Pooled ranks compare scores across families whose scales and contact prevalence can differ.
- **Coverage.** Using every method's available pairs gives long-range family means of 0.6078 for CATParc, 0.6694 for PSICOV, 0.9102 for first-eligible ESM2 and 0.9309 for oracle ESM2. The main conclusion is stable to the common-pair restriction. The intersection can still favor well-aligned regions.
- **Coordinate uncertainty.** The supplied FASTA identifiers do not establish a mapping to an ungapped native reference or PDB chain. Restoring omitted alignment columns moved 299 pairs, including 14 contacts, relative to compressed indices. The largest absolute CATParc AUC change was 0.0229 for short-range PF01430. The long-range ordering of CATParc relative to PSICOV and both ESM2 selections was unchanged in both affected families. The underlying atom definition of the supplied distances was not independently verified.
- **Interpretation.** Only two families represent each structural group. Length, alignment depth, conservation, phylogeny and the distribution of separations inside the open-ended long bin can differ. Pairs share residues and labels, and the ESM2 oracle uses the evaluation labels. These are descriptive estimates with no test of significance or independent validation of model generalization. A high AUC alone cannot establish precision among the top-ranked pairs when contacts are rare.

## Suggested captions

**Table — Mean contact discrimination by sequence separation.** Entries are equally weighted means of six family-specific ROC AUCs on shared, scorable pairs. Pos. and Neg. sum contacts and noncontacts across families. Bold marks the largest mean in each row. ESM-O and ESM-F denote the fixed family-wide oracle and first eligible ESM2 sequence. † PF13560 has only six medium-range contacts.

**Figure 1 — Contact discrimination across sequence separations.** Each point is the mean of six family-specific ROC AUCs on pairs scored by all methods and both ESM2 selections. The dotted horizontal reference denotes chance ranking. The dagger indicates that one medium-range estimate depends on six contacts. Lines connect ordered categories and do not imply equal distances between bins.

**Figure 2 — Separation profiles by family.** Each panel uses the same AUC scale and the common scored pairs within that family. Separation bins are 1–5, 6–11, 12–23 and ≥24 original alignment positions. Shading and the dagger highlight the sparse PF13560 medium-range group. ESM2 sequence choices are fixed across bins.

**Figure 3 — Long-range contact ROC curves.** Curves compare pairs separated by at least 24 original alignment positions. Panel headings give contacts divided by all eligible common pairs. Diagonals indicate chance discrimination. The symbols identify methods at intervals along each curve and carry no threshold interpretation.
