# Experimental results and figure captions

## Section 4.1 · Recovery of permuted blocks

The [case-by-case results](section4.md) cover the two adapted families. The [historical PF00502 designs](tables/section4_historical.csv) are supplementary. Both CATParc and PSICOV achieved mean AUC 1.0000 in those smaller designs.

**ROC caption for PF01430 and PF02115.** Each panel shows the componentwise median ROC over 50 matched permutations at common score thresholds. The insets magnify the region with false-positive rate up to 0.10 and true-positive rate above 0.79. The red dashed line marks 0.05. Filled markers show median empirical Type I error and nominal power at p < 0.05. PSICOV has no rejection threshold. The accompanying AUC table averages replicate areas. Within-block pairs are nominal alternatives defined by the simulation design.

## Section 5.1 · Structural contact prediction

Across six families, 3,479 of 65,620 aligned position pairs met the supplied 4.5 Å contact threshold. CATParc had the highest AUC of the six evaluated methods in every family, with values ranging from 0.7660 for PF02823 to 0.8677 for PF13560. Its unweighted mean AUC was 0.8038, compared with 0.7106 for PSICOV. CATParc AUCs were 0.0199–0.0481 below the corresponding published values. MI and oracle ESM2 agreed with Table 1 to three decimals across all six families. The remaining methods showed discrepancies. The results support the same leading method among those tested, with limited numerical agreement.

**ROC caption.** Curves compare six methods on each family's supplied structural labels. The diagonal denotes chance discrimination. All alignment-column pairs enter the five alignment-based evaluations. ESM2 uses available residue pairs from the sequence selected by maximum observed AUC. Pair coverage is reported in the accompanying metrics table. This selection uses the evaluation labels.

## Independent extension · ESM2 sequence selection

We examined 20,206 eligible sequences across the six families. Giving each family equal weight, the best observed sequence AUC averaged 0.6734. The first eligible sequence averaged 0.6384, and the family medians averaged 0.6440. The mean oracle advantage over the first eligible sequence was 0.0350 AUC units and remained 0.0353 when restricted to common scored pairs. The largest unpaired gap was 0.0474 in PF13560. These descriptive differences quantify sensitivity to choosing a sequence with knowledge of the evaluation labels. They provide no estimate of prospective gains from a sequence selection rule.

**Extension caption.** Points indicate the first eligible sequence, median sequence AUC and maximum sequence AUC within each family. Lines join the first and maximum values. The median summarizes the distribution across eligible sequences. O–F and O–M in the table denote oracle minus first and oracle minus median. Paired O–F uses only jointly scorable pairs.

## Section 5.2 · Residue associations in PF00502

Among 142 contacts separated by at least seven alignment columns, positions 82 and 102 had the largest standardized CATParc statistic. Their supplied distance was 3.3841 Å. We applied the paper's residual analysis to 1,817 PF00502 sequences and all 270 possible combinations of the amino acids observed at the two sites. The original example used positions 23 and 30 of a different, class A beta-lactamase alignment with 8,403 sequences. This is a methodological adaptation.

| Position 82 | Position 102 | Joint count | Partial correlation | Signed Z |
|---|---|---:|---:|---:|
| Tyr (Y) | Cys (C) | 0 | −0.369 | −15.01 |
| Tyr (Y) | Gly (G) | 427 | +0.373 | +14.14 |
| Ile (I) | Cys (C) | 227 | +0.635 | +13.88 |
| Ile (I) | Gly (G) | 0 | −0.238 | −12.19 |
| Phe (F) | Asn (N) | 130 | +0.511 | +10.61 |
| Phe (F) | Cys (C) | 1 | −0.165 | −9.96 |

The two strongly positive combinations Y–G and I–C occurred in 427 and 227 rows, respectively. The corresponding crossed combinations Y–C and I–G were absent and had strongly negative statistics. A small glycine alongside a bulky tyrosine is consistent with a possible packing constraint. The I–C association may reflect a distinct local packing environment. A positive F–N signal alone cannot identify a particular chemical interaction. Shared ancestry, subfamily composition and alignment effects could also produce these patterns. The single reference distance cannot establish contacts for each residue combination. These data do not demonstrate substitution order, functional rescue or compensatory mutations.

At the cell level, 52 of 270 normal-reference p-values fell below 0.05 and 34 remained below 0.05 after within-pair Benjamini–Hochberg adjustment. These counts are exploratory because the same alignment was used to select the contact. Sparse cells warrant particular caution. N82–H102 had the largest absolute raw correlation (0.9998), but each amino acid appeared in just one row and Z was only 1.00.

**Heatmap caption.** Signed self-normalized statistics for 15 amino acids at position 82 and 18 at position 102. Red denotes positive and blue negative residual association. Labels mark the ten largest absolute statistics. Gaps are the omitted reference at both positions.

**Sankey caption.** The 23 largest of 48 estimable group links are shown. Ribbon width and color encode the largest singular value of the corresponding signed-statistic submatrix. The leading links were FWY–CIMLV (20.33), CIMLV–CIMLV (16.22) and FWY–AG (14.55). Norms measure magnitude only. The direction of the drawing indicates the two alignment columns and has no temporal interpretation.
