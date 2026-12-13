# Does a disorder prediction change when the sequence around it changes?

[View the figures](https://hongruiliu.org/ai.html#disorder-scores) · [中文摘要](../README.zh.md) · [Original study](../METHODS.md)

I submitted all 440 public human sequences in the original audit to DR-BERT on Neurosnap. I checked the amino acid string and score count separately for each returned record. **60 records contained the entire submitted sequence but only 1,022 scores.** Pooling them without checking the coordinates would omit 26,100 residues, including 2,754 with overlapping disorder and molecular function annotations.

This is an exploratory analysis prompted by that observation. I use a strict score cutoff of > 0.5 throughout unless specified. A threshold crossing describes a prediction. It does not measure a conformational change.

## Hold the positions fixed

![Same 7,680 positions evaluated at four input lengths](context.svg)

In each of the 60 long proteins, I counted the same 128 positions, residues 448 to 575 inclusive. These positions were chosen geometrically, with no annotation filter. Each protein contributes equally. Windows are centered between residues 511 and 512.

| Input positions | Length | Mean score | > 0.4 | > 0.5 | > 0.6 |
|---|---:|---:|---:|---:|---:|
| 384 to 639 | 256 | 0.4041 | 3,558 | 3,235 | 2,871 |
| 256 to 767 | 512 | 0.2309 | 1,851 | 1,324 | 931 |
| 128 to 895 | 768 | 0.1371 | 605 | 401 | 265 |
| 1 to 1,022 | 1,022 | 0.1101 | 313 | 250 | 136 |

Comparing 256 with 1,022, the short input gave a higher mean score for **60 of 60** proteins. The count above 0.5 rose for 35 proteins and tied for 25. Across all 7,680 positions, 2,985 crossed the threshold toward a higher call, none toward a lower call. The paired difference was +38.9 percentage points (95% cluster bootstrap interval +27.8 to +50.0). Restricting the count to the middle 64 positions still gave 1,731 versus 141 of 3,840.

Input length, position within the input and flanking sequence change together. The shorter windows were scored in one additional job. The 1,022-position reference was reproduced separately for every chain. This design cannot isolate the cause of the shift or determine which score is closer to the physical state. The 60 proteins were selected by length. The interval describes variation across these proteins, without accounting for the exploratory choice of comparison.

## Similar totals can hide different positions

Only the 380 complete single-pass records enter this comparison. The target is the union of positions with both DisProt disorder and molecular function annotations, counted once per protein-position pair. The columns count positions pooled across proteins. Longer annotations contribute more. The [original audit](../README.md) also reports averages that weight each protein equally.

| AlphaFold confidence | Target positions | DR-BERT > 0.5 | IUPred-Short | Both |
|---|---:|---:|---:|---:|
| pLDDT ≥ 70 | 8,445 | 2,331 (27.6%) | 2,373 (28.1%) | 1,295 (15.3%) |
| pLDDT < 70 | 25,033 | 11,813 (47.2%) | 16,371 (65.4%) | 9,740 (38.9%) |

At or above 70, the two predictors differ by only 42 in total counts. They disagree on 2,114 individual positions. In FUS (P35637), among 120 target positions at or above 70, DR-BERT flags 7 and IUPred-Short flags 15, with 3 in common. Among 387 below 70, they flag 383 and 382, with 381 in common. Neither predictor observes PAR exposure or the history of a condensate.

Within the 169 complete proteins that also had other annotated disordered positions, the mean difference in DR-BERT positive fraction between the target and that remainder was +2.9 percentage points (95% interval −2.3 to +8.4). Unannotated function remains possible. The two groups do not clearly separate on this measure.

pLDDT measures confidence in predicted coordinates. IUPred-Short is the existing [MobiDB iups track](https://mobidb.org/statistics), using its deposited intervals. DR-BERT was fine-tuned using DisProt 9.2. Overlap with this cohort is possible, so these counts cannot establish independent accuracy or rank the methods.

## Account for the missing scores

| Original input | Proteins | Returned scores | Positions in chains | Target covered / total |
|---|---:|---:|---:|---:|
| Up to 1,022 | 380 | 172,329 | 172,329 | 33,478 / 33,478 |
| Longer | 60 | 61,320 | 87,420 | 5,553 / 8,307 |
| All | 440 | 233,649 | 259,749 | 39,031 / 41,785 |

I checked 131 overlapping 1,022-residue windows for the long proteins. Each first window matched all scores from its truncated record exactly. For length L, let m be the ceiling of (L − 1022) / 800. Zero-based starts are floor(i × (L − 1022) / m), for i from 0 to m. This covers the full span without padding. For a separate sensitivity analysis I averaged scores at each position across its covering windows, counting each position once and excluding the duplicate original prefix.

Of 45,508 positions with multiple window scores, 571 crossed 0.5 between windows. Among 8,307 long-chain target positions, 268 exceeded 0.5 after averaging, compared with 279 using only the earliest covering window and 340 using the latest. The corresponding total after averaging across long-chain windows and adding the complete short records was 14,412 / 41,785. This reconstruction cannot recover the context of an intact long chain. The contrast with the 380 shorter proteins conflates input length and biological composition.

## Recheck the numbers

Use Python and NumPy from the repository environment. From the repository root, run the following offline checks.

```sh
python comparison/check.py
python comparison/test_comparison.py
python comparison/figure.py
```

[coverage.csv](coverage.csv) contains the lengths, unique target and other disorder counts, high and low pLDDT strata, and counts for each method and their intersection. Only the 60 long rows use averaged windows for scores. [context.csv](context.csv) holds four paired rows per long protein. Each gt column counts scores strictly above the indicated hundredths. [overlap.csv](overlap.csv) summarizes the prefix and overlap checks. Paired intervals use 4,000 percentile bootstrap draws with seed 413 over connected components of shared reference or UniRef50 membership from the original 440. The context comparison has 58 components. The 169-protein comparison has 160.

The public tables suffice to repeat the summaries. For an optional check starting from the original private exports, the reducer expects a cached all.tsv and the 440 MobiDB JSON records matching the hashes in [data](../data). The four original-input export files are pilot.json, a.json, b.json and c.json. The two controls are windows.json and context.json. Files are identified by exact sequence within each analysis, independently of row order. Missing, duplicate, mismatched or unexpectedly shortened inputs raise an error. Use a fresh output directory.

```sh
python comparison/reduce.py /path/to/source-cache /path/to/exports /path/to/new-directory
```

The included checker verifies the released data and the reducer checks an existing export. Neither submits a job. The hosted model revision was not reported in the export. Repeating the hosted computation later may give different results.

## Sources and scope

Public human records from [DisProt](https://disprot.org/), [MobiDB](https://mobidb.org/), [AlphaFold DB](https://alphafold.ebi.ac.uk/) and [UniRef](https://www.uniprot.org/help/uniref) were aligned and reduced to counts. See [original methods and attribution](../METHODS.md) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Analysis date December 13, 2026.

- [Neurosnap Inc. (2022). Neurosnap, an online platform for computational biology and chemistry](https://neurosnap.ai/). [DR-BERT service](https://neurosnap.ai/how-to-use/DR-BERT).
- [Nambiar et al. (2024). DR-BERT, a protein language model to annotate disordered regions](https://doi.org/10.1016/j.str.2024.04.010).
- The repository license covers the analysis code. The free-plan predictions and their derivatives, including the derived counts and figure, remain subject to [Neurosnap's academic attribution and commercial-use terms](https://neurosnap.ai/terms). The code license grants no additional rights to those outputs.

AI-assisted computational analysis for Hongrui Liu. Only derived summaries and code are shared here. The raw job files and account details remain private.
