# What does a confidence cutoff hide in disordered proteins?

**Hongrui Liu** · Structural biology, protein disorder and machine learning

[Explore the cutoffs](explore.html) · [Methods and controls](METHODS.md) · [FUS case](results/fus.csv) · [中文摘要](README.zh.md)

In my work on FUS and poly(ADP-ribose), some of the biology I care about takes place in regions that are difficult to represent with a single structure. That raised a practical question. If I hide the low-confidence parts of an AlphaFold model, how much of the protein with documented molecular function can I still see?

Across **440 human proteins**, a pLDDT cutoff of 70 retains an average of **58.1% of the full chain** and **30.6% of the span annotated for both disorder and molecular function**. In 124 proteins, none of that overlapping span remains visible.

![Coverage curves and the fraction of proteins with no retained positions at 70](results/coverage.png)

Each protein counts once per group. The shaded band is a pointwise 95% cluster bootstrap interval. A region annotation can cover a whole chain. Coverage describes the extent of the annotation. It cannot establish which individual residues are necessary for function.

## How much surrounding sequence does a prediction need?

I sent the original 440 sequences to [DR-BERT on Neurosnap](https://neurosnap.ai/how-to-use/DR-BERT). The export contained a score for every residue in 380 proteins. For the other 60, the scores stopped at residue 1,022. That unexpected gap led to a second question. What happens to a prediction for the same position when I change the sequence around it?

[![The same 7,680 positions in 60 proteins. The percentage above 0.5 falls from 42.1% to 3.3% as input length grows.](comparison/context.svg)](comparison/README.md)

For each of the 60 proteins, I held residues 448 to 575 fixed. At the two extreme input lengths, 2,985 positions changed classification. The mean score was higher with the shorter input in all 60 proteins. Window length, distance to the ends and flanking sequence all changed together. I would check the input boundaries before interpreting a local score as evidence for a biological difference.

[Counts, controls and code](comparison/README.md) · [Website](https://hongruiliu.org/ai.html#disorder-scores) · [Nambiar et al. (2024)](https://doi.org/10.1016/j.str.2024.04.010) · [Neurosnap Inc. (2022)](https://neurosnap.ai/)

## The comparison that changed the interpretation

The 27.5 percentage point gap looks large against the whole chain. What if the comparison also has to be disordered?

In the 200 proteins with both kinds of disordered span, the function-annotated portion retains 28.2% and the remainder retains 26.8%. The paired difference is **+1.4 points** (95% interval −4.2 to +7.1). The remainder may have functions that have yet to be annotated. These data leave little basis for claiming a specific penalty for function within disorder.

Annotation width also matters. In 65 proteins with both short and broader records, positions covered by a function record of at most 50 residues retain 38.3%. Positions covered only by longer records retain 16.4%. The direction persists with 25 and 100 as the boundary. The eligible proteins change with that choice. [Paired comparisons](results/paired.csv)

## FUS makes the denominator visible

The [DisProt record for FUS](https://www.disprot.org/DP01102) includes broad RNA-binding and condensate annotations. I intersected those records and the other molecular function records with curated disorder, then checked the result against my [experimental structure atlas](https://github.com/rayliulhr/fus-structure-atlas/tree/8a86bbb35aaed818aa43433cc2d8e69fe251e96b).

| FUS evidence rule | Positions in overlap | At or above 70 | Below 70 with experimental coordinates |
|---|---:|---:|---:|
| All eligible records | 507 | 120 | 165 |
| Function records spanning at most 50 positions | 11 | 0 | 7 |
| Disorder supported beyond missing coordinates | 214 | 0 | 117 |

Those 165 positions below the cutoff appear in at least one experimental structure. Different experiments can capture different states. Coordinates alone cannot establish a role in RNA binding or condensate formation.

The condensate scaffold group is worth following up. Thirteen of 25 proteins retain no overlap at 70. Only four have enough additional, nonoverlapping annotations for a within-protein scaffold comparison. That makes a scaffold-specific explanation premature.

## Can a whole-protein score stand in for local coverage?

I trained ridge regression and random forests to estimate the **fraction of an already annotated span that passes the cutoff**. Proteins linked by a source reference or UniRef50 cluster stay in the same fold. The useful test is what happens when the model loses access to the target span's own confidence values.

| Inputs to the random forest | Held-out mean absolute error, percentage points |
|---|---:|
| Annotation geometry and record count | 28.23 |
| Same inputs plus whole-chain confidence summaries | 25.64 |
| Same inputs plus confidence summaries from outside the span | 27.91 |

All three rows use the same 411 proteins, folds and model settings. The remaining 29 have no positions outside the span. The apparent gain falls from **2.59 to 0.31 points** when the summaries exclude the span. The interval for that smaller improvement includes zero. Much of the apparent advantage is consistent with the whole-chain summary already containing part of the answer.

For a structural figure, I would show the confidence track and experimental annotation track together. For a quantitative comparison, I would report the denominator and the result after removing overlapping inputs. [Full benchmark](results/models.csv) · [Matched comparison](results/ablation.csv) · [Held-out estimates](results/held_out.csv)

## Reproduce the study

Python 3.14 was used for the reference run. The compact public snapshot supports the main analysis offline after installing the packages.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analyze.py
python figure.py
python report.py
python checks.py
```

Open the downloaded **explore.html** locally to move the cutoff. GitHub displays the HTML source in its file viewer. The [methods](METHODS.md) describe how to reconstruct the snapshot and the separate experimental cross-check.

## What this project contributes

Previous work has examined [conditional folding and AlphaFold confidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC10622901/). This repository contributes a reproducible comparison of annotation coverage, paired controls for disorder and annotation width, a test of overlapping model inputs, and a cross-check against experimental FUS structures. The analysis is exploratory. It does not assign new molecular functions or report new protein designs.

This is an AI-assisted computational project. Codex implemented the analysis, tests, figures and documentation around Hongrui Liu's research questions. The experimental observations and structure predictions come from the credited public sources. No unpublished lab records are included.
