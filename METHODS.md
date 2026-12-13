# Study design and audit trail

## Population

Start with human records in [DisProt release 2026_06](https://www.disprot.org/release-notes), requesting nonobsolete, unambiguous annotations. The exact query is in [fetch.py](fetch.py). Keep proteins with a Molecular function record. Of 467 accessions, two isoform requests returned no usable MobiDB response, 20 lacked complete confidence scores and five had no eligible overlap. The remaining 440 form the cohort. See the [accession ledger](data/sources.csv).

For each accession, require human taxonomy, the same accession, exact sequence agreement at every retained input interval, one score per chain position and a UniRef50 identifier. Coordinates are one-based and inclusive. No alignment or isoform substitution is performed. Score values come from the MobiDB prediction-plddt-alphafold track multiplied by 100. The snapshot captures the served track, whose underlying AlphaFold version may differ from today's database. In FUS the scores agree with the pinned atlas within 0.051 points and give identical classifications at 70.

## Coverage

Let D be the union of DisProt disorder intervals (IDPO:0000002), and F the union of Molecular function intervals. The target T is their intersection. Each position counts once within a protein. For each cutoff from 0 to 95 in steps of 5, divide the number of positions in T at or above the cutoff by the size of T. Average across proteins with nonempty T. The zero column gives the fraction with no retained positions. The pooled column weights proteins by target size. At 70 the pooled result is 23.6%, compared with 30.6% under equal protein weights.

The three named groups restrict F to the exact terms GO:0005515, GO:0003723 and GO:0140693 respectively. They can overlap. Descendant terms are not propagated. Each group recomputes its own T. FUS uses all molecular functions. The cutoff of 70 is a familiar local confidence threshold. It has no special status as a functional boundary.

## Controls and uncertainty

* **Rest** uses D outside F in the same protein. The absence of an annotation is an unknown.
* **Short** uses positions covered by at least one function interval of length 50 or less. **Broad only** excludes those positions from T. The width controls repeat the contrast at 25 and 100. Width can reflect assay design, curation or biological extent.
* **Alternative disorder evidence** drops disorder records supported by missing coordinates in X-ray or cryo-EM models (ECO:0006220 and ECO:0006224) before forming D. Other evidence can overlap the excluded records.
* **Distinct references** requires two different PubMed identifiers at a position, one supporting disorder and one supporting molecular function. Separate papers may still share data.
* Paired comparisons use only proteins eligible on both sides. Subsets therefore have their own denominators. The four-protein scaffold comparison is descriptive.
* Shared source identifiers or UniRef50 membership connect proteins transitively into 405 components. Bootstrap whole components 4,000 times with replacement, retaining their sizes, then take the 2.5th and 97.5th percentiles of protein means or paired differences. Intervals are exploratory and pointwise. They omit database selection, annotation uncertainty and variation across model releases. A single FUS example has no interval.

## Model audit

At 70 the outcome is target coverage, a continuous fraction. It can be calculated exactly given the target mask and local scores. The regression asks how much information survives when only coarse summaries are available. It has no sequence input and produces no activity or binding predictions.

Five GroupKFold partitions hold out whole connected components. There are 439 distinct UniRef50 IDs, so the grouping mainly guards against shared publications. It provides limited evidence about transfer across distant protein families. Component assignments and folds are saved with each prediction.

The metadata features are log chain length, disorder fraction, target fraction, mean normalized distance of target positions to the nearest terminus, target run count and log(1 + molecular function record count). The confidence features are mean pLDDT divided by 100 and the fraction passing 70. The matched ablation recomputes both features outside T. It keeps the target geometry fixed and changes only the confidence summaries. It is a diagnostic for shared information. It cannot uniquely partition the cause of an error reduction.

Compare training mean, training median, the uncalibrated passing fraction, ridge regression (training-fold standardization, alpha 5), and a random forest (250 trees, minimum leaf size 8). Use fixed settings, seed 413 and predictions clipped to [0,1]. Report pooled out-of-fold MAE, RMSE and mean signed prediction error. The delta column subtracts metadata-only forest MAE. Negative favors the row model. Bootstrap intervals condition on fixed held-out predictions and omit refitting variation. On the matched subset the whole-summary gain is 2.59 points (1.51 to 3.70), and the outside-only gain is 0.31 (−0.13 to 0.75). The train-median baseline is important because many proteins have zero coverage.

## Source reconstruction

Use a clean checkout. The main offline snapshot contains threshold counts, summary features and source IDs. Raw sequences stay in the ignored cache. The separate FUS cross-check requires the public inputs.

```sh
python fetch.py
python verify_sources.py
python prepare.py
python fus.py
python analyze.py
python figure.py
python report.py
python checks.py
git diff -- data results
```

The fetcher reuses .cache. The verifier compares the DisProt hash and every MobiDB response hash, including the two unavailable entries. If it reports drift, retain the shipped snapshot for exact comparison and label any refresh separately. Stop before prepare.py to avoid replacing the snapshot. Different library versions may change numerical rounding or image rendering.

The FUS check uses the pinned [atlas table](https://github.com/rayliulhr/fus-structure-atlas/blob/8a86bbb35aaed818aa43433cc2d8e69fe251e96b/results/residues.csv) (SHA256 e6aef5bed7e81a86d639af95b36eecfd4a1144d6b0a8370d607af57cc8718e77). Observed means coordinates exist in at least one mapped experimental chain. A union across entries can include different partners, constructs and conditions.

## Credits

Public inputs accessed December 6, 2026. The tables here combine, filter and summarize records from [DisProt](https://www.disprot.org/), [MobiDB](https://mobidb.org/), [AlphaFold DB](https://alphafold.ebi.ac.uk/faq), [UniRef](https://www.uniprot.org/help/uniref) and the linked atlas based on PDB and SIFTS. Credit the original providers when reusing their data. DisProt and AlphaFold DB provide data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source references for each included protein are preserved in data/snapshot.json.

## Sequence context follow-up

The [DR-BERT comparison](comparison/README.md) uses the same locked inputs. It reports native coverage separately from overlapping windows, pairs identical positions across input lengths and compares two disorder predictions within confidence strata. Its derived tables and figure are subject to [Neurosnap's terms](https://neurosnap.ai/terms) separately from the code license.
