# Does a lower clashscore identify more accurate RNA models after refinement?

**Yernur Kenzhegazin and Alan Berdigaliyev**  
[Structural Bioinformatics and RNA world](https://www.universite-paris-saclay.fr/en/education/masters-degree/bioinformatics/computational-biology/m2-genomics-informatics-mathematics-and-artificial-intelligence-health-and-environment-geniomhe) · M2-GENIOMHE-AI · Université Paris-Saclay

[Report (PDF)](Report.pdf) · [Supplement (PDF)](Supplement.pdf) · [Presentation (PowerPoint)](Presentation.pptx) · [Study index](STUDY_INDEX.md) · [Reproduction guide](REPRODUCE.md)

A lower clashscore indicates fewer severe atomic overlaps. Does it also identify the refinement that better preserves distances in the experimental structure? We measured both changes on the same RNA residues before and after refinement.

## Main findings

Among 150 challenge predictions covering 19 RNAs, 50 accelerated QRNAS steps lowered the clashscore in 120 models. Of those 120 models, **61 gained and 59 lost distance agreement**. Selecting refinements by clashscore alone gave almost the same mean lDDT as accepting every QRNAS refinement.

| Intervention on the same 150 predictions | Lower clashscore | Higher lDDT | Unchanged lDDT | Lower lDDT |
|---|---:|---:|---:|---:|
| Accelerated QRNAS | 120 | 78 | 0 | 72 |
| Restrained OpenMM in vacuum | 123 | 2 | 4 | 144 |

[Paired measurements](results/expanded/four_settings.csv) · [Endpoint summaries](results/review5/challenge_measures.csv) · [Decisions for individual predictions](results/policy5/actions.csv)

![Paired changes in stereochemistry and reference agreement across the challenge predictions](figures/Study5_challenge.png)

## Two predictors, two seeds and 15 RNA targets

We generated 60 sequence-only predictions with Boltz-2 and Chai-1. Fifteen additional Boltz-2 runs tested numerical precision. We averaged the two primary seeds within each RNA and predictor.

Four newly selected RNAs formed the primary replication panel. Both predictors had lower mean clashscores on all four after accelerated QRNAS. Mean lDDT improved on zero of four RNAs for Boltz-2 and one of four for Chai-1. Both Holm-adjusted exact *P* values were 0.25. The small panel limits inference. The [selection record](data/extension5/SELECTION.md) explains why 9M6B enters sensitivity analyses only.

The scoring definition also mattered. Switching OpenStructure stereochemical screening on or off reversed the direction of the mean lDDT change in [21 of 30 RNA–predictor pairs](results/review5/stereocheck_targets.csv). Those pairs share 15 RNAs. Historical sequence and family screens cannot establish complete independence from model training.

## Verify the results

Run from the repository root with Python 3.11 or newer. These checks use the standard library and the included files. They require no network connection, model weights or GPU.

```sh
python3 -B src/verify5.py --sums
python3 -B src/verify5.py
python3 -B src/check_results.py
```

The checks verify the file inventory, prediction records, atom mappings, paired measurements and headline statistics. The [reproduction guide](REPRODUCE.md) also covers regeneration of tables, figures and editable documents.

## Research materials

| Question | Files |
|---|---|
| Which challenge models were eligible? | [Protocol](PROTOCOL.md), [screening](data/screening.csv), [model sources](results/tables/model_metadata.csv), [method classification](results/curation/model_attribution.csv) |
| How did baseline geometry vary? | [By pool, method and length](results/tables/baseline_summary.csv), [correlations](results/tables/correlations.csv) |
| Which local predictions and refinements were attempted? | [Prediction protocol](data/run5s1/PROTOCOL.md), [285 attempts including three failures](results/review5/attempts.csv), [282 measured comparisons](results/review5/by_seed.csv), [two-seed means](results/review5/by_target.csv) |
| How robust are the conclusions? | [Primary tests](results/review5/primary_tests.csv), [decision analysis](results/policy5/README.md), [historical exposure](results/select5/exposure.csv), [alternative references](results/select5/copies/README.md), [historical clashscore comparison](results/rnaqua4/external_summary.csv) |
| Where are the methods and definitions? | [Source code](src), [data dictionary](results/review5/README.md), [figures](figures), [supplementary methods](Supplement.pdf) |

The public release includes the locally generated structures, their processed experimental references, refinement outputs, analysis code and numerical results. For third-party challenge models it provides source URLs, identifiers, checksums and derived measurements. The [data sources and software notes](REPRODUCE.md#data-sources-and-software) identify the original providers and the boundaries of the public release.
