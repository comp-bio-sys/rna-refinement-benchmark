# Brief 5 study index

**Yernur Kenzhegazin and Alan Berdigaliyev**  
M2-GENIOMHE-AI · Structural Bioinformatics and RNA world

The week numbers follow the project brief. They identify the corresponding analyses and files. Dates, selection rules and run identifiers are recorded in the protocols and run logs.

| Week | Analysis | Records |
|---|---|---|
| 1 | Three-model validation and refinement test | [Model IDs](data/smoke.txt), [QRNAS runs](results/pilot/pilot3.csv), [geometry measures](results/tables/baseline_archived.csv), [RNAdvisor interaction scores](results/rnmore/smoke_mc.csv), [OpenStructure scores](results/rnmore/smoke_ost.csv) |
| 2 | Pool selection, method classification and related work | [Screening](data/screening.csv), [metadata](results/tables/model_metadata.csv), [method attribution](results/curation/model_attribution.csv), report references 1–8 |
| 3 | Methods, endpoints and sampling | [Challenge protocol](PROTOCOL.md), [panel](data/panel.txt), [local prediction protocol](data/run5s1/PROTOCOL.md), [locked inputs](data/run5s1/locked.sha256) |
| 4 | Baseline geometry | [180 eligible submissions](results/tables/baseline_archived.csv), [archived neural predictions](results/tables/baseline_modern.csv), [locally generated predictions](results/review5/model_baseline.csv) |
| 5 | Clashes, bond and angle outliers, suite conformers and puckers by method and length | [Grouped statistics](results/tables/baseline_summary.csv), report Table 2 |
| 6 | QRNAS pilot on 50 inputs | [Pilot identifiers](data/pilot.txt), [run times and outcomes](results/pilot/pilot50.csv) |
| 7 | Matched comparison on 150 inputs | [Panel](data/panel.txt), [QRNAS log](results/pilot/primary150.csv), [mapped changes](results/tables/paired_qrnas.csv) for rows with `panel=True` |
| 8 | Primary geometry and accuracy comparison | [Improvement, tie and loss counts](results/review5/challenge_measures.csv), report Figure 1 and Supplementary Table S1 |
| 9 | Second protocol on the same 150 inputs | [Restrained OpenMM runs](results/openmm_runs.csv), [paired measurements](results/tables/paired_openmm.csv), [four matched settings](results/expanded/four_settings.csv) |
| 10 | Accuracy changes and stereochemical defects repaired or introduced | [Site transitions](results/review5/site_changes.csv), [outcomes](results/review5/measures.csv), Supplementary Table S9 |
| 11 | Pre-refinement correlations and model choice | [Challenge correlations](results/tables/correlations.csv), [local correlations](results/review5/correlations.csv), [decision analysis](results/policy5/README.md) |
| 12 | Extended pool and cases | [QRNAS on all 180 eligible predictions](results/qrnas_runs.csv), [30 additional OpenMM attempts](results/openmm_extension_runs.csv), [eight case selections](results/tables/cases.csv), supplementary case studies |
| 13 | Sensitivity to refinement settings, random seeds and steric definitions | [Protocol contrasts](results/expanded/four_contrasts.csv), [paired seeds](results/review5/by_seed.csv), [historical scoring](results/rnaqua4/external_summary.csv), [screening comparison](results/review5/stereocheck_targets.csv) |
| 14 | Frozen results and figures | [File inventory](SHA256SUMS), [plotting code](src/figures5.py), [figures](figures) |
| 15 | Report sources and computational checks | [Report source](src/manuscript_v5.py), [supplement source](src/supplement_v5.py), [reproduction guide](REPRODUCE.md), [independent arithmetic](src/check_results.py) |
| 16 | Final report, repository and presentation | [Report](Report.pdf), [supplementary tables](Supplement.pdf) and [presentation](Presentation.pptx) |

## Interpretation of the denominators

The 50-model pilot is part of the 150-model panel. Both primary interventions returned results for every model in that panel. The separate extension contained 30 additional models. Two vacuum OpenMM runs in that extension failed. The complete QRNAS comparison therefore has 180 observations, and the complete-case vacuum comparison has 178.

In the local benchmark, 60 principal predictions represent two predictors and two seeds on 15 RNA targets. Fifteen additional precision controls bring the total to 75. Three of the 285 scheduled comparisons did not return usable outputs. Their identifiers and causes are retained in the [attempt ledger](results/review5/attempts.csv).

The primary steric measure was MolProbity clashscore. The original RNAQUA client was tested against a local reconstruction as a sensitivity analysis. The reconstruction did not reproduce all published values. Two challenge references have [verified organizer coordinates](results/refs4/artifacts.csv) without a confirmed external PDB accession. [Exposure checks](results/select5/exposure.csv) cannot establish complete independence from model training.

