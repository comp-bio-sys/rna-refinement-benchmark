# Reproducing the RNA refinement benchmark

The commands below run from the root of a clean checkout. Use an unchanged copy to check the published files. Use a second copy for regeneration because analysis scripts write to the results and figures directories.

## 1. Check the archive offline

Python 3.11 or newer is sufficient. Keep assertions enabled.

```sh
python3 -B src/verify5.py --sums
python3 -B src/verify5.py
python3 -B src/check_results.py
```

The first command verifies [SHA-256 digests](SHA256SUMS). The second checks the prediction manifests for the extension, ties scores to saved structures and validation records, and verifies the planned schedule, seed pairs, exact tests and reference masks. The third independently derives the principal counts from individual records, including the challenge decision rule and changes under two OpenStructure settings.

The expected totals are 75 local predictions, 285 planned comparisons, 282 usable comparisons and 132 complete two-seed means across protocols. The 60 primary predictions cover 15 RNAs. The other 15 predictions test mixed precision. The [attempt register](results/review5/attempts.csv) retains the unsuccessful runs. The [data dictionary](results/review5/README.md) defines the overlapping cohorts.

## 2. Regenerate tables and figures

The original analysis used CPython 3.12. The following commands use the saved measurements and local coordinates. Installation requires access to a package index. The analysis itself can run offline.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B src/policy5.py --verify
.venv/bin/python -B src/review5_analysis.py
.venv/bin/python -B src/profile5.py
.venv/bin/python -B src/masks5.py
.venv/bin/python -B src/figures5.py
.venv/bin/python -B src/verify5.py
.venv/bin/python -B src/check_results.py
```

The policy check recomputes all decision tables in memory with the recorded NumPy version, resampling schedule and source digests. The analysis scripts join individual records, calculate the two-seed contrasts, summarize baseline and intervention outcomes, rescore the alternative reference masks and draw the four figures. PDF metadata and rendering can depend on the platform. Compare the numerical results before interpreting a changed checksum.

## 3. Rebuild the report and supplement

```sh
.venv/bin/python -m pip install python-docx==1.2.0
.venv/bin/python -B src/manuscript_v5.py
.venv/bin/python -B src/supplement_v5.py
.venv/bin/python -B src/publication5_verify.py
```

The output files are `article/Report.docx` and `article/Supplement.docx`. The final command verifies the author and course lines, numerical claims, four main tables, four figures, ten supplement tables and report links. The PDFs were exported with LibreOffice using Times New Roman. Plots use DejaVu Sans.

## 4. Locate a prediction

| Input series | Original predictions and settings | Matched coordinates, scores and logs |
|---|---|---|
| Initial ten RNAs, seed 1 and precision controls | [Inputs and outputs](data/expansion) | [First series](results/expanded) |
| Initial ten RNAs, seed 2 | [Inputs and outputs](data/seed2) | [Second seed](results/seed2) |
| Five selected precision repeats | [Inputs and outputs](data/run5precision) | [Repeated controls](results/run5precision) |
| Five additional RNAs, seed 1 | [Inputs and outputs](data/run5s1) | [First seed](results/run5s1) |
| Five additional RNAs, seed 2 | [Inputs and outputs](data/run5s2) | [Second seed](results/run5s2) |

For example, the [first Boltz-2 prediction for 8HZE](data/run5s1/boltz/predictions/XB_8HZE_s1_fp32.pdb) has a [run manifest](data/run5s1/boltz/predictions/XB_8HZE_s1_fp32.json). Its [normalized input](results/run5s1/data/models/XB_8HZE_s1_fp32.pdb), [experimental reference](results/run5s1/data/references/X_8HZE.pdb) and [QRNAS output](results/run5s1/results/qrnas/XB_8HZE_s1_fp32.pdb) share a canonical heavy-atom mapping. Filter [individual measurements](results/review5/by_seed.csv) by that prediction ID and protocol.

## 5. Separate inference and refinement workflows

A fresh run needs separately installed predictors and weights. The [Boltz-2 setup](src/local_boltz_setup.sh) and [Chai-1 setup](src/chai_setup.sh) describe the isolated environments. The study used Boltz 2.2.1 and Chai Lab 0.6.1 on CPU, three recycles, 200 diffusion steps, one sample, and no templates or external alignments. The [sequence selection record](data/extension5/SELECTION.md) and [input lock](data/run5s1/locked.sha256) document the additional cohort.

The [Boltz-2 launcher](src/boltz5.py) uses `STUDY5_BRANCH=s1` or `s2` for the additional targets and `precision` for the diagnostic repeats. The [Chai-1 launcher](src/chai5.py) checks the target digest before starting. The [refinement workflow](src/score5.py) calls [CCTBX validation](src/validate5.py) and the [scoring functions](src/expansion_score.py). Use separate output locations for new runs. Some scripts reuse a saved output when its checks pass. Preserve the first-attempt failures when comparing results.

Full regeneration also depends on the external QRNAS and RNAdvisor installations, archived challenge inputs, original processing logs and predictor assets. The offline checks in sections 1–3 do not run inference or recreate those external services. The [historical comparison](results/rnaqua4/external_summary.csv) measures agreement with published scores. The local reconstruction did not reproduce every score.

## Data sources and software

* [CASP16 RNA predictions](https://predictioncenter.org/download_area/CASP16/predictions/RNA/) and [RNA-Puzzles Round V](https://github.com/RNA-Puzzles/RoundV_reproducibility) supplied the challenge models. See the [per-model sources](results/tables/model_metadata.csv), [archive digests](results/curation/source_checksums.csv) and retrieval scripts for [CASP](src/casp_download.py) and [RNA-Puzzles](src/puzzles_fetch.py). The public copy omits the third-party challenge coordinates, their refined derivatives and copied organizer score tables. The screening, case and two primary challenge comparison tables omit their raw sequence field. Original archive paths in the metadata identify the source files.
* The [Protein Data Bank](https://www.wwpdb.org/about/usage-policies) supplied the experimental structures for the local predictions. The reference tables for the [initial](data/expansion/targets.csv) and [additional](data/extension5/targets.csv) RNAs identify the entries. R1271 and R1293 retain [organizer reference provenance](results/refs4/artifacts.csv) without confirmed independent PDB accessions.
* The separate archived analysis uses RNA3D-Decoy by Chen Xiao and Yadi Hpoo, [Zenodo v1](https://doi.org/10.5281/zenodo.23086377), [associated preprint](https://doi.org/10.64898/2026.10.07.757332), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Predictions were filtered, canonicalized and refined.
* External software and checkpoints retain their own terms. See [Boltz](https://github.com/jwohlwend/boltz), [Chai Lab](https://github.com/chaidiscovery/chai-lab), [QRNAS](https://github.com/sunandanmukherjee/QRNAS), [OpenMM](https://openmm.org/) and [US-align](https://github.com/pylelab/USalign). No third-party software archive, container image or checkpoint is bundled.
