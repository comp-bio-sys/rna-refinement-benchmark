# Prediction records and outcome definitions

The 15 accessions in the principal two-stage benchmark each receive two predictions from each method. Ten additional mixed-precision runs use the first seed, and five diagnostic repeats use the second. The earlier feasibility series and the independent CPU comparison files are outside these denominators.

## Tables to use

| Table | Unit | Interpretation |
|---|---|---|
| [Attempts](attempts.csv) | prediction × intervention | One row per planned job. First failures and screening records remain explicit. Use the ID, series and protocol to locate a file. |
| [Model baseline](model_baseline.csv) | prediction | Geometry, resolution when available, inference time and reference scores before refinement. |
| [By seed](by_seed.csv) | observed comparison | One row per measured change, with its source and seed. Never assume every scheduled prediction has every protocol. |
| [By target](by_target.csv) | RNA × predictor × protocol | Means require two successful seeds. Within-RNA signs, NMR ranges and alternative scoring definitions remain linked. |
| [Cohorts](cohorts.csv) | prespecified or sensitivity panel | Indicator counts, paired gap and bounds, binomial intervals, threshold results, geometry and native scoring. A blank conditional contrast means there is no comparison group. |
| [Primary tests](primary_tests.csv) | predictor | The only two prespecified confirmatory tests. Target count is four. Exact discordance tests, adjusted together by Holm. |
| [Seed summaries](seed_summaries.csv) | panel × predictor × seed | Per-seed directions and magnitudes without averaging over seeds. |
| [Precision pairs](precision_pairs.csv) and [summary](precision.csv) | paired Boltz-2 settings | Float32 versus mixed bfloat16. The joint event is an increase in float32 angle-outlier percentage and decrease in mixed precision. |
| [Thresholds](thresholds.csv) and [hits](threshold_hits.csv) | sequence and qualifying alignment | Audit of identity and coverage. The transposed rule and a relaxed rule are sensitivity analyses only. |
| [Mask pairs](mask_pairs.csv), [target means](mask_targets.csv), [ranges](mask_spans.csv) | reference choice × residue mask | Whole-score recalculations, including omitted terminal positions. A negative-to-positive range indicates strict reversal. |
| [Baseline](baseline.csv), [correlations](correlations.csv), [measures](measures.csv) | panel and endpoint | Descriptive backgrounds and secondary directions. Means and medians are distinguished. The unit column separates models and two-seed target means. |
| [Site transitions](site_changes.csv) | evaluable sites pooled within analysis group | Number of fixed, persistent, introduced and absent outliers. The site count has no inferential weight. |
| [Challenge summary](challenge_measures.csv) | original 150 | Common-mask results, direction-specific counts, medians, quartiles and timing. |
| [Stereochemical screening](stereocheck_targets.csv) and [full-precision calls](stereocheck_states.json) | same 120 states under two settings | Exploratory OpenStructure rerun. Positive changes indicate improved lDDT. The contribution equals the screened change minus the unscreened one. A reversal requires a strict sign change between settings on the two-seed mean. |
| [Local historical service](historical.json) | structural state | The independently reconstructed calculation, with RPC and input digests. No original remote provider score is implied. |

The [decision analysis](../policy5/README.md) recomputes the three comparisons with fixed choices. The [alternative-copy study](../select5/copies/README.md) covers additional reference-based measures. [Numerical replay](../replay5/comparison.csv) and the [long-input control](../replay5/long/comparison.json) are additional tests of inference and do not increase the scientific sample.

## Identifiers and signs

`full` is unsteered float32 Boltz-2. `portable` is CPU Chai-1. `mixed` is the diagnostic bfloat16 Boltz-2 configuration. `qrnas` is the accelerated 50-step intervention. `qrnas_std` restores the standard step limits and electrostatics. `openmm` denotes restrained vacuum minimization and `obc2` its implicit-solvent control. `b_`, `a_` and `d_` indicate before, after and after minus before. Percentage changes in outlier rates are in percentage points. Negative clashscore or RMSD change is favorable. Positive lDDT or INF change is favorable.

`new4` contains 8HZE, 9HRF, 9EBV and 12CI. `new5` also includes 9M6B. `prior5` contains 8ZNQ, 23JZ, 9HRO, 8ITS and 9XAL. `prior10` is the unfiltered first batch. `pooled9` and `pooled10` combine the earlier screened five with the primary four or all five additions. `all15` includes the historically flagged RNAs. `strict` is empty because no new accession meets the extra requirements simultaneously. Additional omission rows describe sensitivity to overlap, assembly and reference choices. These are nested comparisons. Do not sum their sample sizes.

An interval across alternative copies or omitted sites is a deterministic range. It measures neither measurement error nor sampling uncertainty. Binomial intervals are descriptive illustrations for independently sampled targets. Reference choice was fixed across both seeds in every within-target contrast.
