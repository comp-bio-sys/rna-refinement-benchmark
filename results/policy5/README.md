# Does selecting by clashscore improve reference agreement?

## Original panels

**Methods.** We retrospectively evaluated a fixed rule for each refinement protocol. We selected the refined structure only when its current MolProbity clashscore was strictly lower. Ties retained the input. We calculated the paired difference in fixed-contact lDDT between this choice and each of two alternatives, always retaining the input or always taking the refined structure. We averaged predictions within RNA, then weighted RNAs equally. We obtained 95% percentile ranges from 50,000 joint resamples of 16 related-target blocks and 19 submission-source clusters. For each principal predictor we evaluated individual seed decisions, averaged the two decisions within each RNA and resampled whole RNAs. We performed no fitting or threshold optimization.

**Results.** Accelerated QRNAS was selected in 120 of 150 challenge predictions. Compared with retaining every input, the mean lDDT difference was +0.000696 (crossed 95% range −0.000433 to +0.002044). Compared with taking every refinement, it was −0.000004 (−0.000120 to +0.000130). Mean lDDT increased on 17 of 19 RNAs versus retaining inputs, but omitting the 29 predictions from the SimRNA source cluster reversed the overall mean to −0.000141. Seven of the nine gains above 0.005 came from that cluster. All nine were selected and no loss exceeded 0.005 in magnitude. Treating changes of at most 0.005 as neutral gave identical results for selection and universal refinement. On the ten additional RNAs, the rule selected 18/20 Boltz-2 and 20/20 Chai-1 refinements. Mean differences from retaining all inputs were −0.000820 and −0.001269, respectively. On the five RNAs retained after the retrospective family screen the corresponding differences were −0.000923 and −0.000541. All of these seed-level changes were within ±0.005.

### Comparing the four settings

Each value is the equal-target mean change in lDDT on the organizer references. Positive differences favor the selection rule. All four settings use the same 150 initial predictions on 19 targets.

| Protocol | Refined choices | Always refine vs keep | Rule vs keep | Rule vs always refine | Rule vs random choice within target |
|---|---:|---:|---:|---:|---:|
| Accelerated QRNAS, 50 steps | 120 | +0.0006991 | +0.0006955 | −0.0000036 | +0.0001877 |
| Standard QRNAS, 50 steps | 34 | −0.0000030 | +0.0000001 | +0.0000031 | +0.0000008 |
| Restrained OpenMM, vacuum | 123 | −0.0201633 | −0.0171965 | +0.0029668 | −0.0007398 |
| Restrained OpenMM, OBC2 | 123 | +0.0031316 | +0.0027702 | −0.0003614 | +0.0002155 |

Vacuum minimization illustrates why the two comparisons answer different questions. Rejecting some refined outputs reduced the mean loss relative to accepting every refinement. Retaining all inputs performed better. With OBC2 on these challenge models, accepting every refinement yielded the highest mean lDDT of the three fixed rules. No protocol showed a stable benefit from selection over both alternatives. These retrospective results cannot establish equivalence or justify a universal decision rule.

## Estimands and interpretation

Let C equal 1 when the final clashscore is lower, otherwise 0. Let D be final minus starting fixed-contact lDDT. At each prediction the rule's advantage over keeping the input is CD. Its advantage over refining is (C − 1)D. Both outcomes are observed for the same scored input. We used the first reference conformer for the principal local predictions. Decisions use the original clashscore precision in the tables. The comparator always selects the refined structure when defined, even if its clashscore increases. The rule must first generate and evaluate both structures, so the results address selection value only.

A diagnostic benchmark assigns the same number of refined choices uniformly within each RNA. Its expected improvement over keeping all inputs is the product of the within-RNA means of C and D. The rule's advantage is the mean of CD minus that product. This calculation is analytic. It is zero whenever all decisions on an RNA are identical. We recomputed it after every omission and within each bootstrap draw. A positive point estimate can occur despite a negligible difference from always refining. All four challenge intervals for this random-choice contrast include zero.

The difference in marginal gain rates from the original study cannot measure selection benefit. A binary lDDT gain endpoint structurally favors accepting all refinements since a retained input cannot register an improvement over itself. The paired magnitudes above allow both gains and losses. The alternative utilities `lddt_001` and `lddt_005` set D to zero where |D| ≤ 0.001 or |D| ≤ 0.005, respectively, retaining its original magnitude elsewhere. This is a descriptive sensitivity band on reference agreement. It never uses the reference to make a decision. The `neg_rmsd` utility is starting minus final RMSD in Å, so a positive value also favors the chosen structure.

The archive presents source dependence. Resampling related target blocks alone gave a +0.000392 to +0.001069 range for accelerated QRNAS versus keeping. The crossed range includes zero. Omitting each source cluster once gave point estimates from −0.000141 to +0.000845. Omitting each block once gave +0.000566 to +0.000760. Omitting the CASP16 pool and omitting RNA-Puzzles gave opposite signs against always refining. The primary target-weighted contrast of −0.0000036 against always refining is +0.0000042 under model weighting. The small differences are sensitive to population composition.

The 134-model analysis uses the previously mapped deposited reference coordinates for 17 targets and keeps the original measured clashscores. Its accelerated-rule contrasts are +0.000747 versus keeping and +0.000005 versus refining. The 137-model positive-baseline analysis removes 13 models that could never register a current clashscore decrease. Its corresponding contrasts are +0.000745 and +0.000006. Historical clashscores use the unrounded local reconstruction as a separate sensitivity analysis. They change the 150-model contrasts to +0.000723 and +0.000024. The score counts can change through the post-hydrogen atom denominator.

## Sampling and limitations

- We sampled 16 block labels and 19 source labels with replacement independently. Repeated source labels weighted every linked submission, including those from separate targets. We normalized source multiplicities within each RNA and weighted its mean by the sampled multiplicity of its block. This differs from a model-weighted pooled ratio. We recomputed denominators after omissions. In 5,208 of 50,000 draws at least one sampled target had no represented source. Such a target had zero weight for that draw. No entire challenge draw was empty.
- As a check on missing support we also applied independent positive Exp(1) weights to each block and source. This retains all 19 targets in every draw. The accelerated contrast versus keeping spans −0.000217 to +0.001994 and the contrast versus refining spans −0.000100 to +0.000113. The two resampling schemes address sensitivity to the data composition. Neither provides design-based population inference for this selected panel.
- The principal new predictors are Boltz-2 float32 (`full`) and portable CPU Chai-1 (`portable`). We analyzed them separately. Only two seeds per RNA were available. Each seed received its own decision before averaging. We resampled targets and kept the two seeds paired. We excluded the mixed-precision diagnostic. A seed-1 Chai-1 failure on 8K7W in vacuum and OBC2 excluded that RNA's pair under those protocols. Each therefore has 18 analyzed predictions from 20 planned, with 1 failure and 1 successful seed lacking a partner. The ten-target QRNAS samples and the five-target family subset have complete seed pairs. No failures were imputed and no rescue runs were substituted.
- The five-target set is nested in the original ten. Predictor, target, submission-source and reference choices limit generalization. Intervals are descriptive, unadjusted for multiplicity and potentially unstable with sparse clusters. Exact zeros can result from identical paired choices on every sampled target.

## Reproducibility

Run `python3 -B src/policy5.py --verify` from the repository root with NumPy 2.6.0. This recomputes the saved comparisons and checks the input, script and output hashes. The manifest includes both prediction seeds and the replication panel.

| File | Contents |
|---|---|
| [paper_table.csv](paper_table.csv) | Current clashscore and original lDDT. Includes planned, attempted, failed, excluded and available denominators. |
| [summary.csv](summary.csv) | All estimands, raw counts, equal-target and model means, paired percentile ranges, support diagnostics and alternative definitions. |
| [actions.csv](actions.csv) | Per-input choices and reference changes. Scopes overlap. |
| [attempts.csv](attempts.csv) | Seed records and complete-pair inclusion status. Each nested analysis has its own entries. |
| [target_means.csv](target_means.csv) | Per-RNA means and selection counts. |
| [omissions.csv](omissions.csv) | Recomputed raw lDDT contrasts after excluding each related block, source cluster or archive. |
| [uncertainty_sensitivity.csv](uncertainty_sensitivity.csv) | Challenge intervals using blocks alone or positive crossed weights. |
| [manifest.json](manifest.json) | Source and output SHA-256 digests, code digest, NumPy version, seed and draw count. |

The checker requires only [the policy script](../../src/policy5.py), the study tables listed under `inputs` in the manifest and the archived outputs. It does not import scoring or prediction software.
