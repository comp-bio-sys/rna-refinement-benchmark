"""Main report. Run from the project root after reproduce_v5.sh extension."""
from journal5 import *
setup('Does a lower clashscore identify more accurate RNA models after refinement?')
h('Abstract')
abstract=('Does removing steric clashes make an RNA prediction more accurate? Among 150 challenge predictions for 19 RNAs, 50 accelerated QRNAS steps lowered the clashscore in 120 models. Of these, 61 gained and 59 lost agreement with experimental interatomic distances. Accepting only lower-clashscore refinements changed mean accuracy by −0.000004 on a zero-to-one scale compared with accepting every refinement. The gain over keeping every input depended on which modeling groups were included. A separate benchmark tested Boltz-2 and Chai-1 on 15 RNA targets at two seeds. Four new primary targets and one conditional case were selected before prediction. All 16 primary refinements passed the rule. After averaging seeds, the local Distance Difference Test improved on zero of four targets for Boltz-2 and one for Chai-1. Switching on stereochemical screening in the same scoring program changed seven of these eight comparisons from losses to gains. Across all 15 targets, screening reversed 21 of 30 comparisons. A score that incorporates stereochemistry can reward steric relief even when the predicted distances agree less well with experiment. Reporting both outcomes makes that distinction visible.')
assert len(abstract.split())<=200,len(abstract.split())
para(abstract)
h('Introduction')
para('A clashscore can be calculated for any predicted RNA model, including one with no known structure. It is tempting to accept a refinement whenever that number falls. The decision requires evidence that removing a local overlap also improves the relative positions of atoms elsewhere in the molecule.')
para('RNA-Puzzles and the Critical Assessment of Structure Prediction (CASP) have documented the wide range of geometric and structural errors in RNA models (1–4). Refinement algorithms address these errors in different ways (5,6). Evaluation packages can combine geometric checks with reference-based scoring (7). This creates a particular difficulty for a refinement study. If a violation directly reduces the reference score, correcting it can improve both reported endpoints through the same calculation.')
para('Here the local Distance Difference Test (lDDT) measures agreement with an experimental reference without penalties for bad geometry (8). Two questions follow. How often do clashscore and lDDT improve together? Does the clashscore change help choose the more accurate member of a pair? The second question requires comparison with the accuracy obtained by keeping every input or accepting every refinement.')

page('Materials and methods')
h('Challenge predictions and reference coordinates',2)
para('The analysis used CASP16 server and Server-E submissions and standard-track RNA-Puzzles Round V predictions (2–4,9,10). In each pool the first numbered submission per target and group was eligible. The first number need not indicate the highest confidence. Reference files came from the organizers, including the updated R1211 coordinates and solution 0 for RNA-Puzzles. An independent mapping to deposited coordinates was possible for 17 of 19 retained targets.')
para('A continuous RNA segment of 25–120 nucleotides had to match exactly and cover at least 90% of both chains. Only unique terminal trims were allowed. The retained residues needed a complete canonical heavy-atom set and successive O3′–P distances of at most 4 Å. The comparison excluded 5′ phosphates, solvent, ions, original hydrogens, ligands, molecular partners and noncanonical substituents. Missing positions were never fitted. All coordinate comparisons used the same ordered sites on both sides of an intervention.')
para('Of 180 eligible predictions, 75 per pool were selected by cycling through targets in a seeded hash order (seed 120126). A 50-model pilot preceded completion of the 150-model panel. Additional analyses covered the remaining 30 predictions, an alternative sample without duplicate starting coordinates and 57 archived neural predictions drawn from RNA3D-Decoy (11,12). The latter supplied a separate test of reference variability.')
h('Sequence-only predictions and the chronology of selection',2)
para('Boltz-2 and Chai-1 (13,14) were evaluated on the same sequences. The initial local benchmark contained ten targets. A retrospective screen for historical exposure retained five. A second search permitted several copies of one RNA entity and fixed the selected sequences before inference. It identified four primary additions and one assembly-uncertain case. Both predictors were run on all five additions. The four primary additions tested a pattern observed in the earlier results. The combined nine-target analysis was descriptive.')
para('Historical Protein Data Bank (PDB) windows ended on 1 June 2023 for Boltz-2 and 12 January 2021 for Chai-1. Global edit similarity or uninterrupted query coverage of at least 80% triggered a flag. A gapped local match required both 80% paired coverage and 80% identity. Infernal 1.1.5 screened 4,108 Rfam 14.9 families at their gathering thresholds (15,16). A match to a family with a historical structure or a seed alignment with at least 90% identity over 80% of the query also triggered exclusion. Flags were pooled across predictors. The public R-SIM listing supplied a separate accession check (17).')

page('Reference selection and model generation')
para('The expanded search covered 189 PDB entries. Review of sources and constructs admitted 47 to coordinate inspection. Twenty-four had an eligible complete chain, 13 passed the history and prior-study filters, and five remained after choosing one example per family. Selection favored a monomer assignment, an unmodified terminus, shorter length, higher resolution and finally accession order. The first complete chain in lexical order was retained. No target was replaced after generation.')
tcap('**Table 1. Additional experimental references selected before prediction.** All five were determined by X-ray diffraction. Length refers to the RNA entity used for inference.')
table(['PDB','Chain','nt','Å','Construct and reference choice'],[
 ['8HZE','A',35,'1.59','Clivia aptamer (18). The solution study supports a monomer. The deposit labels a dimer and links an extra nucleotide outside the polymer.'],
 ['9HRF','A',70,'1.60','Class V GTP aptamer (19). Alternate A at U44 had the higher occupancy (0.569). The ligand was omitted.'],
 ['9EBV','A',81,'2.52','yjdF riboswitch (20). The canonical G mask excludes terminal GDP phosphates. A short contact prompted a separate copy comparison.'],
 ['12CI','A',82,'2.59','Dopamine aptamer (21). Both RNA copies were complete. The construct has an older guanine riboswitch scaffold.'],
 ['9M6B','D',42,'2.61','Xanthine/guanine aptamer (22). The assembly is dimeric. Only chain D was complete. This case enters sensitivity analyses only.']],
 [.67,.56,.42,.49,4.35],10.3,(0,1,4))
note('The measured contact in 9EBV and the scaffold review were follow-up observations. The choice of chain and the distinction between four primary targets and 9M6B preceded inference.')
h('Local inference',2)
para('For each of 15 sequences, one prediction per seed (1 and 2) was generated with each predictor. Both used three recycles, 200 diffusion steps, one sample, and no templates or external alignments. Confidence scores were never used for selection. The principal Boltz-2 runs used release 2.2.1, the unsteered structure checkpoint and float32 on two CPU threads. A diagnostic used bfloat16 mixed precision on the first ten targets at seed 1 and on the earlier retained five at seed 2.')
para('The Chai Lab 0.6.1 CPU implementation used the released model weights, a single empty alignment row and four threads for the new inputs. Matrix products used float32 arithmetic on bfloat16 operands before conversion back to bfloat16. Computation on shortened arrays was conditional on paired checks against padded arrays. Full-width runs repeated the complete sampling trajectory for the shortest and longest new RNAs. The supplement documents these implementation choices and controls.')


page('Refinement and measurement')
h('Four interventions on matched starting structures',2)
para('QRNAS 0.3.2 (5) ran for 50 steps with a 12 Å van der Waals cutoff and automatic base-pair detection and restraints. The accelerated protocol increased MAXSTEP from 10⁻⁴ to 0.02 and MINSTEP from 10⁻⁸ to 10⁻⁵ and disabled electrostatics. This intentionally nonstandard protocol was the main intervention. The standard-limit control restored both limits and electrostatics. All 150 challenge predictions also received 500 standard steps. A 30-model experiment varied electrostatics and search limits separately.')
para('OpenMM 8.6.1.dev-b399af4 used the AMBER RNA.OL3 force field (23,24). Harmonic restraints of 1,000 kJ mol⁻¹ nm⁻² anchored each heavy atom to its starting position. Minimization used no cutoff or constraints, a 10 kJ mol⁻¹ nm⁻¹ tolerance and at most 100 iterations. A vacuum calculation was paired with an OBC2 implicit-solvent calculation using dielectric constants of 1 and 78.5. The new runs fixed hydrogen preparation at seed 120126 and one CPU thread before import. Force evaluation used one thread and deterministic forces. No experimental restraints were applied. A finite result at the step limit does not establish convergence.')
h('Steric and covalent geometry',2)
para('MolProbity in CCTBX 2025.11 (25,26) assessed each structure after independent hydrogen placement with Reduce 4.17. Probe 2.27 counted nonbonded overlaps of at least 0.4 Å per 1,000 evaluated atoms. Raw counts and a 0.5 Å threshold tested dependence on normalization and severity. Bond and angle outliers exceeded or met four restraint standard deviations. Suite conformers and sugar puckers were scored on evaluable sites. Before–after outlier percentages used the common evaluable restraints. Continuous angle error was the mean absolute deviation from corresponding experimental angles in degrees.')
h('Agreement with experiment',2)
para('For each inter-residue heavy-atom pair separated by at most 15 Å in the reference, the score was the fraction of absolute distance errors strictly below 0.5, 1, 2 and 4 Å. The unweighted mean over pairs was the primary lDDT. Atom labels remained fixed. Secondary definitions omitted OP1 and OP2 or retained only residues at least six positions apart. Heavy-atom root mean square deviation (RMSD) used a least-squares fit with a proper rotation. Interaction network fidelity (INF) divided the shared labeled pairs and stacks by the geometric mean of their counts. Barnaba 0.1.9 provided interactions, torsions and sugar pseudorotation (27). Independent distance and quaternion calculations checked numerical agreement (28). OpenStructure 2.9.2 was rerun on identical coordinates with its stereochemical checks enabled and disabled (Supplementary Table S10).')

page('Statistical analysis')
h('Paired endpoints and the unit of analysis',2)
para('Changes were final minus initial. A steric improvement required a strictly lower clashscore. An accuracy gain required a strictly higher lDDT. Ties counted as neither gains nor losses. The challenge proportions weight each prediction equally. Related targets were grouped into 16 blocks by pairing PZ16a/b, R1209/R1296 and R1263/R1264. Percentile intervals used 10,000 resamples of entire blocks. A sensitivity analysis of the rate difference independently resampled 16 target blocks and 19 modeling-source clusters in 100,000 draws (seed 20261229).')
para('For the local benchmark, changes were averaged over seeds within each RNA and predictor before counting directions. A missing seed excluded the target from that paired estimate. Bounds allow each missing target to favor either indicator. Seed-specific changes and the number of cases improving at both seeds are reported separately. The first deposited conformer was primary. Alternative conformers or chains were applied to both seeds together. Conformers and seeds never counted as additional RNAs.')
para('Two tests were specified before prediction on the four new primary targets. For each predictor, an exact two-sided binomial test compared clash-only with accuracy-only improvements, conditional on their sum and assuming equally probable directions under the null. Holm correction covered both tests. With four observations, the minimum unadjusted P is 0.125. Exact binomial intervals illustrate the uncertainty under independent sampling. The selected panel cannot estimate population prevalence. The ±0.001 and ±0.005 lDDT bands are sensitivity thresholds without biological calibration.')
h('A decision rule that uses no reference coordinates',2)
para('The rule accepts the refined coordinates only when the clashscore falls. Otherwise the starting structure is retained. Let d be the lDDT change for a prediction and let A equal one for acceptance and zero otherwise. The difference from always retaining the input is A × d. The difference from always refining is (A − 1) × d. The random comparator chooses the same number of refinements uniformly within each RNA. Its expected improvement is the acceptance fraction multiplied by that RNA’s mean change.')
para('Contrasts were averaged first within RNA and then across RNAs with equal weight. For the challenge panel, independent resampling of the 16 target blocks and 19 source clusters gave 50,000 crossed replicates (seed 504271). Alternative calculations resampled blocks alone or used strictly positive exponential weights. Local contrasts resampled whole RNAs. The rule was developed after the challenge analysis and fixed before testing the new predictions. Other comparisons are descriptive.')


page('Results')
h('Starting geometry varied by method and target',2)
para('Among 180 eligible challenge submissions, 164 contained a clash, 124 a bond outlier and 155 an angle outlier. At least one suite outlier occurred in 175 and a pucker inconsistency in 126. The 64 predictions assigned to deep learning had a median clashscore of 3.77, compared with 0.69 for human-guided submissions and 109.42 for physics-based workflows. Clashes occurred in 61 of the 64 deep-learning models. Method labels describe workflows reported by the submitting groups. The mix of RNAs and prior optimization differed among groups.')
tcap('**Table 2. Baseline stereochemistry in the full challenge cohort.** Values are medians across submissions. The three sections describe the same 180 models.')
base=select(data('tables/baseline_summary'),source='archived')
labels={'deep learning':'Deep learning','fragment assembly':'Fragment assembly','human-guided':'Human-guided','physics':'Physics-based','unclassified':'Unclassified'}
rows=[]
for r in base:
 if r['stratum'] not in ['pool','method_family','length_bin']:continue
 name=labels.get(r['level'],r['level'])+(' nt' if r['stratum']=='length_bin' else '')
 rows.append([name,r['n']]+[f(r[k],2) for k in ['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']]+[f(r['b_lddt'],3)])
assert len(rows)==10
table(['Group','n','Clashes','Bonds','Angles','Suites','Puckers','lDDT'],rows,[1.52,.38,.77,.71,.75,.73,.84,.74],10)
note('Clashes are reported per 1,000 evaluated atoms. Bond, angle, suite and pucker entries are outlier percentages. Classification is by dominant method. Each prediction contributes once to each section.')
h('A low initial clashscore was a weak indicator of accuracy',2)
para('Across the 180 unrefined models, Spearman’s correlation with lDDT was −0.173 for clashscore and −0.405 for the fraction of angle outliers. Within the 18 targets represented by at least four models, median correlations were −0.190 and −0.625, respectively. The middle half of the within-target clashscore correlations spanned −0.355 to +0.125. A favorable association across different submissions does not establish that decreasing a score within one submission improves its fold.')
h('Excluding duplicate submissions had little effect on the counts',2)
para('The selected 150 predictions represented 147 distinct starting coordinate sets. Accelerated QRNAS lowered clashscore in 120/150 and increased lDDT in 78/150. After replacing the three duplicates according to the original sampling order, the counts were 120 and 75. Median lDDT change in the initial sample was +0.000082.')

page('Steric improvement and reference accuracy diverged')
para('For accelerated QRNAS, the difference between the two improvement rates was 28.0 percentage points (95% target-block interval 18.0–38.3). Resampling both targets and sources widened the interval to 0.0–55.2 points. Of the 120 models with a lower clashscore, 61 improved and 59 lost lDDT. Of the other 30, 17 improved. The higher marginal frequency of clash relief did not translate into a higher conditional probability of an accuracy gain.')
chart('challenge','**Figure 1. Paired outcomes for the same 150 predictions under four protocols.** (A) Counts of strict improvements. (B) Each point is one prediction, displaced vertically for visibility. Blue points have a lower clashscore. Grey points have an unchanged or higher score. Dark ticks denote medians. A common horizontal scale shows the near-zero changes under standard-limit QRNAS.')
tcap('**Table 3. Refinement effects on the challenge panel.** Counts show favorable changes unless marked as a median. Time is the median wall time per input in seconds.')
def line(k,title):
 a=stat(k,'d_lddt')
 return [title,stat(k,'d_n_clashes')['negative'],stat(k,'d_angle')['negative'],a['positive'],fmt(a['median'],6),stat(k,'d_rmsd')['negative'],stat(k,'d_inf')['positive'],f(stat(k,'refine_s')['median'],1)]
table(['Protocol','Raw ↓','Angle ↓','lDDT ↑','Median Δ','RMSD ↓','INF ↑','Time'],[line(k,n) for k,n in methods],[1.29,.61,.77,.71,.94,.83,.68,.62],9.5)
note('Raw counts refer to clashes. Angle denotes the percentage of angle outliers on the common four-protocol mask. Median Δ is the lDDT change. Times include concurrent computation.')
para('Standard-limit QRNAS decreased 34 normalized clashscores but only 29 raw counts. The five other decreases followed changes in the hydrogen denominator. Both OpenMM conditions lowered clashscore in 123 cases. Their accuracy effects differed sharply. Median ΔlDDT was −0.02026 in vacuum and +0.00234 with implicit solvent. Only two vacuum refinements improved lDDT, compared with 104 using OBC2.')

page('Does selecting by clashscore improve accuracy?')
para('The selection rule accepted 120 accelerated refinements. Against always keeping the input, its mean lDDT advantage was +0.000696 with equal weight per RNA. Accepting every refinement gave +0.000699. The rule therefore gave up 0.000004 on average relative to always refining. Among the 150 predictions, all nine gains above 0.005 were accepted. Seven came from the same SimRNA source cluster. No loss exceeded 0.005 in magnitude.')
chart('decision','**Figure 2. Accuracy of the selection rule relative to three alternatives.** Positive values favor the rule. Points show equal-target mean differences after accelerated QRNAS. Lines show 95% resampling ranges. Target and source weights varied independently in the main calculation. Positive weights retained every cluster. The deposited-reference analysis covers the 134 models with mapped structures. Random choice matches the number accepted within each target.')
para('Resampling target blocks alone gave a positive range against keeping the input (+0.000392 to +0.001069). Varying both target and source weights gave −0.000433 to +0.002044. Omitting the 29-model SimRNA cluster reversed the point estimate to −0.000141. Relative to uniform random choice within each RNA, the mean advantage was +0.000188 (−0.000142 to +0.000484).')
para('The choice of comparator also mattered for the other interventions. In vacuum, selecting by clashscore gained 0.00297 versus taking every refinement, but lost 0.01720 versus keeping every input. With OBC2, the rule gained 0.00277 versus keeping the input and lost 0.00036 versus always refining. A steric filter did not reliably improve on the better fixed choice.')


page('A two-seed test on additional RNA targets')
def describe(g):
   r=co('new4',g)
   return r['clash_down']+'/4 lower clashscores and '+r['lddt_up']+'/4 lDDT gains'
para('Both seeds were obtained for each of the five additions with both predictors. On the four primary RNAs, averaging the changes within target gave '+describe('full')+' for Boltz-2 and '+describe('portable')+' for Chai-1. The mean lDDT changes ranged from −0.00165 to −0.00013 for Boltz-2 and from −0.00126 to +0.00023 for Chai-1. The sole Chai-1 gain was on 9HRF. All eight changes were smaller than 0.005 in magnitude.')
chart('targets','**Figure 3. Within-target changes after accelerated QRNAS.** Each row pairs the two seeds for one RNA. Circles denote seed 1 and triangles seed 2. A short dark tick marks their mean. The upper group contains the four primary additions. The asterisk denotes 9M6B, the conditional case. The lower group contains the earlier five. A negative change favors refinement in A and a positive change favors refinement in B.')
p1,p2=(one(tests,group=g) for g,_ in pred)
para('The discordant counts, clashscore only versus lDDT only, were '+p1['clash_only']+' versus '+p1['accuracy_only']+' for Boltz-2 and '+p2['clash_only']+' versus '+p2['accuracy_only']+' for Chai-1. The two-sided exact P values were '+f(p1['raw_p'],3)+' and '+f(p2['raw_p'],3)+' (Holm-adjusted '+f(p1['holm_p'],3)+' and '+f(p2['holm_p'],3)+'). This design cannot distinguish modest differences or support equivalence.')

page('How often did improvement recur at both seeds?')
tcap('**Table 4. Target-level counts under different eligibility rules.** The first four outcome columns use the mean change across seeds. The final two require concordant individual seed signs for lDDT.')
rows=[]
for scope,label in [('new4','New primary'),('new5','New + 9M6B'),('prior5','Earlier screened'),('pooled9','Combined primary'),('pooled10','Combined + 9M6B'),('prior10','Earlier unfiltered'),('all15','All accessions')]:
   for g,name in pred:
       r=co(scope,g);rows.append([label,name]+[r[k] for k in ['n','clash_down','d_n_clashes_neg','lddt_up','joint','d_lddt_both_up','d_lddt_both_down']])
table(['Panel','Predictor','n','CS ↓','Raw ↓','L ↑','Both','L ↑↑','L ↓↓'],rows,[1.55,.87,.35,.55,.68,.5,.61,.66,.68],9.8,(0,1))
note('CS denotes normalized clashscore, Raw denotes the number of clashes and L denotes lDDT. Both requires lower mean clashscore and higher mean lDDT. ↑↑ and ↓↓ require the same direction at both seeds. Panels overlap. Each predictor is analyzed separately.')
h('Selection relative to fixed choices',2)
for g,name in pred:
   a=act('primary5','qrnas',g);z=act('primary5_plus_family5','qrnas',g);r=co('pooled9',g)
   para(name+' passed the clashscore rule in '+a['selected']+'/'+a['models']+' new primary runs. The rule changed mean lDDT by '+fmt(a['vs_keep'],6)+' versus keeping every input and '+fmt(a['vs_refine'],6)+' versus always refining. On the nine combined targets, these contrasts were '+fmt(z['vs_keep'],6)+' and '+fmt(z['vs_refine'],6)+'. Mean lDDT improved by more than 0.001 on '+r['gain_001']+'/9 and declined by more than 0.001 on '+r['loss_001']+'/9.')
para('Neither predictor gained lDDT at both seeds on any new primary RNA. Every new primary run passed the rule. Its equality with always refining therefore follows directly from the decisions. There were no rejected refinements with which to estimate discrimination. The earlier five were selected retrospectively. Neither seeds nor predictors increase the number of independent RNA targets.')

page('Numerical precision changed the apparent benefit')
para('In the earlier five screened RNAs, accelerated QRNAS decreased angle-outlier percentages for mixed-precision Boltz-2 and increased them for float32 on every RNA at each seed. At seed 2 the respective medians moved from 29.10% to 8.11% and from 0.14% to 5.76%. The mixed-precision endpoint remained worse on this summary despite a large improvement from baseline.')
chart('precision','**Figure 4. Angle outliers before and after the same intervention.** Each line joins a single starting model to its refinement. Circles and triangles distinguish seeds. Vertical scales differ because the mixed-precision starting errors were much larger. These are five targets observed twice per precision, with the same checkpoint and three recycles.')
para('Across target means, median changes in absolute angle error were −1.78° in mixed precision and +1.42° in float32. The corresponding median lDDT changes were +0.00677 and −0.00099. The five paired reversals at both seeds give a descriptive exact interval of 47.8–100%. The seed-2 check follows inspection of seed 1. It replicates the numerical condition on the same targets.')
para('None of the five reproduced the reversal with standard-limit QRNAS. Vacuum minimization reproduced it in four evaluable pairs at both seeds. One pair lacked a finite output at seed 1. The diagnostic therefore depends on the refinement protocol as well as the starting coordinates.')
long=json.loads(Path('results/replay5/long/comparison.json').read_text())
assert long['atoms']==1749 and long['different_atoms']==0 and long['byte_identity']
para('At seed 1 on 8HZE, a repeat Boltz-2 run and a full-width Chai-1 run each reproduced all 750 stored atom positions. On 12CI at seed 2, the full-width Chai-1 output matched all 1,749 positions. Each file matched its repeat byte for byte. The full-width Chai-1 runs retained the single alignment row, masked attention and CPU arithmetic. They test array shortening within this implementation.')


page('Sensitivity to references and scoring conventions')
h('Experimental coordinates',2)
para('For the 134 challenge predictions with mapped PDB coordinates, accelerated QRNAS improved lDDT in 73 against the full organizer reference, 75 on its restricted atom mask and 71 after replacing its coordinates with the deposited structure. The remaining 16 predictions belong to R1271 and R1293. The RNA-only and hybrid-complex organizer archives agree for both targets. Neither has a verified external accession. Assigning any improvement pattern to these 16 yields 71–87 possible total gains. Clashscore still improves 22.0–32.7 percentage points more often. The conditional difference in gain rates between accepted and rejected refinements spans −10.0 to +8.3 points.')
para('In the archive test, 17/49 models with multiple experimental conformers changed the sign of ΔlDDT across conformers. In 9EBV, the deposited GDP1 O6–C80 N4 distance was 1.310 Å in copy A, where a covalent link was annotated, and 3.209 Å in copy M. The comparison therefore retained the locked copy, used M independently and repeated scoring without the implicated sites.')
spans=select(get('mask_spans'),protocol='qrnas')
a=[r for r in spans if r['code']!='9M6B']
assert len(a)==8
para('Changing the reference copy, U44 alternate site or the inclusion of terminal and flagged sites reversed the mean effect in '+str(sum(r['flip']=='True' for r in a))+'/8 primary target–predictor comparisons. The full range for each target is reported in Supplementary Table S4. These sensitivity calculations do not rerun or select a prediction.')
h('Stereochemical screening reversed the direction of lDDT changes',2)
para('An independent RNA-Puzzles clash workflow (29) passed archived inputs through the original RNAQUA client and RNAdvisor with a locally reconstructed service. The reconstruction matched all three examples used for development but only 16/38 Round I and 65/581 distinct Round V published scores exactly. Its largest Round V error was 52.56 per 1,000 atoms. Using this definition instead of current MolProbity increased the count of accelerated QRNAS clash improvements from 120 to 127. The original deployed service remains unverified.')
para('A follow-up calculation held the OpenStructure scorer, coordinates and mapping fixed and varied only stereochemical screening. Without screening, one of eight primary target–predictor pairs gained lDDT. With screening, all eight gained. The sign reversed for 13/18 pairs on the combined nine RNAs and 21/30 on all 15 (Supplementary Table S10). The two predictors share targets. These counts describe paired sensitivity to scoring and do not provide independent replicates.')

page('Discussion')
para('On these predictions, a lower clashscore was useful evidence of steric relief but a weak basis for choosing coordinates by reference accuracy. The distinction matters because a selection rule can look favorable against one baseline while losing to another. For vacuum minimization the rule rejected some harmful changes. The larger gain would have come from keeping every unrefined input. The solvent comparison also shows that identical clash-improvement counts can accompany very different accuracy changes.')
para('The geometry results caution against calling a model cleaner on the basis of clashes alone. Accelerated QRNAS increased the percentage of angle outliers in 135/150 predictions and raised mean absolute angle error in 138/150. In 109 models, lower clashscores coincided with more angle outliers. On the common sites within each pair, the procedure resolved 5,626 angle violations but introduced 14,747 (Supplementary Table S9). The standard-limit control produced much smaller changes. Steric relief, covalent geometry and reference agreement can move in different directions even with an unchanged atom set.')
h('What the exposure screen can establish',2)
para('The selected sequences were distinct under the specified rules. Those rules missed relationships at other levels. A post-selection US-align comparison (30) aligned 58 positions between 12CI and the older 4FE5 scaffold with an RMSD of 2.95 Å. The 12CI study identifies a guanine riboswitch parent (21). The 23JZ experiment used an older crystallization scaffold (31). The class V GTP aptamer had prior solution-structure evidence, and yjdF belongs to a known Rfam family. Structural precedent may matter even when exact sequence matches are absent (32).')
def changes(label):
   return ' and '.join(co(label,g)['lddt_up']+'/'+co(label,g)['n'] for g,_ in pred)
para('Removing 23JZ and 12CI left seven combined targets, with mean lDDT gains in '+changes('no_documented_scaffolds')+' for Boltz-2 and Chai-1, respectively. Removing all hits at the relaxed Rfam rule of 80% coverage and 80% identity gave '+changes('pooled_relaxed')+'. Complete checkpoint training lists were unavailable. These analyses cannot certify training independence.')
h('Scope of the result',2)
para('The precision experiment concerns one pinned CPU release. Reports of device-dependent automatic casting and a subsequent upstream correction predate this comparison (33–35). The observed reversal does not characterize all releases or GPU inference. The selected RNAs are short and often ligand-bound. Predicting an isolated chain can penalize a plausible unbound state. No new target satisfied every additional restriction on copy number, terminal chemistry, alternate sites and assembly. Generalization to large RNAs or complexes remains open.')

page('Conclusions')
para('On the challenge panel, accepting only lower-clashscore refinements gave nearly the same mean distance accuracy as accepting all accelerated refinements. On the four new primary RNAs, the rule accepted every refinement and could not distinguish beneficial from harmful changes. The two-seed extension shows why both absolute starting quality and the settings used to generate a prediction belong in a refinement benchmark. A screened score measures a combination of geometry and distance agreement. Reporting the unscreened distance change alongside it reveals which component improved.')
h('Data availability')
para('The accompanying repository contains the analysis code, selection criteria, residue maps, predicted and experimental coordinates, refinement results and validation records. The README describes how to verify the file checksums and recalculate the tables and figures from archived measurements. The reproduction guide describes the separate procedure for generating new predictions. Model weights and third-party software are available under their respective licenses.')
p=para('Public inputs are traceable to ',11.5)
for label,url,after in [('CASP16','https://predictioncenter.org/download_area/CASP16/',' and '),('RNA-Puzzles Round V','https://github.com/RNA-Puzzles/RoundV_reproducibility',', as well as the '),('Protein Data Bank','https://www.rcsb.org/',' and the archived prediction collection (11,12).')]:
 link(p,label,url,11.5);style(p.add_run(after),11.5)
h('Supplementary data')
para('Supplementary Methods and Tables S1–S10 specify cohort construction, software settings, paired changes by endpoint, sensitivity to reference choice, source dependence, precision controls and the outcomes of failed calculations. Individual results are recorded in the accompanying machine-readable tables.')
h('Acknowledgements')
para('The study uses models, structures and assessment resources released by the CASP, RNA-Puzzles and structural biology communities.')



page('References')
ref(1,'Carrascoza F et al. Evaluation of the stereochemical quality of predicted RNA 3D models in the RNA-Puzzles submissions. RNA 28, 250–262 (2022).','10.1261/rna.078685.121')
ref(2,'Bu F et al. RNA-Puzzles Round V. Blind predictions of 23 RNA structures. Nature Methods 22, 399–411 (2025).','10.1038/s41592-024-02543-9')
ref(3,'Westhof E et al. The RNA-Puzzles assessments of RNA-only targets in CASP16. Proteins 94, 218–229 (2026).','10.1002/prot.70052')
ref(4,'Kretsch RC et al. Assessment of nucleic acid structure prediction in CASP16. Proteins 94, 192–217 (2026).','10.1002/prot.70072')
ref(5,'Stasiewicz J et al. QRNAS. Software tool for refinement of nucleic acid structures. BMC Structural Biology 19, 5 (2019).','10.1186/s12900-019-0103-1')
ref(6,'Tsukiyama S et al. RNArefine. AI-guided atomic-level refinement of RNA structures. bioRxiv preprint (2026).','10.64898/2026.06.26.734804')
ref(7,'Bernard C et al. RNAdvisor 2. A unified platform for RNA 3D model quality assessment using metrics, scoring functions, and meta-metrics. Scientific Reports 15, 41487 (2025).','10.1038/s41598-025-23326-y')
ref(8,'Mariani V et al. lDDT, a local superposition-free score for comparing protein structures and models using distance difference tests. Bioinformatics 29, 2722–2728 (2013).','10.1093/bioinformatics/btt473')
ref(9,'Kretsch RC et al. Functional relevance of CASP16 nucleic acid predictions as evaluated by structure providers. Proteins 94, 51–78 (2026).','10.1002/prot.70043')
ref(10,'Magnus M et al. RNA-Puzzles toolkit. A computational resource of RNA 3D structure benchmark datasets, structure manipulation, and evaluation tools. Nucleic Acids Research 48, 576–588 (2020).','10.1093/nar/gkz1108')
ref(11,'Chen X et al. RNA3D-Decoy. A large-scale benchmark dataset of AI-generated RNA structure models for quality assessment. bioRxiv preprint (2026).','10.64898/2026.10.07.757332')
ref(12,'Xiao C and Hpoo Y. RNA3D-Decoys, version 1.0. Zenodo dataset (2026).','10.5281/zenodo.23086377')
ref(13,'Passaro S et al. Boltz-2. Towards accurate and efficient binding affinity prediction. bioRxiv preprint (2025).','10.1101/2025.06.14.659707')
p=para('14.   Chai Discovery. Chai-1. Decoding the molecular interactions of life. Technical report (2024). ',10.5,4,1.02)
link(p,'Report','https://chaiassets.com/chai-1/paper/technical_report_v1.pdf')
ref(15,'Nawrocki EP and Eddy SR. Infernal 1.1. 100-fold faster RNA homology searches. Bioinformatics 29, 2933–2935 (2013).','10.1093/bioinformatics/btt509')
ref(16,'Kalvari I et al. Rfam 14. Expanded coverage of metagenomic, viral and microRNA families. Nucleic Acids Research 49, D192–D200 (2021).','10.1093/nar/gkaa1047')
ref(17,'Krishnan SR et al. R-SIM. A database of binding affinities for RNA–small molecule interactions. Journal of Molecular Biology 435, 167914 (2023).','10.1016/j.jmb.2022.167914')
page('References continued')
ref(18,'Huang K et al. Structural basis of a small monomeric Clivia fluorogenic RNA with a large Stokes shift. Nature Chemical Biology 20, 1453–1460 (2024).','10.1038/s41589-024-01633-1')
ref(19,'Stafflinger H et al. Crystal structure of the class V GTP-binding RNA aptamer bound to its ligand. GTP recognition by a topologically complex intermolecular G-quadruplex. Nucleic Acids Research 53, gkaf1315 (2025).','10.1093/nar/gkaf1315')
ref(20,'Spradlin SF et al. Structural and functional clues challenge the hypothesis that the yjdF riboswitch is natively regulated through broad recognition of azaaromatic compounds. Nucleic Acids Research 53, gkaf1278 (2025).','10.1093/nar/gkaf1278')
ref(21,'Siwik SH et al. Structure of a dopamine-binding RNA aptamer reveals metal-mediated ligand recognition. Nucleic Acids Research 54, gkag1189 (2026).','10.1093/nar/gkag1189')
ref(22,'Worldwide Protein Data Bank. Crystal structure entry 9M6B. Released 16 September 2026.','10.2210/pdb9M6B/pdb')
ref(23,'Eastman P et al. OpenMM 8. Molecular dynamics simulation with machine learning potentials. Journal of Physical Chemistry B 128, 109–116 (2024).','10.1021/acs.jpcb.3c06662')
ref(24,'Zgarbová M et al. Refinement of the Cornell et al. nucleic acids force field based on reference quantum chemical calculations of glycosidic torsion profiles. Journal of Chemical Theory and Computation 7, 2886–2902 (2011).','10.1021/ct200162x')
ref(25,'Williams CJ et al. MolProbity. More and better reference data for improved all-atom structure validation. Protein Science 27, 293–315 (2018).','10.1002/pro.3330')
ref(26,'Richardson JS et al. RNA backbone. Consensus all-angle conformers and modular string nomenclature. RNA 14, 465–481 (2008).','10.1261/rna.657708')
ref(27,'Bottaro S et al. Barnaba. Software for analysis of nucleic acid structures and trajectories. RNA 25, 219–231 (2019).','10.1261/rna.067678.118')
ref(28,'Horn BKP. Closed-form solution of absolute orientation using unit quaternions. JOSA A 4, 629–642 (1987).','10.1364/JOSAA.4.000629')
ref(29,'Cruz JA et al. RNA-Puzzles. A CASP-like evaluation of RNA three-dimensional structure prediction. RNA 18, 610–625 (2012).','10.1261/rna.031054.111')
ref(30,'Zhang C, Shine M, Pyle AM and Zhang Y. US-align. Universal structure alignments of proteins, nucleic acids, and macromolecular complexes. Nature Methods 19, 1109–1115 (2022).','10.1038/s41592-022-01585-1')
ref(31,'Tsuzuki K et al. RNA-binding landscape of amiloride. Large-scale profiling and structural basis of U-U mismatch recognition. RSC Chemical Biology 7, 998–1005 (2026).','10.1039/D6CB00055J')
ref(32,'Lee Y et al. Template-based RNA structure prediction advanced through a blind code competition. Nature Methods (2026).','10.1038/s41592-026-03293-6')
for i,label,url in [(33,'ozvoz. CPU inference and distorted bond lengths, 6 March 2026.','issues/653'),(34,'Christopher-Lee-McClendon. Device-specific autocasting, 20 March 2026.','issues/662'),(35,'Steier J. CPU precision correction, merged 29 May 2026.','pull/670')]:
 p=para(str(i)+'.   '+label+' ',10.3,4,1.02);link(p,'Boltz '+url,'https://github.com/jwohlwend/boltz/'+url,10.3)
save('Report')
