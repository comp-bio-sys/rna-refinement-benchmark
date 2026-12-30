"""Supplementary methods and quantitative checks for the report."""
from journal5 import *
setup('Supplementary methods and results')
para('**Does a lower clashscore identify more accurate RNA models after refinement?**')
h('Challenge selection and atom correspondence',2)
para('The CASP16 pool began with server or Server-E groups on 13 short RNA targets. The RNA-Puzzles archive contained 1,304 standard-track submissions across 19 labels. The initial curation removed 53 without a verified reference deposition, 125 with multiple RNA chains, four submitted after the deadline and three with systematic labeling anomalies. The first numbered submission was taken for each target–group pair among the remaining 1,119. Sequence, continuity and atom checks limited eligibility to 87 CASP16 and 93 RNA-Puzzles predictions.')
para('Prediction and reference were ordered by aligned polymer position and canonical atom name. The complete mapped atom set had to survive refinement. At R1288, A52 has its own chain label, but the flanking O3′–P distances of 1.605 and 1.611 Å support a single chain. Targets PZ16a/b, R1209/R1296 and R1263/R1264 each shared a resampling block. Workflows were assigned by published methods and group abstracts. An unclassified category preserved submissions with uncertain attribution.')
tcap('**Table S1. Directions of change in the 150-model panel.** Each cell gives the numbers improved, tied and worsened, in that order. The denominator for each row and protocol is 150.')
metrics=[('d_clashscore','Clashscore'),('d_n_clashes','Raw clashes'),('d_bond','Bond outliers'),('d_angle','Angle outliers'),('d_suite','Suite outliers'),('d_pucker','Pucker flags'),('angle_mae_change','Angle error'),('d_lddt','lDDT'),('d_lddt_far','Distant lDDT'),('d_rmsd','RMSD'),('d_inf','INF')]
def direction(m,p):
 d=stat(p,m);up=m in ('d_lddt','d_lddt_far','d_inf')
 order=['positive','tie','negative'] if up else ['negative','tie','positive']
 assert sum(int(d[a]) for a in order)==150
 return ' / '.join(d[a] for a in order)
table(['Measure','Fast QRNAS','Standard','Vacuum','OBC2'],[[label]+[direction(m,p) for p,_ in methods] for m,label in metrics],[1.49,1.31,1.22,1.23,1.23],10)
note('Distant lDDT restricts the score to pairs at least six residues apart. Geometry uses the four-way common mask where applicable. Standard QRNAS increases angle outliers in 38 models on pairwise masks. One of these changes becomes a tie when two restraints unavailable for another protocol are removed.')

page('Prediction cohorts and quality control')
h('Archived neural predictions',2)
para('The RNA3D-Decoy screen began with 422 Level 1 reference files. Filename fields required three recycles, 200 diffusion steps, seed 1 and sample 0. Eligibility required 25–100 bases and either solution NMR data or diffraction or cryo-electron microscopy at 3 Å or better. The screen removed challenge overlaps by accession and 90% global edit similarity. Priority followed release tiers, experimental method, resolution, decreasing release date and identifier. The cap of 30 retained 27 NMR and three cryo-electron microscopy targets. Three Chai-1 predictions failed chain continuity. The resulting 57 coordinate sets contained 27 predictor pairs and three singletons on 23 publication blocks.')
para('There were 587 prediction–conformer comparisons covering 309 stored reference conformers across the 30 targets. Among 49 predictions with multiple conformers, five changed the direction of their lDDT response when evaluated against an ensemble mean instead of the first conformer. No conformer was selected by prediction quality.')
h('Locally generated models',2)
para('The feasibility series supplied 26 Boltz-2 and four Chai-1 coordinate sets across ten RNAs, including precision perturbations and repeated seeds. It did not supply independent test cases for the new comparison. The first ten-target benchmark supplied 30 predictions at seed 1 and 20 at seed 2. Five second-seed outputs completed the mixed-precision diagnostic for the five earlier screened RNAs. The extension added 20 principal outputs on five sequences. This gives 60 principal predictions on 15 targets and 15 diagnostic outputs in the two-stage benchmark, or 105 locally generated study outputs including the feasibility series. Independent replay files are excluded from these counts.')
tcap('**Table S2. Median starting values across two-seed target means.** The denominator is the number of unique RNA targets. Geometry is measured before minimization.')
bas=get('baseline')
rows=[]
for scope,label in [('new4','New'),('pooled9','Pooled'),('all15','All')]:
   for g,name in pred:
       r=one(bas,cohort=scope,group=g,length='all')
       rows.append([label,name,r['targets']]+[f(r[k],2) for k in ['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']]+[f(r['lddt'],3)])
table(['Panel','Predictor','n','CS','Bond','Angle','Suite','Pucker','lDDT'],rows,[.7,.84,.35,.73,.68,.71,.76,.87,.79],9.8,(0,1))
note('New denotes four primary additions. Pooled includes the five earlier screened RNAs. All includes all 15, with 9M6B and previously flagged sequences. CS is per 1,000 atoms. Bond, angle, suite and pucker values are percentages. These summaries are descriptive because the panels overlap.')


page('Reconstructing the exposure screen')
para('The 2021 and 2023 windows contained 5,274 and 6,892 experimental PDB entries listing RNA. Suitable sequence records were recovered for 5,265 and 6,881 entries respectively, giving 3,959 and 5,002 unique strings. Archive revision, chimeric membership, unresolved bases and incomplete accessions limit this proxy. The searchable R-SIM listing was a separate accession lookup. No checkpoint-specific training roster was recovered.')
para('Smith–Waterman alignment scored a match +2, mismatch −2, initial gap −5 and extension −1. Identity was matches divided by alignment columns including gaps. Coverage was paired query residues divided by query length. The 80% PDB rule applies to both. The Rfam seed rule requires 90% identity and 80% coverage. An earlier description transposed these two thresholds. The selection code applied 90% identity and 80% coverage throughout. Table S3 compares both definitions using the same stored alignments.')
tcap('**Table S3. Influence of historical overlap and reference flags.** Counts show seed-mean clashscore improvements and lDDT gains after accelerated QRNAS. Each row starts from the same nine targets.')
rows=[]
for scope,label in [('pooled9','Locked inclusion rules'),('pooled_transposed','Rfam at 80% identity and 90% coverage'),('pooled_relaxed','Rfam at 80% identity and 80% coverage'),('no_predeposition','Remove early depositions'),('no_documented_scaffolds','Remove documented scaffolds'),('combined_exclusions','Apply all three exclusions')]:
   b,c=[co(scope,g) for g,_ in pred]
   rows.append([label,b['n'],b['clash_down'],b['lddt_up'],c['clash_down'],c['lddt_up']])
table(['Rule','n','B CS ↓','B L ↑','C CS ↓','C L ↑'],rows,[3.07,.38,.77,.71,.79,.72],9.5)
note('B and C denote Boltz-2 and Chai-1. CS and L denote clashscore and lDDT. The final row excludes early depositions (8HZE, 8ITS), documented scaffold links (23JZ, 12CI) and relaxed Rfam hits (8HZE, 9EBV, 23JZ). Identifiers are counted once. These additional restrictions were evaluated after selection.')
para('The transposed first-traceback rule removes 9EBV among the nine. Its yjdF seed alignment contains 67 matches in 82 columns with 76 of 81 positions paired. The original five remain unchanged. Two additional targets, 8HZE and 23JZ, met the relaxed 80% identity and 80% coverage criterion. Among 2,111 potentially qualifying optimal paths examined in the locked five additions, no alternate optimum triggered a new locked flag.')
h('Structure-level evidence',2)
para('Post-selection US-align comparisons used C3′ atoms in RNA mode, both input orders and both length normalizations. The maximum TM-score was 0.343 within the five additions and 0.367 between them and the earlier five. Against 4FE5, 12CI scored 0.457 and 0.503 under the two normalizations. The historical control set is small and targeted. Low structural similarity cannot certify an unfamiliar fold or absence from training.')

page('Sensitivity to chain, conformer and atom selection')
para('All five additions were scored against the original reference. Three additional complete chains were available, one each for 8HZE, 9EBV and 12CI. An alternative U44 conformation in 9HRF provided a fourth comparison. Only chain D of 9M6B satisfied the complete-polymer rule. Alternate copies were never counted as new observations. In 8HZE, the deposited 35-base polymer covers positions 2–36. A separately represented, linked 5′ nucleotide lies outside that entity.')
para('Each comparison was repeated with four atom masks. The full canonical mask was primary. The others omitted the two terminal residues at each end, the individually flagged positions, or both. The position-specific mask removed position 1 in 8HZE, position 44 in 9HRF and positions 1 and 80 in 9EBV. Each restriction removed all incident contacts before calculating new scores. Both seeds used the same reference copy and mask. Clash flags remained fixed.')
tcap('**Table S4. ΔlDDT range over joint reference and mask choices.** Entries are multiplied by 1,000. Negative values denote reduced reference agreement. Results are for accelerated QRNAS.')
spans=get('mask_spans')
rows=[]
for code in ['8HZE','9HRF','9EBV','12CI','9M6B']:
   for g,name in pred:
       r=one(spans,code=code,predictor=g,protocol='qrnas')
       values=[float(target(code,g)['d_lddt']),float(r['min']),float(r['max'])]
       rows.append([code,name]+[fmt(x*1000,3) for x in values]+['Yes' if r['flip']=='True' else 'No'])
table(['PDB','Predictor','Primary','Lowest','Highest','Reversal'],rows,[.79,1.14,1.13,1.07,1.14,1.14],10,(0,1))
note('A reversal requires at least one strictly negative and one strictly positive mean. The range is over tested cases. It is not a confidence interval. The 9M6B comparison is conditional on treating one chain as an isolated RNA.')
para('Relative to the chosen reference, the three alternative crystal copies had fitted heavy-atom RMSDs of 1.64 Å (8HZE), 1.77 Å (9EBV) and 1.49 Å (12CI). Replacing U44 in 9HRF gave 0.14 Å. Alternative references can alter the sign of a very small effect without changing the model coordinates. A post hoc switch to whichever chain agrees best would bias the comparison.')


page('Seed-specific outcomes and effect sizes')
para('For each RNA, the mean of the two final-minus-initial changes determines the principal direction. A change at one seed can dominate a smaller change at the other. The two-seed agreement columns in the main report and the individual values below distinguish that situation from replication of direction. Signs are calculated before rounding.')
tcap('**Table S5. Individual responses to accelerated QRNAS.** CS is the mean change in normalized clashscore. L1, L2 and mean L are ΔlDDT × 1,000. Angle is the change in angle outliers in percentage points. RMSD is in Å.')
rows=[]
for c in ['8HZE','9HRF','9EBV','12CI','9M6B','8ZNQ','23JZ','9HRO','8ITS','9XAL']:
   for g,name in pred:
       r=target(c,g)
       rows.append([c,name,fmt(r['d_clashscore'],2)]+[fmt(1000*float(r[k]),3) for k in ['d_lddt_s1','d_lddt_s2','d_lddt']]+[fmt(r['d_angle'],2),fmt(r['d_rmsd'],4)])
table(['PDB','Predictor','CS','L1','L2','Mean L','Angle','ΔRMSD'],rows,[.65,.89,.76,.82,.82,.88,.72,.95],9.5,(0,1))
note('Rows follow the main figure. The first four targets comprise the primary extension. 9M6B is the conditional fifth addition. The last five RNAs were selected retrospectively from the original ten.')
for g,name in pred:
   r=co('new4',g);u=co('pooled9',g)
   para(name+' improved lDDT on '+r['lddt_up']+'/4 new targets (exact 95% interval '+rng(r['lddt_low'],r['lddt_high'],1,100)+'%). The corresponding count on the combined panel was '+u['lddt_up']+'/9 ('+rng(u['lddt_low'],u['lddt_high'],1,100)+'%). The lDDT change had opposite signs between seeds on '+u['d_lddt_reversal']+'/9. Dropping phosphate oxygens gave '+u['d_lddt_noOP_pos']+' gains, while the distant-pair restriction gave '+u['d_lddt_far_pos']+'.')
para('A zero change is a tie. Gains and losses inside the reporting bands remain in the continuous means. Ties are retained in all available-case proportions and omitted only from the discordance test when both indicators agree.')

page('Protocol dependence and coordinate precision')
para('QRNAS used the same force-field files for all runs. The accelerated settings increase the maximum step 200-fold and the minimum 1,000-fold relative to the standard limits. The two 50-step versions also differ in electrostatics. This limits attribution to any one parameter. Standard-limit runs were extended to 500 steps on all 150 predictions. They gave 73 lower clashscores, 52 lDDT gains and 123 increases in angle outliers. None of the 150 absolute lDDT changes exceeded 0.005. Six short cases were also run to 5,000 steps. These were drawn from only three related-target blocks.')
tcap('**Table S6. Four protocols on the combined nine-target panel.** Counts require both seeds. Angles are increases in outlier fraction. L is the median target-level ΔlDDT multiplied by 1,000. ±0.005 reports the numbers above +0.005 and below −0.005.')
rows=[]
for p,label in methods:
   for g,name in pred:
       r=co('pooled9',g,p)
       rows.append([label,name,r['n'],r['clash_down'],r['d_angle_pos'],r['lddt_up'],fmt(1000*float(r['d_lddt_median']),3),r['gain_005']+' / '+r['loss_005']])
table(['Setting','Predictor','n','CS ↓','Angles','L ↑','Median L','±0.005'],rows,[1.34,.88,.34,.58,.72,.52,1.04,1.03],9.5,(0,1))
note('The two OpenMM settings share restraints and iteration limit. CS is normalized clashscore. The measurements describe isolated chains and do not assess ligand contacts, complex interfaces or molecular function.')
h('Precision of coordinate reporting',2)
para('Each displayed coordinate has three decimal places in Å. In each of 64 perturbations, independent uniform displacements within ±0.0005 Å per axis were added to starting and final structures while experimental contact sets stayed fixed. This is a sensitivity calculation for coordinate serialization. It does not approximate thermal motion, experimental uncertainty or the distribution over diffusion seeds. An integer calculation on coordinates in thousandths of an ångström independently checked the four strict lDDT thresholds.')
for g,name in pred:
   a=co('pooled9',g);t=co('pooled9',g,'qrnas_std')
   para(name+' had at least one perturbation changing the reported direction in '+a['seed_jitter_sign_changes']+'/'+str(int(a['n'])*2)+' accelerated refinements and '+t['seed_jitter_sign_changes']+'/'+str(int(t['n'])*2)+' standard-limit refinements. Of these, '+a['seed_jitter_reversals']+' and '+t['seed_jitter_reversals']+' crossed from a positive value to a negative one or conversely.')


page('How the comparison with fixed choices was made')
para('For a given protocol, a prediction contributed its observed lDDT change if clashscore fell, and zero otherwise. The reference-free rule never used experimental lDDT to choose a model. Its evaluation used the accuracy of the selected structure. For a target with m models and k accepted refinements, the random strategy has expected change (k/m) times the mean change across all m models. The same calculation was used across two seeds within one RNA and predictor.')
tcap('**Table S7. Rule minus comparator, in thousandths of an lDDT unit.** Values are equal-target means for the challenge predictions. The lower rows repeat the primary comparison on 17 targets with mapped deposited structures.')
rows=[]
for panel,name in [('challenge','Organizer'),('challenge_deposited','PDB')]:
 for p,label in methods:
    r=act(panel,p)
    rows.append([name,label,r['selected']+'/'+r['models']]+[fmt(float(r[k])*1000,3) for k in ['vs_keep','vs_refine','vs_random']])
table(['Reference','Setting','Accepted','Keep','Refine','Random'],rows,[1.02,1.43,1.00,.97,1.00,1.04],10,(0,1))
note('Keep always selects the original model. Refine always selects the post-treatment model. A positive entry favors the clashscore rule. Mapped comparisons use the same starting prediction but restrict the accuracy calculation to sites with a confirmed experimental correspondence.')
h('Dependence among challenge submissions',2)
para('Within each resampled target, the source multiplicities weight models and are normalized to a mean. Each target then receives its block multiplicity. A target with no represented source cannot contribute in that draw. Empty replicates are redrawn. A parallel calculation uses positive, independent exponential weights so that every target and source contributes. In the archived decision comparison, 50,000 draws were used under each scheme. The target-block interval and crossed ranges answer different questions about the source mix.')
para('Across the 19 targets, the clashscore rule beat keeping the input on 17, but several gains were small. Omitting the SimRNA source cluster removed 29 models while retaining all 19 targets. The mean advantage changed sign. The crossed exponential-weight interval also included zero (−0.000217 to +0.001994). These checks concern the composition of the observed benchmark. They do not establish future predictive performance.')
para('For unresolved R1271, the organizer and 9Z0H comparisons each give two gains among eight on the same restricted set. Substitution of 9DEI gives six. Two versions of 9DEI agree on all 1,621 shared RNA atoms. Neither candidate was used as confirmed ground truth. For R1293, the provider’s 8SH5 structure was a template.')

page('Reproducibility and implementation checks')
h('Local inference and the precision control',2)
para('Boltz-2 was evaluated without steering, template inputs, multiple-sequence alignment servers or confidence-based selection. The unmodified structure API used step scale 1.5. Chai-1 ran without protein embeddings, server alignment or templates. Its CPU adaptation collapsed repeated empty alignment rows, used two ordered transition chunks and skipped masked output positions. The first trunk and denoising forwards compared shortened and full-width inputs. An unsupported or discrepant path remained at full width. The original weights and seed were retained.')
tcap('**Table S8. Mixed-precision diagnostic for the five earlier screened RNAs.** The event requires angle outliers to rise in float32 and fall in mixed precision. Both requires this event at each seed.')
pc=data('review5/precision')
rows=[]
for p,label in methods[:3]:
 for seed in ['1','2','both']:
    r=one(pc,protocol=p,seed=seed)
    rows.append([label,seed.capitalize(),r['events']+'/'+r['paired'],fmt(r['full_d_angle'],2),fmt(r['mixed_d_angle'],2),fmt(1000*float(r['full_d_lddt']),2),fmt(1000*float(r['mixed_d_lddt']),2)])
table(['Setting','Seed','Event','A full','A mixed','L full','L mixed'],rows,[1.4,.62,.68,.85,.96,.94,1.03],9.8,(0,1))
note('A is the median change in angle outliers in percentage points. L is median ΔlDDT × 1,000. Both rows use the median of two-seed target means for the quantitative columns. The denominator for the event requires both precision conditions.')
h('Failure accounting',2)
ledger=get('attempts')
failed=[r for r in ledger if r['status']!='ok']
new=[r for r in ledger if r['series'].startswith('run5')]
para('The 75 prediction outputs in the two-stage benchmark generated '+str(len(ledger))+' planned interventions, including three per mixed-precision output and four per principal output. There were '+str(len(failed))+' unavailable outcomes. The newest '+str(len(new))+' interventions accounted for '+str(sum(r['status']!='ok' for r in new))+' of these. Inputs without a result were never treated as ties. The attempt ledger includes identifiers, timing, reasons and hashes. Follow-up reruns do not replace first attempts.')
if failed:para('Unavailable combinations were '+', '.join(r['id']+' ('+r['protocol']+')' for r in failed)+'.',10.5)
para('Beyond the 150-model challenge comparison, two of 30 additional vacuum optimizations failed. All 30 QRNAS runs finished. Both protocols returned all 57 archived neural predictions. The complete challenge and archive cohorts appear separately from locally generated models.')


page('Independent scoring and illustrative cases')
h('Local validation of the clashscore calculation',2)
para('The released Java RNAQUA client and RNAdvisor interface were run on an isolated local service. The service reimplemented the historical score with a pinned Reduce/Probe workflow and preserved input atom records. It did not contact the original remote service. Development used three archived XML outputs. The historical implementation was fixed before comparison with separate published RNA-Puzzles scores. Agreement with the three visible examples alone does not establish server equivalence.')
para('For 38 matched Round I examples, the median and maximum absolute errors were 0.31 and 2.03 per 1,000 atoms. Across 581 unique Round V coordinate sets from nine targets excluded from the study panel, the median error was 2.48, the mean was 5.13 and the Spearman correlation was 0.983. A 2017 software control matched 171/581 exactly, with mean absolute error 0.90. This later implementation performed better on that external set but did not replace the historical procedure after evaluation.')
client=json.loads(Path('results/review5/historical.json').read_text())['records']
accepted=[co('new4',g) for g,_ in pred]
para('The historical check covered '+str(len(client))+' additional coordinate states, bringing the study inventory to '+format(987+len(client),',')+'. For the primary additions, replacing the modern steric criterion with the historical one changed '+str(sum(int(r['historical_switch']) for r in accepted))+' of eight target–predictor classifications after averaging the two seeds. Historical values remain sensitivity measurements.')
h('Why two accuracy measures can disagree',2)
para('For R1288TS450_1, accelerated QRNAS decreased clashscore by 408.13 and angle outliers by 33.33 percentage points. The lDDT gain of 0.00645 accompanied a 0.0465 Å increase in fitted RMSD. For R1264TS306_1 the largest lDDT gain, 0.00817, accompanied 1.96 percentage points more angle outliers. For R1263TS028_1 clashscore fell by 3.37 while lDDT fell by 0.00164 and angle outliers rose by 5.81 percentage points. These deliberately selected extremes illustrate different endpoints and do not estimate their frequency.')
h('Interpretation of small changes',2)
para('RNAdvisor 2.1.8 was also run with MC-Annotate and OpenStructure 2.9.2. The latter was tested both with the default stereochemical screening and without it, with equivalent phosphate labels fixed or exchangeable. In the 150-model panel, 43 predictions acquired screening flags after accelerated QRNAS and all 43 lost screened lDDT. Only 19 of those lost lDDT when screening was disabled at the same precision. A large change under screening can therefore reflect a change in atom eligibility.')

page('Which defects were repaired or introduced?')
para('A smaller outlier percentage may conceal the simultaneous loss and creation of violations at different sites. Each evaluable restraint or residue was assigned to one of four transitions. An initial violation can persist or resolve. A previously normal site can remain clear or become an outlier. The table counts transitions only at sites evaluable both before and after the same treatment.')
tcap('**Table S9. Outlier transitions after 50 accelerated QRNAS steps.** The challenge rows use 150 predictions. The new primary panel comprises four RNAs with two seeds per predictor. The pooled panel adds the five earlier screened RNAs.')
site=get('site_changes')
def countsep(v):return format(int(v),',')
rows=[]
for scope,g,label in [('challenge','all','Challenge'),('new4','full','New B'),('new4','portable','New C'),('pooled9','full','Pooled B'),('pooled9','portable','Pooled C')]:
   for k in ['bond','angle','suite','pucker']:
       r=one(site,panel=scope,protocol='qrnas',group=g,measure=k)
       rows.append([label,k.capitalize()]+[countsep(r[v]) for v in ['sites','initial','resolved','new','final']])
table(['Panel','Class','Sites','Initial','Resolved','New','Final'],rows,[1.02,.82,.97,.86,.98,.85,.92],9.5,(0,1))
note('B and C denote Boltz-2 and Chai-1. Final equals initial minus resolved plus new. Sites differ by class and are correlated within structures. These are counts of the observed burden, with no site-level significance test. Unlike Table S1, this table requires only pairwise evaluability.')
para('The number of flagged bonds decreased from 4,937 to 3,552 even though 80 of 150 challenge models had a higher bond-outlier percentage. A few initially severe structures can dominate a count pooled over sites. In 120 models at least one angle violation was repaired and at least one new one appeared. The net increase was 9,121 flagged angles. Both the choice of statistical unit and the individual transitions matter.')

page('Isolating the effect of stereochemical screening')
para('A discrepancy between RNAdvisor and the primary distance score motivated this follow-up. For all 60 principal predictions, the input and accelerated QRNAS output were each scored twice in the same OpenStructure 2.9.2 image. Only the lddt_no_stereochecks option changed. Both calls used a 15 Å radius, the same atom equivalences, chain mapping and reference coordinates. All 120 screened values reproduced RNAdvisor to its published output precision of three decimal places. All unscreened values agreed with the independent symmetry-aware calculation within 10⁻¹⁰.')
tcap('**Table S10. Primary target means with screening off and on.** All entries are changes in lDDT × 1,000. The final column is the difference between the two OpenStructure changes. Positive values indicate more apparent improvement with the checks enabled.')
z=get('stereocheck_targets')
rows=[]
for c in ['8HZE','9HRF','9EBV','12CI']:
   for g,name in pred:
       r=one(z,code=c,group=g)
       rows.append([c,name]+[fmt(1000*float(r[k]),2) for k in ['fixed_delta','unscreened_delta','screened_delta','screening_contribution']])
table(['PDB','Predictor','Fixed','Off','On','On − off'],rows,[.87,1.08,.96,1.06,1.02,1.48],10.3,(0,1))
note('Fixed is the primary unscreened measurement with fixed labels. Off and On use the same symmetry-aware implementation at full precision. The contribution includes any effect of stereochemical checks on the evaluated model or reference.')
for field,n,expected in [('primary',8,7),('combined',18,13),(None,30,21)]:
   sel=[r for r in z if not field or r[field]=='1']
   assert len(sel)==n and sum(int(r['reversal']) for r in sel)==expected
para('The direction reversed on seven of eight primary comparisons and on 21 of 30 across all 15 RNAs. At full precision, screening yielded gains in 12/15 Boltz-2 and 15/15 Chai-1 outputs after averaging seeds, compared with 3/15 for each method without screening. Rounding each screened value to three decimals before subtraction reduced the Boltz-2 count to 11/15. All reported reversals use unrounded values.')
h('OpenMM preparation and reproducibility',2)
para('In a separate rerun, setting the CPU thread limit before import reproduced all 150 primary challenge vacuum outputs byte for byte. Of 50 earlier local benchmark vacuum attempts, 47 were finite in both calculations. None of the 47 files matched byte for byte. Two failed in both runs. The Boltz-2 prediction for 9MFH at seed 2 failed only in the repeat, in both solvents. The earlier five screened RNAs retained their two-seed directions for clashscore and lDDT. The original preparation thread counts were not recorded. The new runs fixed the limit before import.')
save('Supplement')
