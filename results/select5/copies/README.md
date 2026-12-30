# Sensitivity to experimental reference choice

These post-lock checks preserve each model and its refined coordinates. They change only the matched experimental reference. [Instances](instances.csv) includes one fixed chain per target, all three additional complete author chains, and a separate alternate U44 site for 9HRF. Chains A, B and C of 9M6B fail the full declared-polymer criterion. Their separately deposited 5′ nucleotides cannot be joined to the entity under the fixed rule.

Only [one nonadjacent heavy-atom separation below 2 Å](short_contacts.csv) was found in the nine coordinate sets. Chain A in [9EBV](https://www.rcsb.org/structure/9EBV) contains a 1.3104 Å GDP1 O6 to C80 N4 contact. Its deposited connection type is covalent. Chain M has 3.2087 Å at the corresponding sites. We report the recorded geometry without inferring the cause. The alternative-reference analysis also removes both positions from the lDDT contact set and all-atom RMSD fit in a separate diagnostic.

Run `python -B src/select5_rescore.py --selftest` for coordinate checks and comparisons with available scored pairs. After both seeds have been scored, run `python -B src/select5_rescore.py` and then rerun with `--verify`. The output tables have distinct units.

* `attempts.csv` counts both seeds and missing observations per predictor, target and protocol.
* `per_seed.csv` records each before and after score, input hashes and signed differences. lDDT uses the original integer distance test on fixed atom labels. RMSD uses a quaternion fit. Interaction fidelity uses the study's Barnaba convention. The locked differences must match the study measurements within 10⁻⁹.
* `seed_means.csv` averages the two differences on each experimental copy. It requires both seeds. A copy cannot add an independent target.
* `ranges.csv` records minimum and maximum signed changes and improvement-oriented gains, reversing only the RMSD sign. A gain indicator changes if some choices improve and at least one ties or worsens.
* `panel_bounds.csv` enumerates every possible combination of one complete chain per target. Each reference is held fixed across both seeds of a predictor. A second policy additionally allows the 9HRF minor site. Counts and medians are bounded over all combinations. The joint indicator combines lower clashscore with an lDDT increase above 0, 0.001 or 0.005. No best-reference choice is used for the headline estimate.
