# Our own tests on the competition data (28 December 2026)

Source: scripts `research/experiments/exp12.py` to `exp22.py`, run by the coordinator on the 1,146 registry training
patients (606 progressions). Everything below is an aggregate. All C-index values are Harrell's C on held-out folds:
5 folds repeated with 4 seeds (20 folds), registry columns (62), unless stated. These are measurements on the real
data, not literature and not simulation. Tag: [OWN-DATA].

## 1. Where the current model fails (exp12)

Current model: equal average (on normal scores) of ridge Cox, a kernel pair ranker, an RMST pseudo-value model
(ridge + extra trees) and XGBoost AFT trees.

| Ranker | C-index alone | C on training patients |
|---|---|---|
| Ridge Cox | 0.6405 | 0.679 |
| Pair ranker | 0.6388 | 0.713 |
| RMST model | 0.6445 | 0.731 |
| AFT trees | 0.6486 | 0.717 |
| Equal blend | 0.6491 (bootstrap SE 0.011) | |

- Rank correlations between members: 0.87 to 0.95 (Cox and pair ranker 0.95; AFT trees 0.87 to 0.88 with the others).
- By time of the earlier progression in a pair: year 1 C = 0.685 (56% of pairs, 51% of errors); year 2 C = 0.611
  (27% of pairs, 30% of errors); later C = 0.589 (16%, 19%). Every member shows the same pattern
  (year 1 / year 2 / later: Cox .676/.598/.584, pairs .672/.600/.586, RMST .679/.615/.569, AFT .682/.606/.596).
- Hazard ratio per standard deviation of the blend's score: 2.04 (1.79 to 2.33) in year 1, 1.47 (1.31 to 1.65) later.
- C inside groups: two youngest age groups 0.604 (n = 364); no treatment history on record 0.609 (331); de novo 0.614
  (393); ECOG 1+ 0.634 (500); recurrent 0.655 (699); two oldest age groups 0.660 (439).
- Learning curve of the blend (held-out C): 0.6175 with 229 training patients, 0.6334 with 458, 0.6411 with 688,
  0.6473 with 917.
- After the blend's score, no missing-value flag predicts progression (all p > 0.08) and only 1 of 43 columns shows
  a curved effect at p < 0.05, which is what chance gives.

## 2. Fixes tested, and the rule

Rule fixed before each test: a variant needs +0.003 on the blend to earn a confirmation; feature groups need +0.005.
"Change" is the change in the blend's C-index against 0.6491 unless stated; "x/20" is folds won.

| Fix | Change | Verdict |
|---|---|---|
| Second model trained only on patients still stable one year after day 99 (clock restarted), averaged with the general blend, scored on those patients | −0.013 (2/20); specialist alone 0.572 against 0.603 | Fails |
| Separate models inside de novo, two youngest age groups, no-history, ECOG 1+, recurrent | −0.001 to −0.010 inside each group | Fails |
| Period hazard trees (person-period rows, 7 periods), as fifth voter | −0.000; alone 0.638 to 0.640 | Fails |
| IPCW horizon classifiers at 183 to 1,095 days, trees / linear, as fifth voter | +0.001 / −0.001; alone 0.642 | Fails |
| XGBoost Cox trees as fifth voter | +0.001 (14/20); alone 0.646 | Fails |
| XGBoost AFT with logistic / extreme-value errors | +0.001 / 0.000; alone 0.645 / 0.635 | Fails |
| CatBoost Cox / CatBoost AFT as fifth voter | +0.001 (15/20) / +0.002 (16/20); alone 0.641 / 0.650 | Fails |
| scikit-survival: boosted Cox trees, random survival forest, extra survival trees | +0.001, +0.001, 0.000; alone 0.646, 0.639, 0.642 | Fails |
| Elastic-net Cox (two penalties) as fifth voter | 0.000 to −0.000; alone 0.647 and 0.643 | Fails |
| Component-wise ("one column per step") Cox boosting as fifth voter | +0.001 (13/20); alone 0.650, the best linear model | Fails as a voter |
| Martingale-residual regression | −0.001 | Fails |
| Trees trained on Harrell's pairs (custom XGBoost objective): fifth voter / in place of the kernel pair ranker | +0.001 (14/20) / +0.002 (16/20); alone 0.645 | Fails |
| Random forest on the RMST targets: in place of extra trees / as fifth voter | −0.000 / +0.000 | Fails |
| Cox and pair ranker share one vote | +0.001 (15/20) | Fails |
| AFT trees and Cox trees share one vote | −0.000 | Fails |
| Cox with events weighted by Kaplan-Meier survival or by number at risk | +0.000; alone 0.642 against 0.641 | Fails |
| RMST horizons: 3 years only; 2 and 3 years; 1 to 4 years | −0.000, 0.000, −0.000; alone 0.645, 0.644, 0.645 | Fails |
| Bagging: 5 fits on 80% of the patients, for pair ranker / RMST / AFT | alone −0.001, −0.001, −0.002; as fifth voter −0.002, 0.000, +0.001 | Fails |
| Averaging 5 random seeds | 0.000; the seed moves the blend by SD 0.0003 | No effect |
| All 18 rankings with equal votes; one vote per family | +0.001 (11/20); −0.001 | Fails |
| 29 more columns from the earlier-medicines table | 0.000 | Fails |
| Weak blocks (side-effect detail, vitals, ECG, questionnaires, visit counts) with 3 to 30 times the ridge penalty, or a low sampling weight in the trees | Cox −0.004 to +0.001; AFT −0.007 to −0.002 | Fails |
| Yes/no columns not z-scored in the Cox model | −0.000 to −0.005 | Fails |
| Interactions from the clinical note (grade 3 in young patients, youngest-group flag, site-count bands, de novo with surgery/radiotherapy/diagnosis gap, ECOG with age and sites, body-mass bands) | −0.000 (young), −0.002 (de novo), −0.003 (ECOG and weight), −0.005 (all) | Fails |
| AFT trees with monotone constraints on grade, ECOG, sites and earlier advanced treatment | −0.000 in folds; on the seven held-out groups (trial columns) 0.6292 to 0.6292 | No effect |

## 3. The one candidate that looked good, and the nested test (exp15 to exp18)

- Picked on all patients from about 25 swaps: component-wise Cox in place of ridge Cox and CatBoost AFT in place of
  the pair ranker. Blend 0.6538 against 0.6491 (+0.0047, 20/20 folds).
- Nested test (exp17): the same search (add, drop or swap a member while the inner 5-fold score rises by 0.001;
  pool of 17 rankers) was repeated inside each of 10 outer training folds and scored on the outer test patients.
  Inner gain +0.0057; outer gain **+0.0007 (SE 0.0042), 6 folds won, 4 lost**. A different blend was picked in
  nearly every fold (CatBoost AFT 6 of 10, RMST 6, AFT 6, Cox 4, pair ranker 4, component-wise Cox 3).
- Same nested test for the trial model's columns on seven held-out patient groups (exp18): **−0.0013, 4 of 7 groups
  won**.
- Conclusion: the apparent +0.005 is mostly the result of picking the best of many on the same patients.

## 4. Earlier own results that matter here (before 28 December)

- More than 70 earlier variants, none above the bar: adding detailed side-effect and medicine counts −0.012,
  questionnaires −0.008, vital signs −0.004; SurvivalPFN and Amazon Mitra as fifth voters −0.003 to +0.002; a trial
  model with about 340 columns −0.010; adapting to unlabelled hidden patients +0.002 at best.
- Four leaderboard submissions, all shown as 0.69; the best (version 3) is estimated at 0.6949 before rounding.

## 5. Is the stopping of records predictable?

A ridge Cox model fitted to "record stops" instead of "progression" reaches C = 0.567 on held-out folds (10 folds).
Censoring is only weakly related to the columns, so corrections for covariate-dependent censoring have little to work on.

## 6. Pseudo-values are computed inside each training fold

The RMST targets are built from the training rows of each fold only, so no held-out outcome enters a target.
