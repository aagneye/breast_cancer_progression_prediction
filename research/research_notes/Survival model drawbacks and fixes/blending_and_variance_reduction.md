# Blending survival rankers and reducing variance at about 1,000 patients

Written 28 Dec 2026. Scope: how to combine four highly correlated survival rankers, and how to cut the variance of a model whose learning curve is still rising, at about 1,146 labelled patients and 606 events.

**Bottom line.** Nothing in this area clears our bar of +0.005 C. The equal blend already behaves exactly as theory predicts for four members correlated at about 0.91, and it sits within 0.002 C of what infinitely many such members would give. Learned weights, rank-versus-normal-score choices, semi-supervised tricks and synthetic patients are each worth between -0.002 and +0.002. Bagging the unstable members is the only change with a reliably positive sign, and at blend level it is worth about +0.001. The remaining headroom is in new information (features or patients), not in the combiner.

How to read these notes:

- **Cited Findings** hold published evidence only. Each carries a read-depth tag: **[FT]** I read the full text or the part holding the result; **[AB]** abstract only; **[SN]** search-result summary only, source not opened.
- **Inferences** are mine. **[CALC]** is a closed-form calculation from the scores we measured. **[SIM]** is a simulation on synthetic data. No competition data was used and nothing under `data/` was opened.
- Terms: *C* is Harrell's C-index. A *member* is one of our four rankers. *OOF* means out-of-fold predictions from cross-validation. *Bagging* means refitting a model on resampled patients and averaging; *subagging* does this with subsamples drawn without replacement. *Stacking* means learning the blend weights from OOF predictions. *Normal scores* are ranks mapped to a normal scale.
- Facts already in our reviews 05, 07, 08 and 09 are not repeated. Where I lean on one, I say so.

### How my own numbers were produced

**[CALC] model.** Treat each member's normal score and the patient's latent risk as jointly normal. Then C = 1/2 + arcsin(r)/pi, where r is the correlation between a score and the outcome (the standard link between Kendall's tau and Pearson's r for a bivariate normal). An equal average of k members with mean outcome correlation r and mean pairwise correlation rho has correlation r / sqrt((1 + (k-1) rho)/k) with the outcome. Two checks:

- Our four members (0.641, 0.639, 0.645, 0.648) at rho = 0.91 give a predicted blend of 0.6487. We measured 0.649.
- In the simulation below (mean member C 0.635, rho 0.829) the formula predicts 0.645. The simulated blend scored 0.645.

**[SIM] design.** 52 synthetic datasets (26 in world L, 26 in world N), each with 1,146 training patients, 60 features (24 continuous in correlated blocks, 36 binary with 5% to 50% prevalence), Weibull proportional hazards, about 47% censored, and 3,000 fresh test patients. True effects were redrawn for every dataset. World L has 15% of the signal in thresholds and interactions; world N has 40%. The four members imitate ours: ridge Cox; a pairwise logistic ranker on a degree-2 polynomial kernel (150 Nystrom landmarks, 30,000 sampled pairs); ridge plus extra-trees on RMST pseudo-values; XGBoost AFT with depth 2. The blend is the mean of normal scores. For each dataset I ran full-data fits, 4 x 5-fold CV (20 fits on 80% of patients, which serve both as OOF predictions for stackers and as a 20-model subagged ensemble), 20 bootstrap fits (Cox and AFT) and 20 seeds (AFT).

Limits of the simulation:

- Member correlations are lower than ours (mean 0.829, lowest pair 0.734, against our 0.87 to 0.95), so the simulated blend gains more over its members than ours does.
- Neither world is exactly ours. In world L ridge Cox leads and beats the blend, so the members are less equal than ours. In world N the members are as close together as ours (spread about 0.009), but because they are less correlated the blend beats its best member by more than ours does (+0.0061 against our +0.001). Our case lies between the two.
- My pair ranker uses random landmarks and random pairs, so part of its bagging gain is just the removal of that sampling noise. If our real pair ranker is deterministic, expect less.
- Settings were fixed after a short pilot, not tuned per dataset.
- Standard errors cover dataset-to-dataset variation only.

**Table S1. Levels (mean test C of single full-data fits).**

| World | Datasets | Perfect model | Ridge Cox | Pair ranker | RMST model | AFT trees | Equal blend | Blend minus mean member | Blend minus best member | Mean rank correlation between members (lowest pair) |
|---|---|---|---|---|---|---|---|---|---|---|
| L: 15% of signal non-linear | 26 | 0.678 | 0.648 | 0.636 | 0.641 | 0.620 | 0.645 | +0.0093 (SE 0.0003) | -0.0025 (SE 0.0006) (Ridge Cox) | 0.837 (0.745) |
| N: 40% of signal non-linear | 26 | 0.691 | 0.638 | 0.630 | 0.638 | 0.630 | 0.644 | +0.0101 (SE 0.0003) | +0.0061 (SE 0.0010) (Ridge Cox) | 0.821 (0.723) |

**Table S2. Variance reduction: change in test C against the same member fitted once on all 1,146 patients (both worlds pooled, paired differences, SE in brackets).**

| Model | One fit on 80% | 5 fits on 80% subsamples, averaged | 20 fits on 80% subsamples, averaged | Full fit averaged with the 20-fit bag | 20 bootstrap fits, averaged | 20 seeds on the full data, averaged |
|---|---|---|---|---|---|---|
| Ridge Cox | -0.0044 (SE 0.0004) | 0.0000 (SE 0.0001) | 0.0000 (SE 0.0001) | 0.0000 (SE 0.0000) | -0.0006 (SE 0.0002) | not run |
| Pairwise kernel ranker | -0.0047 (SE 0.0008) | +0.0070 (SE 0.0004) | +0.0083 (SE 0.0004) | +0.0064 (SE 0.0002) | not run | not run |
| RMST pseudo-values (ridge + extra-trees) | -0.0042 (SE 0.0005) | +0.0008 (SE 0.0002) | +0.0009 (SE 0.0001) | +0.0006 (SE 0.0001) | not run | not run |
| XGBoost AFT, depth 2 | -0.0075 (SE 0.0008) | +0.0029 (SE 0.0004) | +0.0038 (SE 0.0004) | +0.0029 (SE 0.0002) | +0.0022 (SE 0.0004) | +0.0031 (SE 0.0003) |
| **Equal blend of the four** | -0.0045 (SE 0.0005) | +0.0009 (SE 0.0002) | +0.0010 (SE 0.0002) | +0.0008 (SE 0.0001) | not run | +0.0003 (SE 0.0001) (only the AFT member seed-bagged) |

**Table S3. Ways of combining the four full-data members: change in test C against the equal average of normal scores (paired, SE in brackets).** Weights were learned on out-of-fold predictions from 4 x 5-fold CV unless stated.

| Combination | World L | World N | Pooled | Datasets where it beat equal weights (pooled) | SD of a weight across datasets (mean over the four members) |
|---|---|---|---|---|---|
| Average of ranks (equal weights) | -0.0001 (SE 0.0001) | -0.0002 (SE 0.0001) | -0.0001 (SE 0.0000) | 37% | n/a |
| Average of z-scored raw outputs (equal weights) | +0.0001 (SE 0.0001) | -0.0005 (SE 0.0001) | -0.0002 (SE 0.0001) | 42% | n/a |
| Cox partial likelihood on the four scores, weights >= 0 | +0.0019 (SE 0.0004) | -0.0003 (SE 0.0006) | +0.0008 (SE 0.0004) | 60% | 0.22 |
| Cox partial likelihood, weights unconstrained | +0.0007 (SE 0.0006) | -0.0011 (SE 0.0006) | -0.0002 (SE 0.0004) | 46% | 0.21 |
| Cox partial likelihood, weights >= 0, OOF from a single 5-fold pass | +0.0024 (SE 0.0004) | +0.0001 (SE 0.0005) | +0.0013 (SE 0.0003) | 65% | 0.18 |
| Pairwise logistic loss, weights >= 0 | +0.0016 (SE 0.0005) | -0.0006 (SE 0.0007) | +0.0005 (SE 0.0004) | 54% | 0.22 |
| Direct C maximisation over a weight grid (steps of 0.1) | +0.0018 (SE 0.0005) | -0.0008 (SE 0.0006) | +0.0005 (SE 0.0004) | 56% | 0.22 |
| Caruana greedy selection with replacement, 25 steps | +0.0017 (SE 0.0004) | -0.0005 (SE 0.0006) | +0.0006 (SE 0.0004) | 58% | 0.20 |
| Pick the single member with best OOF C (discrete super learner) | +0.0021 (SE 0.0007) | -0.0074 (SE 0.0012) | -0.0027 (SE 0.0010) | 46% | 0.37 |
| Half-way between equal and the non-negative Cox weights | +0.0017 (SE 0.0003) | +0.0004 (SE 0.0003) | +0.0010 (SE 0.0002) | 67% | 0.11 |
| Best grid weights chosen on the test set itself (not achievable; upper bound) | +0.0037 (SE 0.0004) | +0.0024 (SE 0.0005) | +0.0030 (SE 0.0003) | 100% | 0.20 |

Apparent gain of the grid-search weights over equal weights on the out-of-fold predictions they were tuned on: +0.0036 (SE 0.0004). True gain of the same weights on fresh patients: +0.0005 (SE 0.0004).

Scripts and raw results are in the session scratchpad, which may be cleared: `C:\Users\aagne\AppData\Local\Temp\claude\s\515072228596\scratchpad\blend` (`lib.py`, `main.py`, `ana.py`, `fill.py`, `theory.py`, `results.jsonl`).

## 1. Stacking against equal weights for survival models at small n

### Takeaway
No published survival study compares learned weights with an equal average on C at about 1,000 patients; the best documented gain of a survival super learner over a strong single model is +0.003 to +0.007 C at 2,087 training patients, on one split. In our setting perfect weights could add at most +0.001 to +0.003. Weights estimated from 1,146 patients captured about half of that where one member clearly led and none of it where members were level (+0.0019 and -0.0003 in my two simulated worlds), so equal weights stay the default and no stacker is worth more than about +0.001 to us.

### Cited Findings
- Rotterdam breast cancer data, 2,087 training and 895 test patients, one split: Cox 0.703, lasso Cox 0.710, random survival forest 0.717. Discrete-time super learners scored 0.716 to 0.720 with a simple library and 0.723 to 0.724 with a richer one; the continuous-time super learner of Westling et al. scored 0.720 and 0.722. Against the forest, the ensembles were therefore -0.001 to +0.003 C with the simple library and +0.005 to +0.007 with the richer one, whose members' own scores are not listed. No confidence intervals are given. The best ensemble's Brier score equalled the forest's (0.196) [FT, first 100,000 of 112,000 characters] — [Super learner tutorial, arXiv 2509.03315v2](https://arxiv.org/html/2509.03315v2)
- The same tutorial lists the losses used by published survival super learners: inverse-probability-of-censoring-weighted (IPCW) Brier, squared error or log-likelihood on discrete-time hazards (Polley and van der Laan); an integrated Brier score fitted by non-negative least squares (Westling et al. 2023); an integrated Brier score over three states, used only to select one learner (Munch and Gerds). In the Brier and squared-error versions the weights are non-negative and rescaled to sum to one [FT] — [arXiv 2509.03315v2](https://arxiv.org/html/2509.03315v2)
- The tutorial's advice on the library: use diverse learners, because highly correlated models add little, and avoid many similar Cox models [FT] — [arXiv 2509.03315v2](https://arxiv.org/html/2509.03315v2)
- Golmakani and Polley propose two super learners for proportional-hazards learners with weights chosen by cross-validated risk, and report that "in all simulation scenarios, the proposed super learners are either the best fit or near the best fit". No numbers were reachable [AB] — [Golmakani & Polley 2020](https://doi.org/10.1515/ijb-2019-0065)
- Stacked survival models (weights minimising a Brier-type error) performed as well as or better than the single model chosen by cross-validation; in one non-linear scenario at n = 200 they cut integrated squared error by about 8% to 15% against the best single model. The measure is error in the survival curve, not C [SN] — [Wey, Connett & Rudser, arXiv 1309.7936](https://arxiv.org/abs/1309.7936)
- A follow-up reports that the stacked estimator can be worse than Cox under some conditions at modest sample sizes [SN] — [Wey et al., arXiv 1410.4247](https://arxiv.org/abs/1410.4247)
- Rules of thumb for specifying a super learner: use leave-one-out below an effective sample size of 30, at least 20 folds below 500, at least 10 below 5,000, at least 5 below 10,000 and at least 2 above (my reading of the paper's flowchart). Evaluate the weighted ensemble as one more candidate next to its members, and keep it only if its own cross-validated score is best. With small effective samples prefer structured learners (lasso, shallow trees) [FT] — [Phillips et al. 2023, arXiv 2204.06139](https://arxiv.org/abs/2204.06139)
- The state learner of Munch and Gerds avoids a pre-specified censoring model by scoring event and censoring learners jointly; IPCW losses need an accurate censoring model [AB] — [arXiv 2405.17259](https://arxiv.org/abs/2405.17259)
- The survivalSL R package lets the user pick the loss for the weights, including two concordance indices (Pencina, Uno), Brier score, time-dependent AUC and a binomial log-likelihood. I could not retrieve its simulation results [SN] — [survivalSL README](https://cran.r-project.org/web/packages/survivalSL/readme/README.html)
- Weights learned for a ranking metric overfit when unconstrained. On 71 classification datasets, with weights tuned on AutoGluon's OOF predictions, a free numerical optimiser (CMA-ES) had mean rank 1.02 on validation and 1.83 on test for binary ROC AUC, and was overtaken by Caruana's greedy selection (1.99 to 1.52). The authors write that it "overfits drastically" for ROC AUC. Forcing weights to be non-negative, to sum to one and to be sparse removed the overfit (1.63 on validation, 1.70 on test). The single best model was last on average. Dataset sizes ranged from 100 to 4.9 million rows, with no small-data breakdown [FT, first 100,000 of 106,000 characters] — [Purucker & Beel 2023, arXiv 2307.00286](https://arxiv.org/html/2307.00286v1)
- Metalearners that maximise AUC directly "can, and often do" beat non-negative least squares on ensemble AUC, with larger gains under class imbalance. Numbers not obtained [SN] — [LeDell, van der Laan & Petersen 2016](https://doi.org/10.1515/ijb-2015-0035)
- Forecast-combination puzzle: estimated "optimal" weights often lose to the simple average. Smith and Wallis attribute this to finite-sample error in the weights and note that when the optimal weights are close to equal, the simple average can dominate [SN] — [Smith & Wallis 2009](https://econpapers.repec.org/RePEc:bla:obuest:v:71:y:2009:i:3:p:331-355)
- Claeskens et al. give the theory: once weights are treated as random, the combination is biased and its variance rises, so the estimated-optimal combination need not beat equal weights [SN] — [Claeskens, Magnus, Vasnev & Wang 2016](https://doi.org/10.1016/j.ijforecast.2015.12.005)
- Blanc and Setzer derive boundaries, in training sample size and in the parameters behind the optimal weights, for when to choose the simple average. I could not read the cut-offs [AB] — [Blanc & Setzer 2016](https://doi.org/10.1016/j.jbusres.2016.05.013)
- "Survival stacking" in the sense of Craig, Zhong and Tibshirani is not model stacking. It stacks one row per patient per risk set to turn survival into binary classification, and with logistic regression it is approximately the Cox model [AB] — [arXiv 2107.13480](https://arxiv.org/abs/2107.13480)
- An unofficial five-dataset test of that method with untuned classifiers put Cox at an average C of 0.698 and the stacked LogitBoost at 0.618 [SN, blog] — [R-bloggers, Dec 2026](https://www.r-bloggers.com/2026/12/survival-stacking-turns-right-censored-data-into-a-binary-classification-problem-with-carets3-classifiers-vs-cox/)
- "Global survival stacking" (Wolock et al.) likewise builds a survival-curve estimator from binary regressions; it is in the R package survML [SN] — [survML vignette](https://cloud.r-project.org/web/packages/survML/vignettes/conditional_survival.html)
- Already held (08): the CIBMTR 2025 winner's full ensemble beat its best single model pair by about +0.002 CV C (0.6947 to 0.6965) with 28,800 rows.

### Inferences
- [CALC] With perfect knowledge of every member's true accuracy and correlation, optimal weights would lift our blend from 0.6487 to 0.6504 at rho = 0.91 (+0.002). The figure is +0.001 at rho = 0.87 and +0.003 at rho = 0.95. At rho = 0.95 the optimum needs a weight of -0.28 on one member, which is exactly the kind of solution that does not survive estimation.
- [SIM] Weights learned on 1,146 patients helped only where one member was clearly ahead. Non-negative Cox weights: +0.0019 (SE 0.0004) in world L, -0.0003 (SE 0.0006) in world N, +0.0008 (SE 0.0004) pooled, better than equal in 60% of datasets. Every learned scheme in Table S3 has this pattern.
- [SIM] How much of the possible gain is captured: weights chosen on the test set itself, which nobody can have, gained +0.0037 in world L and +0.0024 in world N. Learned weights captured about half of that in world L and none in world N.
- [SIM] The weights themselves are unstable: the SD of a member's weight across datasets is about 0.2 on a 0-to-1 scale (Table S3, last column).
- [SIM] Tuning looks better than it is. Grid-search weights "gained" +0.0036 (SE 0.0004) on the OOF predictions they were tuned on and +0.0005 (SE 0.0004) on fresh patients.
- [SIM] Picking the single best member by OOF C (the discrete super learner) is a gamble: +0.0021 (SE 0.0007) in world L, -0.0074 (SE 0.0012) in world N.
- [SIM] Shrinking half-way to equal weights is the safest form of learning: +0.0017 (SE 0.0003) in world L, +0.0004 (SE 0.0003) in world N, better than equal in 67% of datasets. It did not lose on average in either world and keeps most of the gain of the unshrunk weights.
- [SIM] Averaging OOF predictions over four CV repeats before fitting the weights did not help the stacker (compare the two non-negative Cox rows in Table S3). Averaged OOF predictions describe a bagged member, not the single fit the weights are then applied to.
- Applied to us: the theoretical optimum is +0.002 (range +0.001 to +0.003), our members are closer together than in world L, and our own trials of unequal weights showed nothing. A realistic expectation for a shrunk stacker is 0 to +0.001.
- Is there a size below which learned weights lose? No survival paper gives one. The forecasting literature says the answer depends less on n than on how far the optimal weights are from equal. Our members span 0.009 C with the top two 0.003 apart, so the optimal weights are near equal and 606 events are too few to estimate the difference.
- Which loss, if we ever stack? A rank-consistent loss on OOF normal scores: the Cox partial likelihood with the four scores as covariates (four parameters, convex, uses every comparable pair) or a pairwise logistic loss. They behaved alike in Table S3. Direct maximisation of C and Caruana selection were no better. An IPCW Brier loss needs calibrated survival curves from every member and a censoring model, and buys nothing for a rank metric.
- Constraints: non-negative and normalised. This is what Purucker and Beel found necessary for a ranking metric, and the unconstrained Cox stacker was the weakest continuous scheme in my simulation (-0.0002 (SE 0.0004)).
- If OOF predictions are needed for any stacker, the Phillips rule points to 10 folds at our size rather than 5.

### Gaps
- I found no published head-to-head of equal weights against learned weights for survival models scored by C at n near 1,000.
- Golmakani and Polley's simulation tables, the survivalSL paper's simulations and Blanc and Setzer's cut-offs sit behind pages I could not read.
- Westling et al. 2023 was read only through the tutorial's description; its own small-sample results were not checked.
- The simulation covers two synthetic worlds; it cannot rule out a real-data structure where one member is far better on a subgroup.

## 2. How much can an average gain at correlations of 0.87 to 0.95, and what kind of new member would add most?

### Takeaway
Our blend is already within about 0.002 C of the limit for any number of members as similar as these, so more algorithms on the same 60 columns cannot reach our bar. A fifth member adds +0.005 only if it correlates at 0.80 or less with the others at equal accuracy, or is clearly more accurate; in this range a point of accuracy is worth more than a point of diversity.

### Cited Findings
- For squared, cross-entropy and Poisson losses the expected loss of an ensemble splits exactly into average bias plus average variance minus diversity. The authors conclude that diversity is a trade-off to manage, not a quantity to maximise [AB] — [Wood et al. 2023, JMLR](https://jmlr.org/papers/v24/23-0041.html)
- Super learner tutorial: highly correlated candidate models add little [FT] — [arXiv 2509.03315v2](https://arxiv.org/html/2509.03315v2)
- Heterogeneous survival ensemble for the Prostate Cancer DREAM challenge (1,600 training patients): from 1,801 fitted survival models, Caruana-style selection on 5-fold CV predictions, pruned by accuracy and by correlation between predicted risks (threshold 0.6), kept 90 models. In within-trial CV the best single families, Cox and random survival forest, both averaged C 0.681. In between-trial validation the ensemble tied with Cox for first (C 0.636 to 0.689). In the challenge it scored iAUC 0.7646 and ranked 23rd by that measure, against 0.791 for the winner and 0.7432 for the reference model [FT, first 100,000 of 150,000 characters; partly held in 08] — [Pölsterl et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5500862/)
- The same authors note that small validation sets make ensemble selection overfit more easily, which is why they selected on cross-validated predictions [FT] — [Pölsterl et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5500862/)
- Caruana et al. reported that letting the greedy algorithm re-select models reduced overfitting; a later low-data study did not see that benefit in its own setup and notes that with small validation sets the ensembling step itself overfits [SN] — [Deep Ensembles for Low-Data Transfer Learning, arXiv 2010.06866](https://arxiv.org/abs/2010.06866)
- On 71 classification datasets greedy selection kept about 5.8 models on average and was more robust than free weight optimisation for ROC AUC, yet "more affected by overfitting" than the constrained optimiser [FT] — [Purucker & Beel 2023](https://arxiv.org/html/2307.00286v1)

### Inferences
- [CALC] Limit of averaging. With members like ours, the equal blend of four is predicted at 0.6487 for rho = 0.91. Infinitely many members with the same accuracy and correlation would reach 0.6507. At rho = 0.87 the pair of numbers is 0.6514 and 0.6544; at rho = 0.95 it is 0.6462 and 0.6472. So adding members of the present kind is worth at most +0.001 to +0.003.
- [CALC] Value of a fifth member, added to our four (rho = 0.91 among them). First figure: equal weight of one fifth. Second figure: the best possible weight for the newcomer.

| Fifth member's own C | Correlation 0.95 | 0.90 | 0.85 | 0.80 | 0.70 | 0.60 |
|---|---|---|---|---|---|---|
| 0.655 | +0.002 / +0.004 | +0.003 / +0.007 | +0.005 / +0.009 | +0.006 / +0.011 | +0.009 / +0.016 | +0.013 / +0.022 |
| 0.648 | +0.000 / +0.000 | +0.002 / +0.002 | +0.003 / +0.005 | +0.005 / +0.007 | +0.008 / +0.012 | +0.011 / +0.018 |
| 0.640 | -0.001 / 0 | 0.000 / 0.000 | +0.001 / +0.002 | +0.003 / +0.004 | +0.006 / +0.008 | +0.009 / +0.013 |
| 0.630 | -0.004 / 0 | -0.002 / 0 | -0.001 / 0 | +0.001 / +0.001 | +0.004 / +0.004 | +0.007 / +0.009 |
| 0.620 | -0.006 / 0 | -0.004 / 0 | -0.003 / 0 | -0.002 / 0 | +0.001 / +0.001 | +0.005 / +0.005 |

- Reading the table: a different algorithm on the same columns typically lands at C near 0.645 and correlation near 0.90, which is worth about +0.002. That is what we measured when SurvivalPFN and Mitra were added (+0.002). To reach +0.005 at equal weight a newcomer needs correlation of 0.80 or less at C 0.648, or 0.85 at C 0.655. A weak but very different member (C 0.62) pays only below a correlation of 0.60.
- Accuracy against diversity: moving a newcomer from C 0.648 to 0.655 at fixed correlation adds about +0.0015, the same as lowering its correlation by 0.05. A gain of 0.007 in a member's own C is rare; a correlation of 0.80 is only plausible for a member that sees different information.
- So the useful search is for members built on a different view of the patient (a feature group the current members cannot use well, a different time window, a different target such as early progression before a fixed day), not for more learners. Each candidate can be screened in one line: OOF C, mean rank correlation with the current blend, then the table.
- [SIM] Caruana greedy selection with replacement gave +0.0006 (SE 0.0004) against equal weights, no better than other learned schemes. With only four members there is nothing to select.
- [CALC] The same formula reproduces both our measured blend and the simulated one to within 0.001 (see the method note at the top), so I trust it for these what-if figures.

### Gaps
- No published formula or benchmark quantifies ensemble gain in C as a function of member correlation; the table rests on the joint-normal assumption.
- I did not measure the actual correlation of any candidate new member; the +0.002 for a "typical" newcomer is an expectation, not a measurement.

## 3. Rank averaging, normal scores, raw scores or predicted curves

### Takeaway
The only published comparison I found favours ranks over raw scores by +0.006 iAUC for a mixed-type ensemble; between ranks, normal scores and standardised raw outputs my simulation shows differences of 0.0005 or less. Keep normal scores.

### Cited Findings
- Post-challenge test on a Prostate DREAM subsample: averaging ranks instead of raw risk scores of 90 mixed survival models raised iAUC from 0.7644 to 0.7705. The paper notes that a survival model's risk score has an arbitrary scale, so raw values are not comparable across model types [FT; the number is already in 08] — [Pölsterl et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5500862/)
- The Prostate DREAM winner (ensemble of penalised Cox models, 1,600 training patients, 663 deaths by my sum of the three trials) rank-averaged the predictions of its trial-specific components "to avoid trial-specific variation" [FT, first 100,000 of 146,000 characters] — [Guinney et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5217180/)

### Inferences
- [SIM] Against the equal average of normal scores, the average of plain ranks scored -0.0001 (SE 0.0000) and the average of z-scored raw outputs scored -0.0002 (SE 0.0001) (Table S3). Both are far below anything we could detect on real data.
- Reason for the tiny edge of normal scores: they give a little more weight to members that agree a patient is extreme, and less to shuffles in the crowded middle of the ranking.
- Raw outputs are riskier, not better. They were harmless here because every member's output was roughly symmetric. A member with a skewed or heavy-tailed output (an exponentiated hazard, an AFT time in days) would dominate a raw average.
- Averaging predicted survival curves would need calibrated curves from all four members. The pair ranker has none, and the metric ignores calibration, so there is no reason to go that way.

### Gaps
- No published comparison of normal-score averaging against rank averaging for C.
- No published comparison of curve averaging against score averaging for C at small n.

## 4. Bagging and subsampling whole pipelines

### Takeaway
I found no published C-index numbers for bagged penalised Cox, kernel rankers or boosted survival trees near 1,000 rows; theory says bagging helps unstable learners and is equivalent to extra shrinkage for ridge-type models. My simulation agrees: 20 subsample fits left ridge Cox unchanged (0.0000), the RMST model by +0.0009, the AFT trees by +0.0038 and the equal blend by +0.0010.

### Cited Findings
- Bagging reduces variance by smoothing hard decisions such as tree splits and variable selection; subagging (subsample aggregating) is cheaper and has about the same accuracy [SN] — [Bühlmann & Yu 2002, "Analyzing bagging"](https://projecteuclid.org/download/pdf_1/euclid.aos/1031689014)
- Bagging does not always reduce variance [SN] — [Buja & Stuetzle](https://sites.stat.washington.edu/wxs/Learning-papers/sinica-bagging-buja-stuetzle.pdf)
- For ridge regression, averaging fits on subsamples is equivalent to using a larger ridge penalty: the risk of the optimal subsample ensemble equals the risk of the optimally tuned ridge on all data (squared-error loss, proportional asymptotics) [AB] — [Du, Patil & Kuchibhotla, ICML 2023](https://proceedings.mlr.press/v202/du23d.html)
- The equivalence extends along paths in the (penalty, subsample ratio) plane to general linear and quadratic functionals of the estimator: "subsampling fewer observations has roughly the same effect as adding a suitably larger ridge penalty" [AB] — [Patil & Du, NeurIPS 2023](https://proceedings.neurips.cc/paper_files/paper/2023/hash/f976982cd1c1b9e076c096787ef6652e-Abstract.html)
- AutoGluon ablation on the AutoML benchmark (classification and regression, 4-hour budget): full system average rank 1.93; without repeated k-fold bagging 2.12; without any bagging 3.91, with rescaled loss rising from 0.17 to 0.72. Bagging there also feeds the stacker, and results are not split by dataset size [SN of the paper's ablation table] — [Erickson et al. 2020, arXiv 2003.06505](https://arxiv.org/abs/2003.06505)
- An informal re-run on 12 datasets, seven under 4,000 rows, found that bagging a default LightGBM beat the single model on all 12, but that most of AutoGluon's edge came from the model portfolio [SN, blog] — [Towards AI post](https://pub.towardsai.net/autogluon-beat-a-default-lightgbm-on-12-of-12-datasets-i-took-the-ensemble-apart-to-see-why-4887dc9d046e)
- Bagging survival trees improved predicted survival curves (integrated Brier score) on breast cancer and lymphoma data. No C values seen [AB] — [Hothorn et al. 2004](https://doi.org/10.1002/sim.1593)
- In a variable-importance setting, C-index boosting with smaller subsampling proportions showed somewhat larger bias below 1,000 patients and little effect above [SN] — [Wolock et al., arXiv 2311.12726](https://arxiv.org/abs/2311.12726)
- The Prostate DREAM winner is itself an average over data subsets: one elastic-net Cox component per trial, rank-averaged [FT] — [Guinney et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5217180/)

### Inferences
- [SIM] Table S2 is the main result. Averaging 20 fits on 80% subsamples, against one fit on all patients:
  - ridge Cox: 0.0000 (SE 0.0001). This is the ridge-subsampling equivalence in action; bagging a tuned ridge model is the same as nudging its penalty.
  - RMST pseudo-value model (ridge plus extra-trees): +0.0009 (SE 0.0001). Extra-trees are already an average of randomised trees.
  - XGBoost AFT, depth 2: +0.0038 (SE 0.0004).
  - pair ranker: +0.0083 (SE 0.0004), inflated by the sampling noise in my implementation (see limits).
  - equal blend of the four bagged members: +0.0010 (SE 0.0002).
- [SIM] Why the blend gains so little: blending already averages away most of the member-specific noise that bagging removes. The unstable members gain about 0.004 (AFT) to 0.008 (pair ranker) where the blend gains 0.001.
- [SIM] Five fits capture most of it: +0.0029 (SE 0.0004) for AFT with 5 fits against +0.0038 (SE 0.0004) with 20. Going from 20 to 50 fits would add little (my extrapolation; not run).
- [SIM] Bootstrap bagging was worse than subagging for both models tried: ridge Cox -0.0006 (SE 0.0002), AFT +0.0022 (SE 0.0004). A bootstrap sample holds only about 63% distinct patients, and on a rising learning curve that costs more than the averaging returns.
- [SIM] Seed-bagging the AFT trees on the full data gave +0.0031 (SE 0.0003) for the member but only +0.0003 (SE 0.0001) for the blend. That matches our own finding that seed-bagging AFT gave no useful gain: the member improves, the blend barely moves.
- [SIM] Adding the full-data fit to the bag changes little: +0.0008 (SE 0.0001) for the blend against +0.0010 (SE 0.0002) for the 20-fit bag alone. The full-plus-bag version was better than the plain full-data blend in 90% of datasets, the bag alone in 75%. Either costs nothing extra, because the 20 fits are the CV fits we run anyway.
- Subsample fraction: each 80% fit is weaker than a full fit (see section 5), and bagging has to win that back first. For the blend it did: one 80% fit per member costs -0.0045, and averaging 20 of them ends at +0.0010. With 10-fold CV the fits use 90% and should lose less; I did not simulate 90%.
- "Bragging" (median instead of mean aggregation) and double bagging: no evidence found for survival ranking, and with normal scores there are no outlying predictions for a median to protect against.
- Cost: 20 fits of four members is trivial inside a 9-hour notebook.

### Gaps
- No published C-index result for bagging or subagging a penalised Cox model, a kernel ranker or boosted survival trees at about 1,000 rows. The numbers above are from my simulation only.
- I did not read Bühlmann and Yu or Buja and Stuetzle in full.
- The size of the pair ranker's gain depends on whether the real implementation contains sampling; that needs a direct test on our code.

## 5. Does the rising learning curve promise a gain from 100% of the data, and how far is the ceiling?

### Takeaway
Yes, and it arrives automatically: extrapolating our four points gives +0.003 to +0.005 C for training on 1,146 instead of 917 patients, and the simulation gives -0.0045 for the reverse step. The ceiling for the present feature set is poorly identified, with a central estimate near 0.66 (plausible range 0.653 to 0.67), so even unlimited patients of the same kind would add only about +0.01.

### Cited Findings
- Standard method: compute performance at several subsample sizes, fit an inverse power law by weighted non-linear least squares, and read off the prediction at the target size [SN] — [Figueroa et al. 2012](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3307431/)
- Cortes et al. modelled errors as power-law decays towards an asymptote and reported reliable asymptote estimates in their experiments [SN] — [Cortes et al. 1993](https://www.gwern.net/doc/ai/scaling/1993-cortes.pdf)
- A review of learning-curve shapes finds power-law and exponential forms well supported for well-behaved cases but no universal model; its revised version is explicitly more sceptical that power laws are proven to be accurate [AB/SN] — [Viering & Loog, arXiv 2103.10948](https://arxiv.org/abs/2103.10948)
- For sample-size planning of prediction models, fitting a learning-type curve across sample sizes (a deterministic curve, or a Gaussian process centred on it) improves the estimates; illustrated on binary and survival endpoints. The authors advise anchoring any extrapolation to historical evidence where it exists [AB] — [arXiv 2303.09575](https://arxiv.org/abs/2303.09575)
- A mechanistic curve from genomic prediction: accuracy (correlation between predicted and true score) depends on the ratio of training size to the effective number of independent effects, r^2 = N h^2 / (N h^2 + M), so accuracy keeps rising slowly when many small effects exist [SN; the search result showed the formula only as an image, so the expression here is from my memory of the paper] — [Daetwyler et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2561058)
- Already held (05): on synthetic data of our size, the CV estimate missed the true C by 0.014 to 0.020, and repeats did not shrink that.

### Inferences
- [CALC] Our curve (0.618, 0.633, 0.641, 0.647 at 229, 458, 688, 917 patients) is almost exactly log-linear: +0.0145 C per doubling, largest residual 0.0004. Extended to 1,146 it gives 0.652, which is +0.005 over the 917-patient point.
- [CALC] Other shapes give less. A power law with exponent 0.5 gives 0.649 at 1,146; with exponent 1 it gives 0.647. The Daetwyler form, fitted on the correlation scale, gives +0.003 (10th to 90th percentile +0.002 to +0.004 when each point is jittered by 0.004).
- [SIM] The simulation agrees with the upper end: a blend whose members were each fitted once on 80% scored -0.0045 (SE 0.0005) against the full-data blend. Per member the step was -0.0044 (Cox), -0.0047 (pair ranker), -0.0042 (RMST) and -0.0075 (AFT).
- So the 5-fold CV figure understates the final model by roughly 0.003 to 0.005. This is not a gain to chase; it is a reason never to ship a single reduced-data fit, and to average many when fold models are used (section 4).
- [CALC] The ceiling depends on the assumed shape. The free power-law fit is degenerate (asymptote 0.88, exponent 0.08, which is not believable). Fixed exponents give asymptotes of 0.716 (0.25), 0.674 (0.5), 0.661 (0.75) and 0.654 (1.0). The Daetwyler form gives 0.661, with 0.653 to 0.671 under the same jitter.
- [CALC] Doubling the cohort with patients of the same kind and the same columns would add +0.006 (Daetwyler form) to +0.014 (log-linear).
- How to pin the ceiling down better with our own data:
  1. Add points to the curve: 30%, 40%, ... 90% of patients, at least 20 random subsamples each, plus 95% (20-fold) and 90% (10-fold).
  2. Fit at least three shapes (log-linear, power law with exponent 0.5, Daetwyler form) and report the spread, not one number.
  3. Treat anything beyond about four times the current size as unknowable.
- The curve is the blend's. A flatter curve for ridge Cox than for the trees (as in the simulation) would say that the remaining variance sits in the flexible members, which is where bagging acts.

### Gaps
- No published method gives a trustworthy "best achievable C" for a fixed feature set from 1,000 patients; all rely on a curve shape that four points cannot identify.
- I did not find a survival-specific study of learning-curve extrapolation for C.

## 6. Using the unlabelled test patients beyond pseudo-labelling

### Takeaway
Published gains from unlabelled data in survival analysis come from tiny labelled sets (under about 130 patients) or from high-dimensional omics and images. In the closest cases to ours they are +0.000 to +0.015 with standard deviations of 0.03 to 0.06, and the one transductive ranker was "comparable" to its inductive twin. I found no honest evidence of +0.005 at 1,000 labelled low-dimensional rows.

### Cited Findings
- Self-training random survival forests, 15 datasets (78 to 9,549 patients), labels removed at random from 5% to 75% of the training rows, 5-fold CV repeated 10 times. Average over the whole labelled-fraction curve, C x 100: lasso Cox 61.4, forest 61.0, forest with unlabelled rows added as censored at time zero 64.2, self-training 62.3, self-training guided by censoring times 64.9. The best variant was significantly better overall (Friedman-Nemenyi) [FT via the arXiv PDF] — [Nateghi Haredasht & Vens 2022, arXiv 2210.13891](https://arxiv.org/abs/2210.13891)
- In the same paper the gains sit in the small or high-dimensional datasets. Low-dimensional datasets near or above our size: TCGA BRCA with 1,080 patients and 117 covariates, 61.7 (SD 5.4) to 63.1 (SD 5.8); NHANES I with 9,549 patients, 82.37 to 82.41; PBC with 312 patients, 83.1 to 83.2. Small ones: Veer (78 patients) 54.5 to 70.1; LungBeer (86) 56.9 to 66.7. The per-dataset figures for the best variant come from a table that extracted badly, so treat them as approximate [FT] — [arXiv 2210.13891](https://arxiv.org/abs/2210.13891)
- In that design the unlabelled rows are a random part of the same population, not a shifted group as our trial patients are [FT] — [arXiv 2210.13891](https://arxiv.org/abs/2210.13891)
- Transductive survival ranking, which pushes the unlabelled test patients' scores away from zero during training: five TCGA cohorts, 372 to 1,082 patients, 554 to 5,926 gene covariates, overall survival. Mean C by cohort, transductive 0.75, 0.72, 0.69, 0.67, 0.65; the same model without transduction 0.75, 0.71, 0.69, 0.65, 0.64; Cox 0.75, 0.69, 0.69, 0.63, 0.63; SDs 0.02 to 0.03. The authors call the performance "comparable" and present the method as a way to obtain risk groups, not higher C [FT via PDF text] — [Alzaid, Dawood & Minhas 2024](https://proceedings.mlr.press/v240/alzaid24a.html)
- A mean-teacher neural Cox model on TCGA RNA-seq reports average C increases of 0.09 to 0.18 across four cancers over 20 random splits. This is deep learning on thousands of gene columns with few labels [SN] — [Cox-MT, arXiv 2601.20729](https://arxiv.org/abs/2601.20729)
- Semi-supervised training of whole-slide-image survival models improved C on the unlabelled set in 10 of 15 settings, and gains grew as the labelled set grew [SN] — [AdvMIL, arXiv 2212.06515](https://arxiv.org/abs/2212.06515)
- Regularised pseudo-labelling for tabular data is reported by its authors as better across models and datasets; they also note that tree models are incompatible with the gradient-based semi-supervised methods [SN] — [Kim et al. 2023, arXiv 2302.14013](https://arxiv.org/abs/2302.14013)
- Already held (07): self-training lost 0.001 to 0.008 in our shift simulation, and a 2024 study found test-time adaptation methods failing to beat no adaptation on shifted tabular data.

### Inferences
- Why the published gains do not transfer. Unlabelled rows help when the layout of the features says something about the outcome that the labelled rows cannot show: thousands of columns, tens of labels. We have 60 engineered columns and 1,146 labels; the feature layout is already well estimated without the test rows.
- Arithmetic for unsupervised preprocessing: adding 920 test rows to 1,146 training rows improves the precision of any feature mean, variance or principal component by a factor of about 1.34. That matters only for steps that depend on the feature covariance (PCA, whitening, kernel centring, imputation models), and those are not where our error is.
- Our own measurement points the same way: features put on the test group's own scale cost 0.009. Any representation fitted on train plus test moves part of the way towards that.
- Consistency regularisation and mean-teacher methods need a gradient-trained network, which 05 found 0.014 to 0.061 below penalised Cox at our size. Co-training needs two feature views that are each sufficient and roughly independent given the outcome; our views are not known to be.
- Pseudo-labelling gave us +0.002, which is what these studies would predict.
- Expected value of anything in this family: 0.000, give or take 0.002, with a real downside under shift.

### Gaps
- I found no controlled study of PCA or autoencoder features fitted on train plus test and fed to boosted trees or Cox on small tabular data.
- I found no semi-supervised survival study with about 1,000 labelled low-dimensional clinical rows and a shifted unlabelled group.
- Cox-MT and AdvMIL were not read beyond summaries; I could not check their baselines.

## 7. Data augmentation for tabular survival data

### Takeaway
No published evidence shows synthetic patients, mixup or SMOTE-style resampling raising the C of a well-regularised model at about 1,000 rows when the real data are also used. The neutral benchmark says "not enough evidence", and the positive reports are authors' own generators or train-on-synthetic-only protocols. Skip it.

### Cited Findings
- A benchmark of synthetic tabular data for augmentation, class balancing and data summarisation found marginal gains for balancing on some datasets and concluded there is "not enough evidence" that synthetic data helps model training [AB] — [Manousakas & Aydöre 2023, arXiv 2306.15636](https://arxiv.org/abs/2306.15636)
- On seven small tabular health datasets (classification, AUC), generative augmentation helped more when the base dataset was smaller, but only for datasets meeting baseline complexity and performance criteria [SN] — [arXiv 2501.18741](https://arxiv.org/abs/2501.18741)
- FoGS filters a pool of synthetic patients from four generators, scoring each with seven survival models trained on the real data. On 16 public survival datasets, training XGBoost-Cox on the selected synthetic data and testing on real data improved C by 2.17 points on a 0-to-100 scale on average, on 9 of 16 datasets (one-sided Wilcoxon p = 0.039). The abstract does not name the baseline for that figure, says the method "matches or exceeds real-data training on most cohorts", and does not test real plus synthetic data together [AB] — [FoGS, arXiv 2607.00127](https://arxiv.org/abs/2607.00127)
- CK4Gen generates synthetic survival data by distilling a Cox model; its authors report better discrimination and calibration from augmentation on GBSG2, ACTG320, WHAS500 and FLChain [SN] — [CK4Gen, arXiv 2410.16872](https://arxiv.org/abs/2410.16872)
- SurvivalGAN is a generator for censored tabular data with metrics for survival-specific failure modes; I saw no claim of a C gain from augmentation on small data [SN] — [SurvivalGAN, arXiv 2302.12749](https://arxiv.org/abs/2302.12749)
- Adding noise to the inputs during training is equivalent, to leading order, to a Tikhonov (ridge-type) penalty [AB] — [Bishop 1995](https://doi.org/10.1162/neco.1995.7.1.108)
- Already held (08): in the CIBMTR competition, whose data were themselves synthetic, adding noise for some groups raised CV but neither leaderboard.

### Inferences
- A generator trained on our 1,146 patients cannot add information about how features relate to progression. At best its samples act as a regulariser, and our members are already regularised (ridge penalty, depth-2 trees, extra-trees averaging). We tested stronger shrinkage and it did not help.
- CK4Gen makes this explicit: its samples come from a fitted Cox model, so training on them pulls any learner towards that Cox model. That is blending with ridge Cox by another route.
- Noise injection is ridge by another name (Bishop), so it duplicates a setting we already tuned.
- Mixup needs an interpolation rule for a censored outcome, and I found no paper that defines one for tabular survival data. Interpolating RMST pseudo-values is possible, since they are ordinary numbers, but it again amounts to smoothing.
- SMOTE-style methods exist to fix class imbalance. With 606 events in 1,146 patients we have none to fix.
- Expected gain: 0.000, give or take 0.002, for real engineering cost and a new source of leakage risk (a generator fitted before the CV split leaks).

### Gaps
- No study of mixup for censored tabular outcomes was found.
- No neutral benchmark of "real plus synthetic" against "real only" for survival C at about 1,000 rows was found.
- I read only abstracts or summaries of the generator papers.

## 8. Outside patient-level data (a list only; the host has not ruled)

### Takeaway
I found no dataset of HR+ HER2-negative metastatic patients on CDK4/6 inhibitors with progression-free survival and routine clinical columns that is open to everyone without conditions. The two public candidates carry a non-commercial no-derivatives licence (MSK-CHORD) or account-and-terms access that is changing on 31 Dec 2026 (GENIE BPC breast); trial data are all controlled-access.

### Cited Findings

| Source | Patients and content | Access and licence | Read |
|---|---|---|---|
| [MSK-CHORD, cBioPortal study `msk_chord_2024`](https://datacatalog.mskcc.org/dataset/11458) | 24,950 patients with tumour sequencing at one US centre, 5,368 with breast cancer (all subtypes and stages). Medication records, demographics, tumour registry data, genomics, and annotations extracted from notes and radiology reports (progression, sites of disease). Overall survival is the named endpoint; I could not confirm a PFS field, lab values or dated treatment lines in the public files | Public download. **CC BY-NC-ND 4.0**; commercial use needs a separate request to MSK | SN (catalogue text), SN ([paper abstract](https://pubmed.ncbi.nlm.nih.gov/39506116/)), FT of a [third-party summary page](https://jim-bo.github.io/cbio-kb/datasets/msk_chord_2024.html) |
| [AACR Project GENIE BPC breast cohort, v1.0-public](https://aacrprojectgenie.org/data/bpc-brca-v1-0-public/) | 1,130 patients aged 18 to 56 at sequencing (2013 to 2018) at three US centres; male breast cancers included. ER, PR, HER2 and subtype; all systemic anti-cancer regimens with start and stop as intervals from diagnosis (no doses, trial drugs masked); imaging reports and about-monthly oncologist notes curated; PFS by imaging and by oncologist assessment, and overall survival. Labs and performance status are not mentioned | Full data on Synapse, a subset on cBioPortal. An account and agreement to the terms of access are required. The page states that GENIE data will no longer be on Synapse from 31 Dec 2026, with details due on 1 Jan 2027. I could not retrieve the terms' wording on commercial use or redistribution | FT of the release page and the [data page](https://aacrprojectgenie.org/data/) |
| [Razavi et al. 2018, MSK endocrine-resistance cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC6327853) | 1,918 tumours from 1,756 breast cancer patients, 1,501 hormone-receptor-positive tumours, with clinical annotation and outcomes on hormonal therapy. Largely genomic; routine clinical columns are thin | Public on cBioPortal. cBioPortal's default is the Open Database License "unless otherwise noted", and some studies restrict commercial use ([FAQ](https://docs.cbioportal.org/user-guide/faq/)). I did not confirm this study's own terms or that PFS is in the public files | SN |
| [NCTN/NCORP Data Archive](https://nctn-data-archive.nci.nih.gov/about-us) | US cooperative-group trials. Listed there: E2112 (exemestane with or without entinostat, HR+ advanced breast cancer; baseline, treatment and efficacy data, [entry](https://nctn-data-archive.nci.nih.gov/node/1770)). S0226 (anastrozole with or without fulvestrant) has an archive entry, but I could not confirm a released dataset | Since 2 May 2025 requests go through dbGaP, which is controlled access | SN |
| [Vivli](https://vivli.org/?p=6160) | PALOMA-2 (palbociclib plus letrozole against letrozole, first line, NCT01740427) and PALOMA-3 are listed and have been used in approved pooled analyses | Research proposal, data use agreement, analysis inside Vivli's secure environment. One palbociclib request was closed in 2025 under US rules on sharing US participants' data with some countries | SN |
| Project Data Sphere | A [Vivli listing](https://vivli.org/?p=13188) names it as contributor of several breast trials, including a placebo-controlled fulvestrant trial; I could not open its catalogue to list HR+ metastatic comparator arms | Registration and a data-use agreement (as used for the Prostate DREAM challenge) | SN |
| Open repositories (Zenodo, Dryad, figshare) | My search found only papers on real-world CDK4/6 cohorts, no deposited patient-level data | n/a | SN |

- The cBioPortal FAQ asks users to cite both the portal and the original study [SN] — [cBioPortal FAQ](https://docs.cbioportal.org/user-guide/faq/)
- GENIE asks users to cite its 2017 founding paper and the data version [SN] — [AACR GENIE FAQ](https://www.aacr.org/professionals/research/aacr-project-genie/aacr-project-genie-frequently-asked-questions/)
- Already held: the host's ruling in thread 769844 (outside data must be open to everyone at no cost and allow the sponsor's internal use; non-commercial licences advised against; controlled access generally not fine) is in `11_discussion_digest.md`. A 2026 preprint that validated a PFS model on GENIE BPC reached C 0.634 to 0.649 there (`04_ml_for_pfs.md`). Another team reported that with two outside cohorts most of the gain came from columns that are masked or missing here (thread 771706, same digest).

### Inferences
- Against the host's stated test, MSK-CHORD fails on the non-commercial clause and its no-derivatives clause sits badly with building a model from it. GENIE BPC is the nearest to acceptable but needs the host's ruling and a check of its terms; its patients are young by design, which our population is not. Everything trial-based is controlled access.
- Even if allowed, the size of the prize is bounded. Section 5 puts a doubling of patients with identical columns at +0.006 to +0.014. Outside cohorts share only a handful of unmasked columns with ours (age, receptor status, sites of metastasis, prior therapy, treatment partner) and define progression differently, so a realistic figure is a fraction of that. Our own test of literature hazard ratios as priors, which barely moved the ranking, is a preview.
- Nothing in this section may be linked to masked columns. Any use would be restricted to columns whose meaning the host has disclosed.

### Gaps
- I could not read the GENIE terms of access, the Project Data Sphere catalogue or the dbGaP listing of breast trials, so the table is incomplete on those.
- I did not establish whether Novartis's own ribociclib trials (MONALEESA) are requestable through a portal; my search returned nothing on it.
- GENIE's hosting after 31 Dec 2026 is unknown until its announcement.
- Whether MSK-CHORD's public files hold dated treatment lines and progression events that would allow a PFS to be built was not confirmed.

## 9. Ranked list of concrete changes

### Takeaway
Ranked by expected value, the list is short and modest: bag the members through the CV fits we already run (about +0.001 for the blend), keep the equal normal-score blend, treat a half-shrunk stacker as optional (0 to +0.001), and screen any new member with the correlation table. Nothing here is expected to reach +0.005 on its own, and all of it together is worth about +0.001 to +0.002.

### Cited Findings
- All sources are cited in sections 1 to 8. Simulation figures refer to Tables S1 to S3 at the top.

### Inferences

| # | Change | Expected gain in registry C | Source of the number | How to implement (allowed packages only) | Confidence |
|---|---|---|---|---|---|
| 1 | **Bag each member through the CV fits.** For every member keep the 20 fold models from 4 x 5-fold CV (or 2 x 10-fold), predict the test patients with each, convert each prediction to normal scores and average them. Then average that with the full-data fit's normal scores, and blend the four members as now | Blend +0.0008 (bag plus full fit; better than the present blend in 90% of simulated datasets) or +0.0010 (bag alone; better in 75%), SE about 0.0002. Members: AFT +0.0038, RMST +0.0009, Cox 0.0000; pair ranker up to +0.0083 if its fitting involves sampling | Table S2; Bühlmann & Yu; ridge-subsampling equivalence | numpy, scipy (`rankdata`, `norm.ppf`), xgboost, scikit-learn. No new package | Medium-high for the sign, high that it stays under +0.003 |
| 2 | **Keep equal weights on normal scores as the default.** Do not pick a single best member and do not use unconstrained or directly C-maximised weights | 0 by construction; avoids a draw between about -0.008 (single best member, world N) and +0.003 | Table S3; CALC optimum +0.001 to +0.003; Purucker & Beel; forecast-combination literature | No code change | High |
| 3 | **Optional: half-shrunk stacker.** Non-negative Cox partial-likelihood weights on OOF normal scores (one pass of 10-fold CV), normalised to sum to one, then averaged with equal weights | +0.0004 where members are level, +0.0017 where one leads; expect 0 to +0.001 for us. Our own trials of unequal weights showed nothing | Table S3; Phillips et al.; Purucker & Beel | `scipy.optimize.minimize` (L-BFGS-B with bounds at zero) on the Cox partial likelihood, or lifelines `CoxPHFitter` on the four score columns followed by clipping at zero | Medium that it is harmless, low that it is visible |
| 4 | **Never ship one reduced-data fit, and never bootstrap.** A final member is either a full-data fit or an average of at least 5 subsample fits | Avoids a loss: one 80% fit per member costs -0.0045 at blend level; bootstrap bags were worse than subsample bags for both models tried (AFT +0.0022 against +0.0038) | Table S2; learning-curve fits in section 5 | As in 1 | High |
| 5 | **Treat the 5-fold CV figure as about 0.003 to 0.005 too low for the final model**, and stop spending effort to "recover" it | 0 (bookkeeping) | Section 5 CALC and SIM | None | Medium-high |
| 6 | **Screen every candidate member before adding it**: OOF C and mean rank correlation with the current blend, then read the table in section 2. Add only if the table says +0.004 or more. In practice this needs a member built on different information, not a different learner | About +0.002 for a typical new learner (matches our SurvivalPFN and Mitra test); +0.005 to +0.009 only at correlation 0.80 or below with C of 0.648 to 0.655 | Section 2 CALC | numpy, scipy (`spearmanr`) | High for the arithmetic, low that such a member exists on the current columns |
| 7 | **Extend the learning curve** (30% to 95%, 20 subsamples each) and fit three shapes, to know how much any more patients could be worth | 0 directly; tells us whether outside data could matter | Section 5 | numpy, scipy `curve_fit` | High that it is cheap, medium that it changes a decision |
| 8 | **Do not build semi-supervised or transductive variants** | 0.000, give or take 0.002, with downside under shift | Section 6; our pseudo-label test (+0.002) and test-scale test (-0.009) | n/a | Medium-high |
| 9 | **Do not build synthetic-patient, mixup or noise augmentation** | 0.000, give or take 0.002 | Section 7 | n/a (generators such as SurvivalGAN need extra packages; not checked for licence) | Medium-high |
| 10 | **Outside patient data: wait for the host.** If allowed, GENIE BPC breast is the only candidate worth a look, restricted to disclosed columns | At most a fraction of +0.006 to +0.014 | Sections 5 and 8 | Would need the data placed in a Kaggle dataset; licence terms to be read first | Low |

- Taken together, items 1 to 5 are worth about +0.001 to +0.002 in registry C beyond what we have. That is below our bar and far below leaderboard noise: with a bootstrap SE of 0.011 on 1,146 patients, a group of about 300 patients has an SE near 0.02.
- The blend and its variance are therefore not where the next +0.005 is. By the calculations in sections 2 and 5, it can only come from a member that sees something the present four do not, or from better columns.
- Bagging is still worth doing as insurance for the trial half. It cannot be tuned there, but averaging fits reduces dependence on any one draw of registry patients. I see no mechanism by which it would hurt a shifted group, though I did not test that.

### Gaps
- Every gain in this table for bagging and stacking comes from my own simulation on synthetic data shaped like ours, because the literature has no C-index numbers for these steps at our size. The first real check is item 1 on our own repeated-CV harness, scored as a paired difference.
- One idea outside this brief that I did not research: monotone constraints on the AFT trees for features with a well-established direction. It is a variance-reduction step that uses published knowledge in an allowed way, but I have no evidence on its size.
- Package licences for anything beyond numpy, scipy, scikit-learn, xgboost, lightgbm, catboost and lifelines were not needed and not checked.
