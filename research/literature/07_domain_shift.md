# 07. Domain shift: training on registry patients, ranking trial patients with no trial labels

> **Correction, 27 Dec 2026:** the host has answered this. In [topic 771221](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/771221) the host says unsupervised use of test features, and using the model's own predictions as labels, is generally acceptable if everything runs inside the submission notebook. Statements below that call this open or unverified are out of date.

Written 27 Dec 2026. "Our simulation" means a synthetic-data experiment run for this review (section 3). It used no competition data. Its numbers show direction and rough size only.

**Terms used throughout**

- **Domain**: a data source with its own habits. Here the registry (STUDYTYPE=2) is the *source* and the trial (STUDYTYPE=1) is the *target*.
- **Domain shift**: the two sources differ. Three kinds matter here:
  - *Covariate shift*: the patients differ, but the same patient would have the same risk in either source.
  - *Concept shift*: the same features imply a different risk.
  - *Observation shift*: visits, scans and missing values follow different rules.
- **C-index**: the share of comparable patient pairs that the model puts in the right order. 0.5 is a coin flip.
- **ERM** (empirical risk minimisation): ordinary training on the source data, with no adaptation.
- **Ridge Cox**: a linear survival model whose coefficients are pulled toward zero (*shrinkage*).
- **Process features**: columns that describe how a patient was *measured* rather than how sick they are, such as visit counts, gaps between visits and missingness flags.

---

## 1. Bottom line

Ranked by expected effect on our score.

1. **Use a separate, simpler model for the trial half.** In the closest published match to our task, models trained on real-world data were tested on a trial. Gradient boosting beat ridge Cox at home (0.721 vs 0.710) and trailed it on the trial (0.660 vs 0.675). No model was significantly better than the Cox score on the trial. [Loureiro 2021] **High confidence.**
2. **Remove pure process features from the trial model.** Registry cross-validation (CV) will tell you to keep them. In our simulation, plain CV chose a process-feature model 98 to 100% of the time. When those features varied in the trial without carrying signal, they cost 0.006 to 0.008 C-index. **Medium-high confidence.**
3. **Do not spend time on CORAL, MMD, adversarial, IRM or DRO methods.** Five independent benchmarks find no reliable gain over ordinary training, including one on survival models moved between hospitals (largest mean gain +0.003 AUROC, p = 0.47). **High confidence.**
4. **Features that are all zero in train can only be used through outside knowledge.** No model can learn them. In our simulation, correct published directions gained about 0.013 trial C-index and wrong ones lost about 0.027. Only use one if you are more than about 70% sure of its direction. **Medium confidence.**
5. **Shrink toward published effects instead of toward zero, with a modest weight.** Expected gain is small (0.000 to 0.004 in our simulation) and the damage when wrong is limited, because the data can push back. **Medium confidence.**
6. **Blend ridge Cox with a small share of shallow trees.** This is insurance: it cost 0.004 when the truth was linear and gained 0.014 when it was not. **Medium confidence.**
7. **No local split measures trial performance.** A trial-like holdout is useful for rejecting fragile models, not for choosing winners. It only works if process features are also scrambled in the holdout. **Medium-high confidence.**
8. **A public leaderboard move of 0.01 is about one standard deviation of noise.** Treat only drops of 0.02 or more as information. **High confidence** (arithmetic, given a proportional public split).
9. **Whether a notebook may adapt to the unlabelled hidden test features is unanswered.** A participant asked on 25 Dec (topic 772605). There was no host reply when checked on 27 Dec. The plan below does not need it.

---

## 2. Evidence from the literature

### 2.1 Direct matches: survival models moved between real-world data and trials

| Study | Setting | Result | Meaning for us |
|---|---|---|---|
| [Loureiro 2021](https://www.frontiersin.org/articles/10.3389/frai.2021.625573/full) | Trained on about 136K US real-world cancer patients, tested on the OAK lung trial (n = 1,187). Outcome: overall survival. | See table 2.2 | Same direction as our task. The advantage of complex models disappeared. |
| [Pfisterer 2022](https://proceedings.mlr.press/v174/pfisterer22a.html), case A | Lymphoma, trial to real-world (source 1,060, target 733), low-dimensional baseline covariates | Trained on target: 0.703. Cox: 0.695. Survival forest: 0.650. Best domain method (LRD): 0.683. CIDA family: 0.593 to 0.648. IRM and EIIL: 0.345 and 0.364. | Reverse direction, same message. Cox nearly matched a model trained on the target itself. |
| [Gültürk 2026](https://doi.org/10.3390/jcm15228900) | Five breast cancer models trained on Rotterdam (2,982), tested on GBSG (686) and Duke (888) | Uno's C 0.64 to 0.68 (GBSG) and 0.71 to 0.73 (Duke). Three-year risk overestimated about threefold in Duke. Nodal category ranked first in all 15 model-cohort pairs. | Ranking can survive when absolute risk does not. We are scored only on ranking. |
| [Pilgram 2026](https://doi.org/10.2196/88665) | Trained on trial MA.27, tested on the TEAM trial and SEER | Discrimination comparable in SEER. Generalisability limited in TEAM, whose patients differed substantially. | Patient mix matters more than the "trial" label. |

Two cautions on Pfisterer. IRM and EIIL scoring well below 0.5 suggests unstable fitting, so do not read those as precise values. Its Table 2 also lists the best domain method in case A as 0.70, while Table 3 shows 0.683.

### 2.2 Loureiro 2021 in detail (27 covariates, Harrell's C, 95% CI)

| Model | Real-world test set | OAK trial | Drop |
|---|---|---|---|
| ROPRO (published Cox score) | 0.702 (0.698 to 0.707) | 0.668 (0.652 to 0.683) | 0.034 |
| Ridge Cox | 0.710 (0.706 to 0.715) | **0.675** (0.659 to 0.690) | 0.035 |
| Gradient boosting | **0.721** (0.716 to 0.725) | 0.660 (0.644 to 0.676) | 0.061 |
| Random survival forest | 0.721 (0.716 to 0.726) | 0.665 (0.649 to 0.680) | 0.056 |
| DeepSurv (neural network) | 0.721 (0.716 to 0.725) | 0.673 (0.658 to 0.689) | 0.048 |
| Super Learner (ensemble) | 0.721 (0.717 to 0.726) | 0.676 (0.659 to 0.691) | 0.045 |

The trial intervals all overlap, so this does not prove that Cox is better. It shows that a clear home advantage bought nothing on the trial. Going from 27 to 88 covariates did not help on the trial either. The ensemble was never worse than Cox, which supports blending.

### 2.3 Do adaptation methods beat ordinary training?

| Study | Scope | Finding |
|---|---|---|
| [Lerma and Trovò, NeurIPS 2026](https://neurips.cc/virtual/2026/179427) (WiML poster) | CORAL, DANN, CDAN, importance weighting, IRM, GroupDRO. Six simulated shift types, plus a 2,075-patient lung cohort and a public breast cancer registry | Largest mean gain +0.003 AUROC (p = 0.47). In four of six shift types, ordinary training already reached what the target data could support. Under measurement and concept shift there was room to improve (0.105 and 0.163), but the best method closed under 2% of it. |
| [Pfisterer 2022](https://proceedings.mlr.press/v174/pfisterer22a.html) | Four families of domain methods, five oncology shifts | Domain methods won two of five cases when picked with hindsight. Picked by validation data, they lost 0.02 to 0.05 against the hindsight choice. |
| [Guo 2022](https://doi.org/10.1038/s41598-022-06484-1) | Intensive care records over time, neural networks | Neither domain generalisation nor unsupervised adaptation gave more robust models. |
| [WhyShift, v6 2026](https://arxiv.org/abs/2307.05284) | 8 tabular datasets, 172 shifts, 45 methods | Robust methods did no better than plain ones. Model class and tuning mattered more. Concept shift was the most common kind. |
| [TableShift 2023](https://arxiv.org/abs/2312.07577) | 15 tabular tasks, 19 model types | Nothing consistently beat XGBoost, LightGBM or CatBoost. Robust methods narrowed the gap by getting worse at home, not better away. |
| [Shaker and Lawrence 2023](https://arxiv.org/abs/2212.00424) | Unsupervised adaptation across cancer types, gene data (19,171 features) | Positive result: for example 0.604 vs 0.435 for Cox on one cancer. Several baselines were below 0.5, so this is a different regime from ours. |

### 2.4 Importance weighting (giving trial-like registry patients more weight)

| Source | Finding |
|---|---|
| [Ge 2023](https://arxiv.org/abs/2311.15961) | If the model form is right, plain unweighted fitting is already optimal under covariate shift. Weighting can help when the model form is wrong. |
| [Steingrimsson 2021](https://arxiv.org/abs/2101.11182) | Same conclusion. Weighted *evaluation* recovered the true target error in simulation (45.8 estimated vs 45.8 true; unweighted gave 22.5). It needs identical feature-outcome relationships and overlap between the populations. |
| [Li 2023](https://doi.org/10.1111/biom.13796) | Three estimators for a model's AUC in a target population with no outcomes. Same assumptions. |
| Our simulation | Weights fitted on 346 target patients shrank the useful sample from 1,146 to about 290. Full weighting cost 0.003 to 0.018. Softened weights ranged from -0.003 to +0.008. |

### 2.5 Observation shift: visits, scans and missing data

| Source | Finding |
|---|---|
| [DeepJoint 2022](https://arxiv.org/abs/2205.13481) | Models trained on weekend and tested on weekday hospital admissions (and the reverse). Adding test *counts* moved the 1-day C-index by 0.061 and 0.130 between settings. Using only the last value moved it by 0.001 and 0.005. |
| [Zhou 2023](https://ar5iv.labs.arxiv.org/html/2211.02093) | If missingness flags are recorded, missingness shift is just covariate shift. If not, a source model can be worse than a constant. On real hospital data the proposed corrections did **not** help. |
| [Rockenschaub 2024](https://arxiv.org/abs/2406.16484) | Models given the missingness pattern were generally less robust to a change in it than multiple imputation. No single method was clearly best. |
| [Adamson 2022](https://doi.org/10.1002/pds.5323) | Different real-world scan timing biased progression-free survival hazard ratios by 0.4% to 9.6%, always under 10%. |
| [Zeng 2015](https://doi.org/10.1002/sim.6529) | Progression found only at scheduled scans is *interval-censored*: we know a window, not a date. Treating the scan date as the true date is common and biased. |

The scan schedule is therefore a modest problem for ranking. Process features are the larger one.

### 2.6 Validation without target labels

| Source | Finding |
|---|---|
| [WhyShift](https://arxiv.org/abs/2307.05284) vs [TableShift](https://arxiv.org/abs/2312.07577) | TableShift finds home and away accuracy strongly correlated (0.81). WhyShift shows this breaks under concept shift. Registry CV is therefore a fair guide only for shared clinical features. |
| [Agreement-on-the-line](https://arxiv.org/abs/2206.13089) | Estimates away accuracy from how often models agree. Reported for neural network classifiers only, and it fails when the relationship above fails. Not suitable here. |
| [Takada 2021](https://doi.org/10.1016/j.jclinepi.2021.03.025) | Holding out one practice at a time (225 practices), the simplest Cox model ranked about as well as complex ones. Added complexity increased variation between practices. |
| [Debray 2015](https://doi.org/10.1016/j.jclinepi.2014.06.018) | Measure how different the populations are first, then interpret performance. |

### 2.7 What competitors report (forum posts, not verified)

- One team trained on 133 registry patients a trial would probably refuse and scored the other 1,013. Plain ridge Cox got 0.590, trees 0.562, and Cox pulled toward seven published directions 0.624. Using that model for the trial half left the public score at 0.68. The author now uses the split only to drop models that collapse (topic 771403).
- Another raised registry CV from 0.629 to 0.640 with literature shrinkage while the public score fell from 0.70 to 0.68. Both halves were changed at once (topic 770784).
- One team replaced one study's predictions with a constant to read the other half, and reported trial 0.740 and registry 0.660 (topic 772581).

Some posts label masked columns with clinical meanings. We should not reuse those labels.

---

## 3. Our simulation

**Setup.** 1,146 registry and 346 trial patients, about 56% events, C-index about 0.63. There were 22 clinical features (8 with real effects), 3 process features that carry signal only in the registry, and 4 features that are zero in the registry. The trial had fewer high-risk patients. Three versions: covariate shift only, non-linear truth, and concept shift. 60 to 80 repetitions each, scored on 1,000 fresh trial patients.

**Limits.** I chose the effect sizes. Real data will differ. Model settings were fixed, not tuned.

### 3.1 Change in trial C-index against ridge Cox without process features

| Method | Covariate shift | Non-linear truth | Concept shift |
|---|---|---|---|
| Ridge Cox with process features, varying in trial | -0.008 | -0.006 | -0.008 |
| Ridge Cox with process features, near-constant in trial | -0.001 | -0.001 | 0.000 |
| Shallow XGBoost, no process features | -0.016 | **+0.012** | -0.016 |
| Ridge and XGBoost rank blend | -0.004 | **+0.014** | -0.004 |
| Full importance weighting | -0.018 | -0.003 | -0.014 |
| Softened weighting (square root, clipped) | -0.003 | +0.008 | -0.002 |
| CORAL | -0.001 | -0.003 | 0.000 |
| Ranking each feature within its study | 0.000 | -0.003 | +0.001 |
| Self-training on pseudo-labels | -0.008 | -0.001 | -0.007 |
| Dropping every feature that differs between studies | **-0.036** | **-0.014** | **-0.037** |
| Shrinking 5 features toward correct published effects | +0.001 | 0.000 | +0.004 |
| Same, with every direction wrong | -0.003 | 0.000 | -0.008 |
| Trial-only features, correct directions | **+0.013** | **+0.014** | **+0.012** |
| Trial-only features, wrong directions | **-0.029** | **-0.028** | **-0.024** |

Standard errors are 0.0002 to 0.003. The XGBoost, blend, prior-shrinkage and first process rows come from the 60-repetition run. The rest come from the 80-repetition run.

Process features do little harm if they are nearly constant in the trial. They do harm when they vary for reasons unrelated to risk. We cannot tell which holds before the rerun.

### 3.2 Which local check picks the right model?

Regret is the trial C-index lost against the best of four candidates (ridge and XGBoost, each with and without process features). Lower is better. Process features varied in the trial.

| Selection rule | Regret (range over 3 versions) | Picks a process-feature model |
|---|---|---|
| Plain registry CV | 0.008 to 0.010 | 98 to 100% |
| Trial-like holdout | 0.009 | 92 to 95% |
| **Trial-like holdout, process features scrambled** | **0.003 to 0.004** | 18 to 38% |
| Average of CV and scrambled holdout | 0.005 to 0.007 | 68 to 73% |
| Always ridge without process features | 0.000 to 0.001, but 0.013 if the truth is non-linear | 0% |

When process features were near-constant in the trial, the scrambled holdout was no better than plain CV (0.004 to 0.010 vs 0.001 to 0.010). So: **decide on process features by reasoning, not by a score.** Then use the holdout to veto.

### 3.3 How noisy is each number?

SD is the standard deviation from patient sampling alone. "Paired" means two models scored on the same patients, with score correlation 0.95 or 0.90.

| Patients | Used as | SD of C | Paired SD, corr. 0.95 | Paired SD, corr. 0.90 |
|---|---|---|---|---|
| 121 | Trial, public (35%) | 0.036 | 0.014 | 0.018 |
| 201 | Registry, public | 0.028 | 0.010 | 0.014 |
| 225 | Trial, private | 0.026 | 0.010 | 0.013 |
| 346 | All trial, or a 30% registry holdout | 0.022 | 0.008 | 0.011 |
| 1,146 | Registry CV | 0.012 | 0.004 | 0.006 |

What follows, assuming both studies are split 35/65:

- The **public score** has an SD of about 0.023 and the private score about 0.017. A 0.02 gap between teams can be luck.
- Comparing two of our submissions, the public difference has an SD of 0.009 to 0.011. **One displayed step (0.01) is about one SD.**
- If a change truly adds 0.01 to trial C, the public trial patients point the right way only about 71 to 76% of the time, before rounding.
- A constant-study probe reads the trial half with a 95% range of about ±0.07.

### 3.4 Scan schedule

The same patients and the same scores, with only the way progression is detected changed:

| Detection | Measured C |
|---|---|
| Exact date | 0.628 |
| Scans every 8 weeks, later every 12 | 0.632 |
| Scans every 26 weeks | 0.637 |
| Irregular, unrelated to risk | 0.627 |
| Irregular, sicker patients checked sooner | 0.641 |

Schedule alone can move the measured C-index by about 0.01. **Do not compare registry C with trial C and conclude that a model is better in one of them.** I tested one score, so this does not show whether schedule changes the *order* of models.

---

## 4. What to build

### 4.1 Models

| # | Component | Detail | Confidence |
|---|---|---|---|
| 1 | Two pipelines | One for STUDYTYPE=2 using everything that helps CV. One for STUDYTYPE=1 as below. The metric scores them separately, so there is no trade-off. | High |
| 2 | Trial base model | Ridge Cox on 15 to 30 clinical features that exist in both studies. | High |
| 3 | Literature shrinkage | Pull the coefficients of 5 to 8 *unmasked* features toward published log hazard ratios. Start with a prior weight of about 3 times the ridge penalty. Never set a prior on a masked column. | Medium |
| 4 | Small tree share | Rank-average with shallow Cox XGBoost (depth 2 to 3) on the same features. Start at 70% Cox, 30% trees. The 70/30 split is my judgement; the simulation tested only 50/50. | Medium |
| 5 | Trial-only columns | Default weight zero. Consider only unmasked ones such as THERAPY5 (GnRH analogue), and only with a published effect that is *adjusted for age and menopausal status*. Otherwise it may just repeat information already in the model. Use half the published effect. | Low to medium |
| 6 | Softened weighting | Optional member at 25% or less, only if the host allows use of test features. | Low |

### 4.2 Sort every feature into one of three groups first

| Group | Examples | Trial model |
|---|---|---|
| **A. Process only** | Number of visits, gaps between visits, days since last record, missingness flags, record counts | Remove |
| **B. Mixed** | Adverse event counts, concomitant medication counts, medical history counts, number of questionnaires | Trials usually record these more completely. Reduce to yes/no or a coarse level, shrink harder, and keep only if they pass Check 3. |
| **C. Clinical** | Age group, ECOG, stage, weight change, vitals and ECG values, quality-of-life scores, prior treatment | Keep, **even when the distribution differs between studies** |

A high "which study is this?" classifier score is not a reason to drop a feature. Dropping all shifted features was the worst choice in our simulation (-0.014 to -0.037), because the features trials select on are often the prognostic ones.

### 4.3 Validation: four checks

Freeze seeds and folds once. Always compare two models on the same patients.

**Check 1. Registry CV.** 5 folds, 10 repeats, stratified by event and by time tertile. This is the main tool for the registry half.

**Check 2. Trial-like subset of the Check 1 predictions.** Re-score the out-of-fold predictions on the 30% most trial-like registry patients (about 344). There is no loss of training data.

- We cannot fit a real "trial or registry" classifier locally, because only 6 synthetic test patients are visible.
- Build a points score from unmasked columns only: ECOG 0 or 1, no earlier systemic therapy outside the adjuvant or neoadjuvant setting, and complete early vitals, ECG and questionnaires.
- Fix the definition before looking at any result.

**Check 3. Scrambled trial-like holdout.** Train on the other 70%, then score the same 344 patients three ways:

- (a) as recorded;
- (b) with group A and B features shuffled between patients;
- (c) with visits thinned to a fixed schedule before features are built.

A model that wins on (a) and loses on (b) depends on registry habits.

**Check 4. Leave a subgroup out.** Train on one side and test on the other, both ways: age under vs over the median group, previously treated vs untreated for advanced disease, fulvestrant vs aromatase inhibitor partner, and recurrent vs newly diagnosed metastatic disease. Report the mean and the worst result.

### 4.4 Rules for accepting a change

**Registry half.** Accept if both hold:

- mean paired gain in Check 1 is at least +0.004 (about one SD at 1,146 patients);
- the gain is positive in at least 8 of 10 repeats.

**Trial half.** Accept only if all hold:

1. There is a written reason, based on medicine or the literature, that it should work in a trial.
2. Checks 2 and 3(b) are no worse than -0.005 against the current model.
3. The worst subgroup in Check 4 is no worse than -0.015.
4. It does not add group A features.
5. If results are tied, the simpler model wins.

These thresholds are my judgement, set from the noise table. A pass means "not shown to be fragile". It does not mean "better".

**Leaderboard.**

- Change one half per submission.
- Ignore moves of 0.01.
- Revert a trial-half change if the public score drops by 0.02 or more.
- Never tune blend weights on it.

**Final two submissions.** One safe pick (ridge Cox with literature shrinkage for the trial half) and one with a larger tree share.

### 4.5 Order of work

1. Sort features into groups A, B and C. Build both pipelines with ridge Cox.
2. Build Checks 1 to 4 and record the baseline.
3. Add the tree blend, then literature shrinkage, one at a time.
4. Decide on THERAPY5 only after the clinical literature review reports an adjusted effect.
5. At rerun, log summary differences between the two studies. Do not let them change predictions unless the host confirms this is allowed.

---

## 5. What not to do

| Avoid | Why |
|---|---|
| CORAL, MMD, DANN, IRM, GroupDRO, CIDA | No reliable gain in five benchmarks. Several need multiple source domains and we have one. |
| Full importance weighting | Threw away about three quarters of the useful sample in our simulation. |
| Pseudo-labels or self-training | Lost up to 0.008 in our simulation: the model re-learns its own guesses. A [2024 study](https://arxiv.org/abs/2412.10871) also reports that existing test-time methods failed to beat no adaptation on tabular data as shifts grew. One competitor calls it "magic" (topic 770784) but gives no trial-half evidence. |
| Dropping features because they differ between studies | Discards the prognostic ones. |
| Choosing the trial model by registry CV | Favours process features almost every time. |
| Choosing the trial model by a small eligibility split | 133 training patients mostly measures "small training set". The forum author who tried it says the same. |
| Expecting per-study ranking of the final score to help | It cannot change a within-study C-index. It matters only when blending models. |
| Estimating trial accuracy from model agreement | Not validated for survival models or trees. |
| Using the public score to infer facts about hidden features | Raised in topic 772605 with no host answer. Treat as off limits until there is one. |
| Decoding masked trial-only columns to give them a prior | Against the rules. |

---

## 6. Open questions

1. **May a notebook use unlabelled test features to adapt?** Needs a host answer.
2. Are process features near-constant in the hidden trial? This decides whether removing them gains about 0.007 or about zero.
3. Is the public split proportional across the two studies? The noise figures assume so.
4. What is the trial's scan schedule? The 8 and 12 week pattern in section 3.4 is my assumption, not a sourced fact.

---

## 7. Sources

**Full text, or the relevant sections and tables read**

- Pfisterer et al. 2022, PMLR 174:32-47. Licence not checked.
- Loureiro et al. 2021, Front Artif Intell, 10.3389/frai.2021.625573. CC BY (Europe PMC record). Tables read through a page-reading tool.
- Jeanselme et al. 2022 (DeepJoint), arXiv 2205.13481. Results and appendix tables read.
- Shaker and Lawrence 2023, arXiv 2212.00424. Main results table read.
- Kaggle topics 770784, 771403, 772581 and 772605. Selected posts.

**Partly read, or read through a tool summary of the page**

- Gardner et al. 2023 (TableShift), arXiv 2312.07577.
- Wang et al. 2026 v6 (WhyShift), arXiv 2307.05284. Abstract and introduction. arXiv licence CC BY-NC-SA, so do not copy its material.
- Zhou et al. 2023, arXiv 2211.02093.
- Rockenschaub et al. 2024, arXiv 2406.16484.
- Steingrimsson et al. 2021, arXiv 2101.11182.

**Abstract only**

- Lerma and Trovò, NeurIPS 2026 poster 179427 (WiML affinity event). No full paper found.
- Gültürk 2026, J Clin Med 15(22), 10.3390/jcm15228900.
- Pilgram et al. 2026, JMIR 28:e88665. CC BY.
- Guo et al. 2022, Sci Rep 12:2726. CC BY.
- Ge et al. 2023, arXiv 2311.15961.
- Li et al. 2023, Biometrics 79:2382.
- Adamson et al. 2022, 10.1002/pds.5323. CC BY-NC.
- Zeng et al. 2015, 10.1002/sim.6529. CC BY-NC-ND.
- Takada et al. 2021, 10.1016/j.jclinepi.2021.03.025. CC BY.
- Debray et al. 2015, 10.1016/j.jclinepi.2014.06.018. CC BY-NC-SA.

**Search snippet only**

- Baek et al. 2022 (Agreement-on-the-Line), arXiv 2206.13089.
- Fully Test-time Adaptation for Tabular Data 2024, arXiv 2412.10871.

**Not retrieved:** "Safe and reliable transport of prediction models" (PMC10760294). The site showed a browser check, so it is not used here.

Nothing recommended here needs third-party model weights, data or code beyond standard Python libraries. Simulation scripts (temporary folder, may be cleared): `C:/Users/aagne/AppData/Local/Temp/claude/s/515072228596/scratchpad/domain_shift_07/`.
