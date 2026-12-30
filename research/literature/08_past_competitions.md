# 08. Past competitions: what won, and what transfers to us

Written 2026-12-27. Topic: similar contests, their winning methods, and how winners survived domain shift and small test sets.

**Words used here**
- **C-index**: the share of patient pairs ranked in the right order. 0.5 is a coin flip, 1.0 is perfect.
- **Censored**: the patient had not progressed when observation stopped, so we only know "later than this day".
- **iAUC**: a ranking score like the C-index, averaged over several follow-up times.
- **OOF (out-of-fold)**: predictions for training patients made by models that did not see them.
- **CV**: cross-validation. **LB**: leaderboard. **Shake-up**: the rank changes when the private LB replaces the public one.
- **Domain shift**: test patients differ from training patients. Our trial half is an extreme case: no labels at all.
- **Cox model**: the standard linear survival model. **Penalised** means its weights are shrunk to avoid overfitting.

## 1. Bottom line (ranked by expected effect on our score)

1. **Treat the two studies as two separate ranking problems.** The metric scores each study alone and STUDYTYPE is known at prediction time, so each half can have its own model. Where training data came from several sources, the closest contest (Prostate DREAM) rewarded models built per source and averaged, or dropping a dissimilar source.
2. **For the trial half, use a simple, stable score, not a heavily tuned model.** An average of features with weights of only +1 or -1 won the HECKTOR 2022 outcome task. Penalised Cox ensembles won Prostate DREAM. In a separate cross-trial test, Cox tied for best and tree-based gradient boosting was significantly worse.
3. **Bring in outside knowledge for columns the training data cannot teach.** The Novartis-run 2019 contest was won by two XGBoost models plus a Bayesian model that carried the team's own judgement and gave more weight to test-like cases. Our ~60 all-zero training columns need this kind of prior.
4. **Handle reporting differences between studies before modelling.** Counts of prior drugs and lesions differed between prostate trials because of reporting habits. A top team rescaled drug counts per study. Our medical history, medication and adverse event counts carry the same risk.
5. **The public LB is a weak judge.** Our simulation puts its noise at about ±0.025 (1 SD). In WiDS 2026 (survival, 221 training rows) the winner was 997th on the public LB.
6. **Average ranks, not raw scores, across different model types.** One DREAM team gained about 0.006 iAUC from this change alone. Expect ensembling to add 0.002 to 0.01, not 0.05.
7. **Try a rank-type target that uses censored patients.** This won both survival parts of the ALS DREAM contest, which used only the first 3 months of data, much like our day-99 cut.
8. **The CIBMTR "classifier + regressor" trick is worth one test, not a commitment.** It decided that contest, but the winners link its success to the data being synthetic. Ours is real.

## 2. Evidence

### 2.1 Kaggle CIBMTR, post-transplant survival (2024-12 to 2025-03)

Setting: 3,325 teams. Metric: C-index stratified by race group. The data were synthetic, made with a SurvivalGAN-type generator according to the 2nd place team; the 1st place author suspected the same.

| Place | Method | Numbers they reported | Link |
|---|---|---|---|
| 1 | Classifier for "no event" (9 model types) and regressor for event-time rank (3 boosted-tree types), joined by a tuned merge function, then weighted average | Best single pair CV 0.6947; full ensemble CV about 0.6965; private 0.7013. Best tree depth was only 2 for LightGBM and XGBoost | [566550](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566550) |
| 2 | Risk = P(event) x sigmoid(-predicted time given event), plus a neural net trained on a smooth version of the metric; rank-averaged | With the same split, AutoML alone gave private 0.697 to 0.699 | [566522](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522) |
| 3 | Same split. 4-fold CV repeated over 20 to 100 random splits; simulated public/private splits to choose the second submission | Single models private 0.6949 to 0.6969; final blend 0.6994 | [566574](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574) |
| 4 | Expected rank formula from P(event) and E[rank given event]; censored rows weighted by Kaplan-Meier (the standard survival curve estimate) | Single models private 0.6964 to 0.6979; final 0.6994 | [566528](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566528) |

- **What mattered:** splitting the target. A widely used single-model starter scored CV 0.681, LB 0.685 ([550684](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/550684), title only). That suggests about +0.01 from the split plus tuning, but it is not a controlled comparison.
- **Target transforms:** regression on a transformed target that stretches event times and squeezes censored times was competitive with Cox models ([550835](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/550835)).
- **What failed:** ranking models were weaker for the 3rd place team. Adding noise for some race groups raised CV but not either LB (1st). Calibrating the classifier gave +0.002 OOF and about ±0.001 on the LBs (2nd). Removing outliers from classifier training overfitted (3rd).
- **Why it may not transfer:** the generator produced event status and event time in separate steps, so splitting them matched how the data were made. A participant asked in the 2nd place thread whether it would work on real data; I found no answer. In our data, "no event" partly reflects short follow-up, not low risk.

### 2.2 Prostate Cancer DREAM Challenge (2015): train on three trials, test on a fourth

Closest match for "labels here, scoring there". Training: ASCENT2 (n=476), MAINSAIL (526), VENICE (598). Test: ENTHUSE 33 (470). Metric: iAUC for overall survival.

| Finding | Numbers | Source |
|---|---|---|
| Winner ePCR: ensemble of penalised Cox models with interactions | iAUC 0.791, against 0.743 for the 8-variable Halabi reference model. 50 methods compared | [Guinney 2017](https://doi.org/10.1016/S1470-2045(16)30560-5) (abstract) |
| Held up on a fifth trial, ENTHUSE M1 (placebo arm, n=266) | iAUC 0.768 | same, plus [Laajala 2018](https://doi.org/10.1093/bioinformatics/bty477) |
| After the winner, teams were almost tied | Only 0.0171 iAUC between ranks 2 and 25 | [Pölsterl 2016/17](https://doi.org/10.12688/f1000research.8231.3) |
| Winner left out the ASCENT2 trial as too dissimilar | Reported by a competing team | same |
| Train on one or two trials, test on another: a mixed-model ensemble tied with Cox for best; both beat boosted trees significantly | Ensemble C-index 0.636 to 0.689, the narrowest range of any method | same |
| Averaging ranks instead of raw scores | iAUC 0.7644 to 0.7705 (post-challenge, on a subsample) | same |
| Careful cleaning against standard cleaning, same Cox-lasso model | iAUC 0.7535 to 0.7642 | [Kondofersky 2016](https://doi.org/10.12688/f1000research.8680.1) |
| Seven models, one per combination of training trials, averaged | iAUC 0.7642 to 0.7733 | same |
| Special models for high-risk and low-risk patients | +0.003 (low-risk), 0 (high-risk) | same |

**Trial model moved to real-world patients (our shift in reverse).** ePCR applied to a Finnish hospital registry first gave iAUC 0.724 (reported in Laajala 2018).
- A reduced model, using only the 60 variables present in at least 60% of registry patients, did better than the 81-variable version.
- Imputation (filling in missing values) designed for trial data did not work well on the registry.
- Choices that looked best in a small cohort (n=180) were sub-optimal in the larger one (n=587).

**Side task: early docetaxel discontinuation.** 34 teams scored AUPRC (precision-recall area) 0.088 to 0.178, where random is 0.104. A weighted average of the top seven teams reached 0.230 ([Seyednasrollah 2017](https://doi.org/10.1200/CCI.17.00018)). AUROC stayed low (0.599), so this was still a weak signal.

### 2.3 Other medical survival or clinical contests

| Contest | Data and metric | Winner and result | What mattered or failed | Link |
|---|---|---|---|---|
| ALS Stratification DREAM (2015) | >10,000 trial patients and 1,479 registry patients, as separate tasks. **First 3 months of data in**, survival at 12 to 24 months out. Trial models were tested on six unseen trials. At most 6 features | GuanRank: turn time + censoring into one complete risk rank, then ordinary regression. Hidden-set C-index 0.717. It beat the runner-up in 98.4% (trial) and 99.4% (registry) of bootstrap samples | Simple summaries of repeated measures (min, max, mean). Feature choice mattered more than algorithm. Clustering patients gave no consistent gain. Weight was useful in trials but recorded in <10% of registry patients | [Küffner 2019](https://doi.org/10.1038/s41598-018-36873-4), [Huang 2017](https://doi.org/10.1371/journal.pcbi.1005887) |
| Same method, internal test | 20 x 2-fold CV | Rank target + random forest 0.7355, random survival forest 0.7308, Cox 0.7041 | The forest beat Cox in all 40 runs. The two papers disagree on the final model (random forest or Gaussian process) | Huang 2017 |
| HECKTOR 2022, head and neck cancer | 524 train, 359 test, nine centres. C-index for recurrence-free survival | 0.682: keep features whose own C-index passes a threshold, weight each +1 or -1, average the z-scores | A deep multi-task model came second, only 0.00068 behind | [Overview](https://doi.org/10.1007/978-3-031-27420-6_1) (abstract), [winner](https://hal-bioemco.ccsd.cnrs.fr/CURIE/hal-04306174v1) (snippet) |
| Sage/DREAM Breast Cancer Prognosis (2012) | 1,981 train, 184 new test patients. C-index | Model built on three gene signatures found earlier across many cancers | Features chosen from prior knowledge, not mined from the training set. Averaging community models matched the best single models | [Margolin 2013](https://doi.org/10.1126/scitranslmed.3006112), [Cheng 2013](https://doi.org/10.1126/scitranslmed.3005974) (abstracts) |
| PhysioNet 2019, sepsis | 40,336 public patients from hospitals A and B; hidden sets included unseen hospital C | 104 groups, 853 entries | Threshold-based scores did not carry over to C (rank correlation with A or B about 0). **AUROC, a ranking score, did** (0.94 to 0.95). Models that learned hospital-specific recording habits typically underperformed | [Reyna 2020](https://doi.org/10.1097/CCM.0000000000004145) |
| WiDS Datathon 2026, wildfire time-to-threat | 221 training rows. Ranking plus calibration | 3rd and 4th place: small ensembles of survival forests, boosted survival trees and Cox, with a few physics-based features | 4th: broad feature expansion, isotonic calibration and per-horizon tuning did not help | [704743](https://www.kaggle.com/competitions/WiDSWorldWide_GlobalDathon26/discussion/704743), [698793](https://www.kaggle.com/competitions/WiDSWorldWide_GlobalDathon26/discussion/698793) |
| ENS/QRT leukaemia survival | 3,323 train, 1,193 test. IPCW C-index (a censoring-adjusted C-index) | No winner write-up found | One blog's 3-feature Cox scored about 0.663 on its own training data | [challenge 162](https://challengedata.ens.fr/challenges/162) (snippet) |

SurvRNC, named in the task, appears to be a training method rather than a contest. I did not find or read a source for it here.

### 2.4 Shake-ups, tiny test sets and shifted test sets

| Contest | What happened | Lesson | Link |
|---|---|---|---|
| WiDS 2026 | 2,090 teams. Winner was public rank 997. Public top 10 averaged private rank 1,395 | With little data, public rank says almost nothing | [697820](https://www.kaggle.com/competitions/WiDSWorldWide_GlobalDathon26/discussion/697820) |
| ICR age-related conditions 2023 (617 training rows, per a participant's blog) | Winner had hoped for the top 10%. Used a heavily regularised neural net (dropout 0.75/0.5/0.25), 10 folds repeated 10 to 30 times, picked by CV | Feature engineering and boosting overfitted. 2nd place: plain average of CatBoost, XGBoost and TabPFN, chosen by CV with no LB probing | [430843](https://www.kaggle.com/competitions/icr-identify-age-related-conditions/discussion/430843), [430860](https://www.kaggle.com/competitions/icr-identify-age-related-conditions/discussion/430860) |
| AMP Parkinson's 2023 (248 patients) | Winner averaged LightGBM and a small neural net, chosen by leave-one-patient-out CV. That CV-chosen submission scored 60.0 (lower is better); their milder LB-tuned one scored 60.3 | The key signal was *which visits happened*, not the 1,195 protein columns. In the 4th place author's test, random columns "improved" CV as much as the proteins did | [411505](https://www.kaggle.com/competitions/amp-parkinsons-disease-progression-prediction/discussion/411505), [411398](https://www.kaggle.com/competitions/amp-parkinsons-disease-progression-prediction/discussion/411398) |
| Novozymes 2022/23 | Public 1st fell to private 967th after using the public LB as the validation set. An unselected submission of theirs would have won | Do not train or select on the public LB | [376116](https://www.kaggle.com/competitions/novozymes-enzyme-stability-prediction/discussion/376116) |
| TReNDS brain imaging 2020 | Test set included a second scanner site. 1st place (public and private) shifted each test column to line up with training. A site classifier's AUC fell from 0.973 to 0.67 after the shift | Column matching gave a clear gain for linear models. The extra site-2-only shift added just 0.0001 | [163017](https://www.kaggle.com/competitions/trends-assessment-prediction/discussion/163017) |

### 2.5 Past Novartis-hosted contests

- **Kaggle:** a CLI search for "novartis" returned only the current competition (4,265 teams on 2026-12-27). So there is no earlier Novartis Kaggle solution to copy.
- **Novartis DSAI Challenge (internal, 2019-20, on AIcrowd):** predict drug approval from phase 2 data. Over 50 teams, about 3,000 submissions, log loss. Trained on outcomes before 2016 and tested on later ones, so it was also a shift problem ([paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8369231), [results](https://aicrowd.com/challenges/novartis-dsai-challenge/winners)).

| Team | AUC (95% CI) | Method |
|---|---|---|
| MIT baseline | 0.78 (0.75 to 0.82) | Earlier published model |
| 1st, Insight_Out (mostly biostatisticians) | 0.88 (0.85 to 0.90) | Two XGBoost models plus Bayesian logistic regression, with case weights favouring test-like rows, handmade features and expert adjustments |
| 2nd, E2C | 0.84 (0.81 to 0.86) | XGBoost on rank-normalised features, because raw values drifted over time |

Both teams also noticed that late test cases almost always failed (1.8% success against 9.3% overall) and adjusted for it. Final judging included a write-up and business insight. That suggests Novartis values explanation, but it does not tell us this contest's prize rules.

### 2.6 How noisy is our own leaderboard? (our simulation)

Assumptions: 574 registry and 346 trial patients, a random 35/65 split, exponential event times, about 49% events, true C-index about 0.65, and 1,500 repeats. The real split and event rates are unknown.

| Quantity | Value |
|---|---|
| Public LB noise for one model (1 SD) | 0.026 |
| Private LB noise for one model (1 SD) | 0.018 |
| Public minus private gap (1 SD) | 0.031 |
| Public *difference* between two equally good models whose predictions correlate 0.9 (1 SD) | 0.013 |
| Same, for models correlating 0.97 | 0.007 |

What follows from this (derived by hand from the table):
- A public gain under about 0.025 between fairly different models is within 2 SD of zero.
- The best of 50 equally good submissions would look about 0.02 better than it is.
- The public trial part has only about 121 patients. Its C-index alone has an SD of about 0.04.
- The gap between the crowd (0.71 to 0.74) and the top (0.82) is large for pure noise, but part of it may be selection. We cannot tell which.

## 3. What to build

| # | Action | Evidence | Confidence |
|---|---|---|---|
| 1 | **Two prediction paths chosen by STUDYTYPE.** Rank within each study, then output. The registry path may use everything that helps registry CV; the trial path may not | Metric definition; Prostate DREAM; PhysioNet | High |
| 2 | **Trial path v1: sign-weighted score.** Average the z-scores of a short list of features, each weighted +1 or -1 by registry direction *and* published direction. Drop features where the two disagree | HECKTOR 2022 winner; Breast Cancer DREAM (prior-knowledge features) | Medium-high |
| 3 | **Trial path v2: penalised Cox with literature priors.** Shrink towards published hazard ratios instead of zero, and give all-zero training columns their weight from the prior only. Unmasked columns only | Novartis DSAI winner (Bayesian part) | Medium |
| 4 | **Harmonise counts per study.** Convert medication, history and adverse event counts to within-study ranks or z-scores. Do the same for features that drift | Kondofersky (reporting bias); DSAI 2nd place (rank-normalised features) | Medium-high |
| 5 | **Test-like weighting at rerun.** Inside the notebook, train a study classifier on unlabelled test features, then upweight registry patients who look like trial patients. Cap the weights. First check that the rules allow using test features this way | DSAI winner; ePCR dropping ASCENT2. A WiDS post reports a gain, but it was tuned on the public LB | Medium |
| 6 | **Registry path: small, shallow, varied ensemble.** Penalised Cox, random survival forest, boosted trees of depth 2 to 3, and a rank-target model. Average the *ranks* with near-equal weights | CIBMTR 1st (depth 2, weights bounded away from zero); Pölsterl | High |
| 7 | **GuanRank-style target** as one ensemble member | ALS DREAM winner on 3-month data | Medium-high |
| 8 | **CIBMTR split target** as one ablation (a single on/off test): P(event) and rank given event. Keep it only if it wins under repeated CV | CIBMTR top 4, on synthetic data | Low-medium |
| 9 | **Longitudinal features: keep them simple.** First, last, min, max, mean and change to day 99 | ALS DREAM | High |
| 10 | **Visit-pattern features on the registry path only** (number of visits, which assessments exist, gaps). Trial visits follow a protocol, so the same pattern means something else there | AMP Parkinson's (helped); PhysioNet (site habits hurt elsewhere) | Medium-high |
| 11 | **Validation: repeated CV, at least 20 seeds.** Report the mean, the spread, and the share of seeds in which a change wins. Simulate the 35/65 split on OOF predictions | CIBMTR 3rd; ICR 1st | High |
| 12 | **Fake-shift test.** Hold out the registry patients who look most trial-like (for example, the most complete records) and score each trial-path candidate there | Between-trial tests in Pölsterl | Medium: a proxy only |
| 13 | **Random-column test.** A new feature group must beat the same number of random columns | AMP 4th | High |

**Choosing final submissions** (assuming two are allowed; UNVERIFIED, check the rules)
- **A:** best registry path by repeated CV, plus the trial path fixed in advance from evidence.
- **B:** the same registry path with a clearly different trial path. The trial half is where we are least certain, so hedge there.
- Use the public LB only to catch failures, such as a trial path that ranks backwards. Do not use it to choose between close variants.
- Write down the choice rule before the last week.

## 4. What not to do

- **Do not chase public LB gains under about 0.02.** See the simulation, WiDS and Novozymes.
- **Do not probe the LB to recover labels.** The Novozymes post describes doing it. It fell 966 places, and our brief bans using leaked labels.
- **Do not send registry-tuned boosted trees straight to the trial half.** They were significantly worse than Cox across prostate trials, and they cannot use columns that were constant in training.
- **Do not treat a missing block as "no".** One prostate trial had no lesion records at all; the Bavarian team coded that as "unknown". Check whether our all-zero columns mean "absent" or "not recorded".
- **Do not reuse one imputation model for both studies.** It failed when ePCR moved from trials to a registry. Kondofersky imputed within each trial only.
- **Do not assume the CIBMTR recipe is best because it is the most recent.** Its data were synthetic, top teams were separated by about 0.001, and there was no study shift.
- **Do not add many features to 1,146 patients.** This hurt or did nothing in ICR, AMP and WiDS.
- **Do not decode masked columns to apply published hazard ratios.** The host forbids it. Priors go on unmasked columns only.

## 5. Gaps and caveats

- Guinney 2017 was read as an abstract only (the full text sits behind a CAPTCHA). Details of the ePCR recipe come from Laajala 2018 and from competitors' papers.
- No contest found had one *fully unlabelled* population worth half the score. Prostate DREAM gave limited interim feedback on its test trial; TReNDS is the nearest on Kaggle, but it is not survival data.
- Kaggle write-ups are self-reported. Gains quoted by winners are rarely controlled experiments.
- Not covered for lack of a good source: LANL, Don't Overfit II (a search summary only) and other Project Data Sphere contests beyond prostate.

## 6. Sources

| Source | How read | Licence noted |
|---|---|---|
| CIBMTR topics 566550, 566522, 566574, 566528, 550835 | Full post text via Kaggle CLI | Kaggle posts; code licence not checked |
| CIBMTR topic 550684 | Title only | - |
| Guinney 2017, Lancet Oncol | Abstract only | Not open licence |
| Halabi 2014, JCO, [10.1200/JCO.2013.52.3696](https://doi.org/10.1200/JCO.2013.52.3696) | Abstract only | Not checked |
| Pölsterl 2016/17, F1000Research | Full text, key sections | CC BY |
| Kondofersky 2016, F1000Research | Full text, key sections | CC BY |
| Laajala 2018, Bioinformatics (ePCR) | Full text | **CC BY-NC**: cite findings, do not reuse material. R package licence not checked |
| Seyednasrollah 2017, JCO CCI | Full text, key sections | Not checked |
| Küffner 2019, Sci Rep | Full text, key sections | Not checked |
| Huang 2017, PLoS Comput Biol (GuanRank) | Full text, key sections | CC BY (article); code licence not checked. The method is simple to write ourselves |
| HECKTOR 2022 overview | Abstract only | Not checked |
| HECKTOR 2022 winner ("Simplicity Is All You Need") and runner-up | Search snippet only (page blocks automated access) | Not checked |
| Margolin 2013, Cheng 2013, Sci Transl Med | Abstracts only | Not open licence |
| Reyna 2020, Crit Care Med (PhysioNet 2019) | Full text, key sections | CC BY |
| Novartis DSAI paper 2021, Patterns | Full text | CC BY |
| AIcrowd DSAI winners page | Page read via a summarising tool | - |
| WiDS topics 704743, 698793, 696759, 697820 | Post text via CLI (first two in part) | - |
| ICR topics 430843, 430860 | Full post text via CLI | - |
| ICR training size (617) | Search snippet of a participant's blog | - |
| AMP topic 411505 / 411398 | Full post / first part only | - |
| Novozymes topic 376116, TReNDS topic 163017 | First part / nearly all | - |
| ENS challenge 162 and the blog benchmark | Search snippet only | - |
