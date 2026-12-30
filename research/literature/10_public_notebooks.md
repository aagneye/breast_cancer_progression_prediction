# 10. Teardown of 24 public Kaggle notebooks

> **Correction, 27 Dec 2026:** the host has answered this. In [topic 771221](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/771221) the host says unsupervised use of test features, and using the model's own predictions as labels, is generally acceptable if everything runs inside the submission notebook. Statements below that call this open or unverified are out of date.

Snapshot: notebooks pulled around 27 Dec 2026, leaderboard file of 27 Dec 2026 07:37 UTC. Nothing was executed.

**Read this first: limits of the evidence**

- **The pulled `.ipynb` files contain no saved outputs** (0 output blocks in all 24). Every number below comes from the authors' markdown or from numbers typed into their code. I could not check any of them against data. Tables that the notebooks print at run time (for example a full per-feature C-index table, missingness of all 295 columns, or the values of the 6 example test patients) are **not visible to us**.
- Leaderboard scores are the authors' claims. The board shows two decimals.
- Local scores use different folds in different notebooks. Compare numbers within one row or table, not across authors.
- Where I did arithmetic on published numbers, it says "my arithmetic".

**Terms used once and then assumed**

| Term | Meaning |
|---|---|
| Censored | The patient had not progressed when last seen. We know "later than day X", not when |
| C-index (C) | Share of patient pairs with a known order that the model orders correctly. 0.5 is a coin flip, 1.0 is perfect |
| Registry half / trial half | The two parts of the score: STUDYTYPE=2 (routine care, the only one in train) and STUDYTYPE=1 (clinical trial, no labels) |
| Fold / CV | Hold out part of train, fit on the rest, score the held-out part. "13/15 folds" means better in 13 of 15 such tests |
| Cox model | Classic survival regression: each feature multiplies the risk by a constant. "Ridge" shrinks the coefficients to avoid overfitting |
| AFT | Accelerated failure time model: predicts log time to progression instead of risk |
| Pair ranker | Model trained directly on "who of these two progressed first" |
| RMST | Restricted mean survival time: average progression-free time up to a fixed horizon |
| IPCW | Weights that correct for patients censored before a horizon |
| De novo | Cancer already stage IV at first diagnosis, as opposed to a later recurrence |
| ECOG | Doctor-rated fitness, 0 (fully active) to 4 |
| Rank blend | Convert each model's output to ranks, then average |

---

## 1. Bottom line (ranked by expected effect on our score)

1. **The public recipes are one family with a ceiling near 0.73.** 262 teams sit at 0.73, 8 at 0.74, 1 at 0.75, none at 0.76 or 0.77, then 8 teams at 0.78 to 0.82 (4,265 teams). Tuning the public blend will not get us to the top. Nothing in these 24 notebooks explains 0.80+.
2. **The registry half is the weaker half in public work.** Three separate probe designs put public models at about 0.66 on registry and 0.72 to 0.76 on trial. If the trial half stays at 0.76, a score of 0.82 needs 0.88 on registry (my arithmetic), far above any reported CV (about 0.63 to 0.66). Leaders therefore have something different in kind, not a better blend.
3. **Few features carry the signal: prior-treatment history and disease characteristics.** Shuffling prior care costs 0.062 C and disease characteristics 0.053. Vitals and ECG together add about 0. Quality-of-life scores slightly hurt.
4. **Small models beat big ones here.** About 45 chosen variables in a ridge Cox: 0.631. Boosted trees on about 370 features: 0.622. Compact and pairwise models reach 0.654 to 0.658 on the 25-fold bench, while the 337-column "wide panel" gets 0.632.
5. **The most copied blend gives its largest share (39 to 42%) to its weakest model.** On folds, equal shares beat the published shares by about 0.008 to 0.010 in five authors' own tests (all on the same 1,146 patients). On the board this did not show: equal weights scored 0.71 to 0.72.
6. **The 0.73 scores rest on weights solved from public leaderboard scores,** including negative weights. On folds these mixes score lower than equal shares (0.634 against 0.648). Expect some of this to vanish on the private 65%.
7. **Board noise is about ±0.02 (one standard deviation).** Two similar blends (rank correlation above 0.95) need a true gap of about 0.006 to 0.01 to show; dissimilar ones about 0.02. Do not steer by single submissions.
8. **Rule risk is widespread.** Most 0.72 to 0.73 notebooks contain features built on a guessed meaning of masked columns, which the host has ruled out. Do not copy their feature code. Five notebooks state that they removed the guesses from their features.
9. **Most useful ideas to reimplement cleanly:** prior-treatment clocks, a surgery-without-systemic-therapy flag, latest ECOG with baseline fallback, pair rankers, shallow AFT, and an RMST model (its errors differ most from the rest: rank correlation 0.81, others 0.90 or more).

---

## 2. Data facts

Links to all notebooks are in section 9. Short names are used below.

### 2.1 Outcome

| Fact | Number | Source |
|---|---|---|
| Patients in train | 1,146, all STUDYTYPE=2 | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Progressed / censored | 606 (52.9%, my arithmetic) / 540 | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda), [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| Smallest PROGRESSDAY | 100. All visit tables end by day 99 | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Progressed before day 365 | 195 patients | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| Early events dominate the metric | the 45% of progressions before day 500 make 60% of comparable pairs | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| Pairs ordered correctly, by time of the earlier event | about 66% before day 500, about 59% after | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |

The full PROGRESSDAY distribution (quartiles, maximum) is plotted at run time and is not visible.

### 2.2 Patient table

| Fact | Number | Source |
|---|---|---|
| Ethnicity | 96.3% one category; 7 unknown (0.6%). Nearly constant | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Menopausal status | 119 pre/peri, 1,016 post, about 1.0% missing | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda), [lucifer](https://www.kaggle.com/code/lucifer19/novartis-five-questions-vs-337-features) |
| Age-group code | 1 to 2: 364; 3: 343; 4 to 5: 439 | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |
| Stage at first diagnosis | already stage IV 393; earlier 699; not recorded 54 | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |
| Stage IV at treatment start | 97.1%; 391 (34.1%) stage IV at both dates | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Missing initial stage is informative | median disease history 18.9 years against 3.0 | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Years since diagnosis | under 1: 454; 1 to 5: 205; over 5: 487 | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |
| META and LOC both set | 808 (70.5%) | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| No METALOC column set | 51 patients: 22 non-metastatic, 21 metastatic without a listed site, 8 with META missing | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| METALOC3 is rare | 12 patients (1.0%) | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| RECSTATUS all three missing | 84 (7.3%); one profile covers 74.3% | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Tumour grade | 1 to 2: 767; 3 to 4: 282; not recorded 97. **Code 99 means unknown** and must become missing | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends), [sadam](https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t) |
| Ribociclib dose action (AEACNRIB) | recorded in 45.8%; blank means none recorded | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Serious adverse events / grade 3+ events | 172 patients (15.0%) / 32.4% | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Medical history count = 0 | 228 (19.9%); detail columns are blank exactly then, so fill with 0 | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Any concomitant medication | 91.9% | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Endocrine partner | everyone has at least one class; 38 (3.3%) have two; THERAPY5 is all zero | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |

### 2.3 Constant, duplicate and odd columns

| Finding | Detail | Source |
|---|---|---|
| All-zero in train | 56 of 69 medication (CMATC) columns, 3 SAE detail columns, THERAPY5 = 60 columns (my sum; matches the brief) | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Fully redundant | 3 medical-history group columns, and several adverse-event group columns, can be rebuilt from their finer columns | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Blank is not zero | 15 of 172 SAE patients have a count above 0 but blank detail columns. Keep as unknown | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Inconsistent records | 33 receptor profiles (3.3% of complete ones) look out of place for this treatment; 4 patients have contradictory surgery results on one date | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| ECG outliers | authors blank or clip QTcF to 300 to 650 ms and RR to 300 to 1,800 ms | [superduper](https://www.kaggle.com/code/superduperspacezebra/novartis-is-0-73-better-than-0-71-test-bench), [sadam](https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t) |
| QRS and PR intervals | reported as never present for trial patients. Drop them | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |

### 2.4 History tables

| Fact | Number | Source |
|---|---|---|
| Any prior systemic therapy / radiotherapy / surgery record | 622 (54.3%) / 600 (52.4%) / 725 (63.3%) | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| All three / none | 473 (41.3%) / 331 (28.9%) | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Prior medication records per patient | none 524; one 278; two or more 344 (at most 6) | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends), [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Median years since last systemic / radiotherapy / surgery | 2.98 / 5.86 / 5.64 | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Courses finished by day 0 | 98.7% of drug courses, 96.4% of radiotherapy, all surgery | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Still running after day 0 | 14 drug and 18 radiotherapy courses. End days after day 99 are blanked, so a start with no end can mean "still running" | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda), [prvsiyan rank-1](https://www.kaggle.com/code/prvsiyan/rank-1-breasts-and-hope-ensemble) |
| Overlapping courses | 45 patients (drugs), 73 (radiotherapy). Do not add up durations blindly | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Response recorded | 54.9% neoadjuvant, 35.1% adjuvant | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |

### 2.5 Visit tables

| Fact | Number | Source |
|---|---|---|
| Patients with any record, by table | 77.4% to 97.7% | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| ECG recorded / questionnaires answered | 930 / 890 of 1,146 | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |
| Baseline **and** follow-up available | vitals 84.0%, ECOG 77.7%, ECG 50.0%, questionnaires 28.6 to 29.3% | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Questionnaire at baseline | 46.7 to 47.1% | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Visit days | vitals and ECOG peak at days 0, 14, 28, 42, 56, 84; ECG at 0, 14, 28; questionnaires at 0 and about 90 | [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda) |
| Vital-sign visit days per patient | up to 3: 364; 4 to 5: 492; 6 or more: 290 | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |
| Latest ECOG | 0: 541; 1 or more: 500; none 105 | [siem, one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) |
| ECOG rarely changes | 518 of 633 patients with paired values show no change | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Exact-day coverage is thin | day 91: 78 patients with a questionnaire, 54 with ECOG. Use windows, not exact days | [dansmir](https://www.kaggle.com/code/dansmirnov03/novartis-eda-ribanna-ribecca-and-day-91) |

### 2.6 Where the signal is

| Finding | Number | Source |
|---|---|---|
| Shuffle prior care / disease characteristics | C drops 0.062 / 0.053 | [helloromiro](https://www.kaggle.com/code/helloromiro/day-99-ranking-breast-cancer-progression) |
| Shuffle patient table / prior drugs / vitals+ECG (91 columns) / QoL (45 columns) | about 0.06 / 0.02 / 0 / slightly negative | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| Time since last prior therapy | event share highest (72.9 to 75.3%) at 366 to 1,095 days, in all three history tables | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Prior drug record present or absent | event share differs by 9.5 points; 7.4 after age and stage standardisation | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Number of METALOC columns set | 1: 52.2% events (n=596); 2: 57.4% (n=329); no steady rise after that | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Five yes/no questions only | C 0.613; ten questions 0.621. Without site columns 0.589, without drug history 0.601 | [lucifer](https://www.kaggle.com/code/lucifer19/novartis-five-questions-vs-337-features) |
| One numbered site column stands out | METALOC4 is set in 52% of the early progressors the model catches, 2% of those it misses, 16% of everyone else. Reported as a code only | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| Early progressors the model misses | 61 of 195 rank below the middle. They lack the strong flags and look average | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| De novo patients are hardest | C about 0.58 against 0.66 for recurrent disease | [sadam](https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t) |
| Complete records are easier | 0.65 against 0.62 | [sadam](https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t) |
| More patients would help little | pair ranker: 0.630 with 300 patients, 0.640 with 600, 0.642 with 915 | [lucifer](https://www.kaggle.com/code/lucifer19/novartis-five-questions-vs-337-features) |

Event shares ignore follow-up length, so treat those rows as hints, not effect sizes. **No notebook states a full univariate C-index or hazard-ratio table in text.** We must compute it ourselves.

### 2.7 Leakage and the six example patients

- **No outcome leak is reported in these notebooks.** evgend warns that main-table columns carry no dates, so "no record after day 99" can only be verified for the dated tables.
- **Recording intensity is a schedule signal, not biology.** Visit counts and "last visit day" differ between routine care and a trial by design. sadam found that dropping them costs only 0.0016 CV.
- **Example test patients:** six rows, both study codes, synthetic ([leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set), [maksim](https://www.kaggle.com/code/maksimkostritsya/breast-cancer-eda-at-day-99-the-other-half)). They are useful for schema checks only. Their field values are not printed anywhere in the text.

---

## 3. Recipes and lineage

### 3.1 Family tree

```
prvsiyan "Breasts and Hope" v1 (0.70)
  -> kalidenaiarys clinical Cox panel (0.71)
Independent: helloromiro Cox trio (0.71), leoprovorov Day-100 (0.71),
             caoyupeng probit ensemble (0.71), Malyshev domain pair, goodpjw2008 compact
      all mixed by caoyupeng "V13 Peak 072" (0.72)
  -> prvsiyan "Breasts and Hope" (rewrite of the 0.72 blend)
  -> prvsiyan "Rank 1 ensemble" (weights solved from LB scores; 0.72, then 0.73)
       -> kalidenaiarys 0.73 recipe -> leoprovorov (copied cells), adil v3
       -> areebbb V23, dennis, kozykappa -> dosssi, hanif
       -> siem "one step past" (0.72) -> siem "solved again" (0.73) -> helloromiro v15/v16, evgend V26
Separate lines: superduper (own bench), sadam (0.70), lucifer (0.71), georgy
```

Most 0.73 notebooks share over 80% of their code lines (my line-level comparison). They are **not** independent confirmations.

### 3.2 The seven-model 0.72 blend that nearly everyone uses

Source: [caoyupeng V13 Peak 072](https://www.kaggle.com/code/caoyupeng/novartis-bc-v13-peak-072), rewritten in [Breasts and Hope](https://www.kaggle.com/code/prvsiyan/breasts-and-hope). CV column: 25 folds, [lucifer](https://www.kaggle.com/code/lucifer19/novartis-five-questions-vs-337-features).

| Member | What it is | Share registry / trial | CV alone |
|---|---|---|---|
| Wide clinical panel | ridge Cox + boosted Cox + extra trees on about 340 columns | .39 / .42 | .632 |
| Clinical Cox trio | CatBoost Cox, horizon classifiers (249/399/639 days), ridge Cox | .20 / .21 | .642 |
| Day-100 | wide panel + horizon models; the trial version adds SurvivalPFN (35%) | .19 / .21 | .635 |
| Probit ensemble | six learners on 155 clinical columns: kernel pairs, spline pairs, linear pairs, ridge Cox, shallow CatBoost AFT; averaged as normal scores | .10 / .08 | .654 |
| Interval hazard | CatBoost on patient-by-time-interval rows | .05 / .04 | .647 |
| Domain pair | ridge Cox + extra trees on 43 columns, counts as within-study percentiles | .03 / .02 | .643 |
| Compact model | registry: 57 columns with recency decay, horizon models + pairs. Trial: wide clinical models | .04 / .02 | .658 (registry version) |

SurvivalPFN is a pretrained network that takes the training set as context and predicts survival without tuning.

### 3.3 Per notebook

| Notebook | Approach | Trial half handled differently? | Claimed CV | Claimed LB |
|---|---|---|---|---|
| [prvsiyan rank-1](https://www.kaggle.com/code/prvsiyan/rank-1-breasts-and-hope-ensemble) | 0.72 blend + kernels, TabPFN v2, other mixes; weights solved from up to about 22 LB scores, some negative | Yes. Weights re-solved in the run from rank overlaps on hidden trial rows, plus hand-set risk nudges (late visits present, old therapy still open, age, SAE, ECOG) | trial-like registry patients: fixed weights .636, plain blend .647 | 0.73 |
| [prvsiyan breasts-and-hope](https://www.kaggle.com/code/prvsiyan/breasts-and-hope) | Clean rewrite of the 0.72 blend | Separate shares | .635; equal shares .645 | 0.72 (caoyupeng's recipe) |
| [kaliden 0.73 recipe](https://www.kaggle.com/code/kalidenaiarys/novartis-clinical-cox-7-ranker-0-73-recipe) | Fork of prvsiyan V3 | Inherited | none stated | 0.73 |
| [areebbb](https://www.kaggle.com/code/areebbb/novartis-what-survives-distribution-shift-0-73) | Best public log of LB experiments, ends as a prvsiyan fork | "Adaptive trial ranks" | V18 .644 (15 folds) | 0.73 |
| [helloromiro day-99-ranking](https://www.kaggle.com/code/helloromiro/day-99-ranking-breast-cancer-progression) | siem's solved mix (85%) + own pair rankers (15%) | Separate recipe, tested on a trial stand-in group | registry .6516 to .6548; stand-in .6529 to .6561 | 0.73 (v15); v16 not stated |
| [superduper test bench](https://www.kaggle.com/code/superduperspacezebra/novartis-is-0-73-better-than-0-71-test-bench) | Equal shares of 7 + pair vote 20% + RMST 10%. Masked columns as codes only | Same weights, separate model versions | +.010 over published shares (15/15 and 13/15 folds) | 0.71 |
| [kozykappa last visit](https://www.kaggle.com/code/kozykappa/day-99-lb-0-73-the-last-visit) | prvsiyan V5 + two of its checks also on registry | Inherited | .6427 to .6484, tuned on the same folds | source 0.73 |
| [leoprovorov Day 100](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) | SurvivalPFN, then RMST head at 30%; also holds a copied 0.73 section | Trial RMST uses compact clinical features only; registry adds physiology | RMST +.006 to +.007 trial recipe, +.003 to +.007 registry | 0.72 (rank 129 to 8) |
| [hanif comparable pairs](https://www.kaggle.com/code/hanifnoerrofiq/novartis-clinical-cox-comparable-pairs) | Family code + RMST + a published external model | Yes, sequence-of-treatment correction | not visible | not stated in text |
| [siem one step past](https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends) | 70% prvsiyan mix + 30% RMST. Guessed columns removed | Separate mixes | .6355 / .6399 (registry / trial mix); equal shares .6482 / .6457 | 0.72; equal shares 0.71 |
| [siem solved again](https://www.kaggle.com/code/siemmebrahtu/novartis-public-blend-weights-solved-again) | Weights re-solved from 22 LB scores. Guessed columns removed | Separate weights | .6336 / .6358 | 0.73 |
| [caoyupeng peak 072](https://www.kaggle.com/code/caoyupeng/novartis-bc-v13-peak-072) | The seven-model blend; weights at the peak of a parabola fitted to LB scores | Separate shares | none stated | 0.72 |
| [adil v3](https://www.kaggle.com/code/adiltajdar/novartis-clinical-cox-trial-adaptation-v3) | Kaliden fork | Trial only: 35% Cox pulled toward published directions + 15% model trained on its own guesses | none stated | not stated |
| [dennis](https://www.kaggle.com/code/dennis6886/novartis-study-wise-survival-ranks) | prvsiyan V5 fork | Inherited | none | 0.73 (parent) |
| [dosssi](https://www.kaggle.com/code/dosssi4nzk/how-to-hit-0-73-verified-novartis-survival) | Same family; overlap matrix shrunk 85/15 | Inherited, with shrinkage | none | 0.73 |
| [lucifer five questions](https://www.kaggle.com/code/lucifer19/novartis-five-questions-vs-337-features) | Tests all 511 combinations of 9 models. Final: 0.72 recipe on registry, half recipe + half (probit + compact) on trial | Yes | best pair .6587; all nine equal .6504; recipe .6425 | 0.71 |
| [sadam her history matters](https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t) | One ridge Cox on fewer than 50 variables, trees started from it. **Best documented independent work** | Same model | .634 to .640 | 0.70 |
| [evgend deep EDA](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) | Seven-model family, controlled changes | Trial frozen while the registry changes | .635 / .645 / .654 | 0.72 / 0.72 / 0.71 |
| [zok GPU](https://www.kaggle.com/code/zok2135/novartis-v7-domain-stratified-survivalpfn-gpu) | caoyupeng code on GPU | Inherited | .636 / .629 (earlier versions) | 0.69 / 0.70 |
| [matterhorn frontier](https://www.kaggle.com/code/matterhorn3838/novartis-frontier-program) | Text-model embeddings, DeepSurv, transformer. Needs internet and a gated model | No | none | none |
| [georgy missing-visit test](https://www.kaggle.com/code/georgymamarin/novartis-cox-baseline-missing-visit-test) | Ridge Cox baseline | Trial: core columns; registry: core + last visit | not visible | none |

EDA only, no scoring recipe: [antonina](https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda), [dansmir](https://www.kaggle.com/code/dansmirnov03/novartis-eda-ribanna-ribecca-and-day-91), [maksim](https://www.kaggle.com/code/maksimkostritsya/breast-cancer-eda-at-day-99-the-other-half).

---

## 4. What moved the leaderboard

### 4.1 Splitting the score into its two halves

| Probe | Printed | Implied registry / trial | Source |
|---|---|---|---|
| Same file with registry order reversed | 0.71 and 0.55 | 0.66 / 0.76 (each ±0.01) | [prvsiyan](https://www.kaggle.com/code/prvsiyan/breasts-and-hope) |
| Constant for registry | 0.63 | trial 0.76 | [prvsiyan](https://www.kaggle.com/code/prvsiyan/breasts-and-hope) |
| Trial-only run of a 0.70 model | 0.62 | 0.66 / 0.74 | [sadam](https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t) |

How it works: a constant prediction scores exactly 0.5 in its half, so trial C = 2 × (printed − 0.25). This costs one submission and is an ordinary use of the metric. The trial half is easier to rank even for models that never saw a trial patient.

### 4.2 Registry-half changes (trial frozen)

| Change | Before | After | Local evidence | Source |
|---|---|---|---|---|
| Compact blend to the published clinical panel | 0.69 | **0.71** | | [areebbb](https://www.kaggle.com/code/areebbb/novartis-what-survives-distribution-shift-0-73) |
| Add 35% horizon models | 0.71 | 0.71 | +.004, 13/15 folds | areebbb V9 |
| Add pair ranks | 0.71 | **0.70** | won 13/15 folds | areebbb V14 |
| Equal weights for the seven models | 0.72 | 0.72 (place 233 to 188) | .635 to .645 | [evgend](https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda) |
| Rank committee | 0.72 | **0.71** | .645 to .654 | evgend V24 |
| Own newer recipe | 0.71 | 0.71 (passed 164 teams) | ahead on folds | [prvsiyan](https://www.kaggle.com/code/prvsiyan/breasts-and-hope) |
| Own kernels + TabPFN | 0.71 | **0.70** | ahead on folds | prvsiyan, 19 Dec |

### 4.3 Trial-half changes (registry frozen)

| Change | Before | After | Local evidence | Source |
|---|---|---|---|---|
| Compact blend to a wider reconstruction | 0.68 | 0.69 | | areebbb V3 |
| 35% pair ranks | 0.71 | 0.71 | +.010, 14/15 in simulation | areebbb V8 |
| 50% probit ensemble | 0.72 | **0.71** | +.008, 14/15 | areebbb V22 |
| Add a published second-line risk flag | 0.63* | 0.62* | | prvsiyan, 18 Dec |
| Add hand-set dropout scores | 0.63* | 0.62* | | prvsiyan, 18 Dec |
| Own kernels, or committee + TabPFN | 0.71 | 0.70 | | prvsiyan, 20 Dec |

*Registry half held constant, so these scores are on a different scale.

### 4.4 Both halves

| Change | Before | After | Note |
|---|---|---|---|
| Mix six authors' models (caoyupeng) | 0.71 | **0.72** | weights tuned on LB |
| Solve weights from many LB scores (prvsiyan, siem) | 0.72 | **0.73** | LB tuning; prvsiyan's own forecast of the earlier mix was 0.7258 ± 0.0047 and the board printed 0.72 |
| 30% RMST head (leoprovorov) | 0.72, rank 129 | 0.72, rank 8 | the only step here that is both principled and supported by folds and the board |
| 30% AFT (areebbb V6) | 0.71 | **0.70** | won 10/10 folds locally |
| Remove guessed-meaning columns (superduper v3 to v8) | 0.72 | 0.71 | within noise; the price of compliance is small |

**Reading the pattern.** Local wins of 0.004 to 0.010 C predicted the board badly. That fits the noise level: superduper's simulation (about 121 trial and 201 registry patients on the public board) has one blend ranging from 0.61 to 0.69 in 90% of redraws. It is **not** evidence that local CV is useless. It means the public board cannot confirm gains of this size.

---

## 5. Rule risk

The host's reply in [topic 771591](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/771591) (23 Dec) says rule 13(c) bars any attempt to de-anonymise the data. Participants there understood it as "masked columns only as numbered codes". Our saved copy of the reply is cut short, so **read the full reply before submitting**.

### 5.1 Notebooks that depend on a guessed meaning of masked columns

I list only that they do so. The guesses are left out on purpose.

| Notebook | Where |
|---|---|
| caoyupeng peak 072 | interaction features in the probit and hazard members |
| prvsiyan, both notebooks | domain features, treatment-family groupings, two rankings, a trial entry filter |
| kaliden, areebbb V23, leoprovorov (copied section), kozykappa, dosssi, dennis, adil, zok | inherited code |
| hanif | applies an external published model to masked codes |
| lucifer | the filter that selects "trial look-alikes", and text naming one code |
| helloromiro | model features cleaned in v14, but the trial stand-in filter still selects particular masked codes |
| antonina | EDA text proposes labels for some codes. Use its counts, ignore its labels |
| State that guesses were removed | siem (both), superduper, evgend V26, helloromiro (features) |
| Uses codes neutrally, as far as I read | sadam |

### 5.2 Other risks

| Risk | Where | Comment |
|---|---|---|
| Weights tuned on the public board | caoyupeng, prvsiyan, siem solved-again, every fork | Allowed, but likely to overfit the public 35% |
| Hard-coded per-patient predictions | **None found** (searched for literal IDs, long arrays, encoded payloads) | Encoded blocks are an image (leoprovorov) and fold totals (lucifer) |
| Learning from hidden test rows during the run | prvsiyan (re-solves weights, self-training step), adil (pseudo-labels), dosssi | Host answers exist in [topic 771221](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/771221) and topic 771666, but our download was rate-limited. **UNVERIFIED: read them first** |
| Licences | TabPFN v2 (Prior Labs License); MedGemma (gated terms, matterhorn). SurvivalPFN v0.1 is reported as Apache 2.0, one offline copy as CC0 | Check each against the sponsor-use clause |
| Published hazard ratios as priors | adil, hanif, dansmir | A participant asked the host about documented columns; no answer is visible in our copy |

---

## 6. Weaknesses we can improve on

| # | Weakness | Evidence | What we do instead |
|---|---|---|---|
| 1 | Largest weight on the weakest, noisiest member | Leaving the wide panel out **raises** C by about .003 on registry and on the trial stand-in (my mean over helloromiro's 4 folds) | Compact, pairwise and AFT models as the core |
| 2 | Near-duplicate models | Members correlate at .90 to .98 with the blend | Add members for different errors: RMST (.81) |
| 3 | De novo patients barely ranked (C about .58) and they are a third of the data | sadam | Separate de novo terms; report C for this group every time |
| 4 | Trial half never properly validated | Stand-ins rest on guessed codes, or on random folds | Shift tests built from documented columns only (7.5) |
| 5 | Recording intensity used as a feature | visit counts, last visit day | Leave out for trial; at most a sensitivity test for registry |
| 6 | Quality-of-life columns add noise | Removing them: +.0026 CV, +.0061 on complete records, +.0045 across populations (sadam) | Leave out by default |
| 7 | Trial-only columns are ignored | 60 columns are zero in train, so no model can learn them | Small documented-column priors (THERAPY5), only if the host allows |
| 8 | Selection on the same folds | Best 6 of 300 **shuffled** columns "gain" .0125 (sadam) | Few pre-registered ideas, separate confirmation folds |
| 9 | Negative, LB-solved weights | Lower on folds than equal shares | Equal or lightly shrunk non-negative weights |

---

## 7. What to build: a clean baseline from documented columns

Column codes below are as used in several notebooks' code. **Confirm each against the Data page when we have the files.**

### 7.1 Features (about 45 to 60)

| Block | Features | Evidence | Confidence |
|---|---|---|---|
| Disease | de novo flag (STAGEINIT = 8), stage missing flag, years since diagnosis (linear), META, LOC, grade with 99 as missing + grade 3 or higher | sadam: linear years beat log years in 14/15 folds | High |
| Masked codes, treated uniformly | METALOC1-6 as six 0/1 columns, their sum; RECSTATUS1-3 as three columns + missing flag. **No products, no groupings, no chosen index** | siem and superduper reach 0.71 to 0.73 this way | High |
| Prior drugs (PriorMED) | any record; number of records; years since last end; flags by setting (PTMEDSET 1/2/3); stopped for progression (PTMEDREAS = 1); best response progression (PTMEDBRESP = 4); course still open; for **every** PTMEDNAM code the same two columns (count, recency) | sadam: treatment clocks +.005 (14/15 folds, 20/25 fresh) | High |
| Surgery and radiotherapy | years since last surgery + flag; surgery without systemic therapy; residual disease; any radiotherapy, years since | sadam: surgery flag +.004 (15/15; 21/25 fresh) | High |
| Recency shape | also try 1 / (1 + days / 1,095) and exp(−years) | used in the compact model, best single member (.658) | Medium |
| Patient | age group, menopausal status | standard | Medium |
| Fitness | latest ECOG, falling back to baseline; ECOG 1 or higher | sadam +.0027 (12/15), +.0018 (19/25 fresh) | High |
| Body | weight change % (baseline window −45 to 14, late window 56 to 99), BMI | weak alone | Low to medium |
| Treatment | THERAPY1-4, AEACNRIB codes 1 and 2 as separate flags, any SAE, any grade 3+ event | small effects | Medium |
| Leave out at first | QRS, PR, all visit counts, questionnaires, ethnicity, detail columns of adverse events, history and medication | sections 2 and 6 | High |

Missing values: median **plus** a flag. For tables where no record means no event, use 0.

### 7.2 Models (one table, five different learners)

| Model | Starting settings | Why | Confidence |
|---|---|---|---|
| Ridge Cox | tune only the ridge strength | best simple model, .631 to .640 | High |
| Pair ranker, linear and degree-2 kernel | logistic loss on comparable pairs, strong ridge | .652 to .654 in areebbb's 10×5 folds | High |
| CatBoost AFT | depth 2, learning rate .02, column sampling .35 | .646 in the same test; 30% share of the probit ensemble | Medium to high |
| RMST model | targets at 365, 730 and 1,095 days after day 99; ridge + extra trees | most different errors (.81); board rank 129 to 8 | Medium to high |
| Horizon classifiers or interval hazard | horizons about 180 to 1,100 days, IPCW weights | .647 to .658 as members | Medium |
| Optional: SurvivalPFN v0.1 | 20 to 35% share, trial half only | +.002 to +.014 in shifted holdouts, +.0005 in plain CV | Medium |

### 7.3 Blend

Convert each model's output to normal scores **inside each study**, then take a plain equal average. Allow another scheme only if it wins on confirmation folds. Evidence: equal beats published shares on folds in prvsiyan (.645 / .635), siem (.648 / .640), lucifer (.650 / .642), evgend (.645 / .635) and superduper (+.010). Confidence: high on folds, low that the public board will show it.

### 7.4 Study-specific handling

- Same features and learners for both halves at first. sadam's single model already reached a trial C near .74.
- For trial rows, drop anything tied to visit schedule and express counts as within-study percentiles.
- Do not fit weights on hidden rows until topics 771221 and 771666 have been read.

### 7.5 Validation

1. **Development:** 5×5 folds, stratified on event × time quartile. Compare fold by fold and also bootstrap patients.
2. **Confirmation:** a second set of 25 folds with new seeds, used once per idea.
3. **Shift tests:** train without a group, score inside it. Groups: de novo and recurrent, age 70+, ECOG 0 throughout, 5+ ECOG visits, complete and incomplete records, prior therapy and none.
4. **Trial stand-in, documented columns only:** ECOG 0 to 1, metastatic, regular visits, no prior therapy in the "other" setting. No masked codes in the filter.
5. **Accept an idea if** it wins at least 70% of confirmation folds and does not lose on average in the shift tests.
6. **Submissions:** use one for the half-score split. Keep one final submission that was never tuned on the board.

**Target:** about .65 registry CV. Public compact ensembles reach .65 to .66 on their own folds. Our score could still print 0.71 to 0.72, which would be a sound clean base and not a failure.

### 7.6 Where new signal might come from

These are my suggestions, not shown to work by any notebook:

- De novo patients: they have no treatment history, so test grade × age, dose action, early weight and ECOG change within this group.
- Early events: 60% of pairs involve an event before day 500, so test extra weight on early pairs.
- Published effects on documented columns as weak priors for the trial half, if the host permits it.

---

## 8. What not to do

| Do not | Reason |
|---|---|
| Copy feature code from the 0.72 to 0.73 family | It contains guessed meanings of masked columns, which the host has ruled out and could cost us the result |
| Treat ten notebooks at 0.73 as ten confirmations | They are one code base |
| Solve blend weights from board scores | Loses on folds; tuned to about 320 public patients |
| Trust a fold gain under about .005 from one set of folds | Shuffled columns produce .0125 when selected |
| Read a 0.01 board move as proof | Noise is about 0.02 for one submission |
| Start from hundreds of columns | .622 to .632 against .631 to .658 for compact models |
| Add published risk factors to the trial half by hand and assume a gain | prvsiyan: 0.63 to 0.62; cautious columns with published risks: 0.68 |
| Use matterhorn's design | Needs internet and a gated model; no score |
| Go looking for the cause of the 0.80+ scores in leaked labels | Against our rules. The gap is unexplained; watch the discussion for host statements |

---

## 9. Sources

All 24 notebooks: **source text only, outputs were stripped from the download**. "Nearly full" means I read all markdown and most of the code that was not already present in another notebook. "Partial" means all markdown and selected code.

| Notebook | Read |
|---|---|
| https://www.kaggle.com/code/prvsiyan/rank-1-breasts-and-hope-ensemble | Nearly full |
| https://www.kaggle.com/code/prvsiyan/breasts-and-hope | Nearly full |
| https://www.kaggle.com/code/kalidenaiarys/novartis-clinical-cox-7-ranker-0-73-recipe | Partial |
| https://www.kaggle.com/code/areebbb/novartis-what-survives-distribution-shift-0-73 | Partial |
| https://www.kaggle.com/code/helloromiro/day-99-ranking-breast-cancer-progression | Partial |
| https://www.kaggle.com/code/superduperspacezebra/novartis-is-0-73-better-than-0-71-test-bench | Partial |
| https://www.kaggle.com/code/kozykappa/day-99-lb-0-73-the-last-visit | Partial |
| https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set | Partial |
| https://www.kaggle.com/code/hanifnoerrofiq/novartis-clinical-cox-comparable-pairs | Partial |
| https://www.kaggle.com/code/siemmebrahtu/novartis-one-step-past-the-0-72-blends | Partial |
| https://www.kaggle.com/code/siemmebrahtu/novartis-public-blend-weights-solved-again | Partial |
| https://www.kaggle.com/code/caoyupeng/novartis-bc-v13-peak-072 | Partial |
| https://www.kaggle.com/code/antoninadolgorukova/bcpp-clinical-data-eda | Partial |
| https://www.kaggle.com/code/evgendvorkin/the-first-100-days-breast-cancer-deep-eda | Partial |
| https://www.kaggle.com/code/maksimkostritsya/breast-cancer-eda-at-day-99-the-other-half | Partial; most of its numbers are computed at run time and not visible |
| https://www.kaggle.com/code/dansmirnov03/novartis-eda-ribanna-ribecca-and-day-91 | Partial |
| https://www.kaggle.com/code/lucifer19/novartis-five-questions-vs-337-features | Partial; I decoded its saved table of 511 model combinations |
| https://www.kaggle.com/code/georgymamarin/novartis-cox-baseline-missing-visit-test | Partial; no scores visible |
| https://www.kaggle.com/code/sadamtorres/her-history-matters-what-worked-what-didn-t | Partial |
| https://www.kaggle.com/code/adiltajdar/novartis-clinical-cox-trial-adaptation-v3 | Partial |
| https://www.kaggle.com/code/dennis6886/novartis-study-wise-survival-ranks | Partial |
| https://www.kaggle.com/code/dosssi4nzk/how-to-hit-0-73-verified-novartis-survival | Partial |
| https://www.kaggle.com/code/matterhorn3838/novartis-frontier-program | Partial |
| https://www.kaggle.com/code/zok2135/novartis-v7-domain-stratified-survivalpfn-gpu | Partial |

Other sources:

- Host reply on masked columns, https://www.kaggle.com/competitions/novartis-breastcancer/discussion/771591: snippet only (our copy is truncated).
- Test-time learning, https://www.kaggle.com/competitions/novartis-breastcancer/discussion/771221: not read (download rate-limited); known only through prvsiyan's citation.
- Public leaderboard file, 27 Dec 2026, 4,265 teams: full.
