# Our own measurements on 1 January 2027 (checks of the reviews' strongest ideas)

These are measurements on the competition's training data (1,146 registry patients, 606 progressions), made by the project's own scripts in `research/experiments/` and `research/sims/`. All use the same 20 folds (4 seeds x 5) and 7 held-out patient groups as earlier tests, unless stated. Only totals are shown. Every bar was written into the script and committed before the result existed. Status of every number below: measured by us, on registry patients only. Nothing here was measured on trial patients, because the training data has none.

The reference model is the "compact blend": four different rankers (ridge Cox, pair ranker, RMST regression, boosted AFT trees) on about 60 columns, equal weights. Its C-index in the folds is 0.6491, and 0.6313 on the held-out groups. It is the registry half of versions 3, 14 and 15.

## 1. Single-column screen (`exp40.py`)

Question: is there one column that still says something once the compact blend has spoken? Earlier tests added whole groups of columns and lost; a group can hide one good column. The host wrote in topic 769664 that some strong clinical signals are in the data under masked names, which made a direct look worth it.

Method: the blend's out-of-fold score goes into a Cox model; the leftover ("progressed sooner or later than the blend expected") is correlated with every one of the 627 columns, and with "value missing" for columns with gaps. That is 692 tests. The chance level for the largest of 692 correlations comes from shuffling the leftovers between patients 500 times.

| | |
|---|---|
| Largest signal found (z) | 2.63 |
| Largest signal expected by chance alone: median, and the 95% line | 2.95 and 3.72 |
| Tests with z above 2: found, and expected by chance | 25 and 31.5 |
| Largest z among the 20 questionnaire tests | 1.28 |

Result: nothing stands out. No single column, used or unused, masked or not, adds to the blend on registry patients.

## 2. Six feature ideas from the reviews (`exp41.py`)

Each group was added to the compact blend. Bar fixed beforehand: gain of at least 0.003, at least 2 fold standard errors, held-out groups not worse by more than 0.001, and then a repeat on 20 fresh folds.

| Added group | What it is | Gain in C-index | Standard error | Folds won | Held-out groups |
|---|---|---|---|---|---|
| Weight | % change from day 1 to day 85, and a cachexia flag (883 patients have two weights; flag set for 132) | +0.0007 | 0.0005 | 10 of 20 | −0.0001 |
| Heart rate | Median of readings nearest days 1, 29, 57, 85 (1,060 patients) | −0.0014 | 0.0008 | 9 of 20 | −0.0001 |
| Timing of earlier (neo)adjuvant drug therapy | Still running after under 2 years (31 patients), running longer or ended within a year (196), ended over a year ago (355), and recency | −0.0006 | 0.0006 | 9 of 20 | −0.0001 |
| Questionnaire composite | First principal component of the five last scores, used as numbered scores with no direction (871 patients have all five) | +0.0001 | 0.0009 | 13 of 20 | −0.0009 |
| Steadier ECOG | Mean of all readings, and worsening seen twice in a row (59 patients) | −0.0012 | 0.0003 | 5 of 20 | −0.0002 |
| Any serious adverse event | Yes or no (172 patients) | +0.0002 | 0.0001 | 10 of 20 | −0.0001 |
| All six together | | −0.0013 | 0.0013 | 10 of 20 | −0.0017 |

Result: none passes. The best, weight change, gains 0.0007, a quarter of the bar. A first look at weight loss and heart rate against the blend's leftovers had shown z of about 1.8 to 1.9 each, in the direction the literature gives (weight loss and a faster heart rate go with earlier progression), so the direction is real but the size is too small to move the ranking.

Note on the endocrine-resistance category: the drug-class column (`PTMEDNAM`) is a numbered code, so the category was built from the timing of any (neo)adjuvant drug, not of endocrine therapy. The published definition could not be rebuilt without giving a masked code a meaning.

## 3. Pair-type check for a two-part score (`exp42.py`)

The six best teams of the closest past contest (CIBMTR 2025) used a separate model, trained on patients with an event only, for the order among those patients. Stop rule fixed beforehand: build it only if such a model beats the blend by at least 0.01 on pairs where both patients progressed.

| Model | Both progressed (43% of pairs) | One progressed, one not yet (57%) | All pairs |
|---|---|---|---|
| Compact blend | 0.593 | 0.691 | 0.649 |
| Event-only model, ridge | 0.571 | 0.666 | 0.626 |
| Event-only model, extra trees | 0.583 | 0.643 | 0.617 |

Result: stop. The event-only models are 0.010 to 0.022 worse than the blend on exactly the pairs they were built for (better in 2 and 5 of 20 folds). Side result: our blend is much better at "who progresses at all" (0.69) than at "who progresses first" (0.59). The order among patients who all progress is close to unpredictable from these columns.

## 4. NVIDIA Kumo Tabular as a fifth voter (`exp37.py`, `exp38.py`, run on Kaggle's GPU)

A participant had reported +0.005 for a half-and-half blend. On our folds: Kumo alone 0.6481; compact blend with 25% Kumo +0.0013 (standard error 0.0007), with 50% Kumo +0.0015 (0.0014); a control with extra trees in Kumo's place +0.0006. Bar: +0.003, 2 standard errors, 0.001 above the control. Result: not kept, nothing submitted.

## 5. How far luck separates two honest models (`exp39.py`)

373 training patients (the size of the registry half of the final ranking) were drawn 300 times per seed, and each model was scored against the compact blend on the same draw.

| Model, against the compact blend | Rank correlation | Mean difference | Spread (SD) of the difference on 373 patients |
|---|---|---|---|
| A quarter recipe (registry half of version 14) | 0.99 | 0.000 | 0.003 |
| Compact blend with 50% Kumo | 0.99 | +0.002 | 0.003 |
| Boosted trees alone | 0.94 | −0.001 | 0.007 |
| Kumo alone | 0.95 | −0.001 | 0.006 |
| Extra trees alone | 0.91 | −0.004 | 0.009 |
| Ridge Cox alone | 0.97 | −0.009 | 0.005 |
| All-columns blend (version 5) | 0.91 | −0.010 | 0.008 |
| Recipe (registry half of version 12) | 0.84 | −0.016 | 0.010 |

Rule: spread of the difference is about 0.026 x sqrt(1 − rank correlation), or 0.032 after correcting for drawing 373 from only 1,146. One score on 373 patients has a spread of 0.016.

## 6. Chance of a top-10 finish (`research/sims/top_k_chance.py`, no competition data)

Each entry's final score is "the typical honest score plus its own deviation". The luck of the final patients moves everyone together, so only the deviations decide the order. The field is an assumption: 3,000 teams with alike models, 1,600 with looser ones that cost 0.004 on average, 350 leaderboard readers who lose 0.04. Three other assumed fields gave the same pattern. The contest-strategy review re-implemented this separately and got the same figures.

| Our two final picks | Top 10 | Top 100 | Top 500 |
|---|---|---|---|
| Two picks like everyone's | 0.00% | 0.4% | 8% |
| The same, with the model improved by 0.003 | 0.01% | 1.8% | 19% |
| One alike, one different (agreement 0.80, costs 0.003) | 0.7% | 5% | 21% |
| Two different ones (agreement 0.80, cost 0.003 each) | 1.4% | 10% | 28% |
| Two very different ones (agreement 0.60, cost 0.008 each) | 4% | 14% | 28% |
| Two very different ones that cost nothing | 12% | 30% | 50% |

In this field the tenth place lies about 0.026 above the typical honest score.

## 7. Pairs among the submissions we already have

Agreement between the halves of our scored submissions, measured on registry patients (the trial half's agreement is also measured on registry patients, the only ones with outcomes).

| Pair | Agreement, registry half | Agreement, trial half | Spread (SD) of their difference in the final score | Gain from "better of two" if both are equally good |
|---|---|---|---|---|
| Versions 12 and 14 (the settled picks) | 0.91 | 1.00 (same trial half) | 0.005 | +0.002 |
| Versions 15 and 9 or 11 | 0.91 | 0.83 | 0.010 | +0.004 |
| Versions 3 and 9 or 11 (compact in both halves; recipe in both halves) | 0.84 | 0.83 | 0.011 | +0.004 |
| Versions 3 and 15 | 0.99 | 1.00 | 0.002 | +0.001 |

What each version is: 3 = compact blend in both halves; 9 and 11 = our copy of the public "wide clinical panel" recipe in both halves; 12 = recipe for registry patients, half compact and half recipe for trial patients; 14 = three quarters compact and one quarter recipe for registry patients, trial half as 12; 15 = registry half as 14, compact trial half with a small extra risk for patients treated before.

Public scores: version 3 0.695, version 9 0.707, version 12 0.708 (our best), versions 14 and 15 0.70. In our folds the recipe is 0.016 behind the compact blend on registry patients. The public board has about 201 registry and 121 trial patients, so a gap of 0.01 there is about one standard error.

## 8. Earlier checks that bear on the reviews

- Scoring on early events only (`exp26.py`): the recipe is behind the compact blend at every horizon from 3 to 36 months, by 0.017 to 0.027. Every model ranks early events better (version 3: 0.715 on events in the first 3 months after day 99, 0.686 up to one year, 0.649 over all follow-up), so a study with shorter follow-up shows a higher C-index for the same model.
- RMST with other horizons, period-hazard trees and horizon classifiers as extra voters: 0.000 to +0.001.
- Adapting to held-out groups using their features only: self-training +0.002 (standard error 0.002), resampling toward similar patients −0.003, rescaling each feature to the group's own scale −0.009.
- SurvivalPFN and Amazon Mitra v1 and v2 as extra voters: −0.003 to +0.002.
- A test submission that gave every registry patient the same value (version 6) showed the trial half of version 3 at about 0.74 on the public board and the registry half at about 0.65, matching the folds.

## 9. What the forum showed on 1 January

- Other teams report the same ceiling: cross-validation 0.65 to 0.66 and public scores of 0.69 to 0.71 for clean models (topic 775524 and earlier threads).
- The host wrote that some of the clinical information participants asked for (tumour markers, laboratory values, first response assessment) is in the data under masked names, and that no data will be added (topic 769664). Our single-column screen finds no column with such strength.
- The host has still not said whether rebuilding the public patients' order from leaderboard scores is allowed (topic 775066), nor whether outside patient data with access terms may be used.

## 10. Expected score of each pair of final picks (`research/sims/pick_pairs.py`, no competition data)

Added after the report was drafted. Section 7 treats the picks as equally good; this simulation uses what is known about each half. Registry halves: folds (1,146 patients) put the recipe 0.016 behind the compact blend, the public board (about 201 patients) 0.015 ahead; combined by sample size the recipe is expected 0.012 behind (SD 0.007). Trial halves: only the public board on about 121 patients, recipe 0.009 ahead of the compact blend (standard error 0.023), with a prior that true gaps are about 0.015. A half-and-half trial mix is assumed 0.005 above the midpoint of its parts, as measured on registry patients. All figures are the expected final score of the better pick, minus that of version 3 alone.

| Pair | Main case | No bonus for mixing trial models | Registry half judged by the public board only | Spread between the two |
|---|---|---|---|---|
| 8 and 15 | +0.0049 | +0.0049 | +0.0049 | 0.011 |
| 3 and 8 | +0.0048 | +0.0048 | +0.0048 | 0.011 |
| 8 and 14 | +0.0046 | +0.0033 | +0.0046 | 0.006 |
| 3 and 14 | +0.0042 | +0.0026 | +0.0042 | 0.006 |
| 12 and 14 (settled) | +0.0037 | +0.0012 | +0.0118 | 0.006 |
| 8 and 12 | +0.0032 | +0.0025 | +0.0120 | 0.009 |
| 3 and 9 | +0.0031 | +0.0031 | +0.0112 | 0.013 |
| 9 and 12 (Kaggle's default if nothing is ticked) | −0.0014 | −0.0027 | +0.0118 | 0.005 |

Version 8 = compact blend for registry patients, recipe for trial patients (public score 0.699). Status: a simulation built on team measurements for the registry half and on assumptions for the trial half.
