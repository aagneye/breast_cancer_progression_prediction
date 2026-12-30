# Our own measurements on 30 December 2026

Written by the coordinator from the project's own experiments. Every number here is an aggregate over at least 10 patients. Scripts are in `research/experiments/`; each one names its output.

## Leaderboard readings (public board, about 201 registry and 121 trial patients)

| Version | Registry half | Trial half | Printed | Estimate before rounding |
|---|---|---|---|---|
| 3 | compact blend of four rankers, 57 columns | same four rankers, 51 columns | 0.69 | 0.6949 |
| 6 | every registry patient the same value | as version 3 | 0.62 | gives: trial about 0.74, registry about 0.65 |
| 8 | as version 3 | "recipe": ridge Cox, Cox-loss boosted trees, extra trees on residuals, small clinical booster, about 200 columns | 0.70 | 0.6993 |
| 9 | recipe | recipe | 0.71 | 0.7066 |

- Recipe for the trial half: +0.0044 in the total, so about +0.009 in the trial C-index. That is about 0.4 SD of the noise between two such models on 121 patients.
- Recipe for the registry half: +0.0073 in the total, so about +0.015 in the registry C-index.
- Our 20 folds on 1,146 registry patients say the opposite for the registry half: recipe 0.6327, compact 0.6491, difference −0.016 (standard error 0.004).

## Is the registry gain luck? (`exp27.py`)

4,000 draws of 201 training patients, both rankings scored on each draw: the recipe is behind by 0.0165 on average, SD 0.0154. A result of +0.015 or better came up in 2.3% of draws. So the board reading is a 1-in-45 draw if hidden registry patients are like training patients.

Other teams report the same direction (forum topics 774418 and 774273), but they are scored on the same 201 patients, so this is one observation, not several.

## Explanations tested and ruled out

| Explanation | Script | Result |
|---|---|---|
| The board is dominated by early events | `exp26.py` | Recipe is behind at every horizon (3, 6, 12, 24, 36 months and all): −0.027 to −0.016 |
| The recipe wins in some kind of patient | `exp26.py` | Behind in all eight groups tested |
| The recipe gains more from 1,146 training patients than from 917 | `exp28.py` | Gains 0.020 per doubling against 0.014; closes 0.003 of 0.016 |
| File order or ID carries information | `exp27.py` | None (all correlations below 0.01) |
| Duplicate patients | `exp27.py` | None |

## Early events are easier to rank (`exp26.py`)

C-index of the compact blend when only events up to a horizon count: 0.715 (3 months after day 99), 0.697 (6 months), 0.686 (1 year), 0.661 (2 years), 0.649 (all follow-up). A study with shorter follow-up shows a higher C-index for the same model.

## Learning only from early events does not help (`exp29.py`)

Training outcomes cut at a horizon, scored at the same horizon, against the model that learned from all follow-up:

| Horizon | Events used | Change in C-index of the blend | Folds won |
|---|---|---|---|
| 6 months after day 99 | 138 | −0.016 (SE 0.004) | 4 of 20 |
| 1 year | 252 | −0.005 (SE 0.003) | 6 of 20 |
| 2 years | 426 | −0.001 (SE 0.001) | 9 of 20 |

Throwing away late events costs more than matching the horizon gains.

## Patients treated before for advanced disease (`exp30.py`, `exp31.py`)

- `PTMEDSET` = 3 is documented as "other". 27 training patients (2.4%) have it, with 20 events. Their records start a median of about 3 years after first diagnosis (adjuvant records: 4 months), and half end within 2 months before the study treatment. That fits therapy for advanced disease, but the host has not confirmed it.
- Hazard ratio of this group alone: 1.85. Left over after the compact blend's score: 1.20 (0.70 to 2.04). After the recipe: 1.38 (0.81 to 2.37). With 27 patients the interval is wide.
- Their average risk percentile: 68 in the compact blend, 61 in the recipe.
- Pseudo-trials (346 patients, 32% drawn from the 27, 600 draws), gain in C-index from adding an offset to this group's score:

| Outcomes | Ranking | +0.5 SD | +1 SD | +2 SD |
|---|---|---|---|---|
| As recorded | compact | +0.003 | +0.004 | +0.003 |
| As recorded | recipe | +0.009 | +0.015 | +0.018 |
| Their time after day 99 divided by 1.3 | compact | +0.008 | +0.012 | +0.014 |
| Their time after day 99 divided by 1.3 | recipe | +0.015 | +0.025 | +0.034 |
| Divided by 1.8 | compact | +0.015 | +0.023 | +0.027 |
| Divided by 1.8 | recipe | +0.022 | +0.038 | +0.052 |

An offset never hurt in these simulations, up to +3 SD. The limits: the pseudo-trials reuse 27 patients many times, and the real share of such patients in the trial (about 32%) is our assumption from the published trial report.

## No other group is clearly mis-ranked (`exp31.py`)

For 23 groups from documented columns, the hazard ratio left over after the compact blend's score is between 0.88 and 1.26, and none is beyond 1.7 standard errors. The largest: any serious side effect by day 99 (1.26, 0.97 to 1.63), dose action 2 (1.22), worsening ECOG (1.20), earlier therapy for advanced disease (1.20).

## Three de novo columns from the literature do not help (`exp33.py`)

Surgery of the primary without residual disease (46 de novo patients), with residual disease (27), radiotherapy before start (53), set for de novo patients only: blend 0.6491 to 0.6476 (−0.0015, SE 0.0005, better in 3 of 20 folds); inside de novo 0.6152 to 0.6118.

## A check for the hidden registry patients (`exp32.py`)

Idea: inside the Kaggle notebook, train a classifier to tell hidden registry patients from training patients by their columns. If it cannot (AUC near 0.5), the hidden registry patients are like the training patients, and the board gain of wide models is luck. Calibration on training data, where the truth is known (5-fold AUC of an extra-trees classifier on 562 columns, a third of the patients called "hidden"):

| Case | AUC, mean | Lowest | Highest |
|---|---|---|---|
| No difference (12 random splits) | 0.497 | 0.472 | 0.519 |
| Hidden patients 1.5 times as likely to have all visit tables filled | 0.532 | 0.495 | 0.558 |
| 2 times as likely | 0.555 | 0.526 | 0.581 |
| 2 times as likely to be de novo | 0.581 | 0.560 | 0.607 |
| 2 times as likely to have many visits | 0.552 | 0.512 | 0.592 |
| 2 times as likely to have long follow-up (a split by time, not by columns) | 0.518 | 0.483 | 0.555 |

A threshold of 0.54 separates "no difference" from a two-fold shift in a visible characteristic. A difference in outcomes alone cannot be seen this way.

## A half-and-half registry blend is a cheap hedge (cached fold predictions)

Share of the recipe in the registry blend, C-index over 20 folds: 0% 0.6491, 25% 0.6493, 50% 0.6459, 75% 0.6401, 100% 0.6327. Half-and-half costs 0.003 (SE 0.002) against the compact blend, while the recipe alone costs 0.016. All eight members with equal weight: 0.6464.

## How much of the pretreated effect our models already carry (cached fold predictions, Cox fits on 1,146 patients)

The literature review puts the effect of earlier treatment for advanced disease at a log hazard ratio of 0.50 (range 0.35 to 0.70) after day 99.

| Ranking | Log HR per SD of its score | Average score of the 27 patients (SD) | Effect the score already carries | Left over in registry data | Offset to reach 0.50 |
|---|---|---|---|---|---|
| Compact blend | 0.52 | +0.82 | 0.44 | 0.18 (SE about 0.27) | +0.06, about 0.1 SD of score |
| Recipe blend | 0.46 | +0.57 | 0.27 | 0.32 (SE about 0.27) | +0.23, about 0.5 SD of score |

The flag alone has a log HR of 0.615 in the registry data. So the compact blend needs almost no offset. The recipe under-ranks these patients and needs about half an SD. In the pseudo-trials above, +0.5 SD on the recipe is worth +0.009 in trial C with outcomes as recorded.

Age: one SD of age group has a log HR of −0.15 in the registry data (older patients do better). The trial's published model found no age effect, so the age term is a candidate to shrink for trial patients.

## Status of the reviews

Six reviews were started. Two reported back (de novo patients, pretreated patients). Four were cut off by a usage limit after their note files were complete (RIBECCA and RIBANNA outcomes, leaderboard feedback rules, fusing published summaries, external patient data); their files end with a gaps section and are used as they are.
