# What we know, and how we plan to win

State on 1 January 2027. This is the page to read first. It condenses ten literature reviews, a [research report on fixing the models](reports/Survival%20model%20drawbacks%20and%20fixes.md), a [second round of nine reviews on what is left beyond a better model](reports/Levers%20beyond%20the%20model%20ceiling.md), the discussion forum, 24 public notebooks and the full leaderboard. The section "What the real data shows" holds our own results. Other numbers come from papers, the forum, our simulations or other people's notebooks. **Our best public score is 0.71 (version 12, about 0.708 before rounding; median 0.70). Versions 1 to 7 showed 0.69. Version 12 uses our own copy of a public recipe with many more columns for registry patients. For trial patients it averages that recipe with our compact blend. Our own folds rank the recipe 0.016 below version 3 on registry patients, so the leaderboard and our folds disagree; see "Reading versions 8 and 9" and "Reading versions 11 to 13". The two final picks are settled as versions 14 and 12; they still have to be ticked on Kaggle. NVIDIA's pretrained table model was tested on 1 January and added too little to keep, so nothing new was submitted; see "The NVIDIA Kumo Tabular test".** Three findings of 28 December matter most. About 170 variants and six new literature reviews have not produced a model that beats version 3 in our own tests (see "How each ranker works, and where it fails"). A public notebook now shows how scores near 0.80 are made: by rebuilding outcomes from the leaderboard itself, which its authors expect to fail in the final ranking. And the public notebooks at 0.73 to 0.74 fit their weights to public scores (see "How to read the scores above 0.75").

## The problem in four sentences

We rank breast cancer patients on ribociclib by how soon their disease will get worse, using only the first 99 days of treatment. The score is a C-index: the share of patient pairs we put in the right order, where 0.5 is a coin flip and 1.0 is perfect. Half the score comes from routine-care patients (the "registry"), half from clinical trial patients. **The training data holds only registry patients, so half the score comes from a group we have no answers for.**

## What decides this competition

1. **The trial half is where teams differ.** Teams that probed the leaderboard read about 0.66 on the registry half and 0.74 to 0.76 on the trial half. Registry cross-validation is stuck near 0.63 to 0.66 for almost everyone.
2. **A likely blind spot in the training data.** In the published trial that most resembles this one (RIBECCA), about 32% of patients had already been treated for advanced disease. Their disease worsened after a median of 8.8 months, against 21.8 months for first-line patients. The matching registry study (RIBANNA) excluded such patients. Our data fits this: only 27 of 1,146 training patients had earlier therapy for advanced disease, too few for a model to learn from well. The documented column `PTMEDSET` shows who they are. That these are the actual source studies is our assumption; the host has not said so.
3. **Simple models travel better.** In the closest published test (trained on real-world patients, tested on a trial), boosted trees won at home (0.721 against 0.710) and fell behind ridge Cox on the trial (0.660 against 0.675, with overlapping error bars). Prostate DREAM, a contest with the same kind of shift, was won by a group of penalised Cox models.
4. **The public leaderboard is mostly noise at our scale.** One score carries an error of about ±0.02. Two versions of a similar model can be compared more closely, but only by place, not by the printed score (see "Submission log").
5. **Rule compliance can decide who gets paid.** The host has ruled that masked columns must not be given a guessed meaning. Most public notebooks at 0.72 to 0.73 do exactly that.

## Flaws and anomalies, and what we do about each

| Issue | Why it matters | Our answer |
|---|---|---|
| No trial patients in training | Local scores say nothing about half the metric | A separate trial model, plus shift tests used only to reject fragile ideas |
| 60 columns are all zero in training but active in the trial | No model can learn them | Ignored, unless a documented column has a well-supported published effect |
| Trial and registry record things differently (visits, side-effect counts, scans) | A model can learn clinic habits instead of disease | Visit counts, side-effect counts and medication counts never reach the trial model |
| Registry cross-validation and leaderboard disagree | People tune for months on noise | Fixed rule: accept a registry change only above a set gain (see below) |
| De novo patients (cancer already spread at diagnosis) are a third of the data and hardest to rank, C about 0.58 | Untapped room on the registry half | Tracked as its own group in every run |
| Undated columns (`SAECOUNT`, `CTCCOUNT`, `CMCOUNT`, dose action) might count past day 99 | That would leak the outcome in training and fail on the test set | Checked: no sign of it. `SAECOUNT` has an unexplained link to shorter follow-up among censored patients (−0.27), so it stays out of the trial model |
| `HISTGRAD` = 99 means unknown | Read as a number, it wrecks the feature | Handled |
| Tumour markers, blood tests and the first scan are not identifiable in the data | They are the strongest early signals doctors use | Nothing to do; this limits everyone's score |
| 13 teams at 0.76 to 0.83 on 28 December, while the crowd stops at 0.73 | Probably a fault in the hidden trial files or a leaderboard trick, see the next section | We use neither |

## How to read the scores above 0.75

**Update, evening of 28 December: one method is now public.** The notebook [LB 0.80 by reading the leaderboard (overfit)](https://www.kaggle.com/code/ukiyois/lb-0-80-by-reading-the-leaderboard-overfit) appeared on 28 December (last run at 15:49 UTC). We have read its text and have not run it. What its authors state:

- It rebuilds 285 versions of public notebooks and uses 304 of their printed public scores. Each printed score is a measurement of the order in which the public patients progressed. A sampler works that order out and ranks the patients by it.
- It uses no outcome of a test patient and no outside data. It scored 0.80 on the public board, enough for 6th place on 28 December.
- The gain belongs to the roughly 320 public patients only. The authors expect about 0.67 on the private board, below an ordinary public notebook. That figure comes from their simulations and is not measured.
- They call blend weights solved from public scores a mild form of the same thing.

The public notebooks now at 0.73 to 0.74 do the mild form. [One of them](https://www.kaggle.com/code/areebbb/novartis-what-survives-distribution-shift-0-74) says that its solver estimates each ranking's weight from earlier public scores, that some weights are negative, and that this risks overfitting to the public patients. In their own 5-fold tests on registry patients these notebooks report 0.640 to 0.645. Ours scores 0.649 on our folds. The folds differ, so the comparison is rough, but it gives no sign that their models are better than ours.

**What follows for us.** The public rank says little here. Kaggle picks a team's two best public scores as its final submissions unless the team chooses by hand, so we must choose by hand. The explanations below were written before this notebook appeared; a fault in the hidden files is still neither shown nor ruled out.

**They probably do not come from better models.** Participants discuss two explanations: a fault in the hidden trial files, or a trick that uses feedback from the public leaderboard. Neither is proven, and the host has not commented. Its last forum reply was on 23 December. What we know:

- With 0.66 on the registry half, a total of 0.82 needs 0.98 on the trial half. The host's own study reached 0.728 at best, pooled over a registry and a trial, and included variables that are masked for us. Models using gene data reached 0.727.
- Six teams gained 0.04 to 0.07 within one to three submissions, for example from 0.71 to 0.78. Of the 877 teams at 0.71 or more that submitted again in the same two days, 99% gained 0.02 or less (topic 773131).
- Luck does not explain it. Among 4,262 equally good teams, the best would land only 0.02 to 0.04 above the crowd.
- One participant has announced a public notebook above 0.76 for 29 December and calls its source a data leak. The same person later wrote that the method needs a self-trained model and works better the more that model overfits the leaderboard (topic 773131). That sounds more like a leaderboard trick, and such a gain would probably not carry over to the private score.

What participants report having checked: no visit or history record in the hidden files is dated after day 99, and ranking trial patients by low side-effect and medication totals lowered a score from 0.71 to 0.65. Still open: records whose date was removed, and the order of rows or IDs.

**Our position: do not build on either.** The host can correct the files and rescore everyone, and it can disqualify practices it considers unfair (Section C(8)(d) of the rules). Our visit features skip records without a date, so they do not depend on that suspected fault. We have not tried to find or use a fault or a trick. Whether to change this position is a decision for the team, best taken after the host has answered.

## Should we fine-tune a big model from Google, Amazon or NVIDIA?

**No.** We have 1,146 patients, and fine-tuning hurts at this size: in the largest comparison it cut one leading model from 0.849 to 0.755 accuracy on small tables. Above about 700 training rows, these models gain almost nothing over a good classical model.

Licences also rule out the best-known names, because the sponsor must be able to use the winning solution in its business.

| Verdict | Models |
|---|---|
| Tested as an extra voter without fine-tuning, no useful gain | SurvivalPFN v0.1 (Apache-2.0), Amazon Mitra v1 and v2 (Apache-2.0), NVIDIA Kumo Tabular large (OpenMDW 1.1) |
| Not tested by us | TabICL v2 (BSD-3) |
| Not allowed: non-commercial licence | TabPFN 2.5 and later, Google TabFM, TimesFM 3.0, LimiX-2, EXAONE Tabular, MOTOR, CLMBR |
| Skip | Medical language models: masked columns take away the meaning they need |

Measured gain from the first row: at most 0.002 on either half, within noise. Our bar was 0.007 for the first two models and 0.003 for Kumo Tabular, which gained 0.0015 (see "The NVIDIA Kumo Tabular test"). Another team reports that TabICL v2 added nothing to their models (forum topic 775231), so we do not expect more from it.

## The model we built

| | Registry patients | Trial patients |
|---|---|---|
| Main model | Equal average of four different rankers: ridge Cox, pair ranker, RMST model, shallow boosted trees | The same four rankers, trained separately |
| Features | Disease, treatment history, fitness, masked codes as plain numbers, side-effect counts | The same without anything that reflects how the study records data |

**We no longer use published effects.** Version 1 did: its trial model started from hazard ratios in the literature for four documented factors. Version 2 showed that they barely change the ranking (see the submission log), and the host has not confirmed that they are allowed. The code is kept as `PriorTrialBlend`.

**Why the trial half has four rankers.** All numbers come from registry patients, on 20 folds not used before. "Held-out groups" is the average over seven kinds of patient that the model never saw in training, such as de novo patients or patients over 70. It is our closest stand-in for the trial.

| Trial model | C-index in folds | C-index on held-out groups | Rank correlation with version 2 |
|---|---|---|---|
| Version 2: 70% Cox, 30% trees | 0.6466 | 0.6250 | 1 |
| **Equal average of four (now used)** | **0.6481** | **0.6292** | 0.987 |
| Equal average of four without the masked codes | 0.6256 | 0.6008 | 0.885 |

The gain is small: better in 13 of 20 folds and 6 of 7 groups, and within noise in the folds. The one group where it was slightly worse is the one meant to resemble the trial (0.646 against 0.647). We took it because equal shares need no tuning and because it removes the published effects. It ranks patients almost like version 2, yet on the leaderboard it came out about 0.006 ahead (see the submission log).

**Why side-effect counts and dose changes stay out of the trial half.** Adding them helped the 466 training patients with at least one empty visit table (+0.006) but not the 680 with all tables filled (−0.002). Both differences are within noise. They still suggest that these columns partly describe how well a clinic keeps records, and a trial keeps complete ones.

## How each ranker works, and where it fails

All four rankers turn about 60 numbers per patient into one risk score. They differ in what they are trained to get right. The C-index column is each ranker on its own, on 20 folds (`exp12.py`).

| Ranker | How it learns | Its drawback on our data | C-index |
|---|---|---|---|
| Ridge Cox | Gives every column one weight. Each time a patient progresses, the weights move so that this patient scores higher than everyone still stable. "Ridge" pulls all weights towards zero so that a noisy column does little harm. | One fixed effect per column, for every patient and every year. It keeps all 62 columns, although many carry no signal. | 0.641 |
| Pair ranker | Takes every pair of patients where we know who progressed first, and is trained to score that patient higher. This is the competition metric itself. It also sees products of two columns. | It ranks almost like the Cox model (rank correlation 0.95), so it adds little. Early progressions take part in the most pairs and dominate the training. | 0.639 |
| RMST model | Replaces each outcome by "time without progression in the first 1, 2 and 3 years", with a correction for records that stop early. Then it fits an ordinary regression: a linear model plus random trees. | The corrected targets are noisy. It fits the training patients far better than new ones (0.731 against 0.645). | 0.645 |
| Boosted trees | Builds 300 small trees of two yes/no questions. Each tree corrects the errors of those before it. A record that stops early counts as "at least this long". | It assumes that the spread of progression times has one fixed shape. It is the ranker most sensitive to its settings. | 0.648 |
| Equal blend | Averages the four rankings. | A blend gains only when its members make different mistakes. Ours mostly agree (rank correlations 0.87 to 0.95), so the blend is only 0.001 above its best member. | 0.649 |

**All four share the same weak spots.** No ranker is good where another is bad, which is why swapping rankers changes so little.

| Where | C-index of the blend | Share of all ranking errors |
|---|---|---|
| Pairs where the first progression came in year 1 | 0.685 | 51% |
| First progression in year 2 | 0.611 | 30% |
| First progression later | 0.589 | 19% |

| Kind of patient | Patients | C-index inside the group |
|---|---|---|
| Two youngest age groups | 364 | 0.604 |
| No treatment history on record | 331 | 0.609 |
| De novo (advanced at first diagnosis) | 393 | 0.614 |
| ECOG 1 or higher | 500 | 0.634 |
| Recurrent disease | 699 | 0.655 |
| Two oldest age groups | 439 | 0.660 |

Three more measurements say what kind of problem this is:

- **The clues fade with time.** One standard deviation of risk score multiplies the hazard by 2.04 in year 1 and by 1.47 afterwards. What we know at day 99 says a lot about the next year and much less about later years.
- **The model is short of patients, not of flexibility.** With 229 training patients the blend scores 0.618, with 458 0.633, with 688 0.641 and with 917 0.647. The curve is still rising. Each ranker fits its training patients 0.04 to 0.09 better than new ones.
- **Nothing obvious is left in the columns we use.** After the blend's score, no missing-value flag and no curved effect of any column predicts progression beyond what chance produces (43 columns tested, one at p = 0.03).

**What we tried against these weak spots (28 December).** About 100 variants, `exp13.py` to `exp22.py`, on the same 20 folds. A variant needed +0.003 on the blend to earn a confirmation run, and a group of new columns +0.005. Each idea came from the measurements above or from the six literature reviews in [the research report](reports/Survival%20model%20drawbacks%20and%20fixes.md).

| Idea | Why it might help | Change in the blend's C-index |
|---|---|---|
| A second model only for patients still stable after one year | Late progressions are ranked worst | −0.013 inside that group, worse in 18 of 20 folds |
| A separate model for each weak group | A group may follow its own rules | −0.001 to −0.010 inside each group |
| Rankers whose effects may change with time (period hazard trees, horizon classifiers) | The clues fade with time | −0.001 to +0.001 as a fifth voter |
| Cox with each progression weighted the way the C-index counts it | Trains on what is scored | 0.000 |
| RMST with other horizons (3 years only, 2 and 3, 1 to 4) | The first year may count too much | 0.000 |
| Fourteen more rankers as a fifth voter: CatBoost and XGBoost Cox trees, other AFT shapes, forests, elastic net, trees trained on pairs and others | More different opinions | −0.001 to +0.002 |
| Trees trained on pairs in place of the pair ranker | A pair ranker that differs more from Cox | +0.002, better in 16 of 20 folds |
| Five fits on 80% of the patients, averaged | The model is short of patients | −0.002 to +0.001 |
| Five random seeds, averaged | The same | 0.000; the seed moves the blend by only 0.0003 |
| All 18 rankings with equal votes | No picking at all | +0.001 |
| 29 more columns from the earlier-medicines table | History is the strongest group | 0.000 |
| Weak column groups with a much stronger penalty instead of leaving them out | Keep a little of their signal | −0.007 to +0.002 for the single model |
| Yes/no columns left unscaled in the Cox model | Rare flags are stretched by scaling | −0.005 to 0.000 |
| Eight interactions from medical papers on young, de novo and ECOG 1+ patients | Evidence aimed at the weak groups | −0.005 to 0.000 |
| Trees that may only raise risk with grade, ECOG, number of sites and earlier advanced treatment | Protection for the trial half | 0.000 in folds and on held-out groups |

**The one result that looked good did not survive a fair test.** Of about 25 swaps, the best replaced ridge Cox by a sparser linear model and the pair ranker by CatBoost AFT trees: 0.6538 against 0.6491, better in all 20 folds. That number is flattered, because the swap was picked from many on the same patients. So we repeated the picking inside each training fold and scored only patients who had no part in it (`exp17.py`, 10 folds).

| | Where the blend was picked | On patients who had no part in the picking |
|---|---|---|
| Gain over the current four | +0.006 | **+0.001** (standard error 0.004; 6 folds won, 4 lost) |

A different blend was picked in nearly every fold. The same test for the trial half, on the seven held-out patient groups, gave −0.001 (`exp18.py`). The swap may still be worth a little, but this data cannot show it, so the four rankers stay.

**The research says the same.** The reviews cover Cox penalties and fading effects, pair losses, pseudo-value targets, tree ensembles, blending, and clinical predictors in the weak groups. Their common findings:

- At about 1,000 patients, Cox, pair losses, pseudo-value models, forests and boosted trees end within about 0.01 of each other, with no steady winner.
- No published study shows that modelling fading effects raises Harrell's C, the metric used here. Published gains are on a different C-index that lets the ranking change over time.
- Our blend is already where theory puts four rankers that agree this much. A fifth must be as accurate and far more different (rank correlation 0.80 or less) to add 0.005.
- Almost nothing is published on what predicts progression inside young, de novo or ECOG 1+ patients on this kind of drug. Early progression seems driven by tumour biology that our columns do not hold.

**What this means.** The limit is the information in the columns, not the choice of model. The model trained on all 1,146 patients is probably 0.003 to 0.005 better than these fold numbers, because folds train on only 917. That holds for every team. The stopping of records is hardly predictable from the columns (C-index 0.567), so it does not distort the training much.

## What the real data shows

Data checks (`scripts/audit.py`): the files match the description, no patient appears twice, and no dated record falls after day 99.

**Cross-validation on routine-care patients.** This covers only half of the competition score.

| Model | C-index | Against plain Cox |
|---|---|---|
| Registry blend | **0.649** | +0.0095, better in 15 of 15 folds |
| Boosted trees alone | 0.649 | +0.0088, 11 of 15 |
| Trial blend of version 1, scored on registry patients | 0.645 | +0.0051, 10 of 15 |
| Plain ridge Cox | 0.640 | |

Other teams report 0.625 to 0.666 with their own folds, so we are in the normal range, not ahead.

**The published effects agree with our data.** This is the best support so far for the trial model. It does not prove that the effects hold in the trial.

| Factor | Patients | Published hazard ratio | In our training data (95% interval) |
|---|---|---|---|
| Earlier therapy for advanced disease | 27 | 1.73 | 1.90 (1.21 to 2.99) |
| Relapse within a year of adjuvant therapy | 227 | 1.57 | 1.68 (1.40 to 2.02) |
| ECOG 1 or higher | 500 | 1.49 | 1.35 (1.15 to 1.59) |
| Grade 3 | 282 | 1.28 | 1.28 (1.07 to 1.53) |

The trial model does not count earlier therapy twice: the leftover hazard ratio after the model is 1.16 (0.74 to 1.83).

**What the routine-care model relies on.** We shuffled one group of columns at a time between held-out patients and measured how far the C-index fell (10 folds, `exp11.py`).

| Group of columns | Loss when shuffled |
|---|---|
| Earlier medicines, radiation and surgery | 0.061 |
| Masked codes | 0.043 |
| The cancer itself: grade, stage, time since diagnosis, number of sites | 0.016 |
| Activity level (ECOG) | 0.010 |
| Age group and menopause | 0.009 |
| Side-effect totals and dose changes | 0.004 |
| Therapy columns (`THERAPY1` to `THERAPY5`) | −0.002 |

A large loss shows that the model uses the group. It does not show that the group makes the disease worse.

**What we tried and rejected.** More than 70 variants up to the morning of 28 December, none above the bar (0.005 for features, 0.007 for a new model type). About 100 more from the same evening are in "How each ranker works, and where it fails". The first screen used 5 folds, the confirmation 20 fresh ones. Scripts are in `research/experiments/`.

| Idea | Change in C-index |
|---|---|
| Add detailed side-effect and medication counts | −0.012 |
| Add questionnaire scores | −0.008 |
| Add vital signs | −0.004 |
| Add ECG or visit counts | +0.001 |
| Student-t survival model added to the blend | −0.001 |
| Boosting on top of a linear model, added to the blend | 0.000 |
| Extra terms for de novo patients or treatment history | −0.002 to 0.000 |
| SurvivalPFN as a fifth voter, equal share | Trial blend −0.001 (better in 7 of 20 folds), registry blend −0.001 (9 of 20) |
| SurvivalPFN at 35%, the share used in public notebooks | Trial blend −0.002 (7 of 20), registry blend −0.003 (8 of 20) |
| Amazon Mitra v1 as a fifth voter, equal share | Trial blend below +0.001 (11 of 20), registry blend below +0.001 (12 of 20) |
| Amazon Mitra v2 as a fifth voter, equal share | Trial blend +0.002 (13 of 20), registry blend below +0.001 (14 of 20) |
| SurvivalPFN and both Mitra versions together | Trial blend +0.001 (12 of 20), registry blend +0.001 (13 of 20) |
| GuanRank, the target that won ALS DREAM, as a fifth voter | Trial blend 0.000 (7 of 20) |
| Trial model with about 340 columns, as in most public notebooks | −0.010 (3 of 20), and −0.013 on patients with all tables filled |
| Trial model without the masked codes | −0.021 |
| Stronger shrinkage | +0.003 for each model on the first folds, 0.000 in the blend on fresh folds |

The stronger-shrinkage row shows why we use fresh folds: the gain came from choosing the best of several settings.

**Adapting to the hidden patients does not help either.** The host allows a notebook to learn from the features of the hidden patients (topic 771221). We tested this on the seven held-out groups, where the current trial blend averages 0.629. The model saw their features but never their outcomes.

| Adaptation | Change in C-index (standard error) | Groups won |
|---|---|---|
| Learn once more from the model's own predictions | +0.002 (0.002) | 5 of 7 |
| Resample the training data to favour similar patients | −0.003 (0.003); plain resampling alone −0.005 | 3 of 7 |
| Put every feature on the group's own scale | −0.009 (0.002) | 0 of 7 |

This agrees with the literature: five benchmarks found no reliable gain ([review 07](literature/07_domain_shift.md)).

**Every model type we tried stops at about the same level.** Eight model types that work in different ways score between 0.628 and 0.649 on their own, and no mix passes 0.650. More columns make it worse. Others report the same: one team raised its cross-validation from 0.63 to 0.655 and every submission still scored 0.70; another has 0.661 and 0.71 (topics 773131 and 771706). **So 0.70 to 0.71 looks like the level of a clean model.** We are at 0.69, which is within noise of that.

**Two overlapping groups are hardest to rank** when the model is trained without them: patients with no prior drug record (0.601) and de novo patients (0.606). Patients with recurrent disease reach 0.651.

## Submission log

| Date | Version | What changed | Public score | Place |
|---|---|---|---|---|
| 27 Dec 2026 | 1 | Full model, first submission | 0.69 | 3,518 of 4,321, level with 673 others (median 0.70) |
| 27 Dec 2026 | 2 | Trial half without published effects (`--trial DataOnlyTrialBlend`) | 0.69 | 3,620 of 4,511 the next morning |
| 28 Dec 2026 | 3 | Trial half: equal blend of four, no published effects (now the default) | 0.69 | 3,132 of 4,519, near the top of the 710 teams at 0.69 |
| 28 Dec 2026 | 4 | Trial half with the RMST model and boosted trees only (`--trial RmstTreesTrialBlend`) | 0.69 | 3,135 of 4,522, so not better than version 3 |
| 29 Dec 2026 | 5 | Both halves: the four rankers on every column group except visit counts (`--registry WideBlend --trial WideBlend`) | 0.69 | 3,241 of 4,671, so not better than version 3 |
| 29 Dec 2026 | 6 | Measurement only: every registry patient gets the same value, trial half as version 3 (`--registry ConstantRisk`) | 0.62 | Not a candidate |
| 29 Dec 2026 | 7 | Trial half: panel blend after a public recipe (`--trial PanelBlend`), registry half as version 3 | 0.69 | Place unchanged, so not better than version 3 |
| 30 Dec 2026 | 8 | Trial half: closer copy of the public recipe (`--trial RecipeBlend`), registry half as version 3 | 0.70 | 2,963 of 4,954; passed 388 teams that submitted nothing new |
| 30 Dec 2026 | 9 | Both halves: the same recipe (`--registry RecipeBlend --trial RecipeBlend`) | **0.71** | 2,056 of 4,955; passed 906 more |
| 30 Dec 2026 | 10 | Measurement: each half is the compact blend or the recipe, chosen by a count on the test rows (`--registry ShiftCheckedRegistry --trial FlagCheckedTrial`) | 0.70 | Place unchanged (our best stays version 9) |
| 31 Dec 2026 | 11 | Measurement, the spare of the plan: registry as version 9; trial half is the compact blend or the recipe, by the flag share (`--registry RecipeBlend --trial FlagCheckedTrial`) | 0.71 | Unchanged: the same file as version 9 |
| 31 Dec 2026 | 12 | Registry as version 9; trial half is half compact blend, half recipe (`--trial HedgedTrial`) | **0.71** | 1,985 of 5,218; passed 181 more (about 0.7081) |
| 31 Dec 2026 | 13 | Registry as version 9; trial recipe with a lift of 0.5 SD for patients treated before for advanced disease (`--trial LiftedRecipe`) | 0.70 | Unchanged; below version 9 |
| 1 Jan 2027 | 14 | Final candidate. Registry: three quarters compact blend, one quarter recipe, or half and half if the hidden patients look different (`--registry CheckedRegistry`). Trial: half compact blend, half recipe (`--trial HedgedTrial`) | 0.70 | 2,016 of 5,297, not moved by it; below version 12 |
| 1 Jan 2027 | 15 | Final candidate. Registry: three quarters compact blend, one quarter recipe (`--registry LeanRegistry`). Trial: compact blend with a lift of 0.1 SD (`--trial LiftedTrial`) | 0.70 | Unchanged; below version 12 |

**Read the place, not only the score.** Kaggle ranks by the unrounded score (topic 772003). Teams that submit nothing new keep their score, so passing them means that ours rose. `research/experiments/exp10.py` turns our place into an estimate:

| Version | Estimated score before rounding | Idle teams passed |
|---|---|---|
| 1 | 0.6875 | |
| 2 | 0.6886 | 53 |
| 3 | 0.6949 | 492 |
| 4 | not above 0.6949 | 0 |
| 5 | between 0.685 and 0.6949 | 0 |
| 7 | between 0.685 and 0.6949 | 0 |
| 8 | 0.6993 | 388 |
| 9 | 0.7066 | 906 |
| 12 | 0.7081 | 181 |
| 13 | between 0.695 and 0.705 | 0 |
| 14 | between 0.695 and 0.705 | 0 |
| 15 | between 0.695 and 0.705 | 0 |

**Reading version 3.** Only the trial half changed, so the gain of 0.006 means about 0.013 in the C-index of the trial patients. Between two models this alike, luck moves the total score by about 0.003 (one standard deviation, from resampling registry patients in groups of 121, our estimate of the public trial patients). The gain is about twice that and agrees with our own tests, which also favoured version 3. That is a good sign, not proof. The leaderboard shows only our best score, so a worse version would leave our place unchanged.

**Reading version 4.** It did not beat version 3: we passed none of the teams that submitted nothing new. The leaderboard does not show how far below it is. The new mix had led our own tests only by a margin within noise, so this is no surprise. Version 3 stays the default.

**Reading versions 8 and 9: the leaderboard and our folds disagree.** Only one half changed at a time, so each step can be read on its own.

| Step | Change in the total score | Same change in that half's C-index | What our folds predict for registry patients |
|---|---|---|---|
| Version 3 to 8: recipe for trial patients | +0.0044 | +0.009 on about 121 public trial patients | no trial patients to test on |
| Version 8 to 9: recipe for registry patients | +0.0073 | +0.015 on about 201 public registry patients | −0.016 (standard error 0.004) |

With these readings version 9 scores about 0.75 on the public trial patients and 0.665 on the public registry patients. Each number is uncertain by about 0.01.

Could luck explain the registry step? We drew 201 training patients at random 4,000 times and scored both rankings on each draw (`exp27.py`). The recipe came out 0.0165 behind on average, with a spread of 0.0154 (one SD). A gain of +0.015 or more appeared in 2.3% of the draws. So either the 201 public registry patients are a lucky draw of about 1 in 45, or the hidden registry patients differ from the training patients in a way that favours wide models. The trial step is only 0.4 SD of its own noise and proves little.

Other teams report the same on the same public patients, so their reports are not independent evidence: "a better local score went with a worse public score every time" (topic 774418), and a blend of five narrow models that loses in folds (0.642 against 0.658) but gains on the board (0.68 to 0.71, topic 774273).

What we ruled out with our own data on 30 December:

| Possible reason | Test | Result |
|---|---|---|
| The board counts mostly early events | Score the cached fold predictions on events up to 3, 6, 12, 24, 36 months only (`exp26.py`) | The recipe is behind at every horizon, by 0.017 to 0.027 |
| The recipe wins in some patient group | C-index inside eight groups (`exp26.py`) | Behind in all eight, including patients with all visit tables filled |
| The recipe gains more from the extra 229 training patients it gets on Kaggle | Fit on 458, 688 and 917 patients (`exp28.py`) | It gains a little more per doubling (0.020 against 0.014), which closes 0.003 of the gap of 0.016 |
| The file order or the patient ID carries information | Rank correlation with outcome and follow-up (`exp27.py`) | None (all below 0.01) |
| The same patient appears twice | Exact matches on dates, height and weight (`exp27.py`) | None |
| A model for the trial should learn only from early events | Cut the training outcomes at 6, 12 and 24 months (`exp29.py`) | Worse: −0.016, −0.005 and −0.001 for the blend |

A side result of `exp26.py`: every model ranks early events better. Version 3 scores 0.715 on events in the first 3 months after day 99, 0.686 up to one year and 0.649 over all follow-up. A study with shorter follow-up therefore shows a higher C-index for the same model. This may be part of why the trial half scores 0.74.

**What this means for the final picks.** The two explanations lead to opposite choices for the registry half, and the public board cannot separate them, because every submission is scored on the same 201 patients. Kaggle counts the better of our two final picks. So the picks should differ in the registry half: one with the compact model that wins in our folds, one with the recipe that wins on the board. Both should share the same trial half.

**Reading version 10: two facts about the hidden patients, one of them still open.** Version 10 chooses in each half between two models whose scores we know. The registry half uses the recipe only if a classifier can tell the hidden registry patients from our training patients (cross-validated AUC of 0.54 or more, `validation.shift_auc`). The trial half uses the recipe only if 15% to 45% of the trial patients carry the documented flag for earlier treatment of advanced disease.

| Registry check | Trial check | Score this gives | Prints as |
|---|---|---|---|
| Patients look like ours | Flag share as expected | 0.6993 (version 8) | 0.70 |
| Patients look different | Flag share not as expected | 0.7022 (version 3 plus the registry step) | 0.70 |
| Patients look like ours | Flag share not as expected | 0.6949 (version 3) | 0.69 |
| Patients look different | Flag share as expected | 0.7066 (version 9) | 0.71 |

It printed 0.70. So either both checks came out as expected (row 1) or both came out the other way (row 2). I had not seen that these two rows round to the same number; the leaderboard place cannot separate them either, because it only moves when we beat our best. Row 1 is much more likely: it needs no surprise, row 2 needs two. One more submission settles it, and it is the spare of the plan: the recipe for registry patients (as in version 9) with the trial half of version 10. It prints 0.71 if the flag share is as expected, which means row 1, and 0.70 if it is not, which means row 2. It needs no submission that gives a whole group one value.

**How versions 11 to 13 will be read (written on 31 December, before they were submitted).** The planned run of the night did not start, so the three go in today. Version 9 is the reference in all three (0.7066 before rounding). Only the trial half changes.

| Version | Trial half | One standard error of luck |
|---|---|---|
| 11 | Compact blend or recipe, by the flag share (`FlagCheckedTrial`). A measurement: 0.71 means the share is between 15% and 45%, 0.70 means it is not | None, both outcomes are known scores |
| 12 | Half compact blend, half recipe (`HedgedTrial`) | 0.0058 |
| 13 | Recipe with the lift of 0.5 SD (`LiftedRecipe`). Only if version 11 prints 0.71 | 0.0043 |

Kaggle shows two decimals, and our place moves only when we beat our best. So the three levels of the plan are read like this:

| What we see | Level | What the leaderboard-following candidate does |
|---|---|---|
| Our place rises and the estimated gain is 1 standard error or more | Up | Takes the change |
| Our place rises by less, or the score prints 0.71 and the place stays | In between | Version 12: the half-and-half blend. Version 13: half the lift |
| The score prints 0.70 | Down. The loss is 0.002 to 0.012, mostly more than 1 standard error | Keeps the trial half of version 9 |

The plan says that "in between" means the half-and-half average. For version 12 I read that as the half-and-half blend itself: our folds favour the compact blend, the leaderboard favours the recipe, and a test that cannot separate the middle from one end is no reason to leave the middle. If version 11 prints 0.70, the lift cannot apply and version 13 is not submitted; the evidence-only candidate goes in its place.

**Reading versions 11 to 13 (31 December).** All three ran on Kaggle without errors and gave the same file as on this computer.

- **Version 11 printed 0.71: the flag share is as expected.** Between 15% and 45% of the hidden trial patients carry the flag for earlier treatment of advanced disease; the published trial has 29%. With version 10 this also settles the registry question: a classifier cannot tell the hidden registry patients from our training patients (AUC below 0.54). So a visible difference between the two groups does not explain why the recipe does better on the public registry patients. That leaves luck, or a difference the columns do not show.
- **Version 12 is our new best: about 0.7081, up 0.0015.** We passed 181 teams that submitted nothing new. One standard error of luck for this change is 0.0058, so the gain is a quarter of one: "in between". By the rule the trial half becomes the half-and-half blend. Our folds can live with that: there it costs 0.0025 against the compact blend, where the recipe costs 0.015.
- **Version 13 printed 0.70: the lift hurt.** Adding 0.5 SD to the scores of pretreated patients lowered the score by 0.002 to 0.012. One standard error is 0.0043, so this is "down", and the leaderboard-following candidate gets no lift. I expected the opposite. Three explanations fit, and the public board cannot tell them apart: the recipe may already rank these patients high enough among trial patients; the documented setting "other" may not mean treatment for advanced disease for every patient; or it is luck on a few dozen flagged patients.

**The two final candidates.** No tries were left on 31 December, so they went in on 1 January. Both printed 0.70.

| Version | Registry half | Trial half | Our folds (registry half) | Public score |
|---|---|---|---|---|
| 3 | Compact blend | Compact blend | 0.6491 | 0.6949 |
| 9 | Recipe | Recipe | 0.6327 | 0.7066 |
| 12 | Recipe | Half compact, half recipe | 0.6327 | 0.7081 |
| 14 | Three quarters compact, one quarter recipe; half and half if the hidden patients look different (`CheckedRegistry`) | Half compact, half recipe (`HedgedTrial`) | 0.6492 | 0.695 to 0.705 (expected about 0.70) |
| 15 | Three quarters compact, one quarter recipe (`LeanRegistry`) | Compact blend with a lift of 0.1 SD (`LiftedTrial`) | 0.6492 | 0.695 to 0.705 (expected 0.69 or 0.70) |

**Reading versions 14 and 15 (1 January).** Both ran on Kaggle without errors and gave the same file as on this computer. Both printed 0.70, as expected, and neither beat version 12. Kaggle shows two decimals and our place moves only when we beat our best, so all we know of each is that it lies between 0.695 and 0.705. Our place is 2,016 of 5,297. It was 1,985 of 5,218 the day before: no team that submitted nothing new passed us, so the slip comes from teams that improved or joined.

- **Versions 14 and 15 share the registry half.** By the reading of versions 10 and 11 the hidden registry patients look like ours, so the check in version 14 chooses the three-quarter blend.
- **Version 14 is 0.003 to 0.013 below version 12 on the public board.** The two share the trial half, so the difference is the registry half alone. With the compact blend there, the score would be about 0.7008: version 3 plus the two trial steps (0.0044 and 0.0015). The quarter of the recipe therefore kept less than 0.0042 of the recipe's public registry gain of 0.0073, and possibly none of it. A quarter share should do about that. In our folds the order is the other way round: this registry half leads the recipe by 0.0165 in the C-index, which is 0.008 in the total score.
- **Version 15 is at or just above version 3 on the public board.** Version 3 printed 0.69 at about 0.6949; version 15 printed 0.70, so it is at 0.695 or more. It differs from version 3 in two places, the quarter of the recipe for registry patients and the lift of 0.1 SD for trial patients, and one score cannot separate them. Together they added between almost nothing (0.0001) and 0.010. Taken with version 14, the small lift cost less than 0.004, if it cost anything.
- **The board cannot rank versions 14 and 15 against each other.** Both print 0.70. From the known steps version 14 should lead by about 0.006, minus whatever the small lift adds.
- **The picks below are unchanged.** Both results are the ones written down as expected before the submissions, so they are no reason to change the picks.
- **The approved list of submissions is finished.** Six went in (versions 10 to 15); the age test was dropped after `exp36.py`. Any further submission needs a new yes.

**The final picks, settled on 1 January 2027: versions 14 and 12.** Both are scored and complete on Kaggle. They are not ticked yet. That is done by hand on the competition's submissions page, by the account owner, before 18 March.

| Pick | Version | Registry half | Trial half | Public score | How to find it on the submissions page |
|---|---|---|---|---|---|
| 1 | 14 | Three quarters compact blend, one quarter recipe | Half compact blend, half recipe | 0.70 (0.695 to 0.705) | Description starts "v14:"; submitted 1 Jan 2027, 00:05 UTC; ref 60790893; version 14 of our notebook |
| 2 | 12 | Recipe | Half compact blend, half recipe | 0.71 (about 0.7081) | Description starts "v12:"; submitted 31 Dec 2026, 14:10 UTC; ref 60773700; version 12 of our notebook |

Several rows on that page show 0.70 or 0.71, so go by the description, not by the score.

- **Pick 1: version 14.** Its registry half is the one our folds prefer, with a quarter of the recipe that costs nothing there.
- **Pick 2: version 12,** the best public score. Its registry half is the recipe that the board prefers.
- **The two differ only in the registry half.** That is where our folds and the board disagree most (0.008 in the score either way). Both use the half-and-half trial blend: it has the best public score of the three trial halves and loses little in our folds.
- **Kaggle counts the better of the two, so both readings are covered.** If our folds hold for the hidden registry patients, version 14 should end about 0.008 ahead. If the public board holds, version 12 should end ahead, as it does there by 0.003 to 0.013. The final ranking uses about 373 registry patients and 225 trial patients that the public board does not use.
- **Both picks can be rebuilt from the repository.** `python scripts/build_notebook.py --registry CheckedRegistry --trial HedgedTrial` gives the notebook of version 14 byte for byte (code as of commit `6aa69e7`). `--registry RecipeBlend --trial HedgedTrial` gives the notebook of version 12 plus two classes that were added afterwards and that version 12 does not use. Kaggle keeps the exact notebooks as versions 14 and 12 of our private notebook.
- **Rules check of the two picks.** Masked columns enter only as numbered codes. Neither pick uses outside data or published effects. The recipe is our own code, written from the description of a public notebook. No blend weight, threshold or seed was fitted to public scores; the public board was used only to choose between whole models, and for versions 10 to 15 by rules written down beforehand. Version 14 reads one summary of the hidden rows, whether a classifier can tell them from the training rows, to choose its registry blend. The host has called unsupervised use of test features generally acceptable (topic 771221).
- **What would reopen the choice.** A host ruling that touches either pick, or new information that allows a better model. Until then the model stays as it is.
- **Version 15 is the reserve.** The plan named it the evidence-only pick. Its trial half is the compact blend, which scored 0.006 lower than the half-and-half blend on the board, and its small lift now has version 13 against it.
- **If we tick nothing, Kaggle takes our two best public scores.** Today those are versions 12 and 9 or 11, which share the registry half and so cover only one reading.

**The second literature round (1 January): nine reviews, four checks, and no idea that passed the bar.** After the NVIDIA test failed, nine new reviews looked for levers that the first ten reviews and about 180 tests had not covered. The strongest idea of each review was then tested on our data, with the bar written into the script and committed before the result existed. The digest to read is [Levers beyond the model ceiling](reports/Levers%20beyond%20the%20model%20ceiling.md). The notes, with every claim marked as read in full, abstract only or estimated, are in `research/research_notes/Levers beyond the model ceiling/`.

| Review | What it found | Honest expected gain in C-index |
|---|---|---|
| How much this data can tell | Published models that predict progression from clinical data alone reach 0.58 to 0.65 on patients they were not built on. The strong early signals (tumour DNA in blood, scans, laboratory values) are not in our files. The reviewer is about 80% sure that registry patients cannot be ranked above 0.68 with these columns | +0.01 to +0.02 at the very most |
| Different model families | Six benchmarks from 2024 to 2026 end level with Cox on data this small. A new voter would have to agree with our blend at 0.80 or less to add 0.005; the two most different voters we have agree at 0.87 | Zero; about 1 chance in 10 of +0.005 |
| Tricks that won past survival contests | 27 techniques found, 13 already tested here. The one that every top team of the closest contest used, a two-part score, is tested below | Zero; about 1 chance in 4 that anything passes +0.003 |
| Vital signs, weight, ECG | Weight loss over three months is the only candidate with outside evidence, mostly for death in other cancers. Body mass index, the ECG interval QTcF and blood pressure have evidence of no effect | Zero to +0.005 |
| Questionnaires and ECOG | The best single questionnaire scale ranks progression at 0.55 on its own. Published gains exist for survival, not for progression | Zero to +0.005 |
| Adverse events and dose changes | An early dose reduction is neutral in trials and mildly bad in routine care, so it does not carry over. Trials record laboratory side effects several times more often than the registry | Leaving them out of the trial half costs 0 to 0.005 |
| Robustness to the change of population | No reweighting, invariance or worst-group method has verified evidence of a gain at about 1,000 patients; three have verified losses | Probably zero |
| Using the unlabeled trial rows | Published gains come from removing a shift in level between studies. Our score is computed inside each study, so that shift does not count | Zero to +0.003 |
| Contest strategy for a top-10 goal | See the next section | It changes the odds, not the model |

The checks on our data, on the usual 20 folds and 7 held-out groups:

| Check | Bar fixed beforehand | Result |
|---|---|---|
| Every column screened on its own for signal the blend misses (`exp40.py`, details in the next section) | The largest of 692 signals must pass the chance line of 3.72 | The largest is 2.63. Nothing |
| Six feature ideas added to the compact blend (`exp41.py`): weight change from day 1 to day 85 with a cachexia flag, heart rate on fixed days, timing of earlier (neo)adjuvant drug therapy, one composite of the five questionnaire scores, a steadier ECOG, any serious adverse event | +0.003, 2 standard errors, held-out groups not worse, then a repeat on fresh folds | The best is weight change at +0.0007 (standard error 0.0005). The other five lie between −0.0014 and +0.0002, all six together −0.0013. None kept |
| A separate model for "who progresses first", the core of the winning two-part scores (`exp42.py`) | It must beat the blend by 0.01 on pairs where both patients progressed | It is 0.010 to 0.022 worse there. Stopped |
| NVIDIA Kumo Tabular as a fifth voter (`exp37.py`, `exp38.py`, details below) | +0.003, 2 standard errors, 0.001 above a control | +0.0015 (standard error 0.0014). Not kept |

- **None of these ideas passed, but that is not proof that no better model exists.** The expected gain of every idea was zero to 0.005. In our tests the NVIDIA model gave the most, +0.0015, and the rest came out under 0.001. One review puts the remaining room at up to +0.01 to +0.02. Our learning curve also still rises by 0.014 per doubling of training patients (`exp28.py`), so part of the limit is the number of patients and not only the columns.
- **The blend knows "who progresses" far better than "who progresses first".** It ranks pairs in which only one patient progressed at 0.69, and pairs in which both progressed at 0.59 (`exp42.py`). The order among patients who all progress is close to unpredictable from these columns.
- **Weight loss and a faster resting heart rate do point the way the literature says,** towards earlier progression (z of about 1.8 to 1.9 against what the blend leaves unexplained). The effect is real but too small to move the ranking.
- **The timing of earlier treatment could only be built for any drug.** The published "endocrine resistance" category needs the drug class, and that column is a numbered code we may not decode.

**Neural networks and learning more per patient (1 January, evening): still nothing over the bar.** Small neural networks were the one model family never tried here. A participant had reported 0.654 to 0.656 in cross-validation for one (topic 775524). Two more ideas aimed at getting more out of the same patients, because the learning curve still rises. The bar was the usual one, committed before each run: +0.003 on the 20 folds, 2 standard errors, held-out groups not worse. The compact blend scores 0.6491.

| Idea (`exp43.py`, `exp44.py`) | Alone | Change in the blend (standard error) | Folds won | Held-out groups | Kept |
|---|---|---|---|---|---|
| Straight line plus a small network, Cox loss | 0.6394 | −0.0011 (0.0006) | 7 of 20 | −0.0022 | No |
| Network trained on patient pairs | 0.6437 | −0.0002 (0.0004) | 8 of 20 | −0.0012 | No |
| Eight networks that share most weights | 0.6408 | −0.0003 (0.0004) | 10 of 20 | −0.0007 | No |
| The three networks averaged | 0.6438 | −0.0006 (0.0005) | 7 of 20 | −0.0012 | No |
| One linear model for six versions of the outcome, as a fifth voter | 0.6456 | +0.0003 (0.0003) | 11 of 20 | +0.0001 | No |
| The same in place of ridge Cox (0.6405 alone) | | +0.0013 (0.0008) | 11 of 20 | +0.0018 | No |
| All four rankers refitted without the 5% of patients the blend explains worst | | −0.0020 (0.0022) | 8 of 20 | −0.0114 | No |
| All small gains stacked: that linear model, pair ranker, RMST, boosted trees, networks and NVIDIA Kumo, equal votes | | +0.0016 (0.0008) | 13 of 20 | +0.0021 | No |

- **Networks rank like our blend, only a little worse.** Their agreement with it is 0.95 to 0.96, so they bring no second opinion. A fourth network on the recipe's columns reached only 0.62 in the pilot and was left out. They do best after 50 to 75 training steps; longer training overfits.
- **The stacked blend is probably a little better, and we cannot prove it.** With patients redrawn 300 times, its gain is +0.0013 with a standard error of 0.0012, above zero in 86% of the draws. It agrees with the compact blend at 0.995. On the whole score it would be worth about +0.001, too little to show on the public board.
- **Our folds cannot resolve gains much below 0.003.** With 606 progressions, luck in which patients we have is about as large as the gains still on offer.
- **How the pilot was handled.** The first network pilot picked the shortest training it was offered, so the range was widened. The blend run that had started with the old settings was stopped before it printed any result.

**What a top-10 finish would take: being different, not being slightly better (1 January).** The goal set on 1 January is a place in the top 10 of about 5,300 teams. Two measurements on our own data and one simulation say what that needs.

*1. How far luck separates two honest models* (`exp39.py`). From cached out-of-fold predictions, 373 training patients were drawn 300 times per seed, the size of the registry half of the final ranking. Each model was scored against the compact blend on the same draw.

| Model, against the compact blend | Rank correlation | Mean difference | Spread (SD) of the difference on 373 patients |
|---|---|---|---|
| A quarter recipe (registry half of version 14) | 0.99 | 0.000 | 0.003 |
| Compact blend with 50% Kumo | 0.99 | +0.002 | 0.003 |
| Half recipe | 0.96 | −0.003 | 0.006 |
| Kumo alone | 0.95 | −0.001 | 0.006 |
| All-columns blend (version 5) | 0.91 | −0.010 | 0.008 |
| Recipe (registry half of version 12) | 0.84 | −0.016 | 0.010 |

The spread follows one rule: about 0.026 × √(1 − rank correlation), or 0.032 once corrected for drawing 373 out of only 1,146. A single score on 373 patients has a spread of 0.016. Carried over to the whole score (373 registry and about 225 trial patients, half each; the trial part is assumed to follow the same rule), an entry that agrees with the field's typical model at 0.95 ends within about ±0.006 of it, at 0.80 within ±0.012, at 0.60 within ±0.017.

*2. What that means for the top 10* (`research/sims/top_k_chance.py`, no competition data). Every entry's final score is "the typical honest score plus its own deviation". The luck of the final patients moves everyone together, so only the deviations decide the order. The field below is an assumption: 3,000 teams with alike models, 1,600 with looser ones that cost them 0.004 on average, and 350 leaderboard readers who lose 0.04. Three other fields gave the same pattern.

| Our two final picks | Chance of top 10 | Top 100 | Top 500 |
|---|---|---|---|
| Two picks like everyone's | 0.00% | 0.4% | 8% |
| The same, with the model improved by 0.003 | 0.01% | 1.8% | 19% |
| One alike, one different (agreement 0.80, costs 0.003) | 0.7% | 5% | 21% |
| Two different ones (agreement 0.80, cost 0.003 each) | 1.4% | 10% | 28% |
| Two very different ones (agreement 0.60, cost 0.008 each) | 4% | 14% | 28% |
| Two very different ones that cost nothing | 12% | 30% | 50% |

Across the four fields the last row ranges from 7% to 21% and the first from 0.00% to 0.04%. In this field the tenth place lies about 0.026 above the typical honest score.

- **A slightly better model does not reach the top 10.** A gain of 0.003, twice what the NVIDIA model offered, leaves the chance at about 1 in 10,000.
- **Only picks that differ from the field have a measurable chance,** and the chance depends on how little the difference costs. They also make a poor finish more likely. That is the price.
- **The better of two picks counts, so two different picks are worth more than two alike ones.** If both are equally good, the gain is about 0.4 times the spread of their difference.

| Pair of our existing submissions | Agreement, registry half | Agreement, trial half | Gain from "better of two" if equally good |
|---|---|---|---|
| Versions 12 and 14 (the settled picks) | 0.91 | 1.00 | +0.002 |
| Versions 9 or 11 and 15 | 0.91 | 0.83 | +0.004 |
| Versions 3 and 9 or 11 (compact in both halves, recipe in both halves) | 0.84 | 0.83 | +0.004 |

The trial-half agreement is measured on registry patients, the only ones with outcomes. This table alone is not a reason to change the picks: the pairs are not equally good in our folds, where the recipe is 0.016 behind on registry patients. It shows what the choice is worth.

*3. No single column is left* (`exp40.py`). Earlier tests added whole groups of columns and lost. A group can hide one good column, so every one of the 627 columns was screened on its own against what the compact blend leaves unexplained, 692 tests with "value missing" included. The host has said that some strong clinical signals are in the data under masked names (topic 769664), which made this worth a direct look.

| | |
|---|---|
| Largest signal found (|z|) | 2.63 |
| Largest signal expected by chance alone, median and 95% line | 2.95 and 3.72 |
| Tests with |z| above 2: found, and expected by chance | 25 and 31.5 |

Nothing stands out, in the questionnaire scores (largest 1.3) or anywhere else. Whatever the masked columns hold, on registry patients it adds nothing that our blend does not already use.

*4. Which two of our submissions to pick* (`research/sims/pick_pairs.py`, no competition data). A submission is a registry half and a trial half, and what we know about the two differs.

- **Registry halves can be tested.** Our folds (1,146 patients) put the recipe 0.016 behind the compact blend. The public board (about 201 patients) puts it 0.015 ahead. Weighted by sample size, the recipe is expected to be 0.012 behind, with a standard deviation of 0.007. That is about 0.006 on the whole score. The chance that it is truly the better half is about 4%; the chance that it wins on the 373 final patients is about 20%.
- **Trial halves cannot be tested.** The only evidence is the public board on about 121 patients: the recipe is 0.009 ahead of the compact blend, with a standard error of 0.023.

The simulation draws the true gaps from these beliefs, adds the luck of the final patients, and gives the expected final score of the better of two picks. All figures are relative to version 3 alone.

| Pair | What the second pick insures against | Main case | If mixing two trial models gives no bonus | If the public board is right about registry patients | Spread between the two |
|---|---|---|---|---|---|
| 8 and 15 (3 and 8 is the same within 0.0001) | The trial half: recipe or compact blend | +0.0049 | +0.0049 | +0.0049 | 0.011 |
| 8 and 14 | The trial half: recipe or half and half | +0.0046 | +0.0033 | +0.0046 | 0.006 |
| 12 and 14 (settled on 1 January) | The registry half: recipe or mostly compact | +0.0037 | +0.0012 | +0.0118 | 0.006 |
| 9 and 12 (what Kaggle takes if nothing is ticked; version 11 may stand in for 9) | Nothing in the registry half: both use the recipe | −0.0014 | −0.0027 | +0.0118 | 0.005 |

"Main case" combines folds and public board for the registry half, lets true gaps between trial halves be about 0.015, and assumes that a half-and-half mix of two trial models is 0.005 above the midpoint of its parts, as it is on registry patients. Version 8 is the compact blend for registry patients and the recipe for trial patients (public score 0.699).

- **Ticking by hand matters most.** Kaggle's default, our two best public scores, is expected to end about 0.005 below the settled pair, because both use the registry half that our folds rate lower.
- **The settled pair insures the half we can test and shares the half nobody can test.** A pair that keeps the compact registry half in both picks and splits the trial half is expected to end 0.001 to 0.004 higher. It loses about 0.007 in the less likely case that the public board is right about registry patients.
- **The same pair has about twice the spread,** which is what a top-10 or top-100 place needs. Both of its picks have lower public scores (0.699 and 0.70) than version 12 (0.708).
- **These gaps are small and rest on assumptions about trial patients that cannot be checked.** Whether to change the picks is a decision for the team, not a finding.

**The NVIDIA Kumo Tabular test (1 January): not kept, nothing submitted.** The plan of 1 January was to add NVIDIA's pretrained table model as a fifth voter if it passed a bar fixed beforehand. It did not pass, so versions 16 to 20 were not built or submitted, and the final picks stay versions 14 and 12.

What was done:

- **The model was fetched inside Kaggle, not to this computer.** A private notebook with internet (`day-99-kumo-files`) got the package `structured-data-models` 0.4.0 from PyPI (Apache-2.0) and the weights from Hugging Face `nvidia/Kumo-Tabular` (OpenMDW 1.1). It used the large size: 214 million parameters, 855 MB. The hashes of the wheel and the weights are pinned in `research/experiments/exp37_kaggle.py`.
- **The fold test ran offline on Kaggle's T4 GPU** (`exp37.py`, private notebook `day-99-kumo-fold-test`), on the same 20 folds and 7 held-out groups as every earlier test. All 54 splits took 15 minutes.
- **The settings were fixed beforehand and not tuned.** They follow a public report (forum topic 775231): three questions ("progressed by day 365, 730, 1,095?"), patients who left before that day skipped for that question, 8 estimators, 3 runs, no fine-tuning. The risk is the mean of the nine answers.
- **The control** is extra trees asked the same three questions on the same columns (`exp38.py`). It shows what any reasonable extra voter adds.
- **The bar was committed before the fold results existed** (commit `0f5aa94`).

Result on the compact blend for registry patients, which scores 0.6491 alone:

| Added voter | Share | Gain in 20 folds | Standard error | Folds won | Gain in 7 held-out groups | Groups won |
|---|---|---|---|---|---|---|
| Kumo Tabular | 25% | +0.0013 | 0.0007 | 16 | +0.0018 | 5 |
| Kumo Tabular | 50% | +0.0015 | 0.0014 | 14 | +0.0013 | 5 |
| Control (extra trees) | 25% | +0.0006 | 0.0008 | 13 | +0.0013 | 5 |
| Control (extra trees) | 50% | +0.0006 | 0.0016 | 12 | +0.0008 | 3 |

| The bar, at the better share (50%) | Needed | Measured | Met |
|---|---|---|---|
| Gain in the folds | at least 0.003 | 0.0015 | No |
| Gain against its standard error | at least 2 | 1.1 | No |
| Held-out groups not below the blend | at least −0.001 | +0.0013 | Yes |
| Gain above the control's | at least 0.001 | 0.0009 | No |

The 25% share fails the first line as well, so the verdict does not depend on which share is tested.

How to read it:

- **The model is good, and adds almost nothing.** Alone it scores 0.6481 without any training on our side. Our four voters score 0.6388 to 0.6486 alone, and their blend 0.6491. Its ranking agrees with our blend's at a rank correlation of 0.95, so there is little new for the blend to gain from it.
- **The gain is within noise.** Drawing the patients again 300 times gives a standard error of 0.0019, and the gain is above zero in 79% of the draws. Choosing the share on one half of the patients and scoring it on the other gives +0.0011.
- **It matches the public report at the end, not at the start.** That report had 0.6459 for the model alone, 0.6462 for its nine models and 0.6509 for the half-and-half blend. Ours are 0.6481, 0.6491 and 0.6506. The folds differ, so this is a loose comparison. It looks as if every honest approach ends near 0.65 on registry patients, and our blend was already there.
- **Other starting points, recorded and not part of the bar.** On the compact blend with trial columns the gain is +0.0010 to +0.0012. On the recipe, which is weak in our folds (0.6327), Kumo adds +0.0131 and the control +0.0120: anything near 0.645 lifts it.
- **Its best showing is on the trial blend of versions 12 and 14, and it is still small.** The gain there is +0.0020 at a 25% share (standard error 0.0007) and +0.0030 at 50% (0.0018), against +0.0013 and +0.0006 for the control. That would be about 0.001 in the total score. These are registry patients ranked with trial columns, and such folds have not been able to rank trial models before (see "Reading version 7"). The public board could not read a change this small either.

Two practical notes, in case the model is picked up again:

- **Read the answer by label, never by position.** The answer has one column per class, labelled "0" and "1", and the order of the two changes from run to run. On a toy table the column labelled "1" was right in all ten runs; read by position, two runs of one question ranked our patients in opposite order (correlation −0.99). `exp37.py` keeps this probe.
- **It would fit a submission.** Ranking 920 rows from all 1,146 training patients took 31 seconds and 1.6 GB of GPU memory.

**The parts built for the plan (30 December).** All are in `src/pfs99/pipeline.py`, each written after a failing test. Versions 3 and 9 still give the same predictions as when they were submitted.

| Part | What it does | Fixed numbers |
|---|---|---|
| `Mixed` | Averages the compact blend and the recipe, each first turned into normal scores | Share of the recipe: 50% (`HedgedRegistry`, `HedgedTrial`) or 25% (`LeanRegistry`) |
| `Lifted` | Adds a fixed amount to the score of patients with the documented flag for earlier treatment of advanced disease | 0.5 SD on the recipe, 0.3 on the half-and-half blend, 0.1 on the compact blend. Applies only if 15% to 45% of the rows carry the flag |
| `Checked` | Chooses between two blends from a count on the rows to rank. It never sees an outcome | The classifier check (`validation.shift_auc`) at 0.54, or the flag share between 15% and 45% |
| `Without` | A blend that never sees the age columns | None |

None of these numbers comes from a public score. The lifts are the published log hazard ratio (0.50) minus what each score already carries. The threshold 0.54 comes from `exp32.py`.

**Fold checks of the new parts (`exp34.py` to `exp36.py`).** Registry patients, 20 folds and 7 held-out groups.

| Share of the recipe in the blend | 20 folds | Against the compact blend | Held-out groups |
|---|---|---|---|
| 0% (compact blend) | 0.6491 | | 0.6313 |
| 25% | 0.6492 | +0.0001 (SE 0.0012) | 0.6318 |
| 50% | 0.6459 | -0.0032 (SE 0.0023) | 0.6275 |
| 100% (recipe) | 0.6327 | -0.0164 (SE 0.0038) | 0.6056 |

- **A quarter of the recipe costs nothing in our folds, and a half costs 0.003.** So a blend that leans a little towards the leaderboard's favourite is a cheap way to cover both readings. On trial columns the numbers are nearly the same (0.6481, 0.6484, 0.6456, 0.6327).
- **The random seed hardly matters.** Over five seeds the fold score moves with an SD of 0.0006 to 0.0008, two seeds rank patients almost identically (correlation 0.998 to 0.999), and averaging five seeds gains 0.0001 to 0.0003. Averaging seeds was in the plan and is dropped.
- **The age test is dropped for the recipe.** Without the age group the recipe loses 0.0009 (SE 0.0007) and ranks patients almost as before (correlation 0.994). One standard error of luck on the 121 public trial patients is then 0.0025, so a submission could not show whether age misleads. The compact trial blend uses age more: it loses 0.0048 (SE 0.0017), correlation 0.973.
- **The lift cannot be scored here.** Only 2.4% of training patients carry the flag, so the safety catch leaves them alone; `exp30.py` tested it on resampled groups with 29%.

**More from the data on 30 December.**

- **A half-and-half registry blend is a cheap hedge.** Share of the recipe in the registry blend, over 20 folds: 0% scores 0.6491, 25% 0.6493, 50% 0.6459, 100% 0.6327. Half-and-half gives up 0.003 in our folds and should keep a good part of the recipe's gain on the board.
- **Patients treated before for advanced disease are the one group a trial can hold many more of.** `PTMEDSET` = 3 is documented only as "other". 27 training patients (2.4%) have it. Their records start a median of 3 years after first diagnosis and half end within 2 months before the study treatment, which fits therapy for advanced disease. The host has not confirmed this reading (topic 773866). Their hazard ratio is 1.85 alone, and 1.20 (compact blend) or 1.38 (recipe) is left over after the model's score, with wide intervals.
- **An offset for that group never hurt in simulation** (`exp30.py`: 600 pseudo-trials of 346 patients, 32% drawn from the 27). Adding 1 SD to their score gains +0.004 (compact) and +0.015 (recipe) with outcomes as recorded, and +0.023 and +0.038 if earlier treatment shortens their time 1.8-fold, as the published trial results suggest. The 27 patients are reused many times, so the size is uncertain; the direction is not.
- **No other documented group is clearly mis-ranked** (`exp31.py`): for 23 groups the leftover hazard ratio is between 0.88 and 1.26, none beyond 1.7 standard errors.
- **Three de novo columns suggested by the literature did not help** (`exp33.py`: surgery with and without residual disease, radiotherapy before start): −0.0015 overall, −0.003 inside de novo patients.

**Reading version 6: the two halves of version 3.** A file that gives every registry patient the same value scores exactly 0.5 on the registry half, so the trial half is 2 × score − 0.5. The method is from the public notebook [The Trial Half, Measured](https://www.kaggle.com/code/kagankoral/novartis-the-trial-half-measured). The printed 0.62 stands for 0.615 to 0.625:

| Half of version 3 | Public C-index | Our own estimate before |
|---|---|---|
| Trial patients (about 121 public) | 0.73 to 0.75 | none possible |
| Registry patients (about 201 public) | 0.64 to 0.66 | 0.649 in cross-validation |

The registry range uses our estimate of 0.6949 for the full score. The registry half agrees with cross-validation, so our folds are honest for that half.

**Reading version 7: a trial model after the public "wide panel" recipe.** The team behind that notebook measured three trial rankings on the public trial patients: a wide panel (ridge Cox, Cox-loss boosted trees, extra trees on martingale residuals, about 210 columns) at 0.73 to 0.79, their own compact model at 0.71 to 0.73, and AFT trees alone at 0.67 to 0.73. Registry folds rank these in the opposite order, so folds cannot choose a trial model. We wrote our own version of the recipe (`PanelBlend`: three learners with equal weights, 143 columns including trends over the 99 days, flags for missing values; no public code and no public weights) and submitted it for the trial half only.

Result: 0.69 and no idle team passed. The panel blend is therefore between 0 and 0.02 below version 3 on the public trial patients, not above it. Two things explain why the published gap did not appear for us. Version 3's trial half (0.73 to 0.75) already sits above that team's compact model. And our panel is not their panel: it has fewer summaries per measurement, no counts and dates of earlier therapies, equal weights, and median filling where theirs lets the trees handle gaps.

What our own data said before the submission (`exp24.py`, registry patients, 20 folds and seven held-out groups):

| Trial ranking | Folds | Held-out groups | Rank correlation with version 3 |
|---|---|---|---|
| Version 3 trial blend | 0.6481 | 0.629 | 1 |
| Panel blend (version 7) | 0.6307 | 0.605 | 0.89 |
| New learners on version 3's columns | 0.6463 | 0.627 | 0.97 |
| Average of version 3 and the panel blend | 0.6425 | 0.624 | 0.97 |

The rules were fixed in the plan before looking. The new learners on version 3's columns were not submitted, because a ranking that agrees 0.97 with version 3 cannot be told apart from it by a score with two decimals. The average of version 3 and the panel was skipped, because the panel did not beat version 3.

**A closer copy of the public recipe (`RecipeBlend`, versions 8 and 9).** Version 7 differed from the original in several ways, so we rebuilt it from its published description, in our own code: nine summaries for each of 16 repeated measurements, counts and dates of earlier treatments, a ridge penalty about ten times ours, larger sets of extra trees, and boosted trees that see gaps as gaps. The original's published weights come to 0.23, 0.30, 0.25 and 0.22 for its four parts, so our equal weights are nearly the same without using a number that may have been fitted to public scores.

| Registry folds (`exp25.py`) | Ours | Published for the original (its author's folds) |
|---|---|---|
| Whole blend | 0.6327 | 0.6335 |
| Ridge Cox part | 0.6199 | 0.6228 |
| Clinical booster part | 0.6276 | 0.6297 |
| Columns, core and clinical | 204 and 114 | 210 and 115 |

The copy is close by these numbers; we have not compared single rankings with the original. Its rank correlation is 0.83 with version 3 and 0.92 with version 7. In our folds it is 0.015 below version 3 and loses in all seven held-out groups, as the original does against compact models. Both rules set before looking were met: within 0.010 of the published result, and a correlation below 0.95 with version 3.

**A note on repeatability.** The boosted AFT trees give slightly different rankings with one processor thread than with two. The folds in `outputs/members.npz` were computed with one thread and the submissions with two, which acts like a different random seed (0.0003 on the blend, `exp20.py`). With the same setting, the code of the submitted version 3 and the current code give identical predictions for 230 held-out patients.

**Reading version 5.** It did not beat version 3: we passed none of the 3,429 teams that submitted nothing new. It printed 0.69, so it lies between 0.685 and version 3's 0.6949. The place fell from 3,135 to 3,241 only because other teams improved.

Version 5 was built as a second final pick that differs clearly from version 3, not as an improvement. It reads 342 columns and keeps the 169 that have enough different values; version 3 keeps 57 for registry patients and 51 for trial patients. What our own data says about it (`exp23.py`, the 20 folds and seven held-out groups of `exp4.py`):

| | Version 3 | Version 5 | Difference |
|---|---|---|---|
| Folds, against the registry model | 0.6491 | 0.6385 | −0.011, better in 1 of 20 folds |
| Folds, against the trial model | 0.6481 | 0.6385 | −0.010, better in 3 of 20 folds |
| Seven held-out patient groups | 0.629 | 0.608 | −0.021, better in 0 of 7 groups |
| Rank correlation with version 3 | | | 0.91 registry model, 0.89 trial model |

Others report that models with many columns score about 0.02 higher on the public board than compact ones. That did not show for ours. So nothing we can measure favours version 5: it is weaker in our folds and no better on the public patients. The public result cannot separate "0.010 worse, as in the folds" from "equal", because both fit the printed score.

**Reading version 1.** If the registry half scores as in our cross-validation (0.65), the trial half is near 0.73. Teams that probed theirs report 0.74 to 0.76. This is arithmetic from a rounded score on about 320 public patients, not a measurement, and the gap is within noise. There is no sign yet that the published effects help.

**Reading version 2.** The published effects hardly matter, because the training data already teaches the model most of what they say.

| Check | With published effects | Without |
|---|---|---|
| Public score | 0.69 | 0.69 |
| Cross-validation on registry patients, 15 folds | 0.6449 | 0.6461 |
| Average risk percentile of the 27 patients treated before for advanced disease | 77 | 74 |

The two trial models rank patients almost identically: rank correlation 0.99 on registry patients, 0.98 in a mix with 32% pretreated patients. By place, version 2 came out about 0.001 ahead, well within luck. So dropping the effects costs nothing visible.

## Plan for the first submissions

| # | Submission | What it tells us |
|---|---|---|
| 1 | Full model | Our starting point |
| 2 | Same trial half, constant for the registry half. **Only if the host allows it** (open question 3) | Trial C = 2 × score − 0.5 |
| 3 | Same registry half, trial half without published effects. **Done as version 2** | Dropping the effects costs nothing visible |
| 4+ | One change to one half at a time | Anything else cannot be read |

Rules for accepting a change:

- **Everywhere:** choose features inside the folds. One participant raised cross-validation by about 0.01 with columns of random numbers (topic 772146).
- **Registry half:** gain of at least 0.005 for a new feature group, or 0.007 for a new model type, in repeated cross-validation. Double that when picking the best of many variants.
- **Trial half:** judge a change by our own tests first, then by place. Luck alone (one standard deviation) moves the total by 0.003 to 0.004 for models as alike as versions 2 and 3, and by 0.006 for a clearly different one such as boosted trees alone. Believe a gain of three times that, and treat twice that as a hint. Every extra try makes a lucky win more likely, so keep the number of tries small.
- **Final two picks:** settled on 1 January 2027 as versions 14 and 12 (see "The final picks, settled on 1 January 2027"). The first rule, version 3 plus one clearly different model, was replaced when versions 8 and 9 showed that our folds and the board disagree on the registry half. Tick them by hand; otherwise Kaggle takes the two best public scores.

**What is left to do.** State on 1 January 2027, after the second literature round. Our best public score is still 0.71 (version 12). Nothing was submitted after version 15: the NVIDIA model and six further feature ideas were tested and not kept. Any new submission needs a new yes.

1. **Shortly before 18 March: decide the two final picks and tick them by hand on the submissions page.** There is no need to do this earlier, because a better model may come first. As they stand they are versions 14 and 12. "Which two of our submissions to pick" above shows an alternative, versions 8 and 15, and what each pair insures against. If nothing is ticked, Kaggle takes our two best public scores, version 12 and version 9 or 11 (the last two show the same score), which is expected to be the worst of the choices.
2. **Keep searching for a better model, with ideas not tried before.** About 200 tests have not passed the bar, so repeating them is wasted time. Neural networks, a multi-target linear model and a refit without the worst-explained patients were tried on the evening of 1 January and did not pass either. The best candidate on the shelf is the stack of all small gains (+0.0016, not proven).
3. **Follow what the host decides** about leaderboard reading and about outside patient data. Either ruling could change the plan.

## Open questions only a person can settle

A draft post for questions 1 to 3 is at the end of [the discussion digest](literature/11_discussion_digest.md). By 28 December others had asked all three as well, still without an answer.

1. **May AI assistants see the data?** Participants have asked in at least six threads; the host has not answered. Until there is an answer, our scripts print only totals, never patient rows.
2. **Are published hazard ratios fine as priors on documented columns?** This matters only if we bring them back. The host said published literature is generally acceptable with citation, and asks teams to check when unsure. This exact use was asked in topic 771591 and not answered.
3. **Are constant-value submissions allowed?** They show the score of one study alone. Asked in topic 772098, not answered.
4. **Is everyone on the team eligible for a prize?** Under Section B(4) of the rules, government officials cannot receive one, and healthcare professionals must pass a compliance review first. Read the definitions there.
5. **Two papers behind a paywall** would sharpen the trial model: the RIBECCA results table with hazard ratios, and the MONALEESA machine learning preprint (medRxiv 10.64898/2026.10.09.26364892).

## Where to read more

| File in `research/literature/` | Topic |
|---|---|
| [01](literature/01_novartis_ribociclib_studies.md) | The host's own studies: RIBANNA, RIBECCA, MONALEESA |
| [02](literature/02_prognostic_factors.md) | What predicts progression, with effect sizes |
| [03](literature/03_early_on_treatment_signals.md) | What the first 99 days reveal |
| [04](literature/04_ml_for_pfs.md) | Earlier models for the same task and the scores they reached |
| [05](literature/05_small_data_survival_models.md) | Which survival models work on small data |
| [06](literature/06_foundation_models.md) | Foundation models and their licences |
| [07](literature/07_domain_shift.md) | Moving from registry to trial |
| [08](literature/08_past_competitions.md) | What won similar contests |
| [09](literature/09_leaderboard_noise.md) | Leaderboard noise and how to pick submissions |
| [10](literature/10_public_notebooks.md) | Teardown of 24 public notebooks |
| [11](literature/11_discussion_digest.md) | The discussion forum up to 28 December: host rulings, open questions, what others measured |
| [Research report](reports/Survival%20model%20drawbacks%20and%20fixes.md) | How our four rankers work, their drawbacks, and which fixes the literature supports. The six underlying notes and our own test results are in `research/research_notes/Survival model drawbacks and fixes/` |
| [Research report](reports/Levers%20beyond%20the%20model%20ceiling.md) | The second literature round of 1 January: what is left beyond a slightly better model, and the decisions that are the team's to make. The nine underlying notes and our own checks are in `research/research_notes/Levers beyond the model ceiling/` |

Many medical papers could be read only as abstracts, because the sites block automated access. Each file marks its sources as full text, abstract or snippet. Check a figure at its source before quoting it in public.
