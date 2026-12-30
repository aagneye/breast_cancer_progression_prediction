# 09. Leaderboard noise and how to choose submissions

Date: 27 Dec 2026. Leaderboard snapshot: 27 Dec 2026, 07:37 (4,265 teams, 36,033 submissions).
Simulation code: `research/sims/`. All simulation numbers are ours; literature numbers are linked.

**Terms used once and then assumed**
- **Harrell's C (C-index)**: take pairs of patients where we know who progressed first; C is the share of pairs the model ranks correctly. 0.5 = coin flip, 1.0 = perfect.
- **Event rate**: share of patients whose progression was actually seen. The rest are **censored** (still progression-free when follow-up ended). Fewer events = fewer usable pairs = noisier C.
- **SD (standard deviation)**: the typical size of the luck in a number. **SE** is the SD of an estimate.
- **rho**: correlation between two models' predictions. Two seeds of one model are about 0.99, a new feature block about 0.95, a different model family about 0.8 to 0.9 (rule of thumb, measure ours).
- **CV**: cross-validation on our 1,146 registry patients. **LB**: leaderboard.
- **Registry half / trial half**: STUDYTYPE 2 / STUDYTYPE 1. Each is worth half the score.

---

## 1. Bottom line

1. **0.82 is not luck from a 0.73-level model.** If 4,262 teams had equal skill, the best public score would sit about 0.02 to 0.04 above the crowd median, not 0.085 or more. Even the best of all 36,033 submissions reaching that gap has a chance below 1 in a million in our model.
2. **Fitting the public LB with noise does not explain it either.** 27 submissions of pure noise-fitting bought about +0.02 on average (99th percentile about +0.04), and lost 0.01 to 0.02 on private. So the 8 teams at 0.78 or more probably have something real on the public patients. We cannot tell from scores what it is, or whether all of it carries over to private.
3. **The arithmetic points at the trial half.** A 0.73 score with registry C near our CV level (0.63) means a public trial C near 0.83. A score of 0.82 then needs a trial C near 0.94 even if registry C is as high as 0.70. This is inference, not a measurement: one probe submission would settle it (section 5, rule 6).
4. **One public score is accurate to about +/-0.04 to 0.05 (95%).** SD is 0.019 to 0.023 at a 50% event rate. The public-to-private gap has SD 0.023 to 0.029. Most of that luck is shared by all teams, so it moves scores more than ranks.
5. **Our CV is about 2.4 times more precise than the public LB for the registry half** when comparing two models. Registry decisions: 85% CV, 15% LB.
6. **For the trial half the LB is the only labelled evidence, and it is weak.** A trial-only change must move the displayed score by **+0.02** before we believe it. A move of +/-0.01 is about 1 SE, so close to no information.
7. **Smallest CV gain worth taking** (paired, 5x5-fold): about `0.023 x sqrt(1 - rho)` for one pre-planned change, twice that when picking the best of many variants. That is +0.0025 / +0.005 for a small tweak (rho 0.99), +0.005 / +0.010 at rho 0.95, +0.007 / +0.015 at rho 0.90.
8. **"Always trust CV, ignore the LB" is wrong here.** It is right for the registry half only. In our selection simulation, choosing by CV alone was worse than choosing by LB alone in 6 of 7 scenarios, because CV cannot see the trial half. A blend of both was best in all 7.
9. **Final two picks:** the two best by the blended index, chosen to differ in how they treat the trial half.

---

## 2. Evidence: simulations

**Set-up.** Test set 574 registry + 346 trial, split 35/65 inside each study: public = 201 + 121, private = 373 + 225. Exponential event times with proportional hazards, staggered-entry censoring tuned to the event rate. "True C" is the value Harrell's C settles to in a very large sample. Our fast C-index matched `lifelines` exactly on 5 random checks, and the mean simulated C was 0.7003 +/- 0.0003 for a target of 0.70.

### 2.1 Noise of a single score (10,000 replicates; each SD accurate to about 0.7% of its value)

True C the same in both halves.

| Event rate | True C | SD registry public (n=201) | SD trial public (n=121) | **SD public score** | **SD private score** | **SD public-private gap** |
|---|---|---|---|---|---|---|
| 35% | 0.60 | 0.035 | 0.045 | 0.028 | 0.021 | 0.035 |
| 35% | 0.65 | 0.033 | 0.044 | 0.027 | 0.020 | 0.034 |
| 35% | 0.70 | 0.031 | 0.041 | 0.026 | 0.019 | 0.032 |
| 35% | 0.75 | 0.028 | 0.037 | 0.023 | 0.017 | 0.029 |
| 50% | 0.60 | 0.030 | 0.037 | 0.024 | 0.018 | 0.030 |
| 50% | 0.65 | 0.028 | 0.036 | 0.023 | 0.017 | 0.029 |
| 50% | 0.70 | 0.026 | 0.034 | 0.022 | 0.016 | 0.027 |
| 50% | 0.75 | 0.024 | 0.031 | 0.019 | 0.014 | 0.024 |
| 65% | 0.60 | 0.026 | 0.034 | 0.021 | 0.015 | 0.026 |
| 65% | 0.65 | 0.025 | 0.032 | 0.020 | 0.015 | 0.025 |
| 65% | 0.70 | 0.023 | 0.030 | 0.019 | 0.014 | 0.023 |
| 65% | 0.75 | 0.021 | 0.027 | 0.017 | 0.013 | 0.022 |

Mixed case closest to what we suspect (registry C 0.65, trial C 0.82): public SD 0.023 / 0.019 / 0.017 and private SD 0.017 / 0.014 / 0.012 at event rates 35 / 50 / 65%.

### 2.2 Noise of the difference between two models

Event rate 50%, C = 0.65, 2,849 replicates (each SD accurate to about 1.3%). Predictions fixed, no refitting.

| rho | Public score | Private score | Public, registry C only | Public, trial C only | CV 5-fold | CV 5x5-fold |
|---|---|---|---|---|---|---|
| 0.80 | 0.0163 | 0.0117 | 0.0192 | 0.0254 | 0.0082 | 0.0081 |
| 0.90 | 0.0118 | 0.0084 | 0.0138 | 0.0185 | 0.0058 | 0.0057 |
| 0.95 | 0.0084 | 0.0060 | 0.0099 | 0.0133 | 0.0042 | 0.0041 |
| 0.99 | 0.0040 | 0.0028 | 0.0047 | 0.0063 | 0.0019 | 0.0019 |

- At event rate 35% multiply by about 1.14 to 1.25; at 65% by about 0.85 to 0.93.
- Shortcut that fits every row: SD of difference = `k x sqrt(1 - rho)`, with k = 0.037 (public score), 0.027 (private score), 0.044 (public registry C), 0.058 (public trial C), 0.018 (CV without refitting).
- Two teams at rho 0.9 will typically shift relative to each other by about 0.0145 between public and private. With 1,880 teams displayed at 0.71 to 0.74, the middle of the board will reshuffle heavily.

**Refitting adds noise.** With real model fitting inside each fold (ridge model, 60 features, 975 simulated datasets), the error of the 5x5 CV difference was 0.0064 at rho 0.91 and 0.0022 at rho 0.99, which is 1.15 to 1.3 times the fixed-prediction value. We use **k = 0.023** for 5x5 CV. Boosted trees may be noisier still (not simulated).

**What 5x5 buys over 5-fold.** Total noise falls only slightly (0.0067 to 0.0064), because the same patients are reused. The gain is that fold-shuffle noise drops (one 5-fold run: SD 0.0027 at rho 0.91). So repeats stop us fooling ourselves with a lucky seed, but they do not create more patients.

### 2.3 Chance that the truly better model wins

Event rate 50%, C = 0.65. Better by "gain" in both halves. Standard error of each probability is at most 0.01.

| True gain | rho | Wins on public | Wins on private | Wins on 5x5 CV* | Displayed LB goes up / same / down |
|---|---|---|---|---|---|
| +0.005 | 0.80 | 62% | 65% | 74% | 50 / 23 / 27% |
| +0.005 | 0.90 | 67% | 72% | 82% | 50 / 31 / 20% |
| +0.005 | 0.95 | 74% | 79% | 89% | 49 / 40 / 12% |
| +0.005 | 0.99 | 90% | 97% | 99.8% | 49 / 48 / 2% |
| +0.01 | 0.80 | 73% | 79% | 90% | 62 / 21 / 17% |
| +0.01 | 0.90 | 81% | 88% | 96% | 66 / 24 / 10% |
| +0.01 | 0.95 | 89% | 95% | 99% | 72 / 24 / 4% |
| +0.01 | 0.99 | 99% | 100% | 100% | 86 / 14 / 0% |
| +0.02 | 0.80 | 89% | 96% | 99.5% | 83 / 11 / 7% |
| +0.02 | 0.90 | 95% | 99% | 100% | 90 / 8 / 2% |
| +0.02 | 0.95 | 99% | 100% | 100% | 96 / 4 / 0% |
| +0.02 | 0.99 | 100% | 100% | 100% | 100 / 0 / 0% |

*Fixed predictions, so slightly optimistic. With refitting, a true gain of 0.0096 at rho 0.91 had the right sign 94% of the time.

If only the registry predictions change, use the registry-only noise: a +0.01 registry gain at rho 0.9 shows the right sign on public 76% of the time. If only the trial predictions change, 71%.

### 2.4 How far luck alone lifts the best score

All teams equal in skill (registry C 0.65, trial C 0.80, true score 0.725), same test patients, correlated predictions. Values are "best minus crowd median". 34 replicates of 4,262 teams at 50%, 36 at 35%, 19 at 65%; Monte Carlo error of each mean is 0.0008 or less.

| rho between teams | Best of 4,262, event rate 50% | 35% | 65% | Best of 100, event rate 50% |
|---|---|---|---|---|
| 0.80 | +0.039 | +0.044 | +0.033 | +0.027 |
| 0.90 | +0.028 | +0.032 | +0.025 | +0.020 |
| 0.95 | +0.021 | +0.024 | +0.018 | +0.015 |
| 0.99 | +0.010 | +0.011 | +0.009 | +0.007 |

- The largest gap in any replicate was 0.058. The replicate count is too small to measure rare events directly, so the tail chance comes from a normal approximation (it reproduces the table: 0.0108 x 3.64 = 0.039).
- A gap of 0.085 (0.73 to a displayed 0.82) among all 36,033 submissions at rho 0.8: about 3 in 10 million at event rate 35%, far less at 50% or 65%.
- To make 0.085 the *expected* best, teams' predictions would need a correlation of about 0.3 or lower. The crowd's scores would then be much more spread out than they are.
- Relevance for us: after 100 of our own submissions at rho 0.95, our best public score is inflated by about **0.015**.

**Can noise-fitting reach 0.82?** We simulated 15 and 27 submissions that carry no new skill and are combined by displayed score.

| Submissions | Average public gain (best setting tried) | 99th percentile | Average private change at that setting |
|---|---|---|---|
| 15 | about +0.012 | about +0.025 to +0.030 | -0.008 |
| 27 | about +0.020 | about +0.039 | -0.012 to -0.016 |

We tried several settings, not every possible scheme, so treat this as a rough ceiling.

### 2.5 Which selection rule wins

30 to 100 candidates with real skill differences in both halves; 40,000 replicates per scenario. The skill spreads are our assumptions. Numbers are the true gain in final score over a random pick, x 0.001.

| Scenario (spread of true C: registry / trial) | CV only | LB only | Best blend | Perfect knowledge | Blend weights (CV registry C, LB score) |
|---|---|---|---|---|---|
| 0.006 / 0.015, unrelated | 4.6 | 11.0 | **11.6** | 16.5 | 0.16, 0.45 |
| 0.006 / 0.015, related (0.5) | 10.5 | 13.8 | **15.0** | 19.1 | 0.35, 0.46 |
| 0.006 / 0.030, unrelated | 4.5 | 26.8 | **27.1** | 31.3 | 0.07, 0.76 |
| 0.010 / 0.005, related (trial barely varies) | 11.4 | 7.9 | **11.7** | 13.5 | 0.42, 0.15 |
| 0.004 / 0.010, rho 0.95 | 5.3 | 7.7 | **8.7** | 12.1 | 0.28, 0.41 |
| 0.006 / 0.015, 100 candidates | 10.0 | 15.6 | **16.8** | 22.2 | 0.27, 0.46 |
| 0.010 / 0.030, rho 0.8 | 15.7 | 28.6 | **29.4** | 35.0 | 0.23, 0.63 |

**Two final picks** (better private score of the two counts): two best by the blend beat "one best CV + one best LB" in all 7 scenarios, by 0.001 to 0.003. A second pick adds about 0.003 to 0.005 over a single pick.

### 2.6 C moves with follow-up length, not only with skill

The same fixed model has a true C of 0.670 / 0.658 / 0.649 at event rates 35 / 50 / 65% in our simulation. So a 0.01 to 0.02 offset between CV and LB, or between the registry and the trial, can come from follow-up alone. Compare models with each other inside one dataset, never raw C across datasets.

---

## 3. Evidence: the leaderboard itself

| Displayed score | Teams | Median submissions |
|---|---|---|
| 0.82 | 2 | 21 (15 and 27) |
| 0.81 | 1 | 28 |
| 0.80 | 2 | 23.5 (21 and 26) |
| 0.79 | 1 | 16 |
| 0.78 | 2 | 18 (18 and 18) |
| 0.77, 0.76 | 0 | |
| 0.75 | 1 | 27 |
| 0.74 | 8 | 18.5 |
| 0.73 | 262 | 11 |
| 0.72 | 593 | 12 |
| 0.71 | 1,017 | 9 |
| 0.70 | 1,037 | 6 |
| 0.69 | 671 | 4 |
| 0.68 and below | 668 | 2 to 3 for most bins |

- **Two separate groups.** A bell curve fitted to the 0.68 to 0.74 crowd has mean 0.704 and SD 0.014. It predicts a best score near 0.755 and about 0.001 teams at 0.775 or more. We see 8. It also predicts about 46 teams at 0.74; we see 8, so the crowd hits a ceiling near 0.73.
- **The gap.** One team at 0.75 and none at 0.76 to 0.77. A smooth climb by tuning would fill those bins. An empty gap fits a step change: an idea worth about +0.05 in score, or +0.10 in C on one half. This is our reading of the shape, not proof.
- **Submission counts are high but not unusual.** The top 8 made 15 to 28 submissions (median 19.5). The limit so far is 33 (11 days x 3) and none of them reached it. Other active teams (10 or more submissions, n = 1,392) have a median of 15 (p = 0.03, a comparison chosen after seeing the data, so weak).
- **Submitting more does not get you there.** Of 804 teams with 15 or more submissions, 8 are at 0.78 or above. The 201 teams with 25 or more have a median of 0.72.
- Score and submission count correlate at 0.52 (Spearman), which mixes effort, skill and best-of-many luck.
- These are patterns only. They say nothing about how any team got its score.

**What a score implies for the trial half** (trial C = 2 x score - registry C):

| Public score | Registry C 0.60 | 0.63 | 0.66 | 0.70 | 0.75 |
|---|---|---|---|---|---|
| 0.73 | 0.86 | 0.83 | 0.80 | 0.76 | 0.71 |
| 0.82 | 1.04 (impossible) | 1.01 (impossible) | 0.98 | 0.94 | 0.89 |

The public registry C can differ from our CV by about 0.03 (1 SD) through luck, so read this as a direction, not a value.

---

## 4. Evidence: literature

| Finding | Numbers | Relevance to us | Source |
|---|---|---|---|
| Large public test sets resist overfitting; small ones do not | 120 Kaggle competitions; 34 accuracy competitions analysed in depth. Little overfitting overall. Outliers included a public set of 90 and private sets of 100 and 209. Authors suggest about 10,000 examples as a safe minimum | Our public set is about 322 patients with censoring, far below that. The reassuring headline does not cover us | [Roelofs 2019](https://papers.nips.cc/paper/9117-a-meta-analysis-of-overfitting-in-machine-learning) |
| Release a new best only if it beats the old one by more than noise ("Ladder") | Practical version uses a one-sided paired test, threshold about 1 SE (roughly 0.15 significance). k random submissions can gain about sqrt(k/n) | Same idea as our 1-SE rule: keep our own private ladder | [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585) |
| Real Kaggle top 10 often not separable | Photo Quality competition, 3,600 public samples: after correction only a couple of top-10 entries differed significantly from first | Small gaps mean little even with 10 times our patients | [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585) |
| Biomedical challenges are more exposed because samples are small | Simulated step-by-step fitting drove public error to about 0.4 while the true value stayed near 1 | Do not climb the LB in small steps | [Neto 2016](https://arxiv.org/abs/1607.00091) |
| Medical imaging challenges: winner's margin versus noise | 3 of 4 challenges in the preprint had public-private noise larger than the winner's margin over the top 10% | Expect the same in the 0.71 to 0.74 crowd | [Varoquaux & Cheplygina](https://arxiv.org/abs/2103.10292) |
| Compare two C-indices on the same patients with a paired method | Variance of the difference at n = 95 falls from 14.1e-4 (rho 0.50) to 1.7e-4 (rho 0.95), 20% censored | Agrees with our `sqrt(1 - rho)` rule (predicted ratio 10, reported 8.3). Always compare paired | [Kang 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453) |
| CV error bars are too narrow | In one example (n = 90, p = 1,000) intervals had to be about 1.6 times wider. CV describes the recipe, not the exact fitted model | Reason to inflate SE. Our simulation agrees: CV gain did not predict which particular fit was better (correlation about 0) | [Bates 2021/2023](https://arxiv.org/abs/2104.00673) |
| Selecting on a noisy criterion overfits the criterion | Selection effects can be as large as the differences between algorithms | Limit the number of variants compared | [Cawley & Talbot 2010](https://www.jmlr.org/papers/v11/cawley10a.html) |
| One-standard-error rule: mixed value | SE estimate can be off by 50 to 100%. The rule usually hurts pure prediction and helps when picking a small feature set | Use it as a gate for adding complexity, not for tuning shrinkage | [Chen & Yang 2021](https://www.mdpi.com/2571-905X/4/4/51) |
| Harrell's C depends on censoring | Limit depends on the censoring pattern of the study; more bias at heavy censoring | Section 2.6 | [C-index Multiverse 2025](https://arxiv.org/abs/2508.14821), [scikit-survival guide](https://scikit-survival.readthedocs.io/en/v0.15.0/user_guide/evaluating-survival-models.html) |
| Closest past Kaggle task (CIBMTR, stratified C) | A gold-medal competitor reported that teams without stable validation dropped on private. No verified figures found | Supports CV discipline, weak evidence | Search snippet only |

**Winner's curse** (the best of many noisy scores is partly lucky): expected inflation is the idiosyncratic SD times 2.0 for 27 tries, 2.5 for 100 and 3.6 for 4,262. We did not read a dedicated paper on it; these factors come from our own calculation.

---

## 5. What to build: decision rules

**Rule 1. Measure every change the same way.** (High confidence)
Same 5x5 folds for all models. Report the paired CV gain, rho between out-of-fold predictions inside each fold, and `SE = 0.023 x sqrt(1 - rho)`. Use 0.028 if the registry event rate is near 35%, 0.021 if near 65%. Once we have real models, replace the formula with a paired bootstrap over patients.

**Rule 2. Smallest CV gain to accept, registry half.** (High for the noise, medium for the cut-offs)

| Type of change | Typical rho | 1 SE: planned in advance, medically sensible | 2 SE: best of about 10 or more variants |
|---|---|---|---|
| Seed, small tuning | 0.99 | +0.0025 | +0.005 |
| New feature block | 0.95 | +0.005 | +0.010 |
| New model family | 0.90 | +0.007 | +0.015 |
| Very different model | 0.80 | +0.010 | +0.020 |

- Also require a gain in at least 4 of the 5 repeats.
- Below 1 SE: keep the simpler model, or average the two. Averaging needs no winner.
- A registry gain of +0.01 is worth only +0.005 in the final score.

**Rule 3. Weight of the public LB.** (High for registry, medium for trial)

| Half | CV weight | LB weight | Why |
|---|---|---|---|
| Registry | about 85% | about 15% (19% at rho 0.8, 6% at rho 0.99) | 1,146 patients versus 201, plus LB rounding |
| Trial | 0% directly | Believe 20 to 50% of the trial change the LB shows at rho 0.9 | 121 patients, no training labels. The rest of the judgement must come from published trial evidence |

If only the total LB score is known, rank our candidates by `0.25 x (registry CV C) + 0.45 x (LB score)`. Raise the LB weight if candidates differ mainly in trial handling, lower it if they differ mainly in the registry model.

**Rule 4. Reading a trial-only LB move.** (Medium: depends on how much trial C truly varies)
Chance the change is truly better, at rho 0.9:

| Displayed LB change | If true trial changes are small (SD 0.01) | If larger (SD 0.02) | Action |
|---|---|---|---|
| 0.00 | 50% | 50% | Decide on medical prior |
| +0.01 | 67% | 76% | Weak hint only |
| +0.02 | 82% | 92% | Accept |
| +0.03 | 91% | 98% | Accept, build on it |

Mirror the table for drops. Never discard a well-supported idea on a single -0.01.

**Rule 5. Change one study at a time.** (High)
Only ranking inside each study counts, so registry and trial predictions can be swapped independently. A submission that changes both halves cannot be interpreted.

**Rule 6. First submissions: measure the two halves separately.** (High value, cheap)
- Submission A: our model for the registry, one constant value for all trial patients. Displayed score = 0.25 + 0.5 x registry C.
- Submission B: the reverse. Displayed score = 0.25 + 0.5 x trial C.
- Rounding error is +/-0.01 in C. Sampling error stays about +/-0.05 to 0.07 (95%) on the trial half.
- This tells us whether trial C is near 0.65 or near 0.83, which decides where the next weeks go.
- Check first that the scorer accepts constant predictions (`lifelines` gives ties half credit; the competition's own wrapper is UNVERIFIED).

**Rule 7. Spending 3 submissions a day.** (Medium)
1. *Trial slot*: one trial idea, registry frozen. Prefer bold changes (rho 0.8 to 0.9 against the current trial model), because small ones cannot be seen.
2. *Second trial slot or repeat idea*: a different trial idea against the same frozen base. If two related ideas both move up, that is stronger than one.
3. *Registry slot*: only for changes that already passed Rule 2. It is a bug check: a drop of 0.02 or more means investigate a train/test mismatch.
- Unused submissions cost nothing. Do not submit seeds or small tuning.
- Log each one: what changed, rho against the base for each half, CV gain, LB before and after, and the prediction made beforehand.

**Rule 8. Discount our own best score.** (High)
Subtract about 0.010 after 27 similar submissions and 0.015 after 100 (at rho 0.95) before planning around it.

**Rule 9. Final two picks.** (Medium)
- Pick 1: the best by the blended index, built as an average of several accepted models.
- Pick 2: the next best by the same index that handles the trial half differently (for example a published-evidence score instead of a transferred registry model). Aim for trial rho of 0.9 or lower, and an index within about 0.005 of pick 1.
- Freeze the candidate list a week before the deadline, and do not add a candidate because of a last-day LB jump.
- UNVERIFIED: that this competition uses the usual two selections with the better private score counting. Check the rules page.

---

## 6. What not to do

| Avoid | Reason |
|---|---|
| Chasing +0.01 on the LB | A model that is truly +0.005 better shows "same" or "down" half the time |
| Dropping the LB entirely | CV has no trial patients; CV-only selection lost in 6 of 7 scenarios |
| Many small LB-guided steps, or blending submissions by LB score | About +0.02 public after 27 tries, with 0.01 to 0.02 lost on private |
| Assuming the top 8 are lucky and will fall back to 0.73 | Their gap is far outside luck. Some drop is likely, a full collapse is not predicted by noise |
| Assuming their method is known | Scores cannot show it. Do not guess at leaks or rule-breaking |
| Comparing our CV of 0.63 with an LB of 0.73 | Different patients, two studies, different follow-up |
| Adding more CV repeats to "prove" a small gain | Repeats remove shuffle noise only. The limit is 1,146 patients |
| Reading the public trial C as exact | SD is 0.025 to 0.036 on 121 patients at a 50% event rate |

---

## 7. Limits of this analysis

- Event rates in the real test set are unknown to us; 35 to 65% was the range tested.
- We assume the public/private split is random within each study. If it is split by site or date, gaps will be larger.
- Teams are modelled as equally correlated. Real teams come in clusters that share public notebooks.
- The best-of-4,262 runs used 19 to 36 replicates, enough for the mean (error 0.0008 or less) but not for rare tails.
- Refitting noise was tested with a linear model only.
- The selection results depend on assumed skill spreads. The direction (blend beats either alone) held in every scenario; the exact weights did not.
- The blend weights were estimated on the same simulated data they were scored on. With 2 weights and over a million rows, that has no practical effect.

---

## 8. Sources

| Source | Read as |
|---|---|
| Roelofs et al. 2019, A Meta-Analysis of Overfitting in Machine Learning, NeurIPS. [paper page](https://papers.nips.cc/paper/9117-a-meta-analysis-of-overfitting-in-machine-learning), [text version used](https://object.cloud.sdsc.edu/v1/AUTH_da4962d3368042ac8337e2dfdd3e7bf3/ml-papers-txt/NeurIPS/2019/a_metaanalysis_of_overfitting_in_machine_learning__682ee801.txt) | Full text, through a page-reading tool |
| Blum & Hardt 2015, The Ladder, ICML. [arXiv 1502.04585](https://arxiv.org/abs/1502.04585) | Full text, through a page-reading tool |
| Neto et al. 2016, Reducing overfitting in challenge-based competitions. [arXiv 1607.00091](https://arxiv.org/abs/1607.00091) | Full text, through a page-reading tool |
| Kang et al. 2015, Comparing two correlated C indices, Statistics in Medicine 34(4). [PMC4314453](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453). R package `compareC` (licence not checked) | Full text, through a page-reading tool |
| Bates, Hastie & Tibshirani, Cross-validation: what does it estimate. [arXiv 2104.00673](https://arxiv.org/abs/2104.00673) | First half of the full text |
| Varoquaux & Cheplygina, ML for medical imaging. [arXiv 2103.10292](https://arxiv.org/abs/2103.10292) | Full text of a preprint version covering 4 challenges. The published version (npj Digital Medicine 2022) covers 8 according to a search snippet; not read |
| Chen & Yang 2021, The One Standard Error Rule, Stats 4(4). [MDPI](https://www.mdpi.com/2571-905X/4/4/51) | Full text, through a page-reading tool |
| The C-index Multiverse 2025. [arXiv 2508.14821](https://arxiv.org/abs/2508.14821) | Most of the full text |
| Breum & Martinussen, Efficient nonparametric estimators of discrimination measures. [arXiv 2409.05632](https://arxiv.org/abs/2409.05632) | Keyword lines only; background, no numbers used |
| Cawley & Talbot 2010, On Over-fitting in Model Selection, JMLR 11. [JMLR](https://www.jmlr.org/papers/v11/cawley10a.html) | Abstract and snippet only |
| scikit-survival user guide, evaluating survival models. [docs](https://scikit-survival.readthedocs.io/en/v0.15.0/user_guide/evaluating-survival-models.html) | Snippet only |
| Uno et al. 2011, C-statistics. [PMC3079915](https://pmc.ncbi.nlm.nih.gov/articles/PMC3079915) | Not read (page blocked); cited only through the papers above |
| CIBMTR post-HCT survival competition, competitor posts | Snippet only, not verified |

**Scripts** in `research/sims/`: `simlib.py` (C-index, data generator), `s0_check.py` (calibration, `lifelines` check), `s1_sd.py` (2.1), `s2_pair.py` (2.2, 2.3), `s3_max.py` (2.4), `s4_adapt.py` and `s4b_bound.py` (noise-fitting), `s5_refit.py` (refitting), `s6_select.py` (2.5 and rule weights), `s7_final.py` (tail chances, rule 4), `lb_fit.py` (section 3).
