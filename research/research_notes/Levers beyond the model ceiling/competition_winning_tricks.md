# Competition-winning tricks for concordance-scored survival contests, and which of them we have not tried

Written 1 Jan 2027. Scope: what top teams did in survival contests scored by a C-index, which of it we already tested, and what is left. It builds on `research/literature/08_past_competitions.md` and the section "How each ranker works, and where it fails" of `research/REPORT.md`, and does not repeat them.

**Words used here**
- **C-index**: the share of patient pairs ranked in the right order. 0.5 is a coin flip.
- **Censored**: the record stops before progression, so we only know "later than this day".
- **Event**: an observed progression. **Event–event pair**: both patients progressed. **Event–censored pair**: the earlier patient progressed, the later one was censored.
- **OOF (out-of-fold)**: predictions for training patients from models that did not see them. **CV**: cross-validation. **LB**: leaderboard.
- **CIBMTR**: the 2025 Kaggle contest "Equity in post-HCT Survival Predictions" (28,800 synthetic training rows, C-index inside six race groups, score = mean minus standard deviation over the groups).
- **Two-part trick**: one model for "will the event happen", a second for "how early, among those who have it", joined by a formula.

**How each claim was checked**
- **[V]** I read the full text myself. For Kaggle posts this was the forum text fetched with the Kaggle command-line tool. That tool drops some digits and symbols inside code blocks, so formulas marked "rebuilt" were completed by me from the author's own explanation.
- **[V*]** Read through a page-reading tool that summarises the page. The numbers were copied by the tool, not seen raw by me.
- **[U]** Unverified: search-result summary or abstract only.
- I did not open `data/`, `outputs/`, `external/` or `research/raw/`, and ran no project code. Web queries were generic.

---

## 1. CIBMTR 2025: what exactly did the top solutions do, and what did each trick gain?

### Takeaway
Every write-up from places 1 to 6 used the two-part trick, and one top author states that at least the top 7 did. It was worth about +0.01 C there. The authors of places 1, 2 and 5 tie its success to the way the synthetic data were generated. Everything else (target variants, pairwise neural nets, big stacks, post-processing) moved the score by 0.001 to 0.005, and the post-processing by group lost on the private board.

### Cited Findings

**Write-ups read: places 1, 2, 3, 4, 5, 6, 11, 12, 15, 16, 22, 23, 24, 29, 33, 34, and one former public leader who fell to 854th.** All URLs are `https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/<id>`.

| Place | What they did | Numbers they reported | Topic |
|---|---|---|---|
| 1 | Classifier for "no event" (boosted trees, neural nets, a graph net on the 25 nearest neighbours). Regressor for the rank of the event time, trained on all rows with the event flag as an extra feature and the flag set to 1 at prediction; rows weighted 0.6 (event) to 0.4 (censored). Merge function with three tuned exponents (rebuilt): `res = (1 − y)·x + y`, where `x` is a power of P(no event) and `y` a scaled power of the predicted time rank. No early stopping. | Classifier AUC 0.759 to 0.762 for every model type. Regressor C-index among event rows 0.768 to 0.770. Pairs of one classifier and one regressor: CV 0.6917 to 0.6947. Best tree depth 2. | [V] [566550](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566550) |
| 2 | Same split, taken from the paper of the data generator. Risk = P(event) × sigmoid(−predicted time given event). Plus a neural net trained on a smooth copy of the metric (tanh of score differences over valid pairs) with a yes/no side loss; the two are rank-averaged. | AutoML alone with the split: OOF 0.688 to 0.692, private 0.697 to 0.699. A tuned sigmoid on the classifier output: OOF +0.002, public −0.001, private +0.001. | [V] [566522](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522) |
| 3 | Three parts: regression inside event rows, regression inside censored rows, both weighted by class probability. Event target = rank of time mapped to [0, 1], trained with cross-entropy instead of squared error. Censored rows collapsed to one constant (1.35). Rows with very large regression errors removed from training. 4 folds repeated over 20 to 100 seeds. | Blend of boosted trees CV 0.6893, private 0.6979. With neural net and a logistic stack of the classifiers: CV 0.6914, private 0.6994. Ranking models were weaker for them. Removing outliers from the classifier's training overfitted. | [V] [566574](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574) |
| 4 | Expected rank (rebuilt): `risk = P(no event)·s0/2 + P(event)·(s0 + (1 − s0)·E[rank | event])`, where `s0` is the mean P(no event) in the group. The event classifier treats censored rows as partial observations, weighted by the Kaplan-Meier cumulative probability at their censoring time. The rank model uses event rows only, target = normal score of the time rank. | Private 0.69936. Single models private 0.6964 to 0.6979. | [V] [566528](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566528) |
| 5 | `P = a·b − (1 − a)·S`, with `S ≈ 0.42` derived from the data. `a` and `b` kept as logits until the end. On top: 1,780 variants of one target (see below), 42 models chosen by greedy selection from several hundred. | Four models with the split: private 0.69812. All 42: 0.69881. Sharpening both logits by 1.5 to 2 raised CV "greatly" but not the public score. | [V] [568339](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/568339) |
| 6 | Boosted trees for P(event) and for E[time given event]. A TabM neural net trained on a sigmoid-smoothed copy of the metric. A single linear layer, trained with the same smooth loss on OOF predictions, combines the net's score with second-order products of the two tree outputs. 20 folds × 5 seeds. | No component numbers. | [V] [566686](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566686) |
| 11 | Pairwise-loss neural net plus boosted trees on Kaplan-Meier, Nelson-Aalen and Cox-derived targets. Row weights by race group, picked from the two settings with the best public score. | They report that raising CV mostly lowered their public score. | [V] [566624](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566624) |
| 12 | No two-part trick. 98 models on many target transforms, three stacking layers (ridge, hill climbing, AutoML), then a classifier "mask" as the last step. | No component numbers in the post text. | [V] [566584](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566584) |
| 15 | Split the metric into part (a), event–event pairs, and part (b), event–censored pairs. One model trained on event rows only, one on all rows; where the all-rows prediction falls below a threshold it replaces the blend. Targets: rank-Gauss (normal score of the rank). 30 models stacked twice. | Event-only model: part (a) 0.745, whole metric 0.561. All-rows model: part (a) 0.597, whole 0.686. Final mix: part (a) 0.680, whole 0.694. Stacking twice: CV 0.687 → 0.690 → 0.694, private 0.693 → 0.695. | [V] [566756](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566756) |
| 16, 22, 24 | Classifier-based post-processing: lower the risk of rows with a high P(no event) ("classification mask", a shift of 0.1 to 0.2). 24th tuned the shift per race group and stacked eight targets with a multi-task elastic net. 22nd used hill climbing with negative weights. | 24th: LB 0.694. | [V] [567643](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/567643), [566769](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566769), [566809](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566809) |
| 23, 33, 34 | Target and row-weight engineering only. 33rd: target = Kaplan-Meier survival for events and half of it for censored rows, censored rows weighted 0.6. 23rd: half weight for censored rows. 34th: one CatBoost model fitted to three targets at once (MultiRMSE), weights 1.2 for events and 0.5 for censored. | 23rd: CV 0.695, private 0.694. | [V] [566654](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566654), [566572](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566572), [566858](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566858) |
| 29 | CatBoost classifier and CatBoost regressor on event rows, joined as a ratio of two cubic polynomials with six coefficients tuned on the metric. The plain ratio P(event)/time already gave about 0.69. | Public 0.695, private 0.694. | [V] [566685](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566685) |

**Gains by trick, where an author gave a number**

| Trick | Measured effect | On what | Source |
|---|---|---|---|
| Two-part split against one model on one target | About +0.011 to +0.014: a widely used single-model starter had CV 0.681; single pairs with the split had CV 0.692 to 0.695. Not a controlled comparison. | CIBMTR CV | [V] 566550; starter title in [550684](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/550684) [U, title only] |
| Event-rows-only model for event–event pairs | Part (a) C 0.745 against 0.597 for the all-rows model | CIBMTR CV | [V] 566756 |
| Two opposite versions of one target, averaged, against the best single version | The best single version was clearly worse than the pair (no number given). The pair: CV 0.682, public 0.688, private 0.692 with one LightGBM setting | CIBMTR | [V] [566986](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566986) |
| Adding two TabM nets to that pair, then a public pairwise-loss net | CV 0.682 → 0.685; private 0.692 → 0.693 → 0.694 | CIBMTR | [V] 566986 |
| Six extra model types added one by one to a stack | CV 0.686 → 0.691, public 0.691 → 0.696 | CIBMTR | [V] [567566](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/567566) |
| Rank-Gauss target against Nelson-Aalen target | CV 0.680 both; private 0.689 against 0.688 | CIBMTR, one XGBoost | [V] 566756 |
| Cross-entropy on a [0, 1] rank target against squared error | Reported as clearly better (no number). Another gold medallist found squared error best. | CIBMTR | [V] 566574 and its comments |
| Computing the target inside folds against on all rows | Kaplan-Meier 0.675 against 0.675; Nelson-Aalen 0.677 against 0.676; forest-based target 0.663 against 0.656; ensemble 0.6813 against 0.6810 | CIBMTR CV | [V] [553061](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/553061) |
| Extra synthetic rows from the same kind of generator | Naive CV up by 0.002 to 0.026, public score down. With validation on real rows only: CV −0.0046 | CIBMTR | [V] [555490](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/555490) |
| Stock ranking objectives (XGBRanker NDCG or pairwise) | CV 0.59 to 0.65; about 0.67 after tuning | CIBMTR | [V] [558133](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/558133) |
| Adding noise to one race group's predictions | CV +0.0005, public up, private −0.0015; the author fell from a top-50 score to 854th. The 2nd place team saw the same CV gain, found it unstable across folds and dropped it. | CIBMTR | [V] 567566 and its comments |

**The 1,780-target search (place 5).** Base target = 1 − Nelson-Aalen cumulative hazard at the patient's time (the share of risk still ahead). Events keep it with weight 1. For censored rows the target is multiplied by `y`, lowered by `x`, and the row weight is the cumulative hazard at the censoring time multiplied by `wm`, so that an early-censored row counts for little. Grid: `x` 0 to 1, `y` 0.1 to 1, `wm` 0.35 to 1. The best result was the average of two extremes, (x 0, y 1.0, wm 0.35) and (x 1.0, y 0.1, wm 0.4). [V] 566986

**Why the split worked, as the authors explain it.** 1st: a regressor trained only on event rows still predicted the times of censored rows, which should be meaningless; the author puts this down to the data generator. 2nd: the split copies the generator's design, in which a time regressor is trained with the event flag as input. 5th: suspects it mattered so much only because the data were synthetic, and separately offers a metric argument: the product lets the ranking inside the low-risk group depend on P(event) and inside the high-risk group on the time rank. [V] 566550, 566522, 566686 (comments), [567596](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/567596)

**Validation habits of the top.** Fixed number of boosting rounds or epochs instead of early stopping (1st, 5th). 4 folds × 20 to 100 seeds with simulated public and private splits to choose the second submission (3rd). 20 folds × 5 seeds (6th). With pair losses the scores drift between folds, so align each fold's mean before scoring all folds together (1st). Place 5 optimised the plain C-index, not the stratified one, because it has more pairs and less noise. [V] 566550, 566574, 566686, 568339

### Inferences
- In CIBMTR a censored row meant "no event", and almost all events came before a fixed time (place 5 reports a tipping point at 13.3 months with about 2% of rows on the wrong side). So "event or not" and "when" were two clean questions. In our data censoring is mixed in with the event times, and a forum post states in its title that 56.9% of comparable pairs in our training file include a censored patient ([769726](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769726), [U] title only). The trick therefore needs a horizon ("progressed within the first year or two") in place of "event or not".
- The figure that drove the trick, 0.745 against 0.597 on event–event pairs, is far larger than anything a real clinical table would give. A Cox model already learns from every event–event pair. I expect the gap in our data to be close to zero.
- Target variants, row weights for censored rows and target stacking were worth 0.001 to 0.005 on 28,800 rows. Our learning curve says we are short of patients, so the same tricks should be worth less here, not more.
- No write-up among those read reports pseudo-labels or test-time statistics.

### Gaps
- I found no write-ups for places 7 to 10 in the forum's topic list. That at least the top 7 used the split is one author's count (place 5, comment in 566686).
- Place 6 and place 12 give no component numbers in the post text.
- Gains quoted by authors are self-reported and mostly not controlled.

---

## 2. Other survival contests: what generalises to about 1,000 rows?

### Takeaway
Nothing new. Where the data are small and real, the top entries are regularised Cox models, small blends with fixed or near-equal weights, and a handful of features chosen from prior knowledge. That is the model we already run.

### Cited Findings
- **WiDS Datathon 2026 (221 training rows, ranking plus calibration), 2nd place.** Three survival models blended; the regularised Cox model took about 78% of the weight, which the team puts down to its stability on a small data set. A second, more strongly regularised Cox model was fitted to the 69 rows of one subgroup. The team reports that looser regularisation, more features and more flexible models each improved training scores and worsened leaderboard scores. OOF 0.9734, public 0.9746, private 0.9727. — [V] [703405](https://www.kaggle.com/competitions/WiDSWorldWide_GlobalDathon26/discussion/703405)
- **WiDS 2026, team Kagglettes (private 0.966).** Separate blend weights for two subgroups; weights were locked by hand, because a weight search would have had fewer than 30 rows per fold in each subgroup. — [V] [704528](https://www.kaggle.com/competitions/WiDSWorldWide_GlobalDathon26/discussion/704528)
- **WiDS 2026, a 4th place team.** Boosted survival trees as the core, plus yes/no classifiers per horizon blended in at 3% to 55%. — [V] [704700](https://www.kaggle.com/competitions/WiDSWorldWide_GlobalDathon26/discussion/704700)
- **Anti-PD1 DREAM Challenge (lung cancer, 59 teams, 417 models, scored on a trial nobody could see or train on).** The top progression-free-survival model was a two-split decision tree on two known markers. Other top models were a rule on the same two markers, a sparse linear model and a six-feature score; one kernel SVM led one task but with large bootstrap variation. Several held up on a second trial. — [V*] [Mason et al. 2024, J Transl Med](https://pmc.ncbi.nlm.nih.gov/articles/PMC10880244) (read through the Europe PMC full-text copy)
- **Multiple Myeloma DREAM Challenge.** 11 of 42 final entries beat an age-plus-stage baseline; a four-variable model did about as well as models with many gene features. — [U] search summary of [Mason et al. 2020, Leukemia](https://link.springer.com/article/10.1038/s41375-020-0742-z)
- **HECKTOR 2025 (head and neck cancer, recurrence-free survival, over 1,100 patients from 10 centres).** Top C-index about 0.66. A later paper reports one entry with CV near 0.71 that scored 0.53 on the multi-centre test. — [U] search summaries of the [challenge page](https://hecktor25.grand-challenge.org/tasks-and-evaluation/) and of [arXiv 2610.40068](https://arxiv.org/pdf/2610.40068)
- **FinSurvival 2025 (16 survival tasks, average C-index, 21.8 million rows, not clinical).** Won by feature engineering on long user histories. — [U] search summary of [arXiv 2602.23159](https://arxiv.org/pdf/2602.23159)
- **Kaggle.** A search of Kaggle competitions for "survival" returns only CIBMTR and WiDS 2026 besides Titanic-type class contests. No Playground episode scored by a C-index turned up. — [V] Kaggle command-line search, first page of results, 1 Jan 2027
- Prostate DREAM, ALS DREAM, HECKTOR 2022, the breast cancer DREAM and the Novartis DSAI contest are in `08_past_competitions.md` and are not repeated.

### Inferences
- The newer small-data contests repeat the older ones: penalised Cox, few features, fixed blend weights, repeated CV. Our four-ranker blend is that recipe.
- The Anti-PD1 contest is the only one found where nobody had labels from the scored population, as with our trial half. Its winners were prior-knowledge rules. We tried the same idea in version 1 (published hazard ratios) and it barely changed the ranking.

### Gaps
- No winner write-up found for HECKTOR 2025. No clinical survival contest from 2022 to 2026 found on DrivenData, Zindi or Codabench; this may be a search failure, not proof that none exists.
- NCI-CPTAC DREAM is, as far as I recall, a protein-prediction task and not a survival task; not checked.

---

## 3. Optimising Harrell's C directly at small n, beyond standard pair losses

### Takeaway
I found no method with evidence of beating a Cox plus boosted-trees blend at about 1,000 rows. The newest direct-C methods report "comparable" to Cox, and the newest boosted method is below a plain survival forest on its own 1,900-row benchmark.

### Cited Findings
- **SurvivalBoost (boosted trees on patient rows with a random time horizon as an extra column, weighted for censoring).** On METABRIC (about 1,900 patients) its C-index at three horizons is 0.669, 0.637, 0.616; the random survival forest has 0.674, 0.640, 0.634 and DeepHit 0.656, 0.592, 0.604. On SUPPORT (over 8,000 patients) it is level with the forest and boosted Cox (0.614 to 0.617). Its headline gains are in Brier score, not ranking. — [V*] [Alberge et al., arXiv 2410.16765, appendix H.1](https://arxiv.org/html/2410.16765v1)
- **Survival stacking (one row per patient per period, then any classifier).** Five small public data sets, 25 train/test splits: Cox 0.698 on average; stacked logistic models 0.697 to 0.698; stacked boosting 0.689; stacked forest 0.679. — [V*] [R-bloggers, Dec 2026](https://www.r-bloggers.com/2026/12/survival-stacking-turns-right-censored-data-into-a-binary-classification-problem-with-carets3-classifiers-vs-cox/). Our note `pseudo_values_and_horizon_targets.md` already holds this result.
- **Neutral benchmark, 19 models on 34 low-dimensional data sets.** "No method significantly outperforms the commonly used Cox proportional hazards model." — [V*] abstract of [Burk et al., arXiv 2406.04098](https://arxiv.org/abs/2406.04098)
- **Sigmoid concordance loss for deep models (2026).** Discrimination reported as on a par with the usual likelihood losses on 18 data sets; its selling point is that the loss tracks the C-index during training. For a linear model it reduces to a ranking SVM. — [V*] abstract of [arXiv 2607.16802](https://arxiv.org/abs/2607.16802)
- **Doubly robust C-index boosting (R package survML).** Boosts a smoothed C-index with a correction for censoring that depends on the columns. — [U] search summary of the [package vignette](https://cwolock.github.io/survML/articles/v4_cindex_boosting.html)
- **In CIBMTR, pairwise-loss neural nets were useful members but not the core of any top-6 solution.** The 22nd place team names one as its best single model. A widely reused public single model was a pairwise-loss net at public 0.689 (from its notebook title); the 3rd place team found ranking models weaker than the two-part regressors. — [V] 568339 (reference list), 566574, 566769
- **Many target encodings in one ensemble** gave place 5 about +0.001 to +0.004 on 28,800 rows (section 1). — [V] 566986

### Inferences
- Our pair ranker is already a smoothed C-index optimiser. The doubly robust version only differs when censoring can be predicted from the columns; ours barely can (C 0.567 in `REPORT.md`), so its correction has nothing to correct.
- SurvivalBoost is our "horizon classifier" with the horizon as a feature. We measured horizon classifiers at −0.001 to +0.001.
- The honest answer to "which have evidence of beating a Cox plus trees blend at n of about 1,000" is: none that I could find.

### Gaps
- A 2025 paper titled "Predictive Learning in Survival Analysis by Empirical Maximization of Harrell's Concordance Index" ([HAL](https://hal.science/hal-05326874/)) could not be opened (bot protection). Not assessed.
- No small-sample benchmark found for the survML C-index booster.

---

## 4. Post-processing tricks for a stratified C-index

### Takeaway
There is none to use. Our score is the plain mean of two C-indexes, and any change that keeps the order inside a study leaves it untouched. The group tricks in CIBMTR exploited a penalty term our metric does not have, and the best-known one lost on the private board.

### Cited Findings
- CIBMTR's score was the mean of the group C-indexes **minus their standard deviation**. Adding noise to the best-ranked group lowered the spread: CV +0.0005, public up, private −0.0015. — [V] 567566
- The 1st place author reported the same kind of noise raising CV but not either leaderboard (in `08_past_competitions.md`). The 2nd place team dropped it as unstable across folds. — [V] 567566 (comment by the 2nd place author)
- Per-group tuned shifts of the classifier post-processing (24th) and per-group row weights picked on the public board (11th) are the only other group-specific steps in the write-ups read. Neither reports a gain. — [V] 566809, 566624
- Place 5 chose to optimise the unstratified C-index because the stratified one has fewer pairs and, in the author's view, its spread is mostly noise that cannot be reduced. — [V] 568339

### Inferences
- With a plain mean there is no spread to game. Shifting, scaling or recalibrating one study's scores changes nothing. Only a change of order inside a study matters, and that is a model change, not post-processing.
- What a stratified metric does allow is a separate model, feature set and blend for each study. We have that.
- Each study counts for half the score, whatever its size. The trial half has fewer patients (about 346 against 574), so each trial pair weighs more and the trial C-index is noisier. This supports spending effort on the trial half, which the other notes in this folder cover.

### Gaps
- None found beyond the above. I looked for tie-handling tricks and found no write-up that used one.

---

## 5. Training on one population and being scored on another

### Takeaway
No new technique. The one contest with no labels at all from the scored population was won by prior-knowledge rules. The only approach from other contests that we have not tested in its own form is making the training rows look like the test rows, and we already do its simpler version by leaving recording-habit columns out of the trial model.

### Cited Findings
- Anti-PD1 DREAM: simple rule-based and sparse models, built from public knowledge, led on the unseen trial and several held on a second trial. — [V*] [Mason et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10880244)
- PLAsTiCC 2018 (astronomy, training set not representative of the test set): the winner degraded well-measured training objects until they matched test conditions, growing the training set from about 8,000 to 270,000. — [U] search summary of [Boone, arXiv 1907.04690](https://arxiv.org/abs/1907.04690)
- WiDS 2026: the two top write-ups read both split the data into two regimes and gave each its own model or weights. — [V] 703405, 704528
- In the current competition's forum one team reports trial-proxy gains from fixed time windows and from dropping vital signs and ECG, with public score unchanged at 0.69. — [V] [775524](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/775524)
- Already measured by us (`REPORT.md`): learning once more from own predictions +0.002; resampling towards similar patients −0.003; putting features on the held-out group's own scale −0.009.

### Inferences
- The PLAsTiCC idea works when you know exactly how test rows are degraded. We do not know how trial recording differs, beyond it being more complete, so a simulation of it would be guesswork.
- CIBMTR had no population shift, so its tricks say nothing about our trial half.

### Gaps
- No survival contest found with a fully unlabelled scored population other than Anti-PD1 DREAM.

---

## 6. What top solutions did with unlabelled test rows

### Takeaway
In the survival contests read, nothing. No top CIBMTR or WiDS write-up reports pseudo-labels or test-time statistics. Our own three tests of this are negative or within noise.

### Cited Findings
- None of the 17 CIBMTR posts (16 placed teams and the former public leader) and 3 WiDS write-ups read mentions pseudo-labelling, label propagation on test rows or test-set statistics. One CIBMTR commenter tried label propagation and wrote that it did not work. — [V] [565213](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/565213)
- The 1st place graph net links each row to its 25 nearest neighbours; the post does not say whether test rows were linked to each other. — [V] 566550
- Host position in our competition, as recorded in our own digest (`research/literature/11_discussion_digest.md`, topic 771221): unsupervised use of test features and pseudo-labels inside the notebook is generally acceptable. I did not re-read that topic. A later question on test-time statistics and on reading statistics through the public score had no host reply when I read it. — [V] [772605](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/772605)
- A forum post proposes adapting to trial rows by adversarial training on the disagreement of two rankers. It gives no result. — [V] [775181](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/775181)

### Inferences
- There is no competition evidence that test rows help a survival ranker. This matches our measurements and review 07.

### Gaps
- Tabular contests outside survival (where pseudo-labels have helped) were not reviewed here; review 07 and `blending_and_variance_reduction.md` cover the general evidence.

---

## 7. Technique table: already tested, partly tested, or new

### Takeaway
Of 27 techniques found, 13 are already tested by us, 8 are partly tested, and 6 are new. None of the six has evidence on real data of our size.

### Cited Findings

Status is judged against the tested list in `REPORT.md` and the notes in `research_notes/Survival model drawbacks and fixes/`.

| # | Technique | Evidence (source, section above) | Status |
|---|---|---|---|
| 1 | Cox, AFT and boosted survival trees, shallow depth, fixed rounds | CIBMTR 1st (depth 2, no early stopping); WiDS | Already tested (in the blend) |
| 2 | Rank averaging of different model types | CIBMTR, all | Already tested (normal scores of ranks) |
| 3 | Pairwise loss, linear and on trees | CIBMTR public nets, Deotte's CatBoost pair ranker on 10 million pairs | Already tested |
| 4 | Smoothed or weighted C-index training | CIBMTR 2nd, 6th | Already tested (C-weighted Cox, pair ranker) |
| 5 | Classifiers per horizon, period-hazard rows, survival stacking | WiDS 4th; SurvivalBoost | Already tested (−0.001 to +0.001) |
| 6 | Rank-type target that fills in censored rows (GuanRank) | ALS DREAM | Already tested (0.000) |
| 7 | Seed and bag averaging | CIBMTR 3rd, 23rd | Already tested (0.000) |
| 8 | Stacking or greedy selection of members | CIBMTR 5th, 12th, 22nd | Already tested (+0.001 on untouched patients) |
| 9 | Pretrained table models as voters | CIBMTR 22nd (a TabPFN-type model in a hill climb) | Already tested |
| 10 | A separate model per subgroup | WiDS 2nd; Kagglettes | Already tested (−0.001 to −0.010) |
| 11 | Pseudo-labels, test-scale features, resampling towards test-like rows | Section 6 | Already tested (+0.002, −0.009, −0.003) |
| 12 | Prior-knowledge score for the unlabelled population | Anti-PD1 DREAM | Already tested (version 1) |
| 13 | Repeated CV and simulated leaderboard splits | CIBMTR 3rd, 6th | Already done |
| 14 | Kaplan-Meier or Nelson-Aalen value as a regression target | CIBMTR public notebooks, most teams | Partly tested: GuanRank and RMST are close relatives; these exact targets are not in our list |
| 15 | Grid of censored-row shifts, shrink factors and weights on that target, and averaging two extremes | CIBMTR 5th | Partly tested: same family as 14; the weights and the pairing are new |
| 16 | Linear stack trained on the smooth metric, with products of member outputs | CIBMTR 6th | Partly tested: we stacked by picking members, not with products |
| 17 | Two-level stack: OOF survival summaries plus raw features into a Cox-loss tree model | Deotte (his CV was 0.686 before he added other model types) | Partly tested: "boosting on top of a linear model" gave 0.000 |
| 18 | Classifier "mask": lower the risk of rows with a high chance of no event | CIBMTR 12th, 16th, 22nd, 24th | Partly tested: horizon classifiers as an equal voter, not as a non-linear shift |
| 19 | Nearest-neighbour graph model | CIBMTR 1st (AUC 0.759, level with trees) | Partly tested: forests are adaptive neighbour methods; no graph model tried |
| 20 | Cluster or projection features (KMeans, UMAP, t-SNE) | CIBMTR 24th used KMeans, no number; 15th lists UMAP and t-SNE features under what failed | Partly tested: extra columns hurt us; these exact features not tried. Evidence is negative |
| 21 | Make training rows look like test rows | PLAsTiCC winner | Partly tested: we drop recording-habit columns from the trial model |
| 22 | **Two-part score: event-by-horizon model × time-rank model trained on progressed patients only** | CIBMTR places 1 to 6 (+0.010 there) | **New** |
| 23 | **Pair-type breakdown of the C-index (event–event against event–censored) and a blend that uses a different model for each** | CIBMTR 15th | **New** (we break errors down by year and patient group, not by pair type) |
| 24 | **One model fitted to several targets at once** (multi-task elastic net; CatBoost MultiRMSE) | CIBMTR 24th, 34th | **New** |
| 25 | **Row weights for censored patients by how much they tell us** (cumulative hazard passed, or a flat 0.4 to 0.6) | CIBMTR 1st, 5th, 23rd, 33rd, 34th | **New** for our regression-type members |
| 26 | **Small neural net with a pair loss** (TabM or plain MLP), fixed epochs, weight averaging, many seeds | CIBMTR: best public single model; members in places 2, 5, 6, 11, 16 | **New** as a model class for us |
| 27 | **Dropping or down-weighting training rows with very large errors, then refitting** | CIBMTR 3rd (helped regressors, overfitted classifiers) | **New** |

### Inferences
- Items 22 and 23 are one idea seen from two sides, and item 25 is a detail of items 14, 15 and 24. So the six new rows amount to about four separate experiments.
- Item 26 may overlap with the sister note `different_model_families.md` in this folder.

### Gaps
- "Partly tested" is my reading of our notes, not a check of the experiment scripts.

---

## 8. Ranked shortlist of new techniques

### Takeaway
Five candidates, none expected to clear our +0.003 bar. My estimate is about 1 chance in 4 that any one of them does so on fresh folds, and about 4 in 5 that none is worth +0.005. The first is worth running because it is the one trick every top team in the closest contest used and we have never measured it; its first step is a half-hour diagnostic that can stop the rest.

### Cited Findings
Sources for every item are in sections 1 and 7. Expected gains are my judgement; no source measures them on data like ours.

**Common test protocol for all five.** Same 20 folds as `exp12.py`, paired fold-by-fold against the current blend. Report the mean difference, its standard error and the folds won. Anything tuned (a horizon, a constant, a weight) is chosen inside the training folds only, as in `exp17.py`. A variant needs +0.003 on the blend to earn a run on fresh folds. For the trial half, repeat on the seven held-out patient groups.

**1. Two-part score with a pair-type diagnostic** (table rows 22 and 23)
- *Step 0, half an hour, decides the rest.* From existing OOF scores compute, for each member and the blend: the C-index on event–event pairs only, the C-index on event–censored pairs only, and each kind's share of all comparable pairs.
- *Model B, time rank among progressors.* Use only patients who progressed in the training fold (about 485 of 917). Target: `r` = rank of the progression day, earliest = 1, divided by the number of progressors; then `z` = normal score of `r` clipped to [0.03, 0.97]. Fit the ridge model and the depth-2 boosted trees to `z` with fixed settings. Predict `b` = normal CDF of the prediction for every patient. Variant B2 (places 1 and 2): fit on all rows with an extra 0/1 column "progressed", target = time rank within the patient's own class, weights 0.6 and 0.4, and predict with the column set to 1.
- *Model A, progression by a horizon.* Reuse our horizon classifiers at 365 and 730 days after day 99. Alternative from place 4: label = progressed, progressors weighted 1, censored patients weighted by 1 minus the Kaplan-Meier survival at their last day (a patient censored late is a more certain "no").
- *Merge.* `risk = a·(s0 + (1 − s0)·b) + (1 − a)·s0/2`, with `s0` = mean of `(1 − a)` over the patients being ranked in that study. Second form: `risk = a·b − (1 − a)·S`, `S` chosen in the training folds from 0.2 to 0.6. Optional sharpening: multiply the logits of `a` and `b` by 1.5 before merging.
- *Stop rule.* If model B's C-index on event–event pairs is not at least 0.01 above the blend's on the same pairs, stop: the merge cannot gain.
- *Why it could differ.* Model B never sees a censored patient and answers a different question from every member we have. If it differs enough (rank correlation with the blend of 0.80 or less) it is the kind of member our blend note says we lack.
- *Expected gain.* Probably zero. Range for the blend −0.003 to +0.003. The CIBMTR gain is tied by its own winners to synthetic data, and a Cox model already uses every event–event pair.
- *Effort.* Half a day.

**2. One linear model for several targets at once** (rows 24 and 25)
- Build 6 to 8 targets inside each training fold: RMST pseudo-values at 1, 2 and 3 years; Kaplan-Meier survival at the patient's time (halved for censored patients); 1 minus the Nelson-Aalen cumulative hazard (halved for censored patients); our GuanRank target; martingale residuals of the ridge Cox model. Standardise each target.
- Fit scikit-learn's `MultiTaskElasticNet` (one shared set of kept columns for all targets) with `l1_ratio` 0.2 to 0.5 and the penalty chosen in the training folds. Row weights: 1 for progressors, 0.5 for censored patients; apply them by multiplying each row of features and targets by the square root of its weight after centring.
- Score = average of the standardised predictions, each with its sign set so that high means high risk.
- *Why it could differ.* Our sparser linear model looked good and then failed the fair test because the chosen columns changed from fold to fold. Choosing columns jointly for eight targets is steadier than choosing them for one.
- *Expected gain.* 0.000 to +0.002 as a replacement for ridge Cox; probably zero in the blend, because it will rank almost like ridge Cox.
- *Effort.* Two to three hours.

**3. Small neural net with a pair loss, as a different model class** (row 26)
- Inputs: the same standardised columns. Net: two hidden layers of 64 units, dropout 0.3 to 0.5, weight decay, or TabM with small blocks (check its licence before use; not checked here). Loss: for every pair in the batch where the earlier patient progressed, `relu(margin − (score_early − score_late))`, margin 0.1 to 0.5, mean over pairs. Batch = all training patients.
- Fixed number of epochs chosen once in the training folds, no early stopping, average of the weights over the last 15 epochs, average of 10 seeds.
- *Why it could differ.* Same loss as our pair ranker, different function class. Our blend note says diversity comes from the class, not the loss.
- *Expected gain.* −0.002 to +0.002. Keep it only if its own C-index is at least 0.64 and its rank correlation with the blend is 0.85 or lower. In CIBMTR these nets had 28,800 rows; we have 1,146.
- *Effort.* Half a day.

**4. Refit after dropping the worst-fitted patients** (row 27)
- Inside each training fold, get inner OOF scores from the blend. Compute each patient's deviance residual from the ridge Cox model. Drop, or weight at 0.3, the 2% to 5% of patients with the largest absolute residuals, and refit all four members. The share is fixed in advance, not tuned on the outer fold.
- *Why it could differ.* It is the only idea here that changes the training data and not the model. Registry dates can be wrong in a way trial dates are not.
- *Expected gain.* −0.002 to +0.002, probably zero. In real data the "outliers" are mostly the unlucky and the lucky, and removing them biases the fit. CIBMTR's own result was mixed: it helped regressors and overfitted classifiers.
- *Effort.* Two hours.

**5. Two opposite censored-row targets, averaged** (rows 14, 15 and 25)
- Target = 1 − Nelson-Aalen cumulative hazard at the patient's time, computed in the training fold. Version P: censored rows keep the target, weight = 0.35 × cumulative hazard at their last day. Version Q: censored rows' target × 0.1 − 1.0, weight = 0.4 × cumulative hazard. Progressors keep weight 1 in both. Fit ridge and depth-2 trees to each; average the normal scores of P and Q.
- *Why it could differ.* P ranks mainly among progressors, Q mainly separates progressors from the rest. It is a one-model form of idea 1.
- *Expected gain.* 0.000 to +0.001. GuanRank, a more careful version of the same thing, gave us 0.000.
- *Effort.* One to two hours. Run it only if step 0 of idea 1 shows that one pair type is clearly weaker than the other.

### Inferences
- Running step 0 of idea 1 first is cheap and informative whatever it shows: it tells us whether our errors sit in event–event pairs (a "when" problem) or in event–censored pairs (an "if" problem).
- If all five fail, that is a further sign that the ceiling is set by the columns, as `REPORT.md` concludes.

### Gaps
- No source gives a gain for any of these on real clinical data of about 1,000 rows.
- The merge formulas of places 1 and 4 were rebuilt from text in which digits were missing. Check them against the authors' public notebooks before coding: [4th place notebook](https://www.kaggle.com/code/herrahuu/4th-place-solution), [6th place notebook](https://www.kaggle.com/code/myprofileurl/6th-place-two-step-model), [5th place notebook](https://www.kaggle.com/code/roberthatch/cibmtr-5th-place-official-submission). I did not open these notebooks.
