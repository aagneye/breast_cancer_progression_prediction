# Leaderboard feedback rules: using about 121 public trial patients as a validation set, and choosing the final two submissions

Written 30 Dec 2026. This note goes beyond `research/literature/09_leaderboard_noise.md` and `08_past_competitions.md`. It does not repeat them.

**How to read the labels**
- **[Published]**: a result I read in the linked source.
- **[Calculation]**: my own number. Either arithmetic on published numbers, or my simulation.
- **[Assumption]**: an input I chose. Change it and the number changes.
- **[Inference]**: my reasoning from the evidence.

**Terms and units**
- **Trial C**: Harrell's C-index on trial patients only. **Score**: the leaderboard number, 0.5 x trial C + 0.5 x registry C.
- A trial-only change moves the score by half of its change in trial C. So +0.02 in trial C is +0.01 in score.
- **rho**: Spearman rank correlation between two models' trial predictions.
- **SE**: standard error. Here it is the SD of the difference between two models' C-indices on the same patients, when the two models are equally good.
- **Incumbent**: our current best trial model. **Candidate**: the new one. **Knob**: one pre-planned change.
- **Optimism**: public gain shown minus true gain.

**My simulation (used in several sections)** [Calculation, with these Assumptions]
- 121 public and 225 private trial patients. Event rate 50%. Exponential event times, proportional hazards on a hidden true risk. Independent exponential censoring.
- Each model is the true risk plus Gaussian noise. Both models have true C = 0.74 unless a gain is stated. The noise of the two models is correlated so that their Spearman rho hits the target.
- 20,000 replicates per row. Each SD is accurate to about 0.5% of its value. Each probability to about 0.004.
- Changing the split between signal strength and model noise (three settings) moved the SDs by less than 2%.
- Scripts and logs: `research/research_notes/Trial half evidence and tuning rules/leaderboard_feedback_sims/`.

---

## 1. Adaptive data analysis: what step size or threshold, and how many adaptive comparisons are safe?

### Takeaway
Worst-case theory gives no usable guarantee at 121 patients: the Ladder step would be about 0.2 in C. What transfers is the mechanism: compare only against the current best, accept only a gain above about 1 SE of the paired difference, and learn nothing from anything smaller. In my simulation each such comparison adds about 0.002 of optimism to the public score, so a list of 10 to 20 pre-planned comparisons is the realistic size, and the optimism must be subtracted.

### Cited Findings
- **Ladder, step size.** The Ladder releases a new score only when a submission beats the previous best by more than a step eta. The theorem takes eta = O(n^(-1/3) x log^(1/3)(kn)) for n holdout examples and k submissions. The leaderboard error is then at most O(log^(1/3)(kn) / n^(1/3)), for a loss between 0 and 1. It grows with log k, not with sqrt(k). [Published] — [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585)
- **Parameter-free Ladder.** It runs a one-sided paired test on the per-example loss differences. A new best is released only if it improves by more than s/sqrt(n), where s is the SD of the per-example differences. That threshold is exactly 1 SE of the paired difference. The authors say it rejects the null at about the 0.15 level, and call it a heuristic because adaptivity and multiple comparisons are not controlled. [Published] — [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585)
- **Naive leaderboard.** With the usual "show every score" mechanism, a simple attack gains a bias of order sqrt(k/n). Rounding helps only when it is as coarse as about 1/sqrt(n). Kaggle's 5-decimal rounding does not help. [Published] — [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585)
- **Floor for any method.** No estimator can do better than about sqrt(log k / n) in the worst case, even for non-adaptive submissions. [Published] — [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585)
- **Real Kaggle data.** Photo Quality Prediction: 3,600 public and 8,400 private examples, 1,785 scored submissions from 200 teams. After a Bonferroni correction only ranks 8 and 9 differed significantly from the public leader. [Published] — [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585)
- **The attack in plain words.** Submit random predictions, keep those that scored better than chance, and take their majority vote. The public score improves by about sqrt(k/n) without looking at any data. A projection for one real contest moved a team from rank 146 to rank 6 with about 700 submissions (the author calls the projection not definitive). The author adds that an unwitting analyst could run this kind of procedure, because it is so simple and natural. [Published] — [Hardt 2015 blog](https://blog.mrtz.org/2015/03/09/competition.html)
- **Tight rate.** If the accuracy of k adaptively chosen classifiers on n points is revealed, an attacker can reach a bias of order sqrt(k/n) in any two-class problem. The attack needs only the returned accuracy values, not the test points. [Published] — [Feldman, Frostig & Hardt 2019](https://arxiv.org/abs/1905.10360)
- **Thresholdout (reusable holdout).** A query is answered from the training set unless training and holdout disagree by more than a noisy threshold T. Only then is a noisy holdout value returned, and a budget B is reduced by one. The proof uses T = 3 tau / 4 for a target accuracy tau. The number of queries can be exponential in n as long as the number of "overfitting" events stays within the budget. [Published] — [Dwork et al. 2015](https://arxiv.org/abs/1506.02629)
- **Thresholdout experiment.** n = 10,000 holdout points, 10,000 attributes, T = 0.04, noise 0.01. With no real signal, ordinary holdout reuse reported over 63% accuracy at 500 selected variables. The truth was 50%. Thresholdout stayed close to the truth. The authors note that cross-validation and the bootstrap do not fix this. [Published] — [Dwork et al. 2015](https://arxiv.org/abs/1506.02629)
- **Bits of feedback.** If a procedure can output only one of |Y| possible results, the chance of a bad event grows at most |Y|-fold over the non-adaptive case. Short feedback means little overfitting. [Published] — [Dwork et al. 2015](https://arxiv.org/abs/1506.02629)
- **Natural analysts.** Analysts whose reaction to new answers shrinks over time ("conservative", like gradient descent with decaying step sizes), or who gradually forget old answers ("progressive"), overfit far less than the worst case: error about sqrt(K x log t / n), or (K x log t)^(1/4) / sqrt(n), after t rounds. The worst case is sqrt(t/n). If the step size does not decay, the worst case returns. [Published] — [Zrnic & Hardt 2019](https://arxiv.org/abs/1901.11143)
- **Similar models overfit less.** On ImageNet, pairs of models agree on 85% of examples, against 62% if their errors were independent. This multiplies the number of models that can be safely tested by about 4 (similarity bound), and far more under a stronger assumption. The main theorem covers non-adaptive testing only. The adaptive version needs an extra assumption. [Published] — [Mania et al. 2019](https://arxiv.org/abs/1905.12580)
- **Ranking metrics can also be exploited.** An oracle that reports AUC lets an attacker improve guesses of the test labels. [Published, abstract only] — [Whitehill 2015](https://arxiv.org/abs/1506.01339)
- **Practitioner view of the same point.** A Kaggle grandmaster proposed showing ranks only and no scores on tiny test sets, as the limit of "decreasing the display precision as data gets smaller". [Published, forum post] — [CPMP, ICR 2023](https://www.kaggle.com/competitions/icr-identify-age-related-conditions/discussion/428779)

### Inferences
**Translation to 121 patients**

| Quantity | Value for us | Type |
|---|---|---|
| Ladder step n^(-1/3) | 0.20 (0.44 with the log factor for 234 submissions) | [Calculation]. Larger than any real effect, so the guarantee is empty at this size |
| "Effective" holdout size | SD of one public trial C is 0.034 at C = 0.74. That equals an accuracy of 0.74 measured on about 166 examples | [Calculation] from my simulation |
| Parameter-free Ladder threshold = 1 SE of the paired difference | rho 0.80: 0.025 trial C (0.0125 score). rho 0.90: 0.018 (0.009). rho 0.95: 0.013 (0.0065). rho 0.99: 0.006 (0.003) | [Calculation], section 2 |
| Thresholdout's published setting | T = 0.04 at n = 10,000 is 4 x (1/sqrt(n)). Carried over, that is about 4 SE, or 0.07 in trial C at rho 0.9. A true +0.02 would almost never pass | [Calculation]. Thresholdout is built for thousands of queries, not for 20. Not usable here |
| Order information in the public trial set | log2(121!) = 667 bits is an upper bound on what is needed to know the full outcome order | [Calculation] |
| Information per score | About 10 bits, if a 4-decimal score resolves about 1,000 distinct values | [Assumption] |
| Our whole budget | 234 submissions x 10 bits = about 2,300 bits, more than 667 | [Calculation] |

- **[Inference] Why reconstruction works, and where our line is.** The budget carries enough bits to recover most of the public order. That is why a reconstruction method can reach 0.80 in public and still be worth little in private. Fitting blend weights to public scores is a soft form of the same thing: it is the "keep what scored well and average it" attack in the Hardt post. Our line:
  1. Every trial submission answers one question written down in advance.
  2. The answer is read on a coarse grid: up by 1 SE or more, down by 1 SE or more, or neither. That is at most 1.6 bits per submission. Twenty comparisons leak about 32 bits, 5% of 667.
  3. No number is ever fitted to public scores. We only choose between options fixed in advance.
  4. No submission is designed to isolate single patients or small groups.
- **[Inference] The display rounding does not protect us.** Two decimals of score is 0.02 in trial C, about 1 SE at rho 0.9. That is the right grain by Blum and Hardt's argument. But the rank reveals 4 decimals, so the protection is gone unless we impose the grid ourselves (point 2).
- **[Calculation] Typical optimism per comparison** (rho 0.9; true effects of ideas drawn from a normal distribution with mean 0 and SD 0.01 in trial C [Assumption]):

| Accept rule | Optimism per comparison, score | After 12 comparisons, score |
|---|---|---|
| Accept any public gain | 0.0031 | 0.037 |
| Accept at +1 SE | 0.0021 | 0.026 |
| Accept at +2 SE | 0.0007 | 0.008 |

  With true-effect SD 0.02 the figures are 0.0024, 0.0019 and 0.0010. So about **0.002 of score per comparison at the 1 SE rule** in both cases.
- **[Inference]** Twelve disciplined comparisons already lift a public score by about 0.026. That is the same size as the 0.03 gap between weight-fitting teams and honest models. The difference is that the disciplined version does not lose true skill (section 4), and we know how much to subtract.
- **[Calculation] Worst case from the bits argument.** K yes/no answers allow 2^K outcomes. The largest of 2^K noise draws is about sqrt(2 K ln 2) SE: 3.7 SE for K = 10, 5.3 for K = 20, 7.4 for K = 40. With an SE of 0.018 to 0.025 in trial C, K = 10 gives a worst case of 0.07 to 0.09 in trial C. The typical case above is about half of that.
- **[Inference] How many comparisons are safe.** Theory gives no number at this size. A workable answer: the list is as long as the number of ideas with a real prior reason, and in practice 10 to 20 for the trial half. The limit is not the count itself. It is the quality of the ideas: for ideas that hurt on average by 0.01 in trial C, even the 1 SE rule loses true skill (section 4).
- **[Inference]** Zrnic and Hardt's result supports shrinking our reaction over time: later and smaller changes should need more evidence, and accepted changes can be applied at part strength. Mania et al. explain why honest tuning hurts less than the worst case: our candidates are similar (rho 0.9 to 0.99). My SE table already contains this effect through the sqrt(1 - rho) factor.

### Gaps
- I found no adaptive-analysis result for a censored ranking metric at about 100 patients. Every translation above is mine.
- The Ladder paper's attack experiment (number of submissions, size of the bias) is only in a figure. I could not read the values.
- Roelofs et al. 2019 was not re-read. It is covered in `09_leaderboard_noise.md`.
- Whitehill 2015 was read as an abstract only. I did not look for a C-index version, because we will not use such methods.

---

## 2. Statistics of the difference between two correlated C-indices on the same patients

### Takeaway
On 121 trial patients with about 60 events, the SE of the difference between two models' trial C is about 0.62 x sqrt((1 - rho) / n): 0.025, 0.018, 0.013 and 0.006 for rho 0.80, 0.90, 0.95 and 0.99. On 225 patients it is 0.018, 0.013, 0.009 and 0.004. Published values at n = 95 agree within 10 to 20%. A patient bootstrap overstates this SE when models are highly correlated, so use the analytic estimator or subsampling.

### Cited Findings
- **Test.** Kang et al. give a z-test for two C-indices on the same patients: z = (C1 - C2) / sqrt(var1 + var2 - 2 x cov). The variances and the covariance come from a one-shot formula with no resampling. Its variance estimate is almost unbiased (downward bias under 1% in all their simulations). [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **True variance of the difference** (their simulation: exponential times, 20% censored, both C = 0.60, 100,000 replicates). Values x 0.0001. [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)

| n | Correlation 0.50 | Correlation 0.95 |
|---|---|---|
| 50 | 27.9 | 3.6 |
| 65 | 21.2 | 2.6 |
| 80 | 16.8 | 2.1 |
| 95 | 14.1 | 1.7 |

  At n = 95 the SD of the difference is 0.0375 at correlation 0.50 and 0.0130 at 0.95 (square roots, my arithmetic).
- **Power.** For a true difference of 0.05, correlation 0.95, 20% censored, n = 65: power 0.80 with their method, 0.74 with the jackknife, 0.70 with the bootstrap (two-sided 5% test). [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **Bootstrap and jackknife are too cautious for similar models.** At n = 95 and correlation 0.95 the bootstrap overstates the variance by 27% and the jackknife by 16%. At correlation 0.50 the figures are 7% and 5%. Their type I error at n = 95, correlation 0.95, was 0.027 and 0.035 against a nominal 0.05. [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **Small-sample caveat.** Their own test is slightly too liberal at n = 50, more so with heavier censoring. It converges as n grows. [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **Censoring cancels in the difference.** The bias of the difference was under 0.0001 for 0 to 50% censoring. The bias of a single C ranged from 0.012 to 0.084 as censoring went from 10% to 50%. [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **Similar markers can be told apart with tiny differences, given enough patients.** Framingham data, 4,434 people: two markers with C differing by 0.0003 gave p = 0.039. [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **Software.** R `compareC(timeX, statusX, scoreY, scoreZ)` returns the difference, its variance, z and p. The p-value is not valid under non-random censoring. [Published] — [compareC manual](https://rdrr.io/cran/compareC/man/compareC.html)
- **Earlier methods.** Pencina and D'Agostino gave the variance of a single C under end-of-study censoring and no tied scores. Antolini et al. compared two C-indices with a jackknife. [Published, as described by Kang] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)
- **survcomp.** `cindex.comp` compares two C-indices from the same samples with "a Student t test for dependent samples". The manual gives no validation. [Published] — [survcomp manual](https://rdrr.io/bioc/survcomp/man/cindex.comp.html)
- **survival package.** `concordance(fit1, fit2, ...)` returns a joint variance-covariance matrix from an infinitesimal jackknife. A contrast such as c(1, -1) then gives the difference and its SE. The manual says this variance is within about 0.1% of the DeLong estimate. The option `timewt = "n/G2"` gives Uno's C. [Published] — [survival manual](https://rdrr.io/cran/survival/man/concordance.html)
- **Uno's approach.** `survC1::Inf.Cval.Delta` gives the difference in C between two models, with an SE from perturbation resampling (1,000 iterations by default) and a truncation time tau. [Published] — [survC1 manual](https://rdrr.io/cran/survC1/man/Inf.Cval.Delta.html)
- **The same pattern for AUC.** In a resampling study with 2,000 public and 8,000 private rows, one model's AUC had SD 0.0188 (public) and 0.0095 (private). The difference between two related models had SD 0.0058 and 0.0028. [Published, slides] — [Jack (rsakata) 2025](https://speakerdeck.com/rsakata/shake-upwoke-xue-suru)

### Inferences
**Worked numbers** [Calculation: my simulation; equal skill, true C 0.74, 50% events]

| rho | n = 121 (about 60 events): SE in trial C | same in score | n = 225 (about 112 events): SE in trial C | same in score |
|---|---|---|---|---|
| 0.80 | 0.0250 | 0.0125 | 0.0180 | 0.0090 |
| 0.90 | 0.0179 | 0.0090 | 0.0129 | 0.0064 |
| 0.95 | 0.0130 | 0.0065 | 0.0093 | 0.0047 |
| 0.99 | 0.0063 | 0.0032 | 0.0044 | 0.0022 |
| One model alone | 0.0339 | | 0.0246 | |

- **[Calculation] Shortcut.** SE in trial C = k x sqrt(1 - rho). k = 0.056 to 0.058 at n = 121 (0.063 at rho 0.99). k = 0.040 to 0.042 at n = 225 (0.044 at rho 0.99). In one formula: SE = 0.62 x sqrt((1 - rho) / n). In score units at n = 121: **SE = 0.028 x sqrt(1 - rho)**.
- **[Calculation]** The ratio of the n = 225 to the n = 121 values is 0.72. The 1/sqrt(n) law predicts 0.73.
- **[Calculation] Check against Kang.** Kang's n = 95, correlation 0.95 value is 0.0130. My formula gives 0.0142 for n = 95. The settings differ (20% censored and C = 0.60 there, 50% and 0.74 here), so a 10% gap is expected. At correlation 0.50 the formula gives 0.045 against Kang's 0.0375, so the sqrt(1 - rho) law is rough for very different models.
- **[Inference] Events.** I simulated a 50% event rate only. `09_leaderboard_noise.md` found multipliers of about 1.14 to 1.25 at 35% events and 0.85 to 0.93 at 65%. Apply those to the table if the trial event rate differs.
- **[Calculation] What size of gain a formal test needs.** For 80% power in a one-sided 5% test the true gain must be 2.49 SE. On 121 patients that is 0.062 in trial C at rho 0.80, 0.045 at 0.90, 0.032 at 0.95 and 0.016 at 0.99. Gains of 0.01 to 0.03 from a different kind of model cannot be proven on the public set. They can only be bet on.
- **[Calculation] A blend is easier to measure than a switch.** The 50/50 average of incumbent and candidate differs from the incumbent with about half the SE: 0.0096 against 0.0180 at rho 0.9, and 0.0133 against 0.0250 at rho 0.8.
- **[Inference] How to get the SE in practice.** We have no public labels, so `compareC` cannot be run on the leaderboard patients. Use the formula with rho measured between the two prediction vectors. Calibrate k once on registry data: draw 121 registry patients without replacement many times, and take the SD of the difference in C between two real models' out-of-fold predictions. Do not use a patient bootstrap for near-identical models, or shrink its SE by about 10% (the square root of Kang's 27% at correlation 0.95).

### Gaps
- Uno et al. 2011 and Pencina and D'Agostino 2004 were not read. I used package manuals and Kang's description.
- I found no evaluation of the survcomp t-test's error rates, and nothing on mRMRe.
- Kang's supplementary tables (full type I error and power grids) were not accessible.
- No published variance table exists for 121 patients, 50% events and C near 0.74. Those numbers are mine and rest on the assumptions listed at the top.
- I did not check whether a Python library offers a paired C-index test.
- If the test features are not visible to us, rho on the real trial patients cannot be measured directly and must be estimated on other data.

---

## 3. Given a true gain of 0.01, 0.02 or 0.03 in trial C, what is the chance the public leaderboard shows it, and that it carries to private?

### Takeaway
For a different kind of trial model (rho 0.9), a true +0.01 in trial C shows as a public gain 71% of the time and clears 1 SE only 33% of the time. For +0.02 the figures are 87% and 54%, and for +0.03 they are 95% and 75%. The private set confirms the sign 78%, 94% and 99% of the time. A public gain of exactly 1 SE means a 69 to 77% chance that the change is truly better, and only 25 to 55% of the shown gain should be expected in private.

### Cited Findings
- **Reversal chance against sample size** for a true AUC gain of about 0.005 (resampling study). Chance that the weaker model wins: 43% at n = 100, 26% at 1,000, 11% at 4,000, 2% at 10,000. The reading of the table header is uncertain. [Published, slides] — [Jack (rsakata) 2025](https://speakerdeck.com/rsakata/shake-upwoke-xue-suru)
- **A small public set preferred the wrong variant.** In one solution's ablation, removing two components raised the public score from 0.433 to 0.440 and cut the private score from 0.470 to 0.412. Removing one feature block raised public from 0.433 to 0.442 and lowered private from 0.470 to 0.464. [Published] — [Jack, CMI 2024 16th place](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/552569)
- **Same pipeline, ten fold seeds.** Public scores ranged from 0.432 to 0.447 and private scores from 0.464 to 0.472. [Published] — [Jack, CMI 2024 16th place](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/552569)
- **Public order differed from private order.** Five models from one competitor: the best public score (-6.8921) belonged to the third-best private model. The best CV model was the best private model. [Published] — [Y.Nakama, OSIC 2020 6th place](https://www.kaggle.com/competitions/osic-pulmonary-fibrosis-progression/discussion/189220)
- **A gain that showed in CV and public failed in private.** A post-processing step gave +0.0005 in CV and a public gain, then -0.0015 in private. The team finished 854th instead of about 50th. [Published] — [Chris Deotte, CIBMTR 2025](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/567566)
- **C-index on random subsets.** A competitor scored one model on 60,000 random 25% subsets of the training data and concluded that subset composition moves the C-index enough that CV should be trusted over the leaderboard. No SD was reported in the text. [Published, forum post] — [Horikita Saku, CIBMTR 2025](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/554205)
- **Power of a formal test.** A true difference of 0.05 in C at correlation 0.95 has 80% power at n = 65 with 20% censoring. [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)

### Inferences
**Chance that a true trial gain shows** [Calculation: my simulation; public 121, private 225, C 0.74, 50% events]

| True gain in trial C (score) | rho | Public gain above 0 | Public gain above +1 SE | Private gain above 0 | Public above 0 and private above 0 | Both show a loss |
|---|---|---|---|---|---|---|
| 0.01 (0.005) | 0.80 | 66% | 27% | 71% | 47% | 10% |
| 0.01 | 0.90 | 71% | 33% | 78% | 55% | 6% |
| 0.01 | 0.95 | 78% | 41% | 86% | 67% | 3% |
| 0.01 | 0.99 | 95% | 72% | 99% | 94% | 0% |
| 0.02 (0.010) | 0.80 | 79% | 42% | 87% | 69% | 3% |
| 0.02 | 0.90 | 87% | 54% | 94% | 82% | 1% |
| 0.02 | 0.95 | 94% | 71% | 99% | 93% | 0% |
| 0.02 | 0.99 | 100% | 99% | 100% | 100% | 0% |
| 0.03 (0.015) | 0.80 | 89% | 58% | 96% | 85% | 0% |
| 0.03 | 0.90 | 95% | 75% | 99% | 95% | 0% |
| 0.03 | 0.95 | 99% | 91% | 100% | 99% | 0% |
| 0.03 | 0.99 | not possible in my model | | | | |

- **[Calculation]** The normal shortcut reproduces the table: chance of a public gain = Phi(true gain / SE), with the SE from section 2. Public and private patients are different people, so for a fixed true gain the two results are independent and the joint column is a product.
- **[Inference]** A gain of 0.03 with rho 0.99 could not be built in my model. Large gains need large changes. If a small tweak shows +0.03 in trial C, suspect luck or a bug first.
- **[Inference]** A zero-gain change clears +1 SE 16% of the time and +2 SE 2.3% of the time (checked in the simulation: 15 to 16% and 2.2 to 2.5%).

**What a public result means** [Calculation. Assumption: before the test, the true gains of our ideas are spread around zero with SD tau in trial C]

| rho | SE (trial C) | Share of the shown gain to expect in private, tau 0.01 | same, tau 0.02 | Chance truly better if public shows +1 SE, tau 0.01 / 0.02 | if +2 SE |
|---|---|---|---|---|---|
| 0.80 | 0.025 | 14% | 39% | 64% / 73% | 77% / 89% |
| 0.90 | 0.018 | 24% | 56% | 69% / 77% | 84% / 93% |
| 0.95 | 0.013 | 37% | 70% | 73% / 80% | 89% / 95% |
| 0.99 | 0.006 | 72% | 91% | 80% / 83% | 95% / 97% |

- **[Calculation]** The share is kappa = tau^2 / (tau^2 + SE^2). The chance of being truly better is Phi(sqrt(kappa) x gain / SE). This is the standard normal-normal update. It agrees with Rule 4 in `09_leaderboard_noise.md`.
- **[Inference]** Bold changes (rho 0.8) are the hardest to read: only 14 to 39% of what the public set shows should be believed. Small tweaks (rho 0.99) are easy to read but can only bring small gains.

### Gaps
- tau, the real spread of true gains among our ideas, is unknown. It can be estimated from our own submission log (section 7).
- I found no published table of this kind for a C-index at about 100 patients. The figures are mine.
- The Horikita Saku post shows its spread only in figures, which I could not read.

---

## 4. Sequential testing ideas for a noisy evaluation and a budget of about 200 evaluations

### Takeaway
Formal error control is not affordable: with 12 planned tests it leaves about 10% power for a true +0.02. The better frame is a bet with shrinkage: test one candidate per knob from a short written list, switch on a clear public gain, keep the incumbent on a clear loss, and take the fixed 50/50 average in between. In my simulation that three-zone rule gave about twice the true gain of a plain 1 SE accept rule. Then count only 25 to 55% of the shown gain.

### Cited Findings
- **Compare against the best so far, with a 1 SE gate.** This is the parameter-free Ladder (section 1). [Published] — [Blum & Hardt 2015](https://arxiv.org/abs/1502.04585)
- **Alpha spending, the classical route.** Pocock's boundary keeps an overall 5% error over several planned looks by testing each look at 0.0294 (2 looks), 0.0221 (3), 0.0182 (4) or 0.0158 (5). The number of looks must be fixed before the start. [Published] — [Pocock boundary, Wikipedia](https://en.wikipedia.org/wiki/Pocock_boundary)
- **Decision view beats test view when the goal is profit.** Treating an A/B test as a bet with a prior gives test sizes "substantially smaller than typically recommended for a hypothesis test", most of all when responses are noisy or the population is small. [Published, abstract] — [Feit & Berman 2019](https://arxiv.org/abs/1811.00457)
- **Optimizer's curse.** If we pick the option with the highest estimate, we should expect it to deliver less than its estimate, even when every estimate is unbiased. The cure is Bayesian shrinkage of the estimates before choosing. [Published, abstract via search result] — [Smith & Winkler 2006](https://ideas.repec.org/a/inm/ormnsc/v52y2006i3p311-322.html)
- **Winner's curse in A/B testing.** Launching only the experiments with significant positive results overstates their combined effect. Airbnb published a correction. [Published, search result only] — [Lee & Shen 2018, Airbnb](https://medium.com/airbnb-engineering/selection-bias-in-online-experimentation-c3d67795cceb)
- **Overtuning.** In a large re-analysis of tuning benchmarks, about 10% of runs ended with a configuration that generalised worse than the default or the first one tried. Small data is the most affected. [Published, abstract] — [Schneider, Bischl & Feurer 2025](https://arxiv.org/abs/2506.19540)
- **A fixed validation split is the weak design.** Reshuffling the split for every configuration improves the final model, "drastically" for a single holdout. [Published, abstract] — [Nagler et al. 2024](https://arxiv.org/abs/2405.15393)
- **Stopping rule from tuning research.** Stop when the remaining possible improvement is smaller than the statistical error of the validation estimate. [Published, abstract] — [Makarova et al. 2022](https://arxiv.org/abs/2104.08166)
- **Shrinking steps.** Analysts whose step size decays overfit less (section 1). [Published] — [Zrnic & Hardt 2019](https://arxiv.org/abs/1901.11143)
- **Seed test.** A public notebook gained 0.002 on the leaderboard by changing only the starting guess of an optimiser, while its CV went down. "CV down and leaderboard up" is the mark of leaderboard overfitting. The advice: change the seed and resubmit; "the transition from public to private is equivalent to changing the seed." [Published] — [AmbrosM, CMI 2024](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/551758)
- **Use the leaderboard to learn the noise, not the level.** The CMI 2024 winner submitted the same pipeline with different seeds to see the leaderboard variance, and otherwise mostly ignored the score. [Published] — [Lennart Haupts, CMI 2024 1st place](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/552638)
- **Stability across folds as a gate.** The CIBMTR 2nd place team found the same post-processing gain as the team in section 3 but saw that it "was not stable across all the folds". [Published, comment partly cut off in my copy] — [comment under Chris Deotte's post](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/567566)
- **An equality band.** The Mercedes 2nd place finisher treated CV scores within 0.001 of each other as equal, and looked only for material changes. [Published] — [Mercedes 2017 2nd place](https://www.kaggle.com/competitions/mercedes-benz-greener-manufacturing/discussion/36390)
- **Fewer evaluations.** "Keep the number of submissions low, since extra submissions only add upward bias to Public." [Published, slides, translated summary] — [Jack (rsakata) 2025](https://speakerdeck.com/rsakata/shake-upwoke-xue-suru). "Think more, try less" (attributed to Owen Zhang). [Published, slides] — [Mark Peng](https://www.slideshare.net/markpeng/general-tips-for-participating-kaggle-competitions)
- **No tuning in lottery settings.** A competitor who rose in both ICR 2023 and CMI 2024 used no parameter tuning, no threshold tuning and the simplest possible ensemble. [Published] — [Jaewook Kim, CMI 2024](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/552501)
- **Averaging brings a small real gain.** Three single models with CV 0.6853 to 0.6862 blended to 0.6893 (private 0.6949 to 0.6958 became 0.6979). [Published] — [CIBMTR 2025 3rd place](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574)

### Inferences
**Formal control costs too much** [Calculation; rho 0.9, SE 0.018 in trial C]

| Approach | Threshold | Chance to accept a true +0.02 | a true +0.03 |
|---|---|---|---|
| 12 planned tests, 10% overall error (Bonferroni) | 2.39 SE | 10% | 24% |
| One test at one-sided 5% | 1.64 SE | 30% | 51% |
| 1 SE gate (Ladder) | 1 SE | 54% | 75% |
| Any gain | 0 | 87% | 95% |

**Which accept rule earns the most true gain** [Calculation: my simulation. True gain per knob in trial C x 0.001, then optimism after the slash]

Assumed mixes of ideas [Assumption]. Planned: true gains of -0.02 (5%), -0.01 (15%), 0 (30%), +0.01 (25%), +0.02 (15%), +0.03 (10%). Neutral: -0.02 (10%), -0.01 (20%), 0 (40%), +0.01 (20%), +0.02 (10%). Exploratory: -0.03 (10%), -0.02 (15%), -0.01 (25%), 0 (30%), +0.01 (15%), +0.02 (5%).

| Rule (rho 0.9) | Planned ideas | Neutral | Exploratory |
|---|---|---|---|
| Always switch to the candidate | +6.1 / 0 | 0.0 / 0 | -6.1 / 0 |
| Switch if public gain is above 0 | +6.8 / +5.5 | +2.4 / +6.0 | +0.8 / +5.5 |
| Switch if above +1 SE | +4.7 / +4.9 | +1.6 / +4.2 | +0.9 / +3.2 |
| Switch if above +2 SE | +1.9 / +2.4 | +0.5 / +1.4 | +0.3 / +1.0 |
| Always take the 50/50 average | +9.3 / 0 | +6.3 / 0 | +3.2 / 0 |
| **Three zones**: candidate if above +1 SE, incumbent if below -1 SE, 50/50 average otherwise | **+9.3 / +4.1** | **+5.5 / +4.2** | **+3.3 / +4.1** |
| Submit the average as well, and take it if it beats the incumbent | +8.4 / +2.2 | +5.5 / +2.8 | +3.5 / +2.9 |

- **[Calculation]** At rho 0.8 the three-zone rule gives +13.3, +9.8 and +7.2 against +3.6, +1.2 and +0.5 for the 1 SE rule. At rho 0.95 it gives +8.1, +3.8 and +2.0 against +5.9, +2.2 and +1.2.
- **[Assumption that drives this]** In my model each model is the truth plus its own noise, so averaging two equally good models gains true C: +0.013 at rho 0.8, +0.006 at rho 0.9, +0.003 at rho 0.95, +0.0006 at rho 0.99. Real blends gained about +0.003 in the CIBMTR example above, so +0.006 may be generous. Check it for free on registry CV before relying on it.
- **[Inference] Why the half step is sound even without that bonus.** If the true score is a concave function of how far we move towards the candidate, the midpoint gets at least half of a real gain and at most half of a real loss. The public result then only has to rule out the two clear cases.
- **[Inference]** Per-knob gains do not add up over many knobs. Once the incumbent is itself an average, further averaging gains less. Read the table as a ranking of rules, not as a forecast.

**The threshold depends on how good the idea is before the test** [Calculation; normal model, rho 0.9, tau 0.01; true gain per comparison in trial C x 0.001]

| Average true gain of this kind of idea | Accept any gain | Accept at +0.5 SE | at +1 SE | at +2 SE | Best threshold |
|---|---|---|---|---|---|
| +0.005 | +4.9 | +4.0 | +2.9 | +1.0 | none (even "always switch" gives +5.0) |
| 0 | +1.9 | +1.8 | +1.3 | +0.4 | 0 |
| -0.005 | -0.1 | +0.3 | +0.4 | +0.1 | 0.9 SE |
| -0.010 | -1.4 | -0.5 | -0.1 | 0.0 | 1.8 SE |

- **[Calculation]** The best threshold is (expected harm) x SE^2 / tau^2. With tau 0.02 it falls to 0.2 SE and 0.45 SE for the last two rows.
- **[Inference]** A threshold protects against bad ideas, not against noise as such. For ideas with a real prior reason, a high bar throws away true gain. For ideas tried "to see what happens", 1 to 2 SE is the right bar, and at an expected harm of 0.01 almost nothing is worth testing.

**One candidate per knob, or a grid?** [Calculation; gains in trial C x 0.001; the best public candidate of the knob is taken if it shows any gain. Assumptions: candidates inside a knob correlate 0.99 with each other and 0.9 with the incumbent; tau 0.01; true spread inside a knob 0.003]

| Candidates per knob | True gain per knob | True gain per submission | Shown gain per knob |
|---|---|---|---|
| 1 | +1.9 | +1.9 | +8.2 |
| 3 | +2.8 | +0.9 | +10.7 |
| 5 | +3.1 | +0.6 | +11.6 |
| 9 | +3.5 | +0.4 | +12.7 |

- **[Inference]** A grid adds a little true gain per knob and much more optimism. Per submission it is three to five times less productive than a new knob. Since we have more submissions than good ideas, a grid of 3 on a knob that passed is acceptable. A grid of 9 is not.

**"Bagging the public feedback"** [Inference]
- The public noise is frozen. The same 121 patients score every submission, so resubmitting cannot average it away.
- What can be averaged is training noise (seeds). Do that inside one submission, by averaging many seeds before submitting. Then the leaderboard never sees seed luck.
- Seed-only submissions are useful once, to learn how large seed noise is on the leaderboard. They must never be used to pick a seed. In the CMI seed table (section 3), public and private scores across the ten seeds had a correlation of -0.78 [Calculation from the published table; ten points only].

**Decision rules for the trial loop** [Inference, built on the calculations above]

| # | Rule | Number |
|---|---|---|
| 1 | Write the list first. Each knob gets: the change, the prior reason, the expected direction, and its type (planned or exploratory) | 10 to 20 trial knobs in total |
| 2 | One submission per knob. Registry predictions frozen. Seeds averaged inside the submission | |
| 3 | Before submitting, compute rho against the incumbent and the SE | SE in score = 0.028 x sqrt(1 - rho); use 0.032 x sqrt(1 - rho) at rho 0.98 or more |
| 4 | Read the result on three levels only | up by 1 SE or more, down by 1 SE or more, in between |
| 5 | Planned knob: up means switch, down means keep, in between means take the fixed 50/50 rank average | at rho 0.9 the band is +/-0.009 in score |
| 6 | Exploratory knob: switch only at +1 SE or more, otherwise keep. No average | at an expected harm near 0.01 in trial C, use +2 SE or skip the test |
| 7 | Never fit a weight, a threshold or a seed to public scores. Never test more than 3 values of one knob | |
| 8 | Book the shrunk gain, not the shown gain | believe 25% of a shown trial gain at rho 0.9 until our log supports more (up to 55%) |
| 9 | Subtract the optimism from our public score when planning | about 0.002 of score per comparison made |
| 10 | Stop when the list is done. Stop early if, after 10 or more comparisons, the results look like pure noise (section 7). Freeze one week before the deadline | |

### Gaps
- Smith and Winkler, Lee and Shen, and Caruana et al. were seen only as abstracts or search results. Secondary descriptions say Caruana's fixes for a small selection set are selection with replacement, starting from the best few models, and bagging; I could not read the paper itself ([PDF](https://www.cs.cornell.edu/~alexn/papers/shotgun.icml04.revised.rev2.pdf) not readable).
- I found no paper that studies a search with about 200 evaluations on a fixed noisy validation set of about 100 cases and a ranking metric.
- The three-zone result rests on the "truth plus own noise" model. It has not been checked on real survival models. A registry CV check of blend gains at rho 0.8 to 0.95 would settle it.
- The mixes of ideas (planned, neutral, exploratory) are my assumptions.

---

## 5. Evidence from past Kaggle competitions with small test sets and large shake-ups

### Takeaway
Where the public set was small, the people who finished well chose by repeated cross-validation, kept models simple, and used the second pick to hedge the one thing they were unsure about. The people who fell had followed public scores or public notebooks tuned to them. No past case had our problem of a half with no usable cross-validation, so these lessons transfer as habits (stability checks, simple averages, hedged picks), not as "trust CV".

### Cited Findings
| Competition | What happened and what was said | Selection rule that worked or failed | Source |
|---|---|---|---|
| OSIC lung fibrosis 2020 | The winner titled the write-up "mostly unpredictable". Public notebooks tuned to the leaderboard failed in private, as the winner had expected. Validation did not correlate with the leaderboard | Dropped parts that made no sense on logic (a doubtful feature, extreme blend weights on a weak model type). Discarded a model only when it was bad on both validation and leaderboard. Called the final choice "a black box" | [1st place](https://www.kaggle.com/competitions/osic-pulmonary-fibrosis-progression/discussion/189346) |
| OSIC 2020 | "Public LB has not so much data, so you don't need to care about Public LB so much" | Picked the best CV submission. It was the competitor's best private submission | [6th place](https://www.kaggle.com/competitions/osic-pulmonary-fibrosis-progression/discussion/189220) |
| Mercedes-Benz 2017 | Shake-up index 0.146 overall and 0.240 in the top 10% (mean absolute rank change divided by number of teams). Largest fall: 3,564 places. One faller: a simpler model would have put them in the top 30 | | [Shake-up report](https://www.kaggle.com/competitions/mercedes-benz-greener-manufacturing/discussion/36103) |
| Mercedes-Benz 2017 | Winner used 30-fold CV before every decision. Three of the five final submissions would each have won. The simple average of the two final models was the best (0.55551 against 0.55530 and 0.55536) | Choose by CV. Average the finalists | [1st place](https://www.kaggle.com/competitions/mercedes-benz-greener-manufacturing/discussion/37700) |
| Mercedes-Benz 2017 | A top finisher used 20-fold CV averaged 10 times and a 4-feature model: "Thats how you end up in style with less luck involved" | Repeated CV, very small model | [raddar](https://www.kaggle.com/competitions/mercedes-benz-greener-manufacturing/discussion/36136) |
| Mercedes-Benz 2017 | Worked on two parallel tracks "with the goal of selecting one submission from each". One track built on the top public notebook, because "you cannot ignore the highest-scoring public kernels" | Two picks from two different lines of work. CV gains under 0.001 treated as zero | [2nd place](https://www.kaggle.com/competitions/mercedes-benz-greener-manufacturing/discussion/36390) |
| LANL Earthquake 2019 | "The public LB gave bad feedback for private LB... it took me a while to completely ignore public LB, but it was necessary." One final model used four features | Made the training data resemble the test data first (kept a feature only if a train-versus-test distribution test did not reject; resampled training segments). Then trusted a plain 3-fold CV on that data | [1st place](https://www.kaggle.com/competitions/LANL-Earthquake-Prediction/discussion/94390) |
| LANL 2019 | "I only trust my CV and do not rely on LB probing." Capping predictions with knowledge of the public set improved the public score from 1.245 to 1.236; the author lists it as how to overfit the public set | The team could not agree on how to reweight training data. They spent the two picks on the two schemes. One was clearly better in private | [7th place, CPMP](https://www.kaggle.com/competitions/LANL-Earthquake-Prediction/discussion/94407) |
| LANL 2019 | A huge shake-up was predicted six weeks before the end, because the data held only 16 independent earthquake cycles: "16 is a very low number" | Count independent units, not rows | [CPMP](https://www.kaggle.com/competitions/LANL-Earthquake-Prediction/discussion/90281) |
| ICR 2023 | A 4-time grandmaster called it a lottery during the competition: "cross-validation is useless, leaderboard is useless, models are validated on 1-2 data points" | None claimed | [raddar](https://www.kaggle.com/competitions/icr-identify-age-related-conditions/discussion/420342) |
| CIBMTR survival 2025 | 4-fold CV repeated over 20 to 100 split seeds. The team simulated public and private splits on out-of-fold predictions. The real public set sat near the 75% point of their simulated score spread | Made the second pick "more private-oriented": lower public score, better simulated and real private score | [3rd place](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574) |
| CIBMTR 2025 | A step that helped CV by 0.0005 and helped public cost 0.0015 in private (about 50th became 854th). Another top team saw the same gain but found it unstable across folds | Fold stability as a gate | [Chris Deotte](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/567566) |
| CIBMTR 2025 | Advice before the deadline: hedge the two picks "with diversity". A commenter: take the best on the leaderboard and the best in CV | Hedge | [Ravi Ramakrishnan](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566228) |
| CMI internet use 2024 | Winner: "luck played a major role... I was especially lucky actually selecting the best possible notebook." Used CV repeated 10 to 20 times and 39 hand-picked features. "The LB-score itself was mostly ignored" | Repeated CV. Leaderboard used only to see seed variance | [1st place](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/552638) |
| CMI 2024 and ICR 2023 | One competitor rose from 1,773rd to 151st (ICR) and from about 2,425th to 60th (CMI) | Trust CV, no tuning, simplest ensemble. Chose the ensemble although one single model had a better CV | [Jaewook Kim](https://www.kaggle.com/competitions/child-mind-institute-problematic-internet-use/discussion/552501) |

- **General rule in a standard text.** Pick one submission that is best on the leaderboard and one that is best on local validation. If the leaderboard is not trusted (small or non-random samples), pick two strong models or ensembles that are very different from each other. [Published, read as a chapter summary] — [The Kaggle Book, validation chapter](https://alibakh62.github.io/pages/content/book_summary/the_kaggle_book/designing_good_validation.html)
- **A map of competition types.** "Trust CV" when the public set is small and training data are plentiful. "Trust LB" when public and private are alike but training data differ from the test. "Lottery" when test sets are small or the metric is unstable. [Published, slides] — [Jack (rsakata) 2025](https://speakerdeck.com/rsakata/shake-upwoke-xue-suru)
- **When the leaderboard may be trusted.** Only if the K-fold CV follows the same trend as the public leaderboard. [Published, slides] — [Mark Peng](https://www.slideshare.net/markpeng/general-tips-for-participating-kaggle-competitions)

### Inferences
- **[Inference] Our registry half is a "Trust CV" case. Our trial half is a "Trust LB" case by structure and a "Lottery" case by size.** No past competition in this list combined the two. The winners' main tool, repeated CV, does not exist for our trial half.
- **[Inference] What still transfers to the trial half:**
  1. Stability gates. A change must hold across seeds, and on the registry across folds. A change that needs one particular seed is noise.
  2. Simple averages of finalists did at least as well as either finalist (Mercedes winner, CIBMTR 3rd).
  3. The second pick was used to hedge the single biggest open question (LANL 7th, CIBMTR 3rd, Mercedes 2nd). For us that question is the trial path.
  4. Logic first. The OSIC winner removed parts that scored well in public but made no sense. That is our "prior reason" rule.
  5. Count independent units. Our unit is about 60 public trial events.
- **[Inference] What fell:** fitting to public scores, copying public notebooks tuned to them, and small post-processing gains accepted because CV and public agreed by a hair (CIBMTR).
- **[Calculation]** In the CMI seed table (section 3), the seed with the best public score had one of the worst private scores, and the correlation over ten seeds was -0.78. Picking among near-copies by public score was worse than a coin flip there.

### Gaps
- Santander Value 2018 was not covered. Its shake-up came from a data leak, which is a different mechanism.
- Cheng-Tao Chu's post on selecting final models could not be opened (site down, summary page blocked). A search result says it advises picking a diverse subset; this is unverified.
- A search result mentions a rule of thumb "score = X x CV + (1 - X) x LB, with X = 0.5" and "trusting CV is right 90% of the time". I could not find the source deck, so I do not rely on it.
- Kaggle comment threads were cut short in my copies. Main posts were read in full.
- The sizes of the public test sets in OSIC, ICR and CMI were not verified.
- I found no survival competition, other than CIBMTR, with a public post-mortem on submission selection.

---

## 6. Two final picks where the better one counts: how different should they be?

### Takeaway
The value of a second pick is about 0.4 x the SD of the private score difference between the two picks. A near-copy (rho 0.99) is worth about 0.001 of score. A pick whose trial path is really different (rho 0.8 to 0.9) is worth 0.003 to 0.005, and stays the better choice even if its expected score is 0.005 to 0.008 lower. So give both picks the same registry path, and make the trial paths differ on purpose.

### Cited Findings
- **Standard advice.** One pick by leaderboard and one by validation; if the leaderboard is not trusted, two strong and very different models. [Published, chapter summary] — [The Kaggle Book](https://alibakh62.github.io/pages/content/book_summary/the_kaggle_book/designing_good_validation.html)
- **Hedging the open question.** LANL 7th place used the two picks for two competing weighting schemes. CIBMTR 3rd place made one pick public-oriented and one private-oriented. Mercedes 2nd place took one pick from each of two separate lines of work. [Published] — [LANL 7th](https://www.kaggle.com/competitions/LANL-Earthquake-Prediction/discussion/94407), [CIBMTR 3rd](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574), [Mercedes 2nd](https://www.kaggle.com/competitions/mercedes-benz-greener-manufacturing/discussion/36390)
- **A closed form exists for the mean of the larger of two correlated normal variables.** It goes back to Clark (1961) and is restated by Nadarajah and Kotz (2008). [Published; I saw only a search result and an abstract that refers to the closed form] — [Nadarajah & Kotz 2008](https://gwern.net/doc/statistics/order/2008-nadarajah.pdf), [Bergman et al. 2021](https://arxiv.org/abs/2112.07002)

### Inferences
- **[Calculation] Formula.** Let the two picks have expected private scores m1 and m2 = m1 - D, and let theta be the SD of the difference between their private scores. Then the expected gain from holding both, over holding pick 1 alone, is theta x [phi(a) - a x Phi(-a)] with a = D / theta. For D = 0 this is theta / sqrt(2 pi) = 0.40 x theta. I checked the formula against 4 million random draws (agreement to 3 digits).
- **[Calculation] theta has two parts.** Sampling noise on the 225 private trial patients (section 2, halved to score units), and our uncertainty about which path is truly better (tau_d, an Assumption). theta = sqrt(sampling^2 + tau_d^2). The registry half cancels when both picks share it.

**Expected gain from the second pick, score x 0.001** [Calculation]

| Second pick's trial path | Sampling SD of the score difference | Gain if equal expected score | if expected 0.002 lower | if 0.005 lower |
|---|---|---|---|---|
| Near-copy, rho 0.99 | 0.0022 | 0.9 | 0.2 | 0.0 |
| rho 0.95 | 0.0047 | 1.9 | 1.0 | 0.3 |
| rho 0.90 | 0.0064 | 2.6 | 1.7 | 0.8 |
| rho 0.80 | 0.0090 | 3.6 | 2.7 | 1.6 |
| rho 0.90, and true difference uncertain by 0.005 of score | theta 0.0081 | 3.3 | 2.4 | 1.3 |
| rho 0.80, same | theta 0.0103 | 4.1 | 3.2 | 2.1 |
| rho 0.90, true difference uncertain by 0.010 | theta 0.0119 | 4.7 | 3.8 | 2.7 |
| rho 0.80, same | theta 0.0135 | 5.4 | 4.4 | 3.2 |

- **[Calculation] How much expected score a different pick may give up** and still beat a near-copy as second pick: 0.005 at rho 0.9 and 0.008 at rho 0.8 from sampling noise alone. With an uncertainty of 0.005 about the true difference: 0.007 and 0.010.
- **[Inference]** These figures agree with the 0.003 to 0.005 found by simulation in `09_leaderboard_noise.md`. The new point is the split: about 0.001 for a near-copy against 0.003 to 0.005 for a different path, so the choice of second pick is worth 0.002 to 0.004 of score.
- **[Inference]** Because the better pick counts, spread in the second pick is an asset. That is the logic of "one safe pick and one bold pick". It only pays where our uncertainty is large, which is the trial half.

**Final-selection rules** [Inference]

| # | Rule | Reason |
|---|---|---|
| 1 | Both picks use the same registry path: the best by repeated CV | CV already settles the registry half, so a hedge there buys little |
| 2 | Pick 1: the trial path that came out of the disciplined loop (section 4) | Best estimate with leaderboard evidence, after shrinkage |
| 3 | Pick 2: a trial path that used no leaderboard feedback at all, fixed from prior evidence. If none is good enough, the strongest different path | Hedges the risk that our own loop overfitted. Matches "one by leaderboard, one by validation" for a half with no validation |
| 4 | Aim for rho of 0.9 or lower between the two trial paths | Gain of 0.003 to 0.005 instead of 0.001 |
| 5 | Pick 2 may trail pick 1 by up to about 0.005 (rho 0.9) or 0.008 (rho 0.8) in expected score. Count leaderboard evidence only after shrinkage | Break-even from the table |
| 6 | Never choose between near-copies (rho 0.95 or more) by public score. Average them | Their public difference has an SE of 0.003 to 0.007 of score and almost no value as a second pick |
| 7 | Write the two picks' definitions down one week before the deadline | Stops a last-day public jump from deciding |

### Gaps
- I found no published theory or simulation on choosing two final submissions. The analysis is mine and uses a normal approximation.
- tau_d, our uncertainty about the true difference between two trial paths, is a judgement call.
- The formula treats the expected scores as known. In practice they are themselves noisy, which argues for a little more spread, not less.
- I did not read the Nadarajah and Kotz paper itself.

---

## 7. How to combine local cross-validation (registry only) with leaderboard feedback (both halves) into one decision

### Takeaway
Do not blend the two into one number for the trial half. Registry CV decides registry changes. A shrunk leaderboard difference plus the prior reason decides trial changes. CV is used on the trial path only for things that do not depend on the population (seed noise, rho, the SE, blend behaviour) and as a veto against a trial model that is bad on every kind of evidence.

### Cited Findings
- **Check agreement before trusting either.** Build a local CV and check whether its scores move with the public leaderboard. A systematic difference is a red flag that validation does not match the test data. [Published, chapter summary] — [The Kaggle Book](https://alibakh62.github.io/pages/content/book_summary/the_kaggle_book/designing_good_validation.html)
- **Trust the leaderboard only if CV follows the same trend.** [Published, slides] — [Mark Peng](https://www.slideshare.net/markpeng/general-tips-for-participating-kaggle-competitions)
- **When training data differ from the test, the leaderboard is the safer judge, if it is reasonably large.** [Published, slides] — [Jack (rsakata) 2025](https://speakerdeck.com/rsakata/shake-upwoke-xue-suru)
- **Repair the CV instead of dropping it.** The LANL winners resampled training data until its feature distributions matched the test set, kept only features that passed a train-versus-test distribution test, and then trusted CV on that data. [Published] — [LANL 1st place](https://www.kaggle.com/competitions/LANL-Earthquake-Prediction/discussion/94390)
- **A CV that mimics the submission process.** A nested CV (hold out one block, run CV on the rest, average the models on the block) correlated "very good" with the public leaderboard where a plain CV did not. The same team also reweighted training data towards the test distribution. [Published] — [LANL 7th, CPMP](https://www.kaggle.com/competitions/LANL-Earthquake-Prediction/discussion/94407)
- **CV as a veto only.** The OSIC winner found no correlation between validation and leaderboard, and used one rule: a model bad on both was dropped. [Published] — [OSIC 1st place](https://www.kaggle.com/competitions/osic-pulmonary-fibrosis-progression/discussion/189346)
- **Simulate the split.** The CIBMTR 3rd place team tracked simulated public and private scores from out-of-fold predictions and chose by them. [Published] — [CIBMTR 3rd place](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574)
- **Differences travel better than levels.** The difference between two C-indices on the same patients was not biased by censoring (under 0.0001), while single C values were (0.012 to 0.084). [Published] — [Kang et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4314453)

### Inferences
**Who decides what** [Inference]

| Decision | Registry CV | Public leaderboard | Prior evidence |
|---|---|---|---|
| Registry model change | Decides (about 85%, per `09_leaderboard_noise.md`) | Bug check only: investigate a drop of 2 SE or more | Tie-breaker |
| Trial model change | No vote on the ranking | Decides, after shrinkage (sections 3 and 4) | Sets whether the knob is "planned" or "exploratory", and so the threshold |
| Seed noise, rho, SE, gain from averaging two models | Measured here, for free | Not needed | |
| Trial model that is far worse on registry CV and has no prior reason | Veto | | |

- **[Calculation] One formula for a trial change.** Let d be the public change in trial C with standard error s. Let g be the registry CV change, b the slope that turns a registry gain into an expected trial gain, and v the spread of true trial gains around that expectation. Best estimate of the true trial gain = (d / s^2 + b x g / v) / (1 / s^2 + 1 / v). If CV ranks trial models in the wrong order, b is zero or negative. Set b = 0. The estimate then becomes kappa x d, with kappa = v / (v + s^2). CV drops out. This is the same shrinkage as in section 3.
- **[Calculation] Learn kappa from our own log.** For each trial comparison compute z = d / SE. If all changes were noise, the mean of z^2 would be 1. Estimate kappa = max(0, 1 - 1 / mean(z^2)). Under pure noise the mean of z^2 has an SD of sqrt(2 / K): 0.45 after 10 comparisons, 0.37 after 15, 0.32 after 20. So a mean of z^2 above about 1.7 after 15 comparisons is evidence that some changes are real. A mean near 1 says the loop is reading noise, and is the signal to stop (rule 10 in section 4).
- **[Inference] One index for final candidates.** Compare candidates by 0.5 x (registry CV gain) + kappa x (public score gain from trial-only steps). The first term is half of a C gain because the registry is half the score. The second term is already in score units. Use kappa = 0.25 until the log supports more. This replaces a single blended weight on the total leaderboard score, which is only needed when a submission changed both halves at once. We should not make such submissions.
- **[Calculation] Can a "trial-like" CV be validated against the leaderboard?** Hardly. Such a proxy (registry patients who look like trial patients, or reweighted CV) would have to rank already-tested knobs as the leaderboard did. A correlation estimated from K pairs has an SE of about 1 / sqrt(K - 3): 0.38 for 10 knobs, 0.29 for 15. And because each leaderboard result is mostly noise, even a perfect proxy would show a correlation of only about sqrt(kappa), 0.5 to 0.75. So with fewer than about 20 comparisons a proxy cannot be confirmed or refuted.
- **[Inference]** Treat a trial-like CV as part of the prior reason for a knob. It can move a knob from "exploratory" to "planned". It cannot overrule a clear leaderboard result, and a single leaderboard result cannot overrule it either.
- **[Inference] When the two disagree.** On a registry change: CV wins, and a leaderboard drop of 2 SE or more means look for a bug or a train-test mismatch. On a trial change: the registry CV has no vote, so there is no disagreement to resolve. A trial change that helps on the leaderboard and hurts registry CV is not a contradiction, because the two paths are separate.

### Gaps
- I found no paper on combining validation on one population with small-sample feedback on another for a survival ranking metric. The formula is the textbook normal-normal update applied by me.
- The slope b and the spread v cannot be estimated well from 10 to 20 comparisons. That is why the default is b = 0.
- We assume the public and private trial patients are a random split of one population. If they are split by site or by date, every "carries to private" figure in this note is too optimistic. I found no statement from the host on this.
- I did not review methods that use a small labelled set to correct a large proxy set (for example prediction-powered inference). They may offer a more formal version of the same idea.
