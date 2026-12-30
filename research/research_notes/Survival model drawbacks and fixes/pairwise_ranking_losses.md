# Pairwise and other ranking losses for censored survival data: drawbacks, and what measurably raises Harrell's C at about 1,000 patients

Notes written 28 Dec 2026. Scope: only what is new or more specific than `research/literature/05`, `08`, `10` and `REPORT.md`.

How to read these notes:

- **Pair ranker** = a model trained on "which of two patients progressed first". **Cox** = the standard survival model, trained on the Cox partial likelihood. **C** = Harrell's C-index unless stated otherwise. **Uno's C** = a C-index that re-weights pairs to correct for censoring (IPCW weights).
- "Cited Findings" are what the sources say, in my words. "Inferences" are my own reasoning or my own small tests, and are marked as such.
- Each source is tagged **[full]** (I read the full text), **[partial]** (most of the text; some numbers were only in figures or images) or **[abstract]**.
- ΔC always means "ranking method minus Cox-type comparator".

---

## 1. Does a pairwise surrogate of the C-index beat the Cox partial likelihood in honest out-of-sample tests at small n?

### Takeaway

No, not reliably. Across about 15 sources the usual result is "about the same as Cox, inside the noise" (typical |ΔC| ≤ 0.01, sign varies), and ranking-only SVMs are often clearly worse (−0.03 to −0.12). Ranking losses win by 0.02 or more only under conditions we do not have: a mis-specified or unpenalised Cox comparator, very few strong markers with non-proportional hazards, very heavy censoring scored by Uno's C, or deep image encoders.

### Cited Findings

Head-to-head numbers (test or cross-validated; SD or SE in brackets where given):

| Source, read status | Data | Ranking method vs comparator | ΔC |
|---|---|---|---|
| Raykar, Steck et al. 2007 [full] | 5 clinical sets, n = 149 to 477, 11% to 70% censored, linear models, 5-fold CV | Mean test C over the 5 sets (my average of their Table 2): Cox 0.648, log-sigmoid pair loss 0.698, exponential pair loss 0.698. Per set, Cox / log-sigmoid / exponential: MAASTRO (n=285) 0.57 / 0.60 / 0.64; SUPPORT-1 (477) 0.74 / 0.77 / 0.79; SUPPORT-2 (314) 0.63 / 0.68 / 0.68; SUPPORT-4 (149) 0.68 / 0.74 / 0.73; MELANOMA (191) 0.62 / 0.70 / 0.65. Fold SD 0.02 to 0.12 | +0.05 in CV, but on the fixed 30% hold-out only +0.008 (log-sigmoid) and +0.026 (exponential): 0.660 / 0.668 / 0.686 |
| Fouodo et al. 2018 (R package survivalsvm) [full] | veteran (n=137), leuk_cr (130), leuk_death (130), GBSG2 (686), MCLC (168); 5 × 10-fold nested CV | Cox: 0.71 / 0.73 / 0.70 / 0.68 / 0.61. Ranking-only SVM, nearest-neighbour pairs, linear: 0.68 / 0.61 / 0.62 / 0.60 / 0.61. Ranking-only SVM, all pairs, linear: 0.62 / 0.64 / 0.65 / 0.56 / 0.58. Hybrid ranking + regression SVM, additive kernel: 0.71 / 0.72 / 0.72 / 0.68 / 0.61. Forest: 0.70 / 0.70 / 0.72 / 0.69 / 0.60. SD 0.02 to 0.19 | Ranking-only: −0.03 to −0.12 on four of five sets. Hybrid: −0.01 to +0.02 |
| Pölsterl et al. 2016 (kernel survival SVM) [full] | AIDS (n=1,151, 96 events), coronary disease (1,106 patients, 56 features, 149 events), Framingham (4,892, 1,166 events), veteran lung (137), WHAS (500, 215 events); 5-fold CV | Harrell's C, kernel pair SVM vs Cox: 0.759/0.770, 0.739/0.768, 0.778/0.785, 0.676/0.716, 0.768/0.770. Linear pair SVM: 0.767, 0.706, 0.780, 0.716, 0.770. Uno's C, kernel SVM vs Cox: 0.711/0.663, 0.780/0.732, 0.732/0.742, 0.664/0.712, 0.772/0.773 | Harrell: mean −0.018 (kernel), −0.014 (linear). On the set closest to ours in size and width (coronary): −0.029 and −0.062. Uno: +0.048 on the two sets with 86% to 92% censoring, −0.001 to −0.048 on the other three |
| Luck et al. 2018 [full] | COLON (n=929), AIDS3 (3,985), SUPPORT2 (9,105); small neural net; 5-fold, SE in brackets | COLON: Cox 0.6466 (0.004); sigmoid pair loss 0.6422 (0.006); hinge 0.6398 (0.011); log-sigmoid 0.6336 (0.005); exponential 0.6196 (0.009). AIDS3: Cox 0.5484; ranking 0.5528 to 0.5573. SUPPORT2: Cox 0.8490; ranking 0.8496 to 0.8553 | n=929: −0.004 to −0.027. Larger sets: +0.001 to +0.009 |
| Chen et al. 2013 (GBMCI: boosted trees on a smoothed C) [full] | METABRIC breast cancer, 1,001 train / 980 test, one split, 50 repeats; events not reported | Clinical features only: GBMCI 0.7107, boosted Cox 0.7039, stepwise Cox 0.7042. Other feature sets vs boosted Cox: +0.002 to +0.019; one setting −0.0004 | +0.007 on clinical features |
| Mayr and Schmid 2014 (C-index boosting with Uno weights) [partial] | Simulation from a log-logistic AFT model whose 4 true markers also change the scale, so hazards are not proportional; 100 runs; Uno's C | n=100, 5 predictors, 50% censored: 0.764 vs Cox lasso 0.731 and Cox ridge 0.739 (true model 0.779). n=500: 0.778 vs 0.759 / 0.760. n=100, 30 predictors: 0.689 vs 0.673 / 0.637. 70% censored: 0.668 vs 0.628 / 0.593 | +0.02 to +0.08 against the wrong (PH) model |
| Mayr, Hofner, Schmid 2016 [partial; last 11% not read] | Simulation n=200, 50 to 1,000 predictors; breast cancer data n=196, about 41 events, 80 predictors; Uno's C, medians | 1,000 predictors, 4 true: C-boosting 0.789, Cox lasso 0.815, C-boosting + stability selection 0.815 to 0.840. 40 true predictors: 0.698 vs lasso 0.578, and stability selection hurts (0.534 to 0.642). Real data: 0.736 vs lasso 0.652 | −0.03 to +0.12 depending on sparsity |
| Kvamme et al. 2019 (DeepHit = likelihood + ranking term) [full] | METABRIC (n=1,904), Rot. & GBSG (2,232), SUPPORT (8,873), FLCHAIN (6,524); time-dependent C | DeepHit / neural Cox / linear Cox: 0.675 / 0.636 / 0.628; 0.670 / 0.674 / 0.666; 0.642 / 0.611 / 0.598; 0.792 / 0.790 / 0.790. DeepHit was tuned on C, the others on likelihood, and had the worst Brier score on 3 of 4 sets | −0.004 to +0.047 |
| Vauvelle et al. 2023 (Diffsurv; with 2 patients per comparison it equals a pair loss) [full] | METABRIC (1,904), NWTCO (4,028), FLCHAIN (6,524), SUPPORT (8,873); 5 folds, SD in brackets | METABRIC 0.623 (0.012) vs Cox loss 0.615 (0.018); NWTCO 0.691 vs 0.690; FLCHAIN 0.787 vs 0.787; SUPPORT 0.599 (0.004) vs 0.584 (0.004) | 0.000 to +0.015; only the SUPPORT gap is large against its SD |
| Chen, Wang, Wang, July 2026 preprint (sigmoid concordance loss, "SCL") [full, incl. supplement; not peer reviewed] | 10 tabular sets (n = 228 to 9,105), same neural net, only the loss changes; 5-fold × 3 seeds | Tabular mean: SCL 0.785, Cox loss 0.781, forest 0.786, DeepHit 0.760, TripleSurv 0.693. GBSG (n=686): 0.659 vs 0.658 (forest 0.676). WHAS500: 0.749 vs 0.742. lung (n=228): 0.611 vs 0.589. METABRIC (1,904; 801 events): 0.725 vs 0.733 (forest 0.791). Imaging cohorts, n = 197 to 727: 0.607 vs 0.586; 0.626 vs 0.611; 0.691 vs 0.683; 0.634 vs 0.610 | Tabular +0.004 on average, −0.008 to +0.022 over the nine sets I could read. Images +0.008 to +0.024 |

- The original ranking paper concludes that the pair loss is slightly ahead of Cox but that the difference does not look significant. It also explains why: maximising the Cox partial likelihood approximately maximises a lower bound on C, and the log-sigmoid pair loss arises directly from the proportional-hazards model. — [Raykar, Steck et al. 2007](https://papers.neurips.cc/paper_files/paper/2007/file/33e8075e9970de0cfea955afd4644bb2-Paper.pdf)
- In that paper the ridge penalty of the two ranking methods was chosen by 5-fold CV; no penalty is described for the Cox comparator. — [Raykar, Steck et al. 2007](https://papers.neurips.cc/paper_files/paper/2007/file/33e8075e9970de0cfea955afd4644bb2-Paper.pdf)
- On 6 clinical and 3 high-dimensional data sets, SVMs with regression constraints did significantly better than SVMs with ranking constraints only; regression-only and combined models were comparable on clinical data. The abstract gives no Cox numbers. — [Van Belle et al. 2011, abstract only](https://pubmed.ncbi.nlm.nih.gov/21821401/)
- The best survival SVMs and the best reference models (Cox, forest, boosting) differed only slightly, while the differences between SVM variants and kernels were large. — [Fouodo et al. 2018](https://journal.r-project.org/archive/2018/RJ-2018-005/RJ-2018-005.pdf)
- Across five data sets, significance tests found the kernel pair SVM, two simpler pair SVMs, the linear pair SVM and Cox comparable. The authors prefer the kernel pair SVM when censoring is high and note that Cox often did very well on the real data. — [Pölsterl et al. 2016](https://arxiv.org/abs/1611.07054)
- Numbers for the neural-net comparison of pair losses and Cox. — [Luck et al. 2018](https://arxiv.org/abs/1806.01984)
- Numbers for boosted trees on a smoothed C. — [Chen et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3853154/)
- Numbers for C-index boosting; the authors place its strength in settings where proportional hazards is violated. — [Mayr and Schmid 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0084483); [Mayr, Hofner, Schmid 2016](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-016-1149-8)
- DeepHit had the best discrimination overall but paid for it with poorly calibrated survival estimates. — [Kvamme et al. 2019](https://www.jmlr.org/papers/volume20/18-424/18-424.pdf)
- Diffsurv numbers. — [Vauvelle et al. 2023](https://arxiv.org/abs/2304.13594)
- The 2026 preprint describes its own result as a loss that "matches rather than beats" the standard losses on C. Its claimed advantage is different: the loss value tracks C during training (rank correlation 0.96 to 0.99, against −0.11 to 0.53 for likelihood losses). — [Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)
- Theory: a correctly specified likelihood model (Cox, AFT) is consistent for the C-index. A mis-specified Cox model does not converge to the best ranking. The smooth C-index is non-convex, and a badly chosen smoothing value can hurt the fitted model. — [Nowak-Vila, Elgui, Robin 2023, AISTATS](https://arxiv.org/abs/2302.12059) [full; results only in a figure]
- Sample size: on data simulated with non-linear but proportional hazards, plain Cox was best at 300 patients; boosted trees needed 600 to pass it, two neural models 1,200, and forest, DeepHit and DSM 2,400. The authors call Cox very robust at small sample sizes even when its assumptions fail. — [Birolo et al. 2025](https://arxiv.org/abs/2504.17568) [full; numbers in figures]
- In survival forests, splitting on Harrell's C instead of the log-rank statistic helps in smaller clinical studies and when censoring is high; log-rank splitting is better with many noise variables. Real data there: n = 64 to 160. — [Schmid, Wright, Ziegler 2016](https://arxiv.org/abs/1507.03092) [full; differences shown only in box plots]
- Kaggle CIBMTR 2025 (28,800 synthetic patients). 2nd place trained a neural net on a pair loss, `tanh(risk_j − risk_i)` averaged over pairs where patient i had the event first, with an auxiliary event-classification loss and tree regression predictions as inputs. It was used only as one rank-averaged member next to the main two-part model. — [2nd place write-up](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522) [full post, read through the Kaggle CLI]
- Same contest, 3rd place: ranking models were the weaker model family for them. — [3rd place write-up](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574)
- Another CIBMTR solution used a TabM network with a hinge pair loss with margins over all valid pairs; it reports no scores. — [GitHub: cibmtr-2025-competition](https://github.com/mert-byrktr/cibmtr-2025-competition)
- Already in our file 05, repeated only for completeness: the neutral benchmark of 34 data sets found survival SVMs significantly worse than Cox. — [Burk et al.](https://arxiv.org/abs/2406.04098)

### Inferences

- (My reading) The answer to "is the usual finding no better than Cox?" is yes. Our own result, pair ranker 0.639 against ridge Cox 0.641, sits exactly where the literature puts it.
- (My reading) Conditions under which the ranking loss wins by 0.02 or more, and whether they apply to us:

| Condition in the literature | Size of win | Do we have it? |
|---|---|---|
| Comparator is an unpenalised or badly tuned Cox on n < 500 (Raykar) | +0.05 in CV, +0.01 to +0.03 on hold-out | No. Our Cox has a tuned ridge penalty |
| True model has a handful of strong markers and non-proportional hazards (Mayr) | +0.02 to +0.08, Uno's C | Partly. Our hazards are mildly non-proportional (HR per SD 2.04 in year 1, 1.47 later), but effects fade and do not cross, and we have many weak features, the setting where their method lost ground |
| 85% or more censoring, scored with Uno's C (Pölsterl) | +0.05 | No. 47% censored, scored with Harrell's C |
| Deep image encoder trained end to end on n < 1,000 (2026 preprint) | +0.01 to +0.02 | No |
| Neural net with several thousand patients (Luck, Kvamme, Diffsurv) | 0.00 to +0.05 | No |

- (My reading) The 0.05 gain in Raykar's cross-validation shrinks to 0.01 to 0.03 on their own hold-out sets and their fold SDs are 0.02 to 0.12, so it should not be quoted as a 0.05 gain.
- (My reading) In the 2026 preprint several tabular sets score far above the usual benchmark level for every method (PBC 0.97 to 0.995, FLCHAIN 0.93, SUPPORT 0.89; Kvamme reports 0.79 and 0.60 to 0.64 for the last two). Their preprocessing probably keeps outcome-related columns. Loss-against-loss differences inside the paper are still like for like, but I would not lean on those three rows.

### Gaps

- I could not read the full text of Van Belle et al. 2011 (paywalled) or Pölsterl et al. 2015 (ECML paper; the poster and slides are blocked). Their per-dataset Cox comparisons are missing here.
- Mayr and Schmid's real-data medians for ridge Cox and Cox boosting are only in a figure.
- No source compares a logistic pair loss with a ridge Cox on the same polynomial kernel at n near 1,000. Our own measurement (0.639 vs 0.641) is the only data point for that exact design.

---

## 2. Which surrogate works best (logistic, exponential, hinge, squared hinge, sigmoid with a temperature)? Any evidence on temperature or margin?

### Takeaway

There is no consistent winner among surrogates; differences are 0.00 to 0.01 and change sign between data sets. The exponential loss is the riskiest at our size (worst by 0.027 at n = 929). Temperature matters only at the extremes, and for our model it is mathematically the same knob as the ridge penalty, which we have already swept.

### Cited Findings

- Same network, five losses, three data sets (C × 100, SE in brackets). COLON n=929: Cox 64.66 (0.44), sigmoid 64.22 (0.61), hinge 63.98 (1.12), log-sigmoid 63.36 (0.52), exponential 61.96 (0.91). AIDS3 n=3,985: exponential 55.73, hinge 55.41, sigmoid 55.35, log-sigmoid 55.28, Cox 54.84. SUPPORT2 n=9,105: sigmoid 85.53, log-sigmoid 85.44, exponential 85.35, hinge 84.96, Cox 84.90. — [Luck et al. 2018](https://arxiv.org/abs/1806.01984)
- Exponential vs log-sigmoid bound, linear models, n = 149 to 477: equal on average in CV (0.698 vs 0.698), exponential ahead on the hold-out (0.686 vs 0.668); the authors state the difference is not significant. — [Raykar, Steck et al. 2007](https://papers.neurips.cc/paper_files/paper/2007/file/33e8075e9970de0cfea955afd4644bb2-Paper.pdf)
- Replacing the sigmoid by a squared hinge leaves C unchanged; only the link between loss value and C is lost (rank correlation 0.98 falls to about 0.4). — [Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)
- Temperature settings in use: 0.1, fixed and not tuned, for the sigmoid concordance loss ([Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)); steepness 1 for boosted trees, with 2 reported to give about the same results ([Chen et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3853154/)); `Cindex(sigma = 0.1, ipcw = 1)` as the mboost default ([mboost documentation](https://rdrr.io/cran/mboost/man/Family.html)); plain `tanh` with no temperature in the CIBMTR 2nd place net ([write-up](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522)).
- Sensitivity: across five smoothing values, test C moved only between 0.738 and 0.764 (n=100, 5 predictors); the authors call the effect minor. Too large a value approximates the step badly, too small a value may overfit. — [Mayr and Schmid 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0084483)
- With smoothing values of 0.01 and 10 in a simulation, the choice visibly changed the quality of the fitted ranking; the authors warn that it must be chosen properly. — [Nowak-Vila et al. 2023](https://arxiv.org/abs/2302.12059)
- Margin: scikit-survival's survival SVMs use a squared hinge on the pairs (i, j) with y_i > y_j and an event for j, with the margin fixed at 1; only the penalty α is tuned, over 2^-12 to 2^12. — [scikit-survival user guide](https://scikit-survival.readthedocs.io/en/stable/user_guide/survival-svm.html)
- A pair loss whose margin grows with the time gap between the two patients is covered under question 3 (TripleSurv).

### Inferences

- (My maths, not from a source) For any model that is linear in its parameters, as ours is after the kernel step, dividing the score difference by a temperature τ is the same as multiplying the ridge penalty by τ²: minimising Σ ℓ((r_i − r_j)/τ) + λ‖w‖² equals minimising Σ ℓ(r'_i − r'_j) + λτ²‖w'‖² with w' = w/τ. The same holds for a hinge margin. So our ridge sweep (1, 3, 10, 30) has already tested the temperature of the logistic loss, and found nothing.
- (My reasoning) The only real choice left is the shape of the loss: convex and unbounded (logistic, hinge, exponential, Cox) or bounded (sigmoid, tanh). A bounded loss stops paying attention to pairs it gets badly wrong, such as early progressors who look low-risk; a convex loss keeps pushing on them. That makes a bounded loss a different voter, not a better one. Evidence says its C is the same within 0.005.
- (My reasoning) Avoid the exponential loss here. Its penalty grows exponentially for badly mis-ordered pairs, and our data has many of them (file 10: 61 of 195 early progressors rank below the middle). This fits its worst-of-five result at n = 929.

### Gaps

- No study tunes temperature or margin by nested CV at n near 1,000 and reports the gain over a default.
- No direct comparison of logistic against sigmoid pair losses with a linear or kernel model on clinical data of our size. The closest is Luck's neural net at n = 929 (sigmoid +0.009 over log-sigmoid, about 1.1 SE).

---

## 3. Pair weighting: IPCW, time gap, early or late pairs, hard pairs, subsampling

### Takeaway

Our equal weight on Harrell's pairs is already the weighting that matches the metric; it is the "Gehan-Wilcoxon" weighting that favours early events, while Cox uses the "log-rank" weighting that treats every event equally. Published changes of weighting move C in the third decimal. Cutting the pair set down to one pair per patient costs about 0.07. I found no published test showing that re-weighting improves late-event ranking without an early-event cost.

### Cited Findings

- Harrell's C is exactly the score statistic of a Cox model with a time-dependent covariate n(t)·r(t), where n(t) is the number still at risk. With a 0/1 covariate this is the numerator of the Gehan-Wilcoxon test, and using weights of 1 in place of n(t) gives the log-rank statistic. — [Therneau and Atkinson, concordance vignette of the R survival package](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf) [full section]
- The Gehan statistic weights each event by the number of patients at risk, which puts more weight on early events. — [Schmid, Wright, Ziegler 2016](https://arxiv.org/abs/1507.03092)
- Other weightings of the same statistic: S(t) (Peto), S(t)/G(t) (Schemper) and n/G² (Uno; identical to Schemper's when computed carefully). S and S/G put more weight on later time points than the default n(t). — [concordance vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- Effect of the weighting on a fixed model: colon cancer trial (n=929) 0.6556 (n), 0.6544 (S), 0.6536 (S/G and Uno). NAFLD data, chosen as the worst case: 0.8233, 0.8215, 0.8054. The authors add that setting a time limit often matters more in practice than the choice of weight. — [concordance vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- Harrell's estimator gives every comparable pair equal weight, so which pairs count depends on the study's censoring pattern. Without truncation, IPCW weights can become very large and dominate the estimate; packages differ in formula and defaults. Tie handling moved C by 0.001 to 0.003 on METABRIC. — [Sierra et al. 2025, "The C-index Multiverse"](https://arxiv.org/abs/2508.14821) [partial: first 83% of the text]
- Size of the censoring bias in an unweighted pair statistic, simulation: 0.22% at 11% censoring, 1.20% at 42%, 2.39% at 58%, 4.92% at 70%; with IPCW 0.24%, 0.98%, 0.49%, 0.53%. — [Hartman and Richards 2026](https://arxiv.org/abs/2606.06411) [summary of the HTML version]
- IPCW (Uno) weights inside the training loss are what C-index boosting uses; its wins over Cox are listed under question 1 and were scored with Uno's C. — [Mayr and Schmid 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0084483)
- Subsampling pairs. Keeping one pair per patient (the "simple" survival SVM) against all comparable pairs, Harrell's C: 0.682 vs 0.759, 0.645 vs 0.739, 0.707 vs 0.778, 0.605 vs 0.676, 0.724 vs 0.768; mean −0.071. A nearest-neighbour variant with an extra smoothness constraint (Minlip) averaged −0.003 but is reported to generalise poorly when censoring is high. — [Pölsterl et al. 2016](https://arxiv.org/abs/1611.07054)
- Restricting to the nearest neighbour speeds up training considerably but can lower prediction performance. — [Fouodo et al. 2018](https://journal.r-project.org/archive/2018/RJ-2018-005/RJ-2018-005.pdf)
- XGBoost's ranking objectives sample pairs at random under `lambdarank_pair_method="mean"`; the documentation recommends this for small data and says random pair sampling can help generalisation. No numbers. — [XGBoost learning-to-rank tutorial](https://xgboost.readthedocs.io/en/stable/tutorials/learning_to_rank.html)
- Time-gap weighting. TripleSurv adds the time difference of the pair to the margin. The authors' own ablation, on their largest data set (ad bidding): plain pair loss alone 0.757, time-adaptive pair loss alone 0.766; with a likelihood term 0.761 vs 0.779. (The tick marks of that table were lost in text extraction; I inferred the row order.) On METABRIC (n=1,980) their full method scores 0.688 vs 0.674 for the DeepHit-style loss. — [Zhang et al. 2024](https://arxiv.org/abs/2401.02708) [full]
- Contradicted by an independent re-implementation, in which TripleSurv was the worst of seven losses: tabular mean 0.693 vs Cox 0.781, GBSG 0.603 vs 0.658. — [Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)
- Two kinds of pair. C can be split into event-versus-event pairs and event-versus-censored pairs. On METABRIC (n=1,981, 45% events) a Cox model scored 0.560 on event-event pairs and 0.687 on event-censored pairs; forest 0.614 and 0.718. Models differ mainly on the event-event part. — [Alabdallah et al. 2024](https://arxiv.org/abs/2203.00144) [full]
- When no single best ordering of patients exists (survival curves that cross in a cyclic way), the ranking that maximises C depends on the mix of patients, so the best order can change when new patients are added. — [Nowak-Vila et al. 2023](https://arxiv.org/abs/2302.12059)

### Inferences

- (My reasoning) This explains why our pair ranker and Cox are so alike. Both are the same kind of statistic on the same kernel features. The only structural difference is the weight on each event: the pair ranker weights an event by how many patients are still at risk (early events count more), Cox weights all events equally. The vignette shows that this difference moves C by 0.001 to 0.02 for a fixed model, so it cannot produce a large gap or much diversity.
- (My reasoning) IPCW (Uno) weights are the wrong direction for our CV score. The competition metric is Harrell's C, and equal weights on Harrell's pairs already match it. IPCW shifts weight toward later events, which are fewer and harder for us (C 0.589 to 0.611). At 47% censoring the bias that IPCW removes is about 1% of the statistic. Expected effect on registry CV: 0.000 to −0.003.
- (My reasoning) One argument for IPCW remains, and CV cannot test it: the trial half probably has a different censoring pattern from the registry, and IPCW makes the training target independent of the registry's pattern. That is a robustness hedge for the trial model, not a gain.
- (My arithmetic on our measured numbers) Exchange rate between early and late pairs. Overall C ≈ 0.56 × C(year 1) + 0.27 × C(year 2) + 0.16 × C(later) = 0.56 × 0.685 + 0.27 × 0.611 + 0.16 × 0.589 ≈ 0.643. So +0.010 on the "later" pairs is worth +0.0016 overall, +0.010 on year-2 pairs +0.0027, and −0.010 on year-1 pairs costs −0.0056. To gain +0.005 from late pairs alone, every pair after year 1 would have to improve by about 0.012 with no loss in year 1.
- (My reasoning) Can late pairs improve without an early cost? Only to first order. If the final score is `early score + c × late score` with small c, the late score adds signal for late pairs in proportion to c and noise for early pairs in proportion to c². So a small weight is fairly safe, a large one is not. Whether a late score has any signal of its own is an empirical question with a cheap test (see section 7, change 2).
- (My reasoning) "Hard pair" focus: the hinge loss already does this (only pairs inside the margin get a gradient), and the bounded sigmoid does the opposite (it lets go of hopeless pairs). I found no survival paper that tests focal-style weights on pairs.
- (My reasoning) Subsampling pairs as a speed-up is pointless at our size (about 300,000 to 400,000 pairs fit in memory) and the one-pair-per-patient version is harmful. Random pair or patient subsampling as bagging is a different thing; see question 6.

### Gaps

- No published experiment trains with Uno or S/G pair weights and scores with Harrell's C at n near 1,000.
- No published experiment on up-weighting late pairs, or on landmark (still-at-risk) pair sets, for C. The inference above is unverified.
- No survival-specific evidence on hard-pair mining or focal weights.
- Hartman and Richards' simulation n for the censoring study was not stated in the text I could read.

---

## 4. Model class inside the ranker: kernels, and boosted trees with a pairwise objective fed with censored data

### Takeaway

Kernel choice makes little difference on average (clinical or additive kernel: −0.04 to +0.04 against linear, mean about zero). Boosted trees on a pairwise objective roughly tie boosted Cox (+0.002 to +0.019 in one study, weaker in two contests). Stock ranking objectives that build pairs from one label per row cannot represent censoring; the correct routes are CatBoost `PairLogit` with an explicit pair list or a custom objective in XGBoost or LightGBM.

### Cited Findings

- Clinical kernel vs linear, pair SVM, Harrell's C: AIDS 0.759 vs 0.767; coronary 0.739 vs 0.706; Framingham 0.778 vs 0.780; veteran lung 0.676 vs 0.716; WHAS 0.768 vs 0.770 (mean −0.004). On synthetic data the clinical kernel was ahead in every experiment (figure only). — [Pölsterl et al. 2016](https://arxiv.org/abs/1611.07054)
- Veteran lung (n=137): linear ranking SVM 0.720, clinical-kernel SVM 0.709 after a grid search; the guide notes that the kernel model is more sensitive to the penalty α. — [scikit-survival user guide](https://scikit-survival.readthedocs.io/en/stable/user_guide/survival-svm.html)
- Hybrid SVM, linear / additive / RBF kernel: veteran 0.69 / 0.71 / 0.69; leuk_cr 0.71 / 0.72 / 0.71; leuk_death 0.68 / 0.72 / 0.69; GBSG2 (n=686) 0.68 / 0.68 / not finished after 10 days; MCLC 0.62 / 0.61 / 0.64. For ranking-only SVMs the kernel made larger, unsystematic differences. — [Fouodo et al. 2018](https://journal.r-project.org/archive/2018/RJ-2018-005/RJ-2018-005.pdf)
- The clinical kernel was built for classification with least-squares SVMs: average test AUC rose by 0.023, 0.021, 0.122 and 0.019 over a linear kernel on four gynaecology data sets. — [Daemen et al. 2012](https://portal.research.lu.se/en/publications/improved-modeling-of-clinical-data-with-kernel-methods/) [abstract, through a search summary]
- Linear vs deep ranker: a convex linear pair SVM (squared hinge, quasi-Newton) averaged 0.792 over ten tabular sets against 0.785 for the neural net with the sigmoid pair loss; GBSG (n=686) 0.678 vs 0.659, WHAS500 0.766 vs 0.749, lung (n=228) 0.635 vs 0.611; the net wins on SUPPORT (0.886 vs 0.868) and Rotterdam (0.709 vs 0.696). — [Chen, Wang, Wang 2026, Table S3](https://arxiv.org/abs/2607.16802)
- Boosted trees on a smoothed C (depth 6, up to 1,500 trees chosen by CV, n = 1,001): +0.002 to +0.019 over boosted Cox; the authors start the trees from a fitted Cox model. — [Chen et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3853154/)
- XGBoost and LightGBM with custom objectives for a smoothed C and for Cox (package Xsurv): on melanoma data (n=320, 100 resamples) the LightGBM model with the Cox loss, not the C loss, had the best C among their models; the tables were not in the page text. — [Li et al. 2021, bioRxiv](https://www.biorxiv.org/content/10.1101/2021.07.06.451263v1.full) [partial]
- XGBoost: `rank:pairwise` is the RankNet pairwise logistic loss; pairs are formed inside each query group and only between rows with different labels; since version 2.0 the default pair method is `topk`, and for small data the documentation advises `rank:pairwise` or `rank:ndcg` with `mean`. — [XGBoost learning-to-rank tutorial](https://xgboost.readthedocs.io/en/stable/tutorials/learning_to_rank.html)
- LightGBM: `lambdarank` needs integer labels, each smaller than the length of `label_gain` (default 0, 1, 3, 7, ... up to 2^30 − 1); rows must be ordered by query; there is no survival objective; a custom objective can be supplied. — [LightGBM parameters](https://lightgbm.readthedocs.io/en/latest/Parameters.html)
- LightGBM refuses queries longer than 10,000 rows. A CIBMTR participant hit this limit with 25,920 rows and reported that their XGBoost, CatBoost and LightGBM rankers all failed for one reason or another. — [comment in the CIBMTR 2nd place thread](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522)
- CatBoost: `PairLogit` minimises −Σ w_pn·log σ(a_p − a_n) / Σ w_pn over an explicit list of (winner, loser) pairs, each with an optional weight; the list does not have to cover every possible pair. If no pairs are given they are generated from the labels inside each group. `Pool(pairs=...)` takes an N × 2 array of zero-based row indices and `pairs_weight` one weight per pair. — [CatBoost ranking objectives](https://catboost.ai/docs/en/concepts/loss-functions-ranking); [CatBoost Pool](https://catboost.ai/docs/en/concepts/python-reference_pool)
- scikit-survival (FastSurvivalSVM, FastKernelSurvivalSVM, `clinical_kernel`) is licensed GPL-3.0. — [scikit-survival on GitHub](https://github.com/sebp/scikit-survival)

### Inferences

- (My reasoning from the documentation) Why stock rankers are wrong for censored data. `rank:pairwise`, `lambdarank` and CatBoost's automatic pairs all derive pairs from one number per row. A patient censored at day c is known to outlast every event before c, but the order against events after c and against other censored patients is unknown. No single label can say that. Coding a censored patient as "event at c" invents false pairs; giving all censored patients the top label invents pairs against events that happened after their censoring. Only an explicit pair list (CatBoost) or a custom objective (XGBoost, LightGBM) feeds exactly Harrell's pairs.
- (My reasoning) Other pitfalls. Group: use one group holding the whole training fold, because every registry patient is comparable with every other; never mix registry and trial rows in one group, since the metric never compares across studies. Top-heavy objectives (`rank:ndcg`, `lambdarank`, the `topk` pair method, YetiRank) concentrate on the top of the list, while C counts every pair equally. Ties in time: Harrell's C also counts an event and a censoring at the same time as comparable; with day-level times this is a small effect (0.001 to 0.003 in the Multiverse paper). Censored-censored pairs and pairs whose earlier member is censored carry no information and must not be generated.
- (My reasoning) We do not need scikit-survival. Our L-BFGS ranker already does what FastKernelSurvivalSVM does, and the clinical kernel is ten lines of numpy (section 7, change 5). GPL-3.0 is a copyleft licence, not a permissive one, so avoiding it also avoids a licence question.
- (My own test, synthetic data, one run, not evidence of a gain) I ran the code of section 7 on one simulated data set (900 training patients, 580 events, 20 features, proportional hazards with one interaction and one squared term; 3,000 test patients). Test C: linear logistic pair ranker 0.650; clinical-kernel pair ranker 0.643 to 0.646; XGBoost with the custom pair objective 0.674; XGBoost Cox with the same tree settings 0.673, correlation with the pair version 0.977; CatBoost `PairLogit` with explicit pairs 0.669 with one group id, 0.660 without a group id. This confirms the code runs and that, on proportional-hazards data, a tree pair ranker and a tree Cox model are near-duplicates.
- (My reasoning) Random Fourier features are just another way to approximate an RBF kernel; with 1,146 patients we can use the exact kernel, so they add nothing.

### Gaps

- No published benchmark of `rank:pairwise`, LambdaMART or `PairLogit` on censored clinical data with honest C at n < 5,000. The only evidence is one study of a custom smoothed-C objective and anecdotes from the CIBMTR contest.
- No evidence at all on random Fourier features for survival ranking.
- CatBoost's behaviour when pairs are given without a group id is not documented on the pages I read; my synthetic run gave a different and lower score without it, so the group id should always be passed.

---

## 5. How to make the pair ranker deliberately different from Cox so that averaging helps

### Takeaway

A pair loss on the same features and model class as Cox is a near-copy of Cox by construction, which is why ours correlates 0.95. Diversity comes from the model class, the base learner and the information used, not from the loss. By my approximation, a replacement member needs rank correlation of about 0.75 with the other three, at unchanged C, before the blend gains +0.005; changes that only reach 0.85 to 0.90 are worth +0.001 to +0.003.

### Cited Findings

- Maximising the Cox partial likelihood approximately maximises a lower bound on C, and the log-sigmoid pair loss follows from the proportional-hazards model itself. — [Raykar, Steck et al. 2007](https://papers.neurips.cc/paper_files/paper/2007/file/33e8075e9970de0cfea955afd4644bb2-Paper.pdf)
- The Cox partial likelihood is itself a ranking loss; with two patients per comparison the differentiable-sorting loss, the pair loss and the Cox loss coincide. — [Vauvelle et al. 2023](https://arxiv.org/abs/2304.13594)
- Harrell's C and the Cox score differ only in the weight given to each event time (n(t) against 1). — [concordance vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- Evidence that a different base learner, not the loss, makes the model different: coefficients from component-wise C-index boosting correlated 0.77 to 0.99 with those of other boosting methods but only 0.47 to 0.84 with ridge Cox on one breast cancer set, and 0.64 to 0.95 against 0.30 to 0.82 on another. — [Mayr and Schmid 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0084483)
- Models differ mostly on event-versus-event pairs (METABRIC: Cox 0.560, forest 0.614, DeepHit 0.592) and less, in relative terms, on event-versus-censored pairs (0.687, 0.718, 0.668). — [Alabdallah et al. 2024](https://arxiv.org/abs/2203.00144)
- A pair-loss model built to differ: the CIBMTR 2nd place net took tree regression predictions as inputs, used a bounded `tanh` pair loss and an auxiliary classification loss, and was rank-averaged with the main pipeline. No ablation of its contribution is given. — [2nd place write-up](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522)
- Hybrid ranking + regression SVMs match Cox where ranking-only SVMs trail by 0.03 to 0.12, which shows that using the size of the time, not only the order, changes the model materially. — [Fouodo et al. 2018](https://journal.r-project.org/archive/2018/RJ-2018-005/RJ-2018-005.pdf); [Van Belle et al. 2011, abstract](https://pubmed.ncbi.nlm.nih.gov/21821401/)

### Inferences

- (My approximation; it reproduces our measured blend) Treat each member's score as "true signal + noise". Then for an equal-weight average of k members with mean pairwise rank correlation r̄:
  blend C − 0.5 ≈ (mean member C − 0.5) × sqrt( k / (1 + (k − 1)·r̄) ).
  With our numbers (mean member C 0.6433, k = 4, r̄ about 0.90 to 0.91) this gives 0.648 to 0.649; we measured 0.649. For the table below I used the weighted form of the same formula and assumed these correlations, of which only the 0.95 and the range 0.87 to 0.95 are measured: Cox-pair 0.95, Cox-RMST 0.87, Cox-AFT 0.90, pair-RMST 0.87, pair-AFT 0.90, RMST-AFT 0.92.

| Change to the pair-ranker slot (its own C unchanged at about 0.64) | Predicted blend C | Gain |
|---|---|---|
| As now: correlation 0.95 with Cox, about 0.87 to 0.90 with the other two | 0.649 | 0 |
| Correlation 0.85 with all three | about 0.651 | +0.002 |
| Correlation 0.80 with all three | about 0.652 | +0.003 |
| Correlation 0.75 with all three | about 0.654 | +0.005 |
| Correlation 0.70 with all three | about 0.656 | +0.007 |
| Correlation 0.80, but its own C falls by 0.010 | about 0.650 | +0.001 |
| Keep all four, give Cox and pair ranker half a vote each | about 0.650 | +0.001 |

- (My reasoning) So loss-shape changes alone cannot reach our +0.005 bar. For comparison, the most different member in the public notebooks, the RMST model, correlates 0.81 with the others (file 10).
- (My reasoning) Ways to push the correlation down, strongest first:
  1. **Different model class**: trees with the pair objective in place of the kernel. This moves the pair member away from Cox but toward our AFT trees (0.977 with tree Cox in my synthetic run), so the net diversity gain is modest.
  2. **Different information**: a pair set that asks a different question, for example only pairs whose earlier event falls after year 1 (patients still at risk), or only pairs inside one patient group (de novo against de novo, recurrent against recurrent). Within-group pairs are the pairwise version of a stratified Cox model. They aim directly at our weak spots (C 0.60 to 0.61 inside groups) and may matter more for the trial half if trial patients are more alike than registry patients.
  3. **Different loss shape**: a bounded sigmoid, which ignores hopeless pairs. In my synthetic run a linear sigmoid ranker still correlated 0.991 with the logistic one, so expect little.
  4. **Different features**: per-member feature subsets (a random-subspace ensemble). Our files already show wide feature sets hurt, so only compact subsets are worth trying.
- (My reasoning) Adding a regression term (hybrid) would make the pair ranker more like our AFT and RMST members, which already use time magnitudes. It closes a gap that our logistic ranker does not have (it already matches Cox), so I expect no diversity benefit.

### Gaps

- No paper measures the correlation between a pair-loss model and a Cox model on the same features, or the blend gain from combining them. The table above is my approximation, checked against one number of ours and resting on assumed correlations.
- No published test of within-stratum or landmark pair sets as ensemble members.
- The contribution of the CIBMTR 2nd place pair-loss net to their final score is not reported.

---

## 6. Overfitting control for pairwise models (ours: train 0.713, test 0.639)

### Takeaway

A gap of 0.07 between training and test C is normal for pair rankers and for Cox at this size; it is not a sign of a fixable defect. Reported remedies are small or conditional: row subsampling in boosting −0.004 to +0.005, stability selection +0.03 to +0.05 only when a handful of predictors carry all the signal and −0.06 to −0.16 when many do, early stopping not effective. I found nothing on bagging pair rankers.

### Cited Findings

- Train against 5-fold test C, linear models, n = 149 to 477. Log-sigmoid pair loss: 0.69/0.60, 0.83/0.77, 0.79/0.68, 0.80/0.74, 0.76/0.70 (gaps 0.06 to 0.11). Cox: 0.65/0.57, 0.76/0.74, 0.70/0.63, 0.78/0.68, 0.63/0.62 (gaps 0.01 to 0.10). — [Raykar, Steck et al. 2007](https://papers.neurips.cc/paper_files/paper/2007/file/33e8075e9970de0cfea955afd4644bb2-Paper.pdf)
- With n = 196 and 80 predictors the training C of C-index boosting was over 35% above the test median, and on a second data set the authors describe the training value as extremely biased. — [Mayr and Schmid 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0084483)
- Early stopping: for C-index boosting the stopping round matters little, because over-fitting inflates coefficient size more than it changes the ranking; a fixed large number of rounds is recommended. The follow-up paper describes the method as fairly insensitive to over-fitting and early stopping as barely feasible. — [Mayr and Schmid 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0084483); [Mayr, Hofner, Schmid 2016](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-016-1149-8)
- Stability selection (refit on predictors chosen in many subsamples), n = 200, Uno's C. 4 true predictors among 1,000: 0.789 without, 0.815 to 0.840 with. 12 true among 500: 0.885 without, 0.808 to 0.922 with, depending on the threshold. 40 true among 500: 0.698 without, 0.534 to 0.642 with. — [Mayr, Hofner, Schmid 2016](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-016-1149-8)
- Row subsampling of 0.5 in boosted trees on a smoothed C (n = 1,001): −0.0044, +0.0054, +0.0018, +0.0024, −0.0011 on five feature sets. — [Chen et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3853154/)
- Model selection: choosing a neural checkpoint by the sigmoid pair loss costs at most 0.011 C (SD 0.004) against choosing by validation C; choosing by a likelihood or margin loss cost more than 0.02 on 1 to 8 of 18 data sets, and up to 0.08 to 0.11. — [Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)
- Penalty: survival SVM papers tune one ridge-type penalty over 2^-12 to 2^12 by inner CV; the kernel model is more sensitive to it than the linear one. — [Pölsterl et al. 2016](https://arxiv.org/abs/1611.07054); [scikit-survival user guide](https://scikit-survival.readthedocs.io/en/stable/user_guide/survival-svm.html)

### Inferences

- (My reading of our own numbers) Our gaps are: Cox 0.038, pair ranker 0.074, AFT trees 0.069, RMST model 0.086. The pair ranker is in the middle of our own members and inside Raykar's range (0.06 to 0.11). Its test C equals Cox's. So the gap says "150 kernel components fit noise that a ridge leaves harmless", not "the model is broken".
- (My reasoning) Stronger ridge has been tested (10 and 30) without gain, and by the argument in question 2 that also covers temperature and margin. The remaining capacity knobs are the number of kernel components (150 now; 40 to 80 is a cheap test) and replacing the degree-2 polynomial kernel by an additive kernel with no interaction terms. Expect ±0.003.
- (My reasoning) Stability selection fits a world with a handful of true predictors. Ours has about 60 engineered columns with many weak effects, the setting where it lost 0.06 to 0.16. Do not use it.
- (My reasoning) Bagging (average of rankers fitted on bootstrap or 80% subsamples) reduces variance of any unstable learner, but a ridge-penalised linear-in-features ranker is already stable, so the expected gain is about zero; for a tree pair ranker, seed and subsample averaging is standard and cheap. No number to cite.

### Gaps

- No study of bagging, dropout-style noise or pair subsampling as regularisers for kernel or linear pair rankers on censored data.
- No published optimism correction (bootstrap .632 or similar) specific to pairwise losses.

---

## 7. Ranked list of concrete changes to our pair ranker

### Takeaway

No single change to the pair ranker is likely to clear our +0.005 bar. The literature says a pair loss ties Cox, and my blend approximation says a re-shaped member is worth +0.001 to +0.003. The two changes with a credible path to more are a tree-based pair ranker (different model class) and a late-pair or within-group pair set (different information). Each should be judged by paired repeated CV on the blend, not on the member.

### Cited Findings

- Evidence behind change 1 (trees with a pair objective): +0.002 to +0.019 over boosted Cox at n = 1,001 ([Chen et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3853154/)); boosted Cox ahead of boosted C on n = 320 ([Li et al. 2021](https://www.biorxiv.org/content/10.1101/2021.07.06.451263v1.full)); ranking models the weaker family on 28,800 synthetic patients ([CIBMTR 3rd place](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566574)); explicit weighted pairs are supported by CatBoost `PairLogit` ([CatBoost ranking objectives](https://catboost.ai/docs/en/concepts/loss-functions-ranking)).
- Evidence behind change 4 (bounded sigmoid loss): tabular mean +0.004 over the Cox loss, −0.008 to +0.022 per set ([Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)); +0.009 over log-sigmoid at n = 929, about 1.1 SE ([Luck et al. 2018](https://arxiv.org/abs/1806.01984)); used as a blend member by the CIBMTR 2nd place ([write-up](https://www.kaggle.com/competitions/equity-post-HCT-survival-predictions/discussion/566522)).
- Evidence behind changes 2 and 3 (late pairs, within-group pairs, weights): weights that favour later times exist and change C by 0.001 to 0.018 for a fixed model ([concordance vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)); no training experiment found.
- Evidence behind change 5 (clinical or additive kernel): mean −0.004 against linear over five sets, range −0.040 to +0.033 ([Pölsterl et al. 2016](https://arxiv.org/abs/1611.07054)); −0.01 to +0.04 in hybrid SVMs on n ≤ 168 and 0.00 at n = 686 ([Fouodo et al. 2018](https://journal.r-project.org/archive/2018/RJ-2018-005/RJ-2018-005.pdf)).
- Evidence behind change 7 (hybrid ranking + regression): large gains over ranking-only SVMs, parity with Cox ([Fouodo et al. 2018](https://journal.r-project.org/archive/2018/RJ-2018-005/RJ-2018-005.pdf); [Van Belle et al. 2011, abstract](https://pubmed.ncbi.nlm.nih.gov/21821401/)).
- Evidence behind the "do not do" list: one-pair-per-patient sets −0.071 ([Pölsterl et al. 2016](https://arxiv.org/abs/1611.07054)); exponential loss −0.027 at n = 929 ([Luck et al. 2018](https://arxiv.org/abs/1806.01984)); time-gap margins contradicted by an independent re-implementation ([Zhang et al. 2024](https://arxiv.org/abs/2401.02708) against [Chen, Wang, Wang 2026](https://arxiv.org/abs/2607.16802)); stability selection −0.06 to −0.16 with many true predictors ([Mayr, Hofner, Schmid 2016](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-016-1149-8)).

### Inferences

Everything in this block is my recommendation. "Expected gain" is for the **blend**, out-of-fold C, and combines the cited member-level evidence with the blend approximation of question 5. All code uses only numpy, scipy, xgboost and catboost. I ran the snippets for changes 1 to 5 once on synthetic data (results in question 4); none has been run on our data, and the snippet for change 7 has not been run at all.

| Rank | Change | Expected blend gain | Source of the estimate | Confidence that the gain is ≥ +0.003 |
|---|---|---|---|---|
| 1 | Tree pair ranker: XGBoost with a custom pairwise-logistic objective over Harrell's pairs (CatBoost `PairLogit` as a second engine). Test it as a replacement for the kernel pair ranker and as a fifth voter | +0.001 to +0.003; member C about equal to our AFT trees | Chen 2013 (+0.007 on clinical features vs boosted Cox); CIBMTR 3rd (weaker); my blend ruler | Low to medium, about 25% |
| 2 | Late-pair ranker: same kernel ranker trained only on pairs whose earlier event is after day 99 + 365, added with a small weight (0.15 to 0.30 of a vote). Run the diagnostic first | 0.000 to +0.004 | No direct literature. Our own numbers: 43% of pairs have C 0.59 to 0.61; exchange-rate arithmetic in question 3 | Low, about 20% |
| 3 | Within-group pair ranker: only pairs inside the same group (de novo / recurrent, or treatment history yes / no) | 0.000 to +0.003 on registry CV; possibly more on a homogeneous trial population | No direct literature; pairwise analogue of a stratified Cox model | Low, about 15% |
| 4 | Bounded sigmoid loss, started from the logistic solution | −0.001 to +0.002 | SCL preprint (ties Cox); Luck (+0.009 over log-sigmoid, 1.1 SE); correlation 0.991 with logistic in my synthetic run | Low, about 10% |
| 5 | Additive "clinical" kernel in place of the degree-2 polynomial, and 40 to 80 components in place of 150 | −0.003 to +0.003 | Pölsterl 2016 (mean −0.004); Fouodo (0.00 at n = 686) | Low, about 10% |
| 6 | Half a vote each for Cox and the pair ranker (no retraining) | about +0.001 | My blend ruler only | Very low for ≥ +0.003; it is free |
| 7 | Hybrid: add a censoring-aware regression term on log time | 0.000 to +0.002 | Fouodo, Van Belle: fixes ranking-only SVMs, which is not our problem | Low, about 5% |

**Not recommended** (with the reason): IPCW (Uno) pair weights for the registry score (they move away from the metric; expected 0.000 to −0.003; keep only as an untestable hedge for the trial model); time-gap weights or margins (conflicting evidence); one-pair-per-patient or nearest-neighbour subsampling (−0.07); exponential loss (−0.03 at n = 929); hinge ranking-only SVMs (−0.03 to −0.12); stability selection; `rank:pairwise`, `lambdarank` or YetiRank fed with one label per row (cannot represent censoring); scikit-survival as a dependency (GPL-3.0, and not needed).

**Change 1. Tree pair ranker (ran on synthetic data: 0.674 against 0.673 for XGBoost Cox).**

```python
import numpy as np, xgboost as xgb

def make_pair_obj(t, e, w=None):
    """Pairwise logistic loss over Harrell's pairs: patient i had the event before time t_j."""
    M = ((t[:, None] < t[None, :]) & (e[:, None] == 1)).astype(float)   # M[i, j] = 1 if i beats j
    if w is not None:
        M = M * w                                   # optional n x n pair weights
    scale = M.sum() / len(t)                        # pairs per patient; keeps min_child_weight meaningful
    def obj(f, dtrain):                             # f = current risk score, higher = earlier progression
        P = 1.0 / (1.0 + np.exp(np.clip(f[:, None] - f[None, :], -30, 30)))   # sigmoid(-(f_i - f_j))
        G = M * P
        H = G * (1.0 - P)
        grad = (G.sum(0) - G.sum(1)) / scale        # push losers down, winners up
        hess = (H.sum(0) + H.sum(1)) / scale + 1e-6
        return grad, hess
    return obj

def fit_tree_pair_ranker(X, t, e, seed=0):
    params = dict(max_depth=2, eta=0.03, subsample=0.7, colsample_bytree=0.5,
                  min_child_weight=5, reg_lambda=10, base_score=0.0, seed=seed)
    return xgb.train(params, xgb.DMatrix(X), num_boost_round=300, obj=make_pair_obj(t, e))

# risk = fit_tree_pair_ranker(X_tr, t_tr, e_tr).predict(xgb.DMatrix(X_te), output_margin=True)
# Average 5 to 10 seeds. The objective must be rebuilt for every training fold.
```

CatBoost version, same pairs (ran on synthetic data: 0.669; always pass one group id):

```python
from catboost import CatBoost, Pool
i, j = np.where((t[:, None] < t[None, :]) & (e[:, None] == 1))            # i = winner (earlier event), j = loser
pool = Pool(X, pairs=np.c_[i, j].astype(np.int32), group_id=np.zeros(len(t), dtype=int))   # pairs_weight=... optional
m = CatBoost(dict(loss_function="PairLogit", depth=2, iterations=300, learning_rate=0.03,
                  l2_leaf_reg=10, verbose=0, random_seed=0, allow_writing_files=False)).fit(pool)
# risk = m.predict(X_te)
```

Cost: each took about a minute for 300 rounds at n = 900 on a busy laptop (xgboost 3.5.0, catboost 1.2.10); a 5-fold, 10-seed run fits easily in the 9-hour limit. Decide by: paired repeated-CV difference of the blend with and without it, and its rank correlation with the AFT trees. If that correlation is above 0.95, drop it.

**Changes 2, 3, 4 and the pair-weight hook, in our existing L-BFGS ranker (gradients checked numerically for both losses).**

```python
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

def fit_pair(Z, i, j, lam=3.0, bounded=False, w0=None, pw=None):
    """Z: n x k kernel components. (i, j): pair index arrays, i progressed first. pw: weight per pair."""
    pw = np.ones(len(i)) if pw is None else pw
    def f(w):
        r = Z @ w
        d = r[i] - r[j]
        if bounded:                                  # soft count of wrong pairs (sigmoid, temperature 1)
            s = expit(-d); loss = pw @ s; g = -pw * s * (1 - s)
        else:                                        # logistic loss = what we run now
            loss = pw @ np.logaddexp(0, -d); g = -pw * expit(-d)
        gr = np.bincount(i, g, len(r)) - np.bincount(j, g, len(r))
        return loss + lam * w @ w, Z.T @ gr + 2 * lam * w
    w0 = np.zeros(Z.shape[1]) if w0 is None else w0
    return minimize(f, w0, jac=True, method="L-BFGS-B").x

i, j = np.where((t[:, None] < t[None, :]) & (e[:, None] == 1))
w_now  = fit_pair(Z, i, j)                                        # current model
late   = t[i] > 365                                               # earlier event after day 99 + 365 (t counted from day 99)
w_late = fit_pair(Z, i[late], j[late])                            # change 2: late-pair ranker
same   = grp[i] == grp[j]                                         # grp = de novo / recurrent, or history yes / no
w_grp  = fit_pair(Z, i[same], j[same])                            # change 3: within-group pairs
w_sig  = fit_pair(Z, i, j, bounded=True, w0=w_now)                # change 4: bounded loss; re-tune lam (0.3, 1, 3, 10)
w_soft = fit_pair(Z, i, j, pw=np.where(late, 2.0, 1.0))           # softer form of change 2: late pairs count double
```

Diagnostic for change 2 before anything else: compute out-of-fold C of `Z @ w_late` on late pairs only, and compare with the blend's C on the same pairs (0.611 and 0.589 in our report). If the late ranker is not ahead by at least 0.015 there, there is no late-specific signal in these features and the idea is dead. If it is ahead, blend as `z(blend) + c·z(late)` with c in {0.15, 0.30} and check early-pair C does not fall by more than a third of the late-pair gain (the exchange rate in question 3). The bounded loss is not convex, so always start it from the logistic solution; temperature is redundant with `lam` (question 2). With fewer pairs the same `lam` is a stronger penalty, so re-tune it for the late and within-group rankers.

**Change 5. Additive "clinical" kernel (ran on synthetic data: positive semi-definite; member C 0.643 to 0.646 against 0.650 linear there).**

```python
def clinical_kernel(A, B, rng_, nominal):
    """Mean over columns of: 1 - |a - b| / range for ordered columns, 1 if equal else 0 for nominal ones."""
    K = np.zeros((A.shape[0], B.shape[0]))
    for c in range(A.shape[1]):
        a, b = A[:, c][:, None], B[:, c][None, :]
        K += (a == b) if nominal[c] else np.clip(rng_[c] - np.abs(a - b), 0, None) / rng_[c]
    return K / A.shape[1]

rng_ = X_tr.max(0) - X_tr.min(0)                       # ranges from the training fold only
ev, V = np.linalg.eigh(clinical_kernel(X_tr, X_tr, rng_, nominal))
k = 60; ev_k, V_k = ev[-k:], V[:, -k:]
Z_tr = V_k * np.sqrt(ev_k)
Z_te = clinical_kernel(X_te, X_tr, rng_, nominal) @ V_k / np.sqrt(ev_k)
```

The nine masked 0/1 codes go in as plain 0/1 columns like any other binary feature; nothing here gives them a meaning. This kernel has no interaction terms, so it also tests whether the degree-2 interactions are what over-fits.

**Change 7. Hybrid term (not run; lowest priority).** Inside `f(w)` add, with one extra intercept parameter `b` and weight `rho`:

```python
y = -np.log(t); y = (y - y.mean()) / y.std()          # higher = earlier, same direction as the risk score
res = y - (r + b)
res = np.where((e == 0) & (res > 0), 0.0, res)        # censored: no penalty when predicted later than the censoring time
loss += rho * res @ res                                # gradient w.r.t. r is -2 * rho * res
```

How sure I am overall: high (about 85%) that no loss-shape, temperature, margin or pair-weight change will give +0.005 on registry CV; medium (about 60%) that the best of changes 1 to 3 gives a real but sub-bar gain of +0.001 to +0.003; low (about 15%) that any of them reaches +0.005.

### Gaps

- None of the expected gains is a measured effect on our data. Each needs the usual paired repeated-CV test on the blend; member-level C is the wrong yardstick.
- The blend approximation was checked against a single number (our four-member blend) and uses assumed pairwise correlations. It assumes weak signals and should be re-checked once a new member's actual correlations are known.
- Nothing here can be validated for the trial half, where no outcomes exist. Within-group pairs and IPCW weights are the two ideas whose value might differ there, and registry CV cannot show it.
- I did not find the pair-loss network details of the CIBMTR 1st and 4th place teams beyond what file 08 already records.
