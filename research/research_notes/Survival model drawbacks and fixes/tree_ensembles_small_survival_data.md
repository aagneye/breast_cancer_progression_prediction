# Tree ensembles for small survival data: drawbacks of boosted AFT trees and what could raise Harrell's C at about 1,000 patients

Written 28 Dec 2026. Scope: only what is new or more specific than `research/literature/05_small_data_survival_models.md` and `08_past_competitions.md`.

How to read the labels:
- **Cited Findings** hold published or primary-source facts only, each with a link and a note on how it was read (full text, abstract, snippet, source code).
- **Inferences** hold my own reasoning. Three kinds of own work are marked: **[OWN-CODE]** (I read the XGBoost source), **[OWN-RUN]** (I ran the installed package), **[OWN-SIM]** (a synthetic simulation, described in the box below; full table in section 8). None of this used competition data, and no score or data detail went into a search query.

> **[OWN-SIM] set-up, used in several sections.** Synthetic data shaped like ours: 1,146 training rows, 60 columns (8 continuous, 52 flags with 2.5% to 40% prevalence, correlated through one latent factor), about 45% censored, times in days with a median near 500. Signal strength was set so that a ridge Cox and our exact AFT configuration both score about 0.64 on fresh patients and the AFT model about 0.72 on its own training rows, which is where our real models sit. Two worlds: **A** = linear effects plus one threshold, proportional hazards; **B** = the same linear part plus thresholds, three interactions, and a spread that depends on a covariate (non-proportional hazards). 6 independent data sets per world, 3,000 fresh test patients each, plus a second "shifted" test set (sicker latent factor, a 2.5% subgroup grown to 30%). All settings were fixed in advance and nothing was tuned. Standard errors (SE) are over the data sets, on paired differences. Limits: one fixed set of true effects per world; 12 data sets detect differences of about 0.003 and larger, not smaller; a simulation ranks methods only under its own assumptions. Scripts: `C:\Users\aagne\AppData\Local\Temp\claude\s\515072228596\scratchpad\tree_research\sim\sim.py` and `ana.py` (the scratchpad may be cleared).

## 1. Known weaknesses of XGBoost `survival:aft`, and is `survival:cox`, CatBoost or LightGBM more reliable for ranking at about 1,000 rows?

### Takeaway
The AFT objective has real defects (a guessed error scale that also silently changes leaf size and shrinkage, a start value of 0.5 time units, censored patients who fade out of the fit, a likelihood metric computed with the wrong scale), but they damage predicted times and calibration, not the ordering that Harrell's C scores. No alternative objective is shown to rank better: published AFT-minus-Cox gaps run from -0.017 to +0.013 C with no consistent sign, and in our simulation the winner flipped with the data-generating world.

### Cited Findings
**The AFT paper itself (Barnwal, Cho and Hocking, JCGS 2022; full text read)**
- The scale σ (`aft_loss_distribution_scale`) and the error distribution are fixed by the user, not estimated. The paper tunes six hyperparameters: learning rate, depth, `min_child_weight`, L1, L2 and σ, with σ searched over 0.5 to 2.0 — [Barnwal et al.](https://arxiv.org/abs/2006.04920)
- Numerical guards are built into the loss: all gradients are clipped to ±15, every row gets a hessian of at least 1e-16, and for a right-censored row whose prediction lies far above its censoring time the gradient is set to 0 and the hessian to 1e-16 (normal and logistic errors) — [Barnwal et al., section 2.3 and Table 3](https://arxiv.org/abs/2006.04920)
- The only right-censored test in the paper is synthetic: 1,000 rows, 20 features, 4-fold outer CV, 100 random-search trials, Uno's C truncated at the 80th percentile of time. With proportional-hazards data and 20% censoring a linear Cox scored slightly higher than all XGBoost models; at 50% and 80% censoring they were similar. With AFT-generated data the normal AFT was slightly best at 20% censoring, there was "no clear winner" at 50%, and at 80% the linear Cox was best with both XGBoost objectives slightly behind. Values appear only in a figure. The paper's real data sets are interval-censored genomic segmentation problems, not clinical survival data — [Barnwal et al., section 3.2](https://arxiv.org/abs/2006.04920)
- More tuning did not help: random search with 1,000 trials gave the best validation score every time but not the best test score; grids over one or two hyperparameters with fewer than 100 trials tested better — [Barnwal et al., section 3.3](https://arxiv.org/abs/2006.04920)
- Stated limitations: two AFT models that differ only in σ can have nearly the same C but very different predicted mean survival times, and survival curves built from the chosen distribution "may not be well-calibrated". The authors point to XGBSE (a second model stacked on the AFT output) as the remedy — [Barnwal et al., section 4](https://arxiv.org/abs/2006.04920)

**XGBoost source code and issue tracker (primary sources, read 28 Dec 2026)**
- `AFTObj` does not override `InitEstimation`, so it inherits the generic default `base_score` = 0.5. Its `ProbToMargin` is the natural log, so every row starts at a margin of log(0.5) = -0.69, a predicted survival time of 0.5 in whatever unit the labels use. `survival:cox` overrides the same method and starts at zero — [aft_obj.cc](https://github.com/dmlc/xgboost/blob/master/src/objective/aft_obj.cc), [objective.cc](https://github.com/dmlc/xgboost/blob/master/src/objective/objective.cc), [objective.h](https://github.com/dmlc/xgboost/blob/master/include/xgboost/objective.h), [regression_obj.cu](https://github.com/dmlc/xgboost/blob/master/src/objective/regression_obj.cu)
- The clipping constants in the shipped code match the paper: gradient in [-15, 15], hessian in [1e-16, 15]; for normal errors the limiting hessian is 1/σ² on one side and 1e-16 on the other — [survival_util.h](https://github.com/dmlc/xgboost/blob/master/src/common/survival_util.h)
- Open bug, filed 2 Oct 2026 and reproduced on versions 1.6.2 to 3.4.1 and a nightly build: `aft-nloglik` is computed with σ = 1.0 instead of the trained σ (a) in `Booster.eval` after training, copying or reloading, and (b) in the per-round training curve whenever `eval_metric` is left at its default. In the reporter's example the correct value at σ = 1.3 is 1.5385 and the reported one is 1.4944. Early stopping or model comparison on the default metric therefore uses the wrong likelihood whenever σ ≠ 1 — [xgboost issue 12645](https://github.com/dmlc/xgboost/issues/12645)
- Open bug, filed 22 Dec 2026: `xgb.cv` with a scikit-learn splitter object fails for AFT data that has only label bounds, and `stratified=True` fails too; explicit fold index lists work — [xgboost issue 13017](https://github.com/dmlc/xgboost/issues/13017)
- Censored (ranged) labels cannot be set through the scikit-learn wrapper; `xgb.train` with a `DMatrix` is required — [XGBoost AFT tutorial](https://xgboost.readthedocs.io/en/latest/tutorials/aft_survival_analysis.html)
- `min_child_weight` is the "minimum sum of instance weight (hessian) needed in a child", not a row count — [XGBoost parameters](https://xgboost.readthedocs.io/en/latest/parameter.html)

**Neutral benchmarks: how XGBoost AFT and Cox ranked**
- Burk et al., journal version (Bioinformatics, May 2026; 34 data sets with at least 100 events each, now 21 learners; full text read): for Harrell's C the best average ranks went to boosted AFT from the R package `mboost`, the plain parametric AFT, an additive Cox model and CoxBoost. Forests and boosted trees had average ranks between 6.5 and 8. "Pen, XGBCox, NCV, XGBAFT, and Flex fall slightly behind", all inside the critical difference of 4.55 ranks. Nothing beat plain Cox significantly — [Burk et al. 2026](https://doi.org/10.1093/bioinformatics/btag186), [full text](https://europepmc.org/article/PMC/PMC13148964)
- Same study: XGBoost Cox's "poor showing [is] partly attributable to computational errors requiring imputation"; it was among the worst calibrated and one of three learners significantly worse than Cox on the Brier-type score. The AFT distribution was tuned inside the search (normal, logistic, extreme; σ in 0.5 to 2), which the authors call unconventional because the chosen distribution can differ between resampling rounds — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964); search space in [the preprint, Table 5](https://arxiv.org/abs/2406.04098)
- Same study: AFT-type learners "rank well for discrimination but fall behind Cox-based methods" on the Brier-type score, so their time predictions are less reliable than their ordering — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- Dening et al. (49 data sets; full text read): switching model selection from C to the Brier score improved XGBoost's median Brier score by 0.083 with no measurable change in C. C-selected XGBoost models are badly calibrated, but their ranking is unaffected. XGBoost is named among the leaders only on large data sets — [Dening et al. 2026](https://arxiv.org/abs/2611.24837)

**Head-to-head numbers, AFT objective against Cox objective**

| Source | Data | AFT trees | Cox trees | AFT minus Cox | Tuning | Read |
|---|---|---|---|---|---|---|
| [Jaeger et al.](https://arxiv.org/abs/2208.01129) | 35 tasks from 21 data sets, n 137 to 17,549 (median 1,384), 7 to 1,692 columns (median 41) | 0.762 | 0.749 | +0.013 (time-dependent C) | Both: depth 6, leaf 10, √p columns, only the number of rounds tuned | Full text |
| [XGBSE benchmark page](https://loft-br.github.io/xgboost-survival-embeddings/benchmarks/benchmarks.html) | FLCHAIN | 0.772 | 0.775 | -0.003 | Defaults, early stopping | Full page |
| same | METABRIC | 0.600 | 0.617 | -0.017 | same | Full page |
| same | RRNLNPH (synthetic) | 0.823 | 0.824 | -0.001 | same | Full page |
| same | SAC3 (synthetic) | 0.691 | 0.686 | +0.005 | same | Full page |
| same | SUPPORT | 0.609 | 0.610 | -0.001 | same | Full page |
| [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964) | 34 data sets | lower end of ranks | lower end of ranks, with errors | not separated | 50 Bayesian-optimisation steps per hyperparameter | Full text |
| [Barnwal et al.](https://arxiv.org/abs/2006.04920) | synthetic, n = 1,000 | similar | similar | about 0 at 50% censoring | 100 random trials | Full text |

- CIBMTR Kaggle 2025 (28,800 synthetic rows), as relayed by a participant's notes on the public starter posts: XGBoost `survival:cox` CV 0.672, CatBoost `loss_function="Cox"` CV 0.670, against CV 0.681 for boosted regression on a transformed time target. An AFT starter notebook's own title suggests CV 0.665, which I could not confirm in the text — [blog notes on the CIBMTR starter posts](https://dongsunseng.tistory.com/entry/CIBMTR-Equity-in-post-HCT-Survival-Predictions-6-How-To-Train-XGBoost-with-Survival-Loss)
- CatBoost offers a `Cox` loss (negative label = censored) and a `SurvivalAft` loss with Normal, Extreme or Logistic errors and a `scale` that defaults to 1.0; both are CPU-only. I found no neutral benchmark that includes either — [CatBoost loss documentation](https://catboost.ai/docs/en/concepts/loss-functions-regression)
- LightGBM has no built-in survival objective: the parameter reference on the main branch lists no Cox, AFT or other survival objective, so a custom objective is required — [LightGBM Parameters.rst](https://github.com/microsoft/LightGBM/blob/master/docs/Parameters.rst)

### Inferences
- **[OWN-RUN]** With xgboost 3.5.0, a `survival:aft` booster trained for zero rounds predicts 0.5 for every row. This confirms the source reading.
- **[OWN-CODE] + [OWN-SIM] The 0.5 start value costs rounds, not accuracy, and "fixing" it alone makes things slightly worse.** With times in days the start is about log(median/0.5) ≈ 6 to 7 log-units too low. At learning rate 0.03 the gap shrinks by about 3% per round, so about 5% is left after 100 rounds and 0.01% after 300. In effect our 300 rounds are about 100 rounds of finding the intercept plus about 200 of real fitting. In the simulation, setting `base_score` to the median time and keeping 300 rounds lowered C by 0.0012 (SE 0.0003; better on 1 of 12 data sets) and raised training C from 0.714/0.721 to 0.721/0.728, which is extra overfitting. With `base_score` set and 150 rounds, C was +0.0012 (SE 0.0007) against our configuration, which is no real difference. So the default start is acting as a built-in delay. It explains why 150 and 500 rounds made no difference for us, and it means `base_score` should only be set together with roughly half the rounds.
- **[OWN-CODE] σ is not only a likelihood setting; it rescales `min_child_weight` and `lambda`.** For an event row with normal errors the hessian is exactly 1/σ². At σ = 1.2 that is 0.69 per event, so `min_child_weight = 10` means about 14 event-equivalent rows per leaf. At σ = 0.8 it means about 6 rows and at σ = 1.8 about 32. The leaf value is -G/(H + λ), so λ = 5 also weighs about 2.3 times more at σ = 1.8 than at σ = 1.2. Our tests of scale 0.8 and 1.8 therefore changed three things at once. A clean re-test would hold `min_child_weight × σ²` and `lambda × σ²` fixed. I do not expect a gain from it; it only removes a confound.
- **[OWN-CODE] Censored patients fade out of the fit.** For a right-censored row the hessian is h(z)(h(z) - z)/σ², where z = (log censoring time - prediction)/σ and h is the normal hazard function. That is 64% of an event row's weight when the prediction equals the censoring time, 37% when the prediction is one σ above it, and 11% at two σ; the gradient shrinks the same way. Long censored follow-up among patients already predicted to do well adds almost nothing to gradients, leaf sizes or leaf values, so the model has little to order the long survivors by. This fits our measured pattern (C 0.68 for pairs decided in year 1, about 0.60 later), although every model family shares most of that pattern because day-99 features lose relevance over time. The Cox objective does not have this property, which is one reason to keep a Cox-objective sibling in the average (section 8).
- **Our train-test gap is normal for this configuration, not a fault.** [OWN-SIM] Our exact settings gave training C 0.714 (world A) and 0.721 (world B) against 0.641 and 0.646 on fresh patients. Our real numbers are 0.717 and 0.648.
- **Is `survival:cox` more reliable for ranking?** No. The sign of the published AFT-minus-Cox gap flips between sources, and the one neutral study found the Cox objective failing more often. [OWN-SIM] With identical tree settings XGBoost Cox was 0.003 above our AFT model where hazards were proportional (world A) and 0.003 below where they were not (world B); pooled +0.0001 (SE 0.0013). The two agree closely (rank correlation 0.97).
- **Error distribution.** [OWN-SIM] Extreme-value errors were 0.003 better than normal errors in world A, whose true errors are extreme-value, and 0.002 worse in world B, whose true errors are normal; logistic sat in between. This matches the paper's "no clear winner". The truth for our data is unknown, so the expected gain from switching is about zero with a spread of ±0.003.
- **CatBoost or LightGBM as a replacement:** no published support. CatBoost Cox was 0.002 below XGBoost Cox in the one competition comparison. [OWN-SIM] CatBoost Cox at depth 3 and learning rate 0.03 averaged 0.005 below our AFT model (SE 0.003, from +0.002 in world A to -0.011 in world B) and collapsed by 0.034 at learning rate 0.1 with 500 trees. LightGBM needs a hand-written loss and would only reproduce one of the XGBoost objectives.
- **Calibration does not matter to us.** Every calibration complaint above (σ, mean survival time, Brier score) concerns predicted times. Harrell's C uses only the order. XGBSE and similar wrappers repair the curves and leave the order essentially where it was.

### Gaps
- No published study isolates the effect on C of `base_score`, of σ at fixed effective leaf size, or of the censored-row hessian decay. The statements above come from the code and one simulation.
- The AFT paper has no real clinical right-censored benchmark, and its right-censored results are given only as a figure.
- No neutral benchmark includes CatBoost's survival losses or a LightGBM custom survival loss.
- Per-data-set C values for XGBoost AFT and Cox in Burk et al. are in supplement figures that I did not read, so the size of "slightly behind" is unknown.

## 2. Random survival forests against boosting at this size, oblique forests, and the other tree learners

### Takeaway
At 500 to 2,000 patients, forests and boosted trees are statistically tied in every neutral study, and both sit at or slightly below a well-set linear Cox; the newest evidence adds that on data sets under 1,000 rows the linear learners lead and that boosting gains on larger ones. Oblique forests have a published edge of about +0.010 C over axis-aligned forests and XGBoost in their authors' own study, but there is no Python implementation, and a hand-written numpy version did badly in our simulation.

### Cited Findings
**Forests against boosting**
- Burk et al. 2026, sample-size split (new in the journal version): rankings differ significantly between data sets with fewer than 1,000 rows and those with 1,000 or more (P < .001). "On larger datasets, models with larger hypothesis spaces such as MBSTAFT and MBSTCox rank higher, while CPH and CoxB lead on smaller datasets." — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- Same study: where the Cox model is misspecified (significant Grambsch-Therneau test), boosted AFT and boosted Cox from `mboost` rank best for Harrell's C, and conditional inference forests and oblique forests rank best for the Brier-type score. The authors caution that this test has more power on larger data sets, so the two findings overlap — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- Same study: the censoring share changes rankings for the Brier-type score but not for Harrell's C; oblique and conditional inference forests "rank considerably better on low-censoring datasets" — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- Same study, what was tuned: both forest packages used 1,000 trees with `mtry` from 1 to p, minimum node size 1 to 50, sampling with or without replacement, and a split rule chosen among log-rank, C-index and maximally selected rank statistics (ranger) or log-rank and Brier gradient (randomForestSRC). The `mboost` learners chose between linear and tree base learners, 10 to 5,000 steps, step size up to 0.1, and for AFT between the Gehan (rank-based) and Weibull losses — [Burk et al. preprint, Table 5](https://arxiv.org/abs/2406.04098)
- Jaeger et al. (the aorsf authors; 35 tasks, 25 random 50/50 splits each; median n 1,384, median 41 columns): time-dependent C was 0.772 for the fast oblique forest, 0.771 for the older oblique forest, 0.765 for conditional inference forests, 0.762 for ranger with random splits, 0.762 for XGBoost AFT, 0.755 for the standard random survival forest, 0.749 for XGBoost Cox and 0.656 for a neural Cox model. Forests used node size 10, √p columns and 500 trees; XGBoost had only its number of rounds tuned, at depth 6 — [Jaeger et al.](https://arxiv.org/abs/2208.01129) (full text; the 05 review quoted the headline numbers, the settings and the conditional-forest row are new)
- Dening et al.: "RSF provides the strongest trade-off between discrimination, calibration, and robustness", with no outliers in time error, but it does not scale to very large n. Their forest grid was 50 to 300 trees, depth unlimited, 3, 6 or 10, minimum leaf 5% or 20% of the rows — [Dening et al. 2026](https://arxiv.org/abs/2611.24837)
- Spooner et al. 2020, two clinical data sets close to our shape (873 rows, 251 columns, 82% censored; 800 rows, 185 columns, 47% censored; 5 x 5-fold CV): penalised Cox and likelihood-boosted Cox were best; a forest that splits on maximally selected rank statistics beat the log-rank forest "in almost all cases"; XGBoost with a linear booster beat XGBoost with trees "in almost all cases"; XGBoost trees did poorly once feature selection was applied on the 873-row data set. Best C 0.82 and 0.93; per-model values are only in heat-map figures — [Spooner et al.](https://doi.org/10.1038/s41598-020-77220-w) (full text)
- Schmid, Wright and Ziegler: splitting forests on Harrell's C instead of the log-rank statistic improves accuracy "especially ... where the censoring rate or the fraction of informative continuous predictor variables is high"; log-rank is better with many noise columns and has a stronger preference for unbalanced splits. They recommend C-splitting for "smaller scale clinical studies" — [Schmid et al.](https://arxiv.org/abs/1507.03092) (abstract only; it gives no numbers)

**Oblique forests in Python**
- The aorsf package is R and C++ only. Its reference page does not mention Python, and a GitHub repository search for "oblique random survival forest" returns four repositories, all R, C++ or slides (ropensci/aorsf, bcjaeger/obliqueRSF and two companions) — [aorsf reference](https://docs.ropensci.org/aorsf/reference/orsf.html), [aorsf repository](https://github.com/ropensci/aorsf)
- Python packages with oblique trees cover classification and regression only: scikit-tree (now treeple), scikit-obliquetree and odte. None lists survival trees — [scikit-tree](https://pypi.org/project/scikit-tree), [scikit-obliquetree](https://pypi.org/project/scikit-obliquetree/0.1.3/), [odte](https://pypi.org/project/odte/)
- The algorithm and its defaults: 500 trees; at each node draw ⌈√p⌉ columns, fit a Cox regression to them with a single iteration, use the fitted linear combination as the split variable, try 5 cut-points and keep the one with the largest log-rank statistic if it exceeds 3.84; split only nodes with at least 10 rows and 5 events; leaves hold at least 5 rows and 1 event; up to 3 retries with new columns — [aorsf reference](https://docs.ropensci.org/aorsf/reference/orsf.html)

**The other learners named in the brief**
- scikit-survival 0.28.0 (5 Jul 2026, needs scikit-learn 1.9 or later) provides `RandomSurvivalForest` and `ExtraSurvivalTrees` (log-rank splitting only; defaults 100 trees, `min_samples_split` 6, `min_samples_leaf` 3, √p columns), `GradientBoostingSurvivalAnalysis` (losses: Cox partial likelihood, a censoring-aware squared error, and censoring-weighted least squares, which is an AFT model; defaults learning rate 0.1, 100 trees, depth 3; optional dropout and row subsampling) and a component-wise boosting class — [RSF API](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.ensemble.RandomSurvivalForest.html), [boosting API](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.ensemble.GradientBoostingSurvivalAnalysis.html), [release notes](https://scikit-survival.readthedocs.io/en/stable/release_notes.html)
- scikit-survival is licensed GPL-3 (copyleft, not a permissive licence) — [JMLR software paper](https://jmlr.org/beta/papers/v21/20-729.html). It is not in the list of extra packages Kaggle installs into its notebook image; neither are lifelines or xgbse (catboost, optuna and scikit-learn are listed) — [Kaggle docker-python requirements, read 28 Dec 2026](https://github.com/Kaggle/docker-python/blob/main/kaggle_requirements.txt)
- XGBoost's linear booster, the nearest thing to component-wise boosting inside the allowed packages, is marked deprecated since version 3.3.0 — [XGBoost parameters](https://xgboost.readthedocs.io/en/latest/parameter.html)
- XGBSE (wrappers around XGBoost AFT for calibrated curves), default settings on five data sets: its variants ranged from 0.030 above plain XGBoost AFT in C (METABRIC, 0.630 against 0.600) to 0.060 below (SAC3, 0.631 against 0.691). Plain Cox was 0.001 (FLCHAIN) and 0.008 (METABRIC) below the best method, and 0.015 to 0.043 below on SAC3, RRNLNPH and SUPPORT — [XGBSE benchmark page](https://loft-br.github.io/xgboost-survival-embeddings/benchmarks/benchmarks.html)
- Conditional inference forests: third among forests in Jaeger et al. (0.765) and "almost identical" to Cox on the Brier-type score in Burk et al. — [Jaeger et al.](https://arxiv.org/abs/2208.01129), [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- BART for survival is not among the 21 learners in Burk et al., and I found no multi-data-set benchmark that includes it. One single-cohort study (1,500 breast cancer patients) reports a C comparable to a random survival forest — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964), [Saha et al.](https://arxiv.org/abs/1910.02160) (snippet only)

### Inferences
- **For 500 to 2,000 patients and 50 to 100 columns the neutral studies give no reason to expect a forest to beat our boosted model, or the reverse.** Across sources: linear Cox ≥ forests ≈ shallow boosting, all within about 0.01 to 0.02 C, with the order changing by data set. [OWN-SIM] agrees: a random survival forest (leaf 20 or 50, 30% of columns per split, 300 trees) equalled our AFT model in world A (+0.0003) and was 0.007 below it in world B.
- **The top-ranked boosting learner for Harrell's C in the neutral study uses a different library and partly a rank-based loss, but I could not reproduce an advantage.** `mboost` with the Gehan loss needs no error distribution and no σ. [OWN-SIM] A Gehan loss written as an XGBoost custom objective (constant hessian, step 0.1, 300 rounds, untuned) was 0.006 below our AFT model (SE 0.0008; worse on all 12 data sets). The benchmark result may come from the linear base learners and the long tuning rather than from the loss.
- **Oblique forest, hand-written.** [OWN-SIM] A 70-line numpy version of the aorsf recipe (100 trees, one Newton step per node, 5 cut-points, log-rank threshold 3.84, leaves of at least 10 rows) scored 0.019 below the ordinary forest (SE 0.002; worse on all 12) and took 25 s per fit. It is untuned and may differ from aorsf in details that matter, so this does not refute the published result. It does show that the gain is not available cheaply.
- **Extra survival trees are not worth a slot.** [OWN-SIM] They were 0.010 below the ordinary forest with the same leaf size (SE 0.002; worse on all 12), in line with our earlier simulation. Jaeger et al. report the opposite order for two R packages (random splits 0.762, standard forest 0.755), so the published picture is mixed. This raises a question about our third blend member, which uses extra-trees on pseudo-values (see section 8, item 1).
- **scikit-survival's boosted Cox is a second implementation of what `survival:cox` in XGBoost already gives.** [OWN-SIM] At depth 2 it matched our AFT model on average (-0.0002, SE 0.0016) and correlated 0.95 with it. It needs a GPL-3 wheel attached to the notebook, so the dependency is not worth it for this learner alone.
- **Maximally selected rank or C-index splitting** is the one forest variant with repeated published support at clinical sizes (Spooner; Schmid). scikit-survival does not offer it, and I have no measured gain to quote.
- XGBSE cannot raise C by itself: a monotone re-mapping of one score leaves the order unchanged. The spread on its benchmark page reflects different defaults and different base learners (single trees, neighbours), not a better ranker.

### Gaps
- No Python oblique survival forest exists that could be installed offline. The published advantage comes from the package authors' benchmark with lightly tuned competitors; in the neutral study the oblique forest was mid-table for Harrell's C.
- Per-data-set C values for the under-1,000-row subgroup in Burk et al. are in the supplement and were not read.
- No benchmark numbers were found for BART, for scikit-survival's extra survival trees, or for maximally selected rank splitting at about 1,000 rows beyond the qualitative statements above.
- Burk et al. stop at 26 columns; no neutral low-dimensional study matches our mix of about 50 rare flags.

## 3. Which hyperparameters matter most at about 1,000 rows, and do monotone or interaction constraints help?

### Takeaway
For boosting, learning rate with the number of rounds and tree size carry most of the tunable performance, the total tunable gain beyond sensible defaults is small, and heavy searches overfit the validation data; for forests it is `mtry` and node size. Monotone constraints have one clinical study showing they remove wrong-direction effects at no cost in discrimination and none showing an out-of-sample ranking gain; I found nothing on interaction constraints.

### Cited Findings
- Probst, Boulesteix and Bischl (38 classification data sets): the average AUC gained by tuning XGBoost beyond good fixed defaults was 0.014 (0.043 from the package defaults); for a random forest it was 0.006 (0.010). For XGBoost "there are two parameters that are quite tunable: eta and the booster"; for the forest it is `mtry` — [Probst et al.](https://arxiv.org/abs/1802.09596) (full text; the per-parameter table was not readable in the extracted text)
- Barnwal et al.: 100 random configurations were enough; 1,000 gave the best validation score and a worse test score than small grids — [Barnwal et al., section 3.3](https://arxiv.org/abs/2006.04920)
- The benchmarks that put XGBoost near the bottom used deep trees or fast learning rates: depth 6, 10 or unlimited with learning rate 0.1 or 0.3 and 500 or 1,000 rounds in Dening et al.; depth 6 with only the rounds tuned in Jaeger et al.; depth 1 to 20 with early stopping in Burk et al. — [Dening et al., Table C.2](https://arxiv.org/abs/2611.24837), [Jaeger et al.](https://arxiv.org/abs/2208.01129), [Burk et al., Table 5](https://arxiv.org/abs/2406.04098)
- Random survival forest tunability on engine run-to-failure data (not clinical): tuning raised C by 0.055 on average; number of trees and `mtry` mattered most; node size was best between 10 and 30; changing the split rule had negative average value — [Yardımcı and Cavus 2025](https://arxiv.org/abs/2504.14744) (abstract only)
- Default leaf sizes differ widely between forest packages: 15 rows for survival in randomForestSRC, 5 rows and 1 event in aorsf, 3 rows in scikit-survival; Jaeger et al. used 10 for all forests; Burk et al. tuned 1 to 50 — [randomForestSRC](https://www.randomforestsrc.org/reference/rfsrc.html), [aorsf](https://docs.ropensci.org/aorsf/reference/orsf.html), [scikit-survival](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.ensemble.RandomSurvivalForest.html)
- Monotone constraints, bladder cancer recurrence (BOXIT trial, 435 patients, 153 recurrences, 18 predictors, 7 constrained from guideline risk tables, 50 cross-validation folds): unconstrained XGBoost had learned that higher stage and carcinoma in situ lower the risk, reversing 74.3% and 90.2% of single-feature what-if comparisons; discrimination, calibration and SHAP size did not reveal it. With constraints AUC was 0.723 against 0.718 (difference 0.005, p = 0.47). The task was binary 2-year recurrence, not a survival loss; validation was internal-external only — [arXiv 2610.00858](https://arxiv.org/abs/2610.00858) (abstract only)
- Monotone constraints, transfusion prediction (JMIR Medical Informatics 2026): used with pre-specified directions and cross-site hold-out; the authors state that external validation is still needed — [JMIR Med Inform 2026](https://medinform.jmir.org/2026/1/e83889) (snippet only)
- XGBoost supports `monotone_constraints` and `interaction_constraints` for tree boosters — [XGBoost parameters](https://xgboost.readthedocs.io/en/latest/parameter.html)

### Inferences
- **Our settings are already where the evidence points** (depth 2, learning rate 0.03, 300 rounds, row and column sampling, a leaf constraint, L2), and our own flat results for depth 1 and 3 and for 150 and 500 rounds agree with a tunable gain near zero. [OWN-SIM] A deeper variant (depth 4, `min_child_weight` 30) scored 0.0095 below our settings (SE 0.0010; worse on all 12 data sets) and lost a further 0.003 on the shifted test set.
- **Leaf size for a forest at our size:** 20 and 50 rows performed the same in the simulation (0.6408 and 0.6410 in world A, 0.6389 and 0.6393 in world B). The package defaults of 3 to 5 rows are too small for 1,146 rows with weak signal; start at 20 to 50.
- **Monotone constraints are a safety device for the trial half, not a way to gain registry C.** The bladder study shows what they prevent: a small-sample model learning a clinically reversed effect that no cross-validated metric detects. That risk is highest for our rare subgroups, for example the 27 patients with earlier therapy for advanced disease. The direction flips for AFT because the model predicts time: a factor that raises risk needs constraint -1.
- **Interaction constraints:** our depth-2 trees allow only pairwise interactions already, and depth 1 (no interactions) tested the same for us. Nothing published suggests more is gained by restricting which pairs may interact.

### Gaps
- No tunability study exists for survival boosting at about 1,000 rows; Probst et al. is classification and Yardımcı and Cavus is machinery data.
- No study reports an out-of-sample C gain from monotone constraints in a survival model, and none tests interaction constraints on clinical ranking.

## 4. Bagging: does averaging boosted models trained on bootstrap or subsample draws beat averaging seeds?

### Takeaway
I found no published number for bagging boosted survival models at small n, and our simulation measured a gain of zero: 10 seeds added +0.0001 C over one model and 10 subsample bags were 0.0003 below the 10 seeds. Bagging pays for unstable learners such as single trees (+0.005 to +0.046 C); our shallow, slow, already-subsampled booster is a stable learner.

### Cited Findings
- Bagging single survival trees helps a lot: in the XGBSE benchmarks a bootstrap ensemble of Kaplan-Meier trees beat one such tree on all five data sets, by +0.013, +0.034, +0.005, +0.046 and +0.009 C — [XGBSE benchmark page](https://loft-br.github.io/xgboost-survival-embeddings/benchmarks/benchmarks.html)
- AutoML ablation (classification and regression, not survival): removing repeated bagging moved AutoGluon's average rank from 1.93 to 2.12; removing bagging entirely moved it to 3.91, but that variant also changes how validation data are used, so the number does not isolate bagging — [AutoGluon-Tabular](https://arxiv.org/abs/2003.06505) (search summary of the ablation table; paper not re-read)
- On small learning sets, "subsampling 67% of the objects might increase bias too much to be offset by the variance reduction" — [Louppe, Understanding Random Forests](https://arxiv.org/abs/1407.7502) (snippet only)
- A 2026 paper on seed stability states that the variance of a sub-bagged average is the single-model prediction variance divided by the number of independent seed-and-bag pairs; it is a variance argument and does not test boosted survival models — [arXiv 2604.17694](https://arxiv.org/abs/2604.17694) (snippet only)
- For bagged survival trees on very small samples (under 100 rows) or heavy censoring, Bayesian-bootstrap variants (random weights instead of resampled rows) are reported to help; boosting was outside that paper's scope — [Ballante et al. 2025](https://arxiv.org/abs/2503.11738) (snippet only)

### Inferences
- [OWN-SIM] With our AFT settings, averaging 10 seeds changed C by +0.0001 (SE 0.0003) against a single model. Ten models each trained on a random 80% of the patients were 0.0003 below the 10 seeds (SE 0.0003; 0.0009 below in world A, on all 6 data sets). As a third voter next to Cox and one AFT model, either ensemble added +0.0001. Seeds and bags correlate 0.99 with the single model, so there is no variance left to average away.
- This agrees with our real 5-seed test and with our learning curve (0.641 at 688 training rows, 0.646 at 917): each model trained on a subsample starts about 0.002 to 0.005 lower and has nothing to win back.
- Bagging is not worth more experiments for the AFT member. It would matter only for an unstable member, such as deep trees or a forest with tiny leaves, which we should not use anyway.

### Gaps
- No published C-index numbers for bagging gradient-boosted survival models were found, at any sample size.
- The AutoGluon and Louppe statements were not verified in the full texts.
- The simulation did not test bootstrap draws with replacement or Bayesian-bootstrap weights.

## 5. Diversity: which tree learner is least correlated with a boosted AFT model and a Cox model while about as accurate?

### Takeaway
No published study reports prediction correlations between survival learners, so this rests on the simulation. There, the random survival forest was the only learner both close to the AFT model in accuracy and clearly different from it (rank correlation 0.92 with AFT, 0.84 with Cox); every XGBoost variant correlated 0.95 to 0.99 with the AFT model, and CatBoost Cox was more different still (0.87 and 0.81) but less accurate and fragile. The value of that diversity was small: +0.002 C as a third voter and nothing on a shifted population.

### Cited Findings
- Published benchmarks compare accuracy, not agreement between learners. The nearest evidence is indirect: forests and boosted trees occupy the same band of average ranks (6.5 to 8) in the neutral study, and the learners that rank differently from them for Harrell's C are the linear and rank-based ones — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- The organisers' summary of the 221-row WiDS 2026 survival task says "the most resilient solutions blended" gradient-boosting survival models with a second model family — [WiDS winners post](https://www.widsworldwide.org/get-inspired/blog/2026-wids-worldwide-global-datathon-winners-announced/)

### Inferences
- [OWN-SIM] Rank correlations on fresh patients, pooled over both worlds (the full table is in section 8):

| Learner | With ridge Cox | With the AFT model | C minus our AFT | Gain as third voter next to Cox + AFT |
|---|---|---|---|---|
| Our AFT model | 0.89 | 0.99 | reference | +0.0007 (the effect of simply doubling the AFT weight) |
| XGBoost Cox, same trees | 0.91 | 0.97 | +0.0001 | +0.0008 |
| AFT with logistic or extreme errors | 0.90 | 0.97 to 0.98 | -0.0002 to +0.0004 | +0.0006 to +0.0009 |
| scikit-survival boosted Cox | 0.88 | 0.95 | -0.0002 | +0.0014 |
| Random survival forest, leaf 20 to 50 | 0.84 | 0.91 to 0.92 | -0.003 | +0.0017 to +0.0019 (SE 0.0005; 10 to 11 of 12 data sets) |
| CatBoost Cox, rate 0.03 | 0.81 | 0.87 | -0.005 | +0.0023 (SE 0.0008; 9 of 12) |
| Extra survival trees | 0.83 | 0.81 | -0.014 | 0.0000 |
| Hand-written oblique forest | 0.83 | 0.78 | -0.022 | -0.0025 |

- The simulated AFT-to-Cox correlation of 0.89 matches our measured 0.87 to 0.88, so the simulation is in the right regime.
- Low correlation alone is not useful: the two least correlated learners were also the least accurate and added nothing or subtracted. The forest is the only candidate that combines a small accuracy loss with real independence.
- The third-voter gains must be read against the +0.0007 obtained by just giving the AFT model more weight. Net of that, the forest adds about +0.001 and CatBoost Cox about +0.0015.
- Our real blend already holds two partial stand-ins for a forest: the extra-trees regressor on pseudo-values and the AFT trees. A fifth voter will add less than a third voter did in the simulation.
- On the shifted test set every third-voter gain was within ±0.001 of zero except scikit-survival's boosted Cox (+0.0013, SE 0.0004). Diversity bought on the registry population did not carry over to a different patient mix.

### Gaps
- No published rank-correlation or error-overlap numbers between survival forests, boosted AFT trees and Cox models.
- The simulation measures a third voter added to Cox plus AFT, not a fifth voter added to our four.

## 6. Behaviour under population shift: which tree settings are more robust?

### Takeaway
There is no published test of depth, leaf size or column sampling against population shift for survival trees. The shift literature shows that the model that is best in-distribution is usually best out-of-distribution and that no method reliably closes the gap. In our one simulated shift, the shallow booster held its place, while the forest and the deeper booster each lost a further 0.003 to 0.005 C relative to it.

### Cited Findings
- TableShift (15 tabular classification tasks, 19 model types, 100 tuning trials each on in-distribution validation data): in-distribution and out-of-distribution accuracy are linearly related (correlation 0.81); "no model consistently outperforms the standard tabular baselines"; robustness methods shrink the gap mainly "by reducing average ID performance, not by improving OOD performance"; the size of the gap tracks the change in the outcome rate (correlation about 0.7) — [TableShift](https://arxiv.org/abs/2312.07577) (first 100,000 characters of the full text)
- A second benchmark of natural tabular shifts (22 methods, 7 shifts, more than 86,000 configurations) finds tree ensembles competitive but still degrading clearly — [WhyShift](https://arxiv.org/abs/2307.05284) (snippet only)
- A NeurIPS 2022 study of more than 340,000 configurations on eight data sets reports that tree models are robust to subgroup shift and less sensitive to hyperparameters than neural networks — [Zhang et al. 2022](https://papers.neurips.cc/paper_files/paper/2022/file/408cf1a1d9ff35d5fea7075565dbf434-Paper-Conference.pdf) (snippet only)
- A wrong-direction effect learned by unconstrained XGBoost on 435 patients was invisible to discrimination and calibration and was removed by monotone constraints (details in section 3) — [arXiv 2610.00858](https://arxiv.org/abs/2610.00858)
- Burk et al.: forest rankings depend on the censoring share for probability scores but not for Harrell's C — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)

### Inferences
- [OWN-SIM] On the shifted test set (sicker patients; a subgroup of 2.5% in training grown to 30%), differences to our AFT model moved as follows: random survival forest from -0.003 to -0.008; AFT at depth 4 from -0.010 to -0.012; CatBoost Cox from -0.005 to -0.011; AFT with logistic or extreme errors from 0.000 to -0.003 or -0.004; XGBoost Cox from 0.000 to -0.001; scikit-survival boosted Cox from 0.000 to +0.001. Ridge Cox moved from 0.000 to +0.005 in the linear world and from -0.008 to -0.006 in the non-linear one. So the shallow boosters and the linear model were the stable ones, and the learners that partition more finely lost the most. This is one invented shift.
- Taken with the cross-trial result in our 08 review (boosted trees significantly worse than Cox when trained on one prostate trial and tested on another), the practical rule is: choose tree settings by registry CV, keep them shallow, and limit what a tree model can do on the trial half by structure (constraints, lower weight, no forest) instead of by tuning.
- Three structural points follow from how trees work, not from a study: (a) a tree cannot use a column that was constant or nearly constant in training, so trial-only patient types get the prediction of whatever leaf they fall into; (b) a split on a median-imputed column separates "was missing" from "was recorded" whenever the median sits at the cut, and trial patients with complete records never take the "missing" branch; (c) large leaves and few columns per split make each tree lean on prevalent, well-measured features, which are the ones most likely to mean the same thing in both studies.
- Monotone constraints on the few features whose direction is established in the literature are the only tree setting with direct evidence of preventing a shift-type failure. Expected cost in registry CV: about zero.

### Gaps
- No study varies tree depth, leaf size, column sampling or L2 and measures survival ranking on a shifted clinical population.
- TableShift and WhyShift are classification benchmarks, mostly much larger than ours; their tree-specific results were not read in detail.
- The simulated shift is a single scenario and does not include our difference in record completeness.

## 7. Small-data survival competitions 2023 to 2026: which tree learners and settings, and what failed?

### Takeaway
Little is new beyond our 08 review: winners publish model families, not hyperparameters. The additions are per-objective baselines from CIBMTR (Cox-objective boosting 0.009 to 0.011 C below regression on a transformed time target; CatBoost Cox no better than XGBoost Cox) and the organisers' WiDS 2026 summary (overfitting control and blending across families, not a particular tree learner).

### Cited Findings
- CIBMTR 2025 public baselines by one author: XGBoost `survival:cox` CV 0.672; CatBoost `Cox` CV 0.670; boosted regression on a transformed target CV 0.681 (public leaderboard 0.685); a small neural network CV 0.670. A participant who left the time column among the features reported CV 0.989 and leaderboard 0.58 — [blog notes on the CIBMTR starter posts](https://dongsunseng.tistory.com/entry/CIBMTR-Equity-in-post-HCT-Survival-Predictions-6-How-To-Train-XGBoost-with-Survival-Loss)
- WiDS Datathon 2026 (wildfire time-to-threat, "only a few hundred training samples", top five "within thousandths"): "the strongest solutions treated overfitting as the central adversary"; teams split between "classical gradient boosting survival models", valued for stability on small data, and neural models; "the most resilient solutions blended the two while enforcing the monotonicity" the task required. No learner names, hyperparameters or failed ideas are given — [WiDS winners post](https://www.widsworldwide.org/get-inspired/blog/2026-wids-worldwide-global-datathon-winners-announced/)
- QRT/ENS leukaemia survival challenge (3,323 training patients, censoring-weighted C): the challenge page lists winners without code or write-ups; a student project on the same data combined ridge Cox, XGBoost Cox and a random survival forest for a combined C of 0.73 — [challenge page](https://challengedata.ens.fr/challenges/162), [student project](https://wp2025.cs.hku.hk/fyp25104/) (snippets only)
- Already in our 08 review and not repeated here: CIBMTR first place found depth 2 best for both XGBoost and LightGBM; WiDS 2026 third and fourth place used small ensembles of survival forests, boosted survival trees and Cox, and fourth place reported that broad feature expansion, isotonic calibration and per-horizon tuning did not help.

### Inferences
- The CIBMTR gap between Cox-objective boosting and transformed-target regression is specific to that synthetic data (event and time were generated in separate steps, as our 08 review notes). Our blend already holds a transformed-target member (pseudo-values of restricted mean survival), so the idea is covered.
- Nothing in these write-ups points to a tree learner or setting we have not tried. The recurring advice is what we already do: shallow trees, several families, equal-weight rank averaging, repeated CV.

### Gaps
- No top WiDS 2026 or QRT solution publishes tree hyperparameters; the WiDS first-place method is not described anywhere I could find.
- The CIBMTR numbers come from a third-party blog relaying the original Kaggle posts; I did not open the Kaggle threads in this pass.
- I found no other survival competition from 2025 to 2026 with fewer than 5,000 rows and a published tree-based solution.

## 8. Ranked list of concrete changes

### Takeaway
No tree-ensemble change has evidence for a gain at our acceptance bar of +0.005 to +0.007 C. The best supported additions are worth about +0.001 to +0.002 on the registry blend and about zero on a shifted population; the AFT member itself is already at its plateau and should be left alone.

### Cited Findings
- Differences between tree learners at this size are small and not significant: forests and boosted trees share average ranks 6.5 to 8 of 21, none beats Cox, and linear learners lead below 1,000 rows — [Burk et al. 2026](https://europepmc.org/article/PMC/PMC13148964)
- The largest published average gaps between tree learners at a comparable size are about 0.01: oblique forest +0.010 over XGBoost AFT and over random-split forests, AFT +0.013 over Cox objective, from the oblique-forest authors' own study with lightly tuned competitors — [Jaeger et al.](https://arxiv.org/abs/2208.01129)
- On single data sets the AFT-against-Cox gap ranges from -0.017 to +0.005 with default settings — [XGBSE benchmark page](https://loft-br.github.io/xgboost-survival-embeddings/benchmarks/benchmarks.html)
- Monotone constraints: +0.005 AUC, not significant (p = 0.47), with wrong-direction effects removed; 435 patients, 153 events — [arXiv 2610.00858](https://arxiv.org/abs/2610.00858)
- scikit-survival is GPL-3 and is not in Kaggle's list of added packages; catboost is — [JMLR software paper](https://jmlr.org/beta/papers/v21/20-729.html), [Kaggle docker-python requirements](https://github.com/Kaggle/docker-python/blob/main/kaggle_requirements.txt)

### Inferences
**Ranked changes.** "Blend gain" means the change in C when the learner is added as a third equal voter to ridge Cox plus our AFT model in [OWN-SIM]; expect less in our four-member blend. Simply doubling the AFT weight gives +0.0007, so that is the zero line.

| # | Change | Expected gain and source | Starting settings | How to build it with the allowed packages | Confidence |
|---|---|---|---|---|---|
| 1 | **Add a bagged-forest voter with large leaves, registry path only** | Blend gain +0.0017 to +0.0019 (SE 0.0005; 10 to 11 of 12 data sets) [OWN-SIM]; standalone 0.003 below AFT; published: forests tie with boosting within ±0.01 (Burk, Jaeger). On the shifted set: standalone 0.008 below AFT, blend gain 0.000 | 300 to 500 trees, leaf 20 to 50 rows, 30% of columns per split, bootstrap rows | (a) No new package: `RandomForestRegressor(n_estimators=500, min_samples_leaf=30, max_features=0.3)` on the restricted-mean pseudo-values we already compute, tested against the extra-trees regressor it would replace or join (untested here; survival extra trees were 0.010 below the survival forest in the simulation). (b) With a scikit-survival wheel attached as a data set (GPL-3, not preinstalled): `RandomSurvivalForest(n_estimators=500, min_samples_leaf=30, min_samples_split=60, max_features=0.3, low_memory=True)`; about 10 s per fit | Medium that it does not hurt; low that it reaches +0.003 |
| 2 | **Make the tree vote an average of AFT and a Cox-objective twin** | Blend gain +0.0008 (SE 0.0003), which is no more than re-weighting. Standalone +0.003 where hazards are proportional, -0.003 where not [OWN-SIM]; published sign also flips. The value is insurance against the wrong error model and against the fading of censored patients, not a gain | Same trees as now: depth 2, rate 0.03, 300 rounds, subsample 0.7, `colsample_bynode` 0.35, `min_child_weight` 10, lambda 5 | `xgb.train({... "objective": "survival:cox"}, xgb.DMatrix(X, label=np.where(event, time, -time)), 300)`; risk = `predict(output_margin=True)`; convert both tree models to normal scores and average them into one voter | High that it is harmless; low on gain |
| 3 | **Monotone constraints on 3 to 6 features with a literature-established direction, trial path first** | Registry CV: about 0 (published +0.005 AUC, p = 0.47). Purpose: stop a rare-subgroup effect from being learned with the wrong sign, which no CV metric shows | Constrain only features with a clear published direction; leave the rest at 0 | `params["monotone_constraints"] = "(" + ",".join(str(s) for s in signs) + ")"` with one entry per column; for `survival:aft` use -1 for a factor that raises risk (the model predicts time), for `survival:cox` use +1 | Medium as protection; low as a gain |
| 4 | **One-off check of the error distribution** | Standalone -0.002 to +0.003 depending on the true error shape, pooled +0.0004 (SE 0.0013) for extreme and -0.0002 for logistic [OWN-SIM]; "no clear winner" in the AFT paper. Both alternatives lost 0.003 to 0.004 against normal errors on the shifted set | `aft_loss_distribution` = `extreme`, then `logistic`; keep `min_child_weight × σ²` and `lambda × σ²` at today's values if σ is changed as well | Two extra repeated-CV runs with the existing code | Low |
| 5 | **CatBoost Cox as an extra voter** | Blend gain +0.0023 (SE 0.0008; 9 of 12), the largest measured, but standalone 0.005 below AFT (from +0.002 to -0.011), 0.011 below on the shifted set, and a collapse of 0.034 at rate 0.1 with 500 trees [OWN-SIM]. Published: CV 0.670 against 0.672 for XGBoost Cox on CIBMTR | `loss_function="Cox"`, depth 3, learning rate 0.03, 400 trees, `l2_leaf_reg` 5, `rsm` 0.35, `subsample` 0.7 with `bootstrap_type="Bernoulli"` | `CatBoostRegressor(...).fit(X, np.where(event, time, -time))`; risk = `predict(X)`; preinstalled on Kaggle; registry path only | Low |

**Do not spend more time on these (numbers are C against our AFT settings in [OWN-SIM] unless stated):**
- More seeds or subsample bagging of the AFT model: +0.0001 for 10 seeds; 10 bags of 80% were 0.0003 below the seeds.
- Setting `base_score` by itself: -0.0012 (SE 0.0003). Only set it together with about half the rounds, and expect no gain (+0.0012, SE 0.0007).
- Deeper trees: depth 4 with larger leaves -0.0095, and -0.012 on the shifted set.
- A Gehan rank loss as an XGBoost custom objective: -0.006 (untuned).
- Extra survival trees: -0.014; 0.010 below an ordinary forest.
- A hand-written oblique forest: -0.022, 25 s per fit. The published +0.010 needs the R package or a faithful port.
- scikit-survival's boosted Cox: -0.0002 and 0.95 correlated with AFT; not worth a GPL-3 dependency by itself.
- XGBSE: changes calibration, not order.
- LightGBM with a custom survival loss: duplicates an XGBoost objective.
- BART: no benchmark evidence and no allowed package.
- Further tuning of σ, depth, rounds, L2 or sampling for the AFT member: published tunable gain beyond sensible defaults is about 0.01 AUC in classification, and our own tests are already flat.

**How to test what is left.** Each remaining item is expected to move the blend by 0.001 to 0.002, and our bootstrap SE on the blend is 0.011. Only paired differences on identical repeated folds can show such an effect; by the rule in our 05 review, a new member needs +0.005 with a clinical reason or +0.010 without one. On that rule, none of the five is likely to pass. Items 2 and 3 are worth doing anyway because they are safeguards that cost nothing.

**Simulation table [OWN-SIM].** C on 3,000 fresh patients, mean of 6 data sets per world. Paired columns pool both worlds (12 data sets). Rows marked "with `base_score`" also start from the median time, so compare them with the fourth row; the seed and bag rows do the same. Rank correlations are with the ridge Cox and with the AFT model started at the median time.

| Learner | C, world A | C, world B | Minus our AFT (SE) | Same, shifted test (SE) | Rank corr. with Cox | Rank corr. with AFT | Blend gain as third voter (SE; wins of 12) | Same, shifted test |
|---|---|---|---|---|---|---|---|---|
| True risk score (ceiling) | 0.6712 | 0.6731 | +0.0289 (0.0011) | +0.0301 (0.0017) | 0.82 | 0.83 | n/a | n/a |
| Ridge Cox | 0.6408 | 0.6383 | -0.0037 (0.0019) | -0.0004 (0.0023) | 1.00 | 0.89 | n/a | n/a |
| **XGBoost AFT, our settings** | 0.6405 | 0.6461 | reference | reference | 0.89 | 0.99 | +0.0007 (0.0003; 9) | +0.0001 |
| AFT, `base_score` = median time | 0.6392 | 0.6450 | -0.0012 (0.0003) | -0.0013 (0.0005) | 0.89 | 1.00 | n/a | n/a |
| AFT, `base_score` = median, 150 rounds | 0.6427 | 0.6463 | +0.0012 (0.0007) | -0.0002 (0.0008) | 0.88 | 0.98 | +0.0015 (0.0003; 12) | +0.0004 |
| AFT, logistic errors (with `base_score`) | 0.6416 | 0.6446 | -0.0002 (0.0007) | -0.0038 (0.0013) | 0.90 | 0.98 | +0.0006 (0.0002; 9) | -0.0008 |
| AFT, extreme-value errors (with `base_score`) | 0.6438 | 0.6437 | +0.0004 (0.0013) | -0.0028 (0.0014) | 0.90 | 0.97 | +0.0009 (0.0003; 9) | -0.0004 |
| AFT, depth 4, `min_child_weight` 30 (with `base_score`) | 0.6297 | 0.6378 | -0.0095 (0.0010) | -0.0124 (0.0018) | 0.87 | 0.95 | -0.0016 (0.0005; 1) | -0.0029 |
| XGBoost `survival:cox`, same tree settings | 0.6434 | 0.6433 | +0.0001 (0.0013) | -0.0014 (0.0016) | 0.91 | 0.97 | +0.0008 (0.0003; 8) | -0.0001 |
| XGBoost, Gehan rank loss (custom objective) | 0.6337 | 0.6402 | -0.0064 (0.0008) | -0.0049 (0.0013) | 0.88 | 0.97 | -0.0010 (0.0005; 2) | -0.0011 |
| AFT, 10 seeds averaged (with `base_score`) | 0.6396 | 0.6447 | -0.0011 (0.0004) | -0.0006 (0.0004) | 0.90 | 0.99 | +0.0001 (0.0003; 7) | -0.0003 |
| AFT, 10 models on 80% subsamples (with `base_score`) | 0.6387 | 0.6450 | -0.0014 (0.0005) | -0.0011 (0.0006) | 0.90 | 0.99 | +0.0001 (0.0003; 5) | -0.0004 |
| Random survival forest, leaf 20, 30% columns | 0.6408 | 0.6389 | -0.0034 (0.0015) | -0.0083 (0.0010) | 0.84 | 0.92 | +0.0017 (0.0005; 11) | -0.0001 |
| Random survival forest, leaf 50 | 0.6410 | 0.6393 | -0.0031 (0.0016) | -0.0078 (0.0012) | 0.84 | 0.91 | +0.0019 (0.0005; 10) | +0.0003 |
| Extra survival trees, leaf 20 | 0.6335 | 0.6256 | -0.0138 (0.0026) | -0.0168 (0.0023) | 0.83 | 0.81 | 0.0000 (0.0007; 6) | -0.0009 |
| CatBoost Cox, depth 3, rate 0.03, 400 trees | 0.6420 | 0.6350 | -0.0048 (0.0032) | -0.0113 (0.0051) | 0.81 | 0.87 | +0.0023 (0.0008; 9) | -0.0001 |
| CatBoost Cox, depth 3, rate 0.1, 500 trees | 0.6124 | 0.6062 | -0.0340 (0.0038) | -0.0421 (0.0064) | 0.65 | 0.70 | -0.0023 (0.0010; 2) | -0.0047 |
| scikit-survival boosted Cox, depth 2, rate 0.05, 200 trees | 0.6446 | 0.6417 | -0.0002 (0.0016) | +0.0011 (0.0019) | 0.88 | 0.95 | +0.0014 (0.0004; 9) | +0.0013 |
| Oblique forest, hand-written numpy, 100 trees | 0.6231 | 0.6194 | -0.0220 (0.0022) | -0.0151 (0.0026) | 0.83 | 0.78 | -0.0025 (0.0006; 1) | -0.0006 |

Other simulation facts: training C of our AFT settings 0.714 (A) and 0.721 (B); the two-member blend scored 0.0016 (A) and 0.0007 (B) above its better member, close to our real +0.001; fits take 1 to 5 s for XGBoost, 2 s for CatBoost, 7 to 11 s for scikit-survival models.

### Gaps
- Every expected gain in the table comes from one simulation with two invented worlds; the published record supplies only the bound that differences between tree learners at this size are about 0.01 or less.
- Item 1(a), a random forest on our pseudo-values in place of extra-trees, was not simulated; the survival-forest result is the nearest evidence.
- The value of a fifth voter in our real four-member blend, and the effect of any of these on the trial half, can only be measured on our own repeated CV and shift checks.
- lifelines does not appear in Kaggle's added-package list either; whether it is in the base image should be checked in a notebook before relying on it.
- Licences of aorsf and xgbse were not checked because neither is recommended.
