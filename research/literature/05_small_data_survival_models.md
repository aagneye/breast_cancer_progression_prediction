# 05. Which survival models rank best with ~1,100 patients and ~300 mostly sparse columns?

Written 27 Dec 2026. Two kinds of evidence are kept apart throughout:
- **[LIT]** published benchmarks.
- **[SIM]** small simulations I ran on synthetic data shaped like ours. No competition data was used (`data/raw` was empty when I looked).

## Terms, once each

- **C-index (Harrell's C):** the share of comparable patient pairs that the model puts in the right order. 0.5 is a coin flip, 1.0 is perfect.
- **Censored:** the patient left or the study ended before progression was seen. We only know they lasted at least that long.
- **Cox model:** the standard survival regression. It gives each patient a risk score that is a weighted sum of features.
- **Ridge / lasso / elastic net:** Cox with a penalty. Ridge shrinks all weights a little. Lasso sets most weights to exactly zero. Elastic net mixes both.
- **Boosting / forest (RSF):** many small decision trees, added in sequence or averaged. An **oblique** forest splits on weighted sums of features instead of one feature.
- **EPV (events per variable):** progressions divided by columns. Below about 10, unpenalised models overfit. If about half of our 1,146 patients progressed, EPV is only about 2 to 3 (the event count is my assumption; check it in the data).

## 1. Bottom line

1. **Model choice is worth about 0.00 to 0.03 of C. Features and the trial half are worth more.** In a 49-dataset benchmark, the dataset explained 67% of the variation in C. Model, tuning choice and dataset descriptors together explained 23%. [LIT]
2. **For the unlabelled trial half, shrink toward published effects instead of toward zero.** With a reasonable prior, ridge gained +0.011 to +0.038. With a poor prior it still gained +0.006 to +0.021. This is the largest gain I found, but the simulation assumes the prior covers the strongest features. [SIM]
3. **Do not z-score rare 0/1 columns before a penalised Cox.** Scaling them all by one constant instead gave +0.008 to +0.022 over standard z-scored ridge, in all three simulated worlds. It costs one line of code. [SIM]
4. **Use both a sparse and a dense linear model.** Ridge wins only when many features each matter a little. Lasso or elastic net wins by 0.03 to 0.04 when about 10 to 15 features carry the signal, and loses less than 0.01 otherwise. [SIM]
5. **Add one shallow boosted-tree model (depth 1 to 3, slow learning rate).** It lost 0.005 to 0.007 in a dense linear world and won 0.02 to 0.05 elsewhere. Aggressive depth-6 settings scored 0.014 to 0.019 below the shallow version. [SIM] Published benchmarks put XGBoost 0.02 to 0.05 below elastic-net Cox. [LIT]
6. **Average the ranks of 3 to 5 different models with equal weights.** The blend was never more than 0.002 below ridge and up to 0.04 above it. Its value is protection against choosing the wrong model, not a big jump. [SIM]
7. **Skip deep survival networks trained from scratch.** They ran 0.014 to 0.061 below elastic-net Cox. [LIT]
8. **Our own cross-validation cannot see differences below about 0.01 between model families.** For a true gap of 0.009, the average of 6 repeats picked the right winner only 63% of the time. [SIM]

## 2. Evidence

### 2a. Neutral benchmarks

| Source | Setting | Result | Compared with Cox | Read |
|---|---|---|---|---|
| [Burk et al. 2024/2026](https://arxiv.org/abs/2406.04098) | 34 low-dimensional datasets, at least 100 events each, 19 models, nested CV | Order by C: boosted AFT, AFT, ranger forest, CoxBoost, **Cox 5th**, boosted Cox, oblique forest, ... XGBoost Cox and AFT near the bottom | **Nobody significantly beat plain Cox.** glmnet Cox, single trees and survival SVM were significantly worse. A second penalised Cox with tuned L1 and L2 did better than glmnet | Full text; C values only in plots |
| [Dening et al. 2026, NeurIPS benchmark track](https://arxiv.org/abs/2611.24837) | 49 datasets, 10 methods, 5-fold CV | See table 2b. Advice for small and mid-sized data: elastic-net Cox as default. Forest, elastic-net Cox and gradient boosting stay reliable with many columns | Elastic-net Cox is the reference | Full text |
| [SurvBoard 2025](https://www.biorxiv.org/content/10.1101/2022.11.18.517043) | 28 cancer datasets, 6 models | BlockForest second on C and best on Brier. A neural Cox model was best on C but worst on calibration. Model order changed a lot between CV repeats | C ranks only, no C differences in the text | Full text of the 2024 preprint |
| [Herrmann et al. 2020](https://arxiv.org/abs/2003.03621) | 18 TCGA cancers, n = 35 to 735, up to 100,000 columns | Clinical-only Cox 0.618; BlockForest 0.620; CoxBoost 0.552, but **0.618 when clinical columns were favoured**; group ridge 0.587; lasso 0.546; plain forests 0.562 to 0.567 | Telling the model which columns to trust was worth **+0.066** | Full text |
| [Tabular foundation models 2026](https://arxiv.org/abs/2601.22259) | 54 SurvSet datasets, median n = 482 | MITRA 0.699, Cox 0.695, forest 0.692, XGBoost 0.688 to 0.691, TabPFN 0.665 to 0.675, DeepSurv 0.665, DeepHit 0.622 | **Close to zero gain above 700 training rows** | Full text |
| [SurvPFN 2026](https://arxiv.org/abs/2606.04564) | 22 datasets, at most 1,000 rows and 10 columns | SurvPFN 0.672, Cox 0.667, forest 0.652, DeepSurv 0.637 | No pair significantly different | Full text |

### 2b. C-index gap to elastic-net Cox, by model class

I computed these from the per-dataset values printed in Dening et al., Figures E.1 and E.3. They are my calculation, not the authors'. The reference is elastic-net Cox (mix tuned from near-ridge to near-lasso), because **no benchmark I found reports a pure ridge Cox column at our size**. The metric is Antolini's C, a close relative of Harrell's.

| Model class | Many columns, small n (10 datasets) | Ordinary clinical size (up to 34 datasets) | Datasets won (many-column / ordinary) |
|---|---|---|---|
| Random survival forest | -0.003 (SE 0.010) | -0.012 (SE 0.006) | 4/10; 36% |
| Gradient boosting (scikit-survival) | -0.031 (SE 0.011) | -0.015 (SE 0.008) | 1/10; 31% |
| XGBoost Cox/AFT | -0.053 (SE 0.023) | -0.018 (SE 0.007) | 2/10; 24% |
| DeepSurv | -0.024 (SE 0.010) | -0.014 (SE 0.007) | 2/10; 24% |
| DeepHit | -0.061 (SE 0.015) | -0.034 (SE 0.011) | 2/10; 29% |
| Unpenalised Cox | not runnable | +0.009 (SE 0.007) | n/a; 56% |

Notes:
- 5 of the 39 ordinary-size datasets are missing because the figure text did not parse cleanly.
- Their XGBoost grid used learning rates of 0.1 to 0.3, depth 6, 10 or unlimited, and 500 to 1,000 rounds. That is far too aggressive for our size, so the XGBoost row is pessimistic for a well-set shallow model.

### 2c. Simulation at our size [SIM]

Setup: 1,146 training patients, 20 continuous and 280 rare 0/1 columns (1% to 35% prevalence), about 48% events, 3,000 fresh test patients. A perfect model scores 0.69. Cells show test C and the gap to z-scored ridge Cox.

| Model | About 15 real effects | All 300 weak effects | 10 effects plus thresholds and interactions | Runs |
|---|---|---|---|---|
| **Ridge Cox, z-scored (reference)** | 0.629 | 0.647 | 0.610 | 24 |
| Ridge Cox, 0/1 columns not z-scored (one shared constant) | +0.022 | +0.008 | +0.020 | 12 |
| Elastic net, 10% L1 | +0.032 | -0.002 | +0.029 | 24 |
| Lasso Cox | +0.041 | -0.006 | +0.042 | 24 |
| Component-wise boosting, 200 steps | +0.037 | -0.009 | +0.036 | 8 |
| XGBoost Cox, depth 2, rate 0.02 | +0.022 | -0.005 | +0.043 | 24 |
| XGBoost Cox, depth 6, rate 0.1 | +0.004 | -0.019 | +0.025 | 24 |
| LightGBM on martingale-type target | +0.021 | -0.005 | +0.043 | 24 |
| LightGBM on plain Kaplan-Meier target | +0.014 | -0.010 | +0.036 | 24 |
| CatBoost Cox, depth 4 | +0.009 | -0.015 | +0.020 | 8 |
| Random survival forest | +0.010 | -0.013 | +0.031 | 12 |
| Extra survival trees | -0.002 | -0.018 | -0.001 | 12 |
| Linear pairwise-ranking SVM | -0.014 | -0.032 | -0.020 | 8 |
| Rank average: ridge + XGBoost | +0.020 | +0.003 | +0.032 | 24 |
| Rank average: elastic net + XGBoost + component-wise + forest | +0.033 | -0.002 | +0.039 | 8 |
| Good external prior + ridge | +0.038 | +0.011 | +0.038 | 24 |
| Poor external prior + ridge | +0.021 | +0.006 | +0.018 | 24 |

Standard errors are 0.001 to 0.004. **They cover only the random draw of patients.** Each world uses one fixed set of true effects, so the gaps could move with a different set. Other limits:
- Real data will sit somewhere between these worlds, and I do not know where.
- Settings were fixed in advance, not tuned per run.
- True effects were set per raw 0/1 unit, which favours the ridge without z-scoring.
- The prior covered the 12 strongest columns by design, which flatters the prior rows.
- The ranking SVM barely reacted to its penalty setting, so it may be under-tuned.

### 2d. Findings on specific methods

| Question | Evidence | Read |
|---|---|---|
| Ridge, lasso or elastic net at low EPV? | [Ojeda et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4996851): all three performed alike, and beat the full model and backward elimination. Some over-shrinkage at the lowest EPV | Snippet only |
| Oblique forest (aorsf)? | [Jaeger et al.](https://arxiv.org/abs/2208.01129), 35 tasks: aorsf 0.772, ranger 0.762, XGBoost AFT 0.762, glmnet Cox 0.757, standard RSF 0.755, XGBoost Cox 0.749, neural Cox 0.656. These are the package author's own results. In the neutral Burk study it ranked 7th, just behind Cox | Full text |
| Optimise C directly? | [Mayr & Schmid 2014](https://arxiv.org/abs/1307.6417), simulation, n = 500: C-boosting 0.778, ridge 0.760, lasso 0.759. Only 4 true markers existed. On real breast cancer data (n = 196), training C was 0.986 against 0.736 on test | Full text |
| C-boosting with stability selection? | [Mayr et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4957316): sparser than lasso Cox, with better discrimination on one breast cancer gene set. Works best when few features matter | Snippet only |
| Forest against Cox on trial data? | [Graf et al. 2025](https://arxiv.org/abs/2502.03119), n = 312 and 474: the forest usually had higher C, and lost some settings at 60% censoring. The bootstrap gap (0.776 against 0.844 to 0.868) looks too large to expect here | Full text |
| Does tuning on C matter? | Dening et al.: tuning on Brier score instead of C changed C by -0.009 to +0.009 | Full text |
| Does stacking beat the best single model? | [Super learner tutorial](https://arxiv.org/abs/2509.03315), Rotterdam breast cancer, 2,087 training patients: ensemble Brier 0.196, best single model 0.196 | Most of the full text |
| Borrow outside coefficients? | [survkl](https://cran.r-project.org/web/packages/survkl/vignettes/survkl.html) (R) penalises distance to an external Cox model and tunes the strength by CV. A [JASA 2023 transfer Cox](https://pmc.ncbi.nlm.nih.gov/articles/PMC10950074/) reports better precision in inflammatory breast cancer. I found no published C gain | Snippet only |
| Machine learning against Cox in cancer overall? | A 2025 meta-analysis of 7 studies: standardised difference 0.01 (95% CI -0.01 to 0.03) | Snippet only |

**Gaps:** I found no published head-to-head of pseudo-observation targets, or of rank averaging, measured by C at small n. For those, the only numbers here are my simulations.

### 2e. How noisy is cross-validation? [SIM]

30 synthetic datasets of 1,146 patients, 5-fold CV, 6 repeats each. The true C of each fitted model came from a separate test set.

| Quantity | Value |
|---|---|
| Change in CV score from reshuffling the folds only | SD 0.004 to 0.005 |
| Change in CV score from having drawn different patients | SD 0.010 to 0.016 |
| Typical error of CV against true C, 1 repeat | 0.014 to 0.020 |
| Same, 6 repeats averaged | 0.014 to 0.020 (at most 0.001 better) |
| Ridge against LightGBM, true gap 0.009: right winner picked | 57% with 1 repeat, 63% with 6 |
| Two ridge penalties, true gap 0.005: right winner picked | 97% with 1 repeat, 100% with 6 |

**Repeats remove the fold-shuffling noise. They cannot remove the noise from having only 1,146 patients.** CV is good at tuning one model and poor at choosing between model families.

## 3. What to build

### 3a. Shortlist

| # | Model | Starting settings | Confidence |
|---|---|---|---|
| 1 | **Ridge Cox with grouped penalties and a prior** | Scale continuous columns to SD 1. Multiply every 0/1 column by the same constant, 2.5, instead of z-scoring it. Drop columns with fewer than 5 to 10 non-zero patients. Penalty `alpha` 100 to 3,000 on the summed log-likelihood. Penalty factor 0.02 to 0.2 for trusted clinical columns and the prior score, 1 for the rest | High for the model, medium for the prior |
| 2 | **Elastic-net Cox** (`CoxnetSurvivalAnalysis`) | `l1_ratio` 0.1, 0.5 and 0.9; `alphas` 0.02 to 0.3 on z-scored data. Average over folds and seeds, because the selected columns are unstable | High |
| 3 | **XGBoost Cox** | `max_depth` 1 to 3, `eta` 0.01 to 0.03, 200 to 800 rounds, `subsample` 0.6 to 0.8, `colsample_bytree` 0.2 to 0.4, `min_child_weight` 5 to 20, `reg_lambda` 5 to 30, 5 to 10 seeds | Medium |
| 4 | **LightGBM regression on a censoring-aware target** | Target: event flag minus Nelson-Aalen cumulative hazard at the patient's own time. `num_leaves` 4 to 8, rate 0.02, 200 to 500 rounds, `min_data_in_leaf` 20 to 50, `feature_fraction` 0.3 | Medium |
| 5 | **Random survival forest** | 300 to 500 trees, `min_samples_leaf` 15 to 40, `max_features` 0.1 to 0.3, `low_memory=True` | Medium |
| 6 | Component-wise boosting, as a second sparse model | 100 to 400 steps, rate 0.1. It correlates 0.95 with elastic net, so add it only if CV improves | Low to medium |

Models 3 and 4 correlate 0.98 with each other in the simulation. Keep both only as cheap extra seeds, and count them as one vote.

### 3b. The regression target (for model 4)

- The martingale-type target, a mean-survival pseudo-value, and a Kaplan-Meier target with censored patients shifted down all scored the same, and the same as XGBoost Cox.
- All three beat the plain Kaplan-Meier and Nelson-Aalen transforms by 0.005 to 0.009.
- The plain versions do worse because they treat a patient censored on day 200 like one who progressed on day 200. Confidence: medium.

### 3c. The external prior

1. Build one score per patient from published hazard ratios: sum of log(hazard ratio) times feature. Candidate sources are in `02_priors.json` and `02_prognostic_factors.md`; I have not checked them.
2. Add that score as one extra column with a very small penalty (factor 0.02), and keep every original column at the normal penalty. The data can then correct the prior.
3. Tune the prior's weight on registry CV, but **do not let registry CV set it to zero for the trial half**. Columns that are all zero in training can only get a non-zero weight from outside knowledge.
4. Use only features whose meaning the host disclosed. Do not guess masked columns.

Confidence: medium. The mechanism is well supported. The size of the gain depends on the quality of the prior.

### 3d. Ensembling

- Convert each model's output to ranks **within each study**, then average.
- Start with equal weights by family: linear (1 and 2), boosted trees (3 and 4), forest (5).
- Only move away from equal weights if the change helps in at least 80% of CV repeats **and** by at least 0.005. Weights fitted on about 1,100 patients mostly fit noise.
- Allow different weights for the trial half: more on the prior-informed linear model, less on trees. Trees cannot extrapolate to columns that were constant in training. Confidence: medium, by reasoning rather than a test.

### 3e. Cross-validation design

1. **5 folds x 10 repeats** for routine comparisons, 5 x 20 for final ones. Stratify on event flag crossed with follow-up-time quartile. Save the fold assignments and use the same ones for every model.
2. Do all fitting inside the training folds: scaling, column dropping, feature selection, targets, tuning and blend weights.
3. Report the mean of per-fold C, plus the paired difference to a frozen baseline on the same folds. Pooled out-of-fold C agreed within 0.001 in my test.
4. **Acceptance rule:**
   - Same model, new setting: accept at +0.003 if at least 80% of repeats agree.
   - New model family or feature block: accept at +0.010, or at +0.005 with a clinical reason.
   - Anything smaller counts as a tie. Take the simpler option, or average both.
5. Do not use the plain standard error across 50 folds, because folds share patients. The Nadeau-Bengio correction multiplies the variance of the fold differences by (1/50 + 1/4) for 5 x 10 folds. (Formula from memory, not re-checked: UNVERIFIED.)
6. Bootstrap patients on the out-of-fold predictions for an honest interval on C.
7. Limit the number of comparisons and log every one. The best of many tied variants will look about 0.01 better than it is.
8. Registry CV says nothing direct about the trial half. Keep a second check that imitates the shift, such as training without a trial-like subgroup and scoring on it (see `07_domain_shift.md`).

### 3f. Feature selection

- Prefer shrinkage to selection. Backward elimination is the one approach the low-EPV literature clearly advises against.
- If a short list is needed for the write-up, refit elastic net on 100 half-samples and report how often each column is chosen. Treat columns chosen in 60% to 80% or more of refits as stable (conventional cut-off, UNVERIFIED here).
- Group rare columns into counts, such as number of organ systems with an event, before dropping them. Confidence: medium.

### 3g. Fast ridge Cox with penalty factors

This matched `CoxPHSurvivalAnalysis(ties="breslow")` to within 5e-9 on every coefficient. It fitted three penalties in 0.2 s, against 1.6 to 2.0 s per penalty. Tied event times are handled only approximately, so check it again on the real day counts.

```python
def cox_ridge(X, t, e, alphas, pen=None, offset=None, iters=12):
    """Breslow ridge Cox by Newton. pen = per-column penalty factor. Returns {alpha: coef}."""
    o = np.argsort(-t, kind="stable"); X, e = X[o], e[o].astype(bool)
    off = np.zeros(len(t)) if offset is None else offset[o]
    p = X.shape[1]; pen = np.ones(p) if pen is None else pen; b = np.zeros(p); out = {}
    for a in sorted(alphas, reverse=True):                 # warm start, strong to weak
        for _ in range(iters):
            w = np.exp(np.clip(X @ b + off, -15, 15)); S0 = np.cumsum(w)
            M = (np.cumsum(X * w[:, None], 0) / S0[:, None])[e]
            L = np.cumsum((e / S0)[::-1])[::-1]
            g = X[e].sum(0) - M.sum(0) - a * pen * b
            H = (X * (w * L)[:, None]).T @ X - M.T @ M; H[np.diag_indices(p)] += a * pen
            step = np.linalg.solve(H, g); b = b + step
            if np.abs(step).max() < 1e-5: break
        out[a] = b.copy()
    return out
```

**Units.** In the simulation I divided continuous columns by their SD and multiplied all 0/1 columns by 2.5. A 0/1 column with 20% prevalence then has SD 1, and rarer ones have less, so they shrink more. The best `alpha` was 300, with 1,000 close behind. For z-scored columns the best was 300 to 1,000. Real data will differ, so tune over 100 to 3,000, and tune the 2.5 as well.

## 4. What not to do

- **No DeepSurv, DeepHit or similar from scratch.** They trail elastic-net Cox by 0.014 to 0.061 at these sizes.
- **No deep or fast boosting** (depth 6 and up, rate 0.1 and up). It cost 0.014 to 0.019 against the shallow version.
- **No plain Kaplan-Meier or Nelson-Aalen targets** without separating censored patients. It costs 0.005 to 0.009.
- **No unpenalised Cox on all columns,** and no backward elimination.
- **Do not lead with direct C optimisation or pairwise losses.** Gains were shown for very few true markers, training C is wildly optimistic, and my linear ranking model was worse than ridge everywhere.
- **Do not choose a model family on a CV gap under 0.01,** and do not tune blend weights to the third decimal.
- **Do not make aorsf a priority.** The neutral benchmark showed no gain over Cox, and it is an R package.
- **Do not expect a foundation model to be a step change on its own.** Average gains above 700 rows were near zero. It may still help as one more vote. Check each weight licence first (see `06_foundation_models.md`).

## 5. Sources

**Full text, or the parts holding the results**
- Burk et al., arXiv 2406.04098v2. The arXiv page is labelled CC BY 4.0. Code: github.com/slds-lmu/paper_2023_survival_benchmark
- Dening et al., arXiv 2611.24837v1. CC BY 4.0. Code: github.com/sdening/surv-bench-study
- SurvBoard (Wissel et al.), bioRxiv 2022.11.18.517043, June 2024 version. CC BY-NC-ND 4.0, so cite it but do not reuse its material. The 2025 journal version (doi 10.1093/bib/bbaf521) was seen as a snippet only.
- Herrmann et al., arXiv 2003.03621
- Jaeger et al. (aorsf), arXiv 2208.01129
- Tabular Foundation Models Can Do Survival Analysis, arXiv 2601.22259v3
- SurvPFN, arXiv 2606.04564. Page CC BY 4.0. Code licence not stated in what I read.
- Graf et al., arXiv 2502.03119v2
- Mayr & Schmid 2014, arXiv 1307.6417
- Super learner tutorial, arXiv 2509.03315v2 (all but the last part)

**Partly read**
- SurvivalPFN, arXiv 2605.15488: 61 test datasets. Best median rank overall, strongest on small datasets, but forest, component-wise boosting and DeepSurv rank higher on C. C values appear only in figures. Page CC BY-NC-SA 4.0, a non-commercial licence.

**Snippet only**
- Ojeda et al. 2016 (PMC4996851)
- Mayr, Hofner & Schmid 2016 (PMC4957316)
- survkl package vignette (CRAN)
- Transfer-learning Cox, JASA 2023 (PMC10950074)
- 2025 meta-analysis of machine learning against Cox in cancer (BMC Medical Research Methodology). I did not open it, so the exact link is UNVERIFIED.

**My own work**
- Simulation scripts are in the session scratchpad, which may be cleared: `C:\Users\aagne\AppData\Local\Temp\claude\s\515072228596\scratchpad\sim`
- Main files there: `lib.py`, `models2.py`, `run1.py`, `run2.py`, `scale.py`, `cvnoise.py`, `ana.py`, `ana2.py`

Software licences for scikit-survival, XGBoost, LightGBM, CatBoost, aorsf and survkl were not checked here: UNVERIFIED.
