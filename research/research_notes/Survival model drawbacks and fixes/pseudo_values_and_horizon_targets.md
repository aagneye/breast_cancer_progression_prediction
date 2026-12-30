# Pseudo-values and horizon targets: drawbacks, fixes, and which censored-data targets rank best on small data

Written 28 Dec 2026. Scope: targets that turn censored survival data into ordinary regression or classification (pseudo-observations, horizon classifiers, discrete-time hazards, censoring unbiased transformations), with special attention to ranking late events. Three kinds of evidence are kept apart in every section:

- **[LIT]** published work. Each item says how much I read: *full text*, *most of the text*, *abstract*, or *snippet* (search-result text only).
- **[OWN]** my own reasoning from the published facts. Not tested by anyone else.
- **[SIM]** simulations I ran today on synthetic data shaped like ours. No competition data was opened. Design and limits are in section 7. Scripts: `C:\Users\aagne\AppData\Local\Temp\claude\s\515072228596\scratchpad\pseudo_sim\` (`sim.py`, `sim_hz.py`, `sim_wcox.py`, `sim_cdep.py`, `summ.py`). The scratchpad can be cleared, so copy them if they matter.

Terms, once each:

- **Pseudo-value (pseudo-observation):** a number computed for every patient, censored or not, that can stand in for an outcome we could not fully observe. It is built by asking how much a summary of the whole group (for example the Kaplan-Meier curve) changes when that one patient is left out.
- **RMST (restricted mean survival time):** the average progression-free time up to a fixed horizon. For an uncensored patient its pseudo-value is close to min(own time, horizon).
- **Jackknife / infinitesimal jackknife (IJ):** two ways to compute pseudo-values. The jackknife refits the curve n times, once without each patient. The IJ uses a formula for the same quantity and needs one fit.
- **IPCW:** weights that make up for patients censored before a horizon, by up-weighting similar patients who stayed in follow-up.
- **Horizon classifier:** an ordinary classifier for "progressed before day H: yes or no", trained with IPCW weights.
- **Discrete-time hazard model (person-period data, "survival stacking", "interval hazard"):** follow-up is cut into intervals; each patient contributes one row per interval they entered, with the label "progressed in this interval". Any classifier can then be used.
- **Landmark model:** a model trained only on the patients who are still progression-free at a later day, to predict what happens after that day.
- **Pair share:** the share of the comparable pairs in Harrell's C whose earlier event falls in a given period. Ours: 56% year 1, 27% year 2, 16% later.
- **Days** in this note are counted from day 99 (the prediction time), unless stated otherwise.

What our existing reviews already hold and is not repeated here: model-family benchmarks and my earlier simulation in which a martingale-type target, a mean-survival pseudo-value and a shifted Kaplan-Meier target all tied with XGBoost Cox, while plain Kaplan-Meier or Nelson-Aalen targets lost 0.005 to 0.009 (`05_small_data_survival_models.md`); the CIBMTR 2025 winners and GuanRank (`08_past_competitions.md`); the public notebooks' horizon classifiers (249/399/639 days), interval-hazard model and RMST head (`10_public_notebooks.md`). The sister note `cox_time_varying_and_penalties.md` in this folder covers weighted Cox regression and risk summaries computed from true coefficients; where our simulations overlap they agree, and I point to it instead of repeating it.

**The answer in one paragraph.** None of the targets in this family is likely to reach our bar of +0.005 C. Published benchmarks at 176 to 12,588 patients put all of them within about 0.01 of each other and of Cox, with no consistent sign. In my simulations the best change to the RMST member (horizons out to 5 years instead of 3) is worth +0.0015 to +0.0025 for the member and nothing for the blend; the best new member (IPCW horizon classifiers) adds +0.0006 to +0.0007 to the blend; a late-only model raises C on late pairs by up to 0.03 but lowers the overall score once merged. Our measured C by period (0.685, then about 0.60) is the same fact as our hazard ratios of 2.04 and 1.47 per SD seen from another side: the score is less strongly tied to late progression. Whether that is because the same features simply matter less later (nothing to repair) or because other features matter later (repairable in part) is not known; section 5 gives a check that tells the two apart.

## 1. Pseudo-observations: known drawbacks, fixes, and what the literature reports on ranking

### Takeaway

Three weaknesses are documented: pseudo-values assume that censoring does not depend on the covariates, values at late times are noisy and can leave the natural range, and the choice of time points is arbitrary. All three are shown to damage coefficient estimates and calibration. The one study that also measured ranking under covariate-dependent censoring found the same C-index with and without the fix, and no published study shows a pseudo-value refinement that raises the C-index at our sample size.

### Cited Findings

Assumption on censoring and its fixes
- **[LIT, most of the text]** A 2025 review of "reduction techniques" states that the large-sample properties of pseudo-values hold only under fully independent censoring, calls this restrictive, and notes that pseudo-values cannot be used with left truncation. — [Piller et al. 2025, arXiv 2508.05715](https://arxiv.org/abs/2508.05715)
- **[LIT, full text]** Simulation with censoring driven by the covariate (2,000 training patients, about 50% censored, true coefficient 1.0): regression on ordinary pseudo-values gave a mean coefficient of 0.783 (MSE 0.05); pseudo-values built from an IPCW-weighted survival estimate, with a Cox model for censoring, gave 1.002 (MSE 0.0026). In the same simulation **all methods had the same C-index**; only the Brier score (a calibration-type error) differed. On the real CHS data (5,380 patients) the IPCW version performed the same as the plain one. — [Zhao & Feng 2020, DNNSurv, arXiv 1908.02337](https://arxiv.org/abs/1908.02337)
- **[LIT, snippet]** Binder, Gerds and Andersen proposed the modified pseudo-values used above: they rely on a correctly specified regression model for the censoring times, and were tested for bias and efficiency by simulation. I could not open the full text, so I have no bias percentages from it. — [Binder et al. 2014, Lifetime Data Anal](https://pmc.ncbi.nlm.nih.gov/articles/PMC4573528)
- **[LIT, first two-thirds of the text]** Comparison of three Kaplan-Meier-weighted approaches (weighting whole patients, weighting only the outcome, and pseudo-observations). None always has the lowest variance, but the pseudo-observation approach "generally wins". Variance × n at n = 800: 1.48 against 1.81 for outcome weighting when half the patients are censored at one early time point; 1.46 against 1.62 (patient weighting) and 1.69 (outcome weighting) under exponential censoring. When censoring depended on a covariate (n = 1,000), computing the Kaplan-Meier curve within strata of that covariate moved all three approaches towards the uncensored answer, and pseudo-observations were best with few strata. — [Overgaard 2024, arXiv 2412.07495](https://arxiv.org/abs/2412.07495)
- **[LIT, first two-thirds of the text]** The same paper shows the price of too many strata on small data: with 64 patients in 32 strata the pseudo-observation variance was 291.7 against 92.7 and 123.8 for the other two approaches, and interval coverage fell to 73%. — [Overgaard 2024](https://arxiv.org/abs/2412.07495)
- **[LIT, most of the text]** The survival package's own guide gives the practical rule: if censoring is uninformative only within strata, compute the pseudo-values from per-stratum curves. — [Therneau, pseudo-value vignette](https://cran.csiro.au/web/packages/survivalVignettes/vignettes/pseudo.html)
- **[LIT, full text]** A registry study (9,605 patients) did exactly this, stratifying pseudo-observations by calendar period of entry because follow-up length depended on entry date. — [Sachs et al. 2019, arXiv 1902.02533](https://arxiv.org/abs/1902.02533)
- **[LIT, snippet plus first two-thirds of the text]** A 2024 paper (revised August 2026) places pseudo-observations inside the theory of censoring unbiased transformations: IJ pseudo-values coincide with the efficient estimating function only when censoring is completely random, and a doubly robust version (it needs a model for censoring and a model for the outcome, fitted on separate folds) relaxes that. The paper notes that such pseudo-outcomes have extra variance even when both models are known exactly. Its simulations use 1,000 to 30,000 patients and one covariate. — [Sandqvist 2024, arXiv 2411.04909](https://arxiv.org/abs/2411.04909)

Noise and out-of-range values
- **[LIT, most of the text]** Pseudo-values of a survival probability are not confined to 0 to 1 once censoring has started (examples 1.03 and −0.11 at 24 months in a small leukaemia data set); a patient censored before the first event gets a pseudo-value with no variation at all; with moderate censoring the values cluster near 0 and 1 like a yes/no outcome. — [Therneau vignette](https://cran.csiro.au/web/packages/survivalVignettes/vignettes/pseudo.html)
- **[LIT, most of the text]** For RMST, pseudo-values of patients with an event before the horizon can fall below their observed time and can even be negative. — [Schenk, Basten & Schmid 2025, arXiv 2411.01381](https://arxiv.org/abs/2411.01381)
- **[LIT, full text]** Predictions from models trained on pseudo-values are unbounded, which gave extreme outliers for single-time-point models in one simulation scenario. — [Sachs et al. 2019](https://arxiv.org/abs/1902.02533)

Infinitesimal jackknife
- **[LIT, introduction and methods only]** IJ pseudo-observations have the same large-sample behaviour as jackknife ones and are much faster. — [Parner, Andersen & Overgaard 2023, Lifetime Data Anal](https://link.springer.com/article/10.1007/s10985-023-09597-5)
- **[LIT, most of the text]** R's `survival::pseudo` now returns IJ values; the numerical difference from the jackknife is described as minuscule except possibly for large outliers. — [Therneau vignette](https://cran.csiro.au/web/packages/survivalVignettes/vignettes/pseudo.html)
- **[LIT, most of the text]** Closed forms. With H(u) = share of patients still at risk at u, dΛ(u) = events at u divided by number at risk, S = Kaplan-Meier curve and A(u) = area under S from u to the horizon τ: pseudo-value of S(t) ≈ S(t) · [1 − 1{event at T_i ≤ t}/H(T_i) + Σ_{u ≤ min(t, T_i)} dΛ(u)/H(u)]; pseudo-value of RMST(τ) ≈ RMST − 1{event at T_i ≤ τ} · A(T_i)/H(T_i) + Σ_{u ≤ min(τ, T_i)} A(u) dΛ(u)/H(u). Speed-up 14 to 27 times (4.08 s against 0.16 s at n = 1,000); regression results identical to the third decimal. — [Bouaziz 2023, arXiv 2109.02959](https://arxiv.org/abs/2109.02959)

Number of time points, horizon and link
- **[LIT, most of the text]** Sensitivity analyses cited in the review suggest 5 to 10 equally spaced time points are typically enough. — [Piller et al. 2025](https://arxiv.org/abs/2508.05715)
- **[LIT, full text]** Five intervals "worked quite well in most cases"; going from six intervals to two left C-index and Brier score almost unchanged. Entering the time point as indicator columns in one pooled model worked better than entering it as a number. — [Zhao & Feng 2020](https://arxiv.org/abs/1908.02337)
- **[LIT, most of the text]** In the colon-cancer example, using 1, 3 or 6 time points hardly changed the estimate or its test statistic. — [Therneau vignette](https://cran.csiro.au/web/packages/survivalVignettes/vignettes/pseudo.html)
- **[LIT, most of the text]** For RMST the horizon must not be too small (information is thrown away) or too large (the estimate becomes unstable). A log link performed poorly for treatment effects; the identity link is the usual choice. — [Schenk et al. 2025](https://arxiv.org/abs/2411.01381)
- **[LIT, most of the text]** For survival-probability pseudo-values a logit link fails because values fall outside 0 to 1; bounded links exist but one example produced a coefficient of about −6 × 10^14. — [Therneau vignette](https://cran.csiro.au/web/packages/survivalVignettes/vignettes/pseudo.html)
- **[LIT, first five-sixths of the text]** Ordinary pseudo-values are correlated with each other because each depends on the whole sample. "Split" pseudo-values (Kaplan-Meier fitted on a separate part of the data) remove this, gave very similar predictions, and the authors still recommend the ordinary ones in practice because they leave more data for training. — [Cwiling, Perduca & Bouaziz 2025, arXiv 2404.17211](https://arxiv.org/abs/2404.17211)

Ranking results reported for pseudo-value learners
- **[LIT, full text]** C-index, mean of 10 random splits: CHS (5,380 patients, 65% events) Cox 0.70, pseudo-value network 0.69; MESA (6,547 patients, 5.4% events) 0.73 and 0.73; SRTR (7,288 patients, 11% events) 0.72 and 0.78. — [Zhao & Feng 2020](https://arxiv.org/abs/1908.02337)
- **[LIT, full text]** AUC at 5 years on a hold-out half of 9,605 patients: stacked ensemble of learners on pseudo-observations 0.64; random survival forest 0.60 to 0.63 (text and table disagree); boosted Cox 0.60; the same ensemble trained as an IPCW yes/no classifier 0.50. Single learners on pseudo-observations, cross-validated: lasso 0.64, XGBoost 0.63, GLM 0.63, GAM 0.63, splines 0.61, random forest 0.59, kernel SVM 0.59, single tree 0.57. — [Sachs et al. 2019](https://arxiv.org/abs/1902.02533)
- **[LIT, most of the text]** Pseudo-value random forest for RMST (1,000 training patients per run, 25% to 75% censoring, independent of covariates): Cox was best when its assumptions held; the forests were best when the data had interactions and a treatment effect that changed over time. Errors are given only in figures; no C-index. On a breast cancer trial (3,652 patients, 458 events, 5-year horizon) cross-validated error was 0.95 years for the conditional-inference forest, 0.95 for Cox and 1.00 for the CART forest. — [Schenk et al. 2025](https://arxiv.org/abs/2411.01381)
- **[LIT, first five-sixths of the text]** RMST "super learner" on pseudo-values (200 to 2,000 patients, 47% censoring, independent): Cox best in the linear scenario with the super learner and forest slightly behind; in the non-linear scenario the super learner beat Cox from 500 patients upward and the survival forest at every size. Colon cancer data (888 patients, about 480 events): the three had similar error. Mean squared error only; no C-index. — [Cwiling et al. 2025](https://arxiv.org/abs/2404.17211)

### Inferences

- **[OWN]** For ranking, the covariate-dependent censoring problem is smaller than its reputation. The bias is a distortion of the size of effects, and a ranking survives any distortion that keeps the order. The DNNSurv result (coefficient off by 22%, C-index unchanged) is the only published number on this and it points the same way.
- **[SIM]** I made censoring depend on the true risk (high-risk patients followed for less time). With a censoring model whose own C-index was 0.77, the RMST member fell from 0.003 behind ridge Cox (independent censoring) to 0.006 behind; with 0.86 it was 0.008 behind. (In this script the member starts 0.003 behind Cox; my other scripts put that starting gap at 0.000 to 0.001, so read the change, not the level.) Computing the pseudo-values within 3 strata of a fitted censoring score recovered +0.0003 (SE 0.0001) and +0.0012 (SE 0.0004); 5 strata were no better. With independent censoring, stratifying cost nothing (0.0000). So: check first, fix only if the check is clearly positive, and expect little.
- **[OWN]** Our censoring is most likely administrative (later enrolment means shorter follow-up). It depends on covariates only if patient mix changed over calendar time. We have no enrolment date, so the test is empirical: fit a ridge Cox model to the censoring times (event = "censored") and look at its out-of-fold C-index. Below about 0.55, ignore the issue.
- **[SIM]** At our size the IJ formula and the exact jackknife are interchangeable: largest absolute difference 0.95, 1.9 and 2.7 days at horizons 365, 730 and 1,095, against pseudo-value standard deviations of 94, 237 and 389 days; correlation 1.0000.
- **[SIM]** RMST pseudo-values are much better behaved than survival-probability pseudo-values at late times. RMST: range 2.6 to 1,097.5 days at the 1,095-day horizon (barely outside 0 to τ). Survival probability: none outside −0.02 to 1.02 up to day 730, but 26% to 37% outside at day 1,095 and 37% at day 1,460, with minima of −0.32 and −0.92. Even so, six survival-probability targets ranked as well as five RMST targets (section 4), because the standardised targets feed a regression and only the order of predictions matters.
- **[OWN]** Why the current member is weak on late pairs. For an uncensored patient the RMST pseudo-value is about min(time, τ), so an event on day u moves the target at horizon τ by (τ − u) days and not at all if u > τ. After standardising each horizon (SDs about 103, 249, 404 days in the synthetic data) and averaging the three, the pull of one event relative to an event on day 0 is: day 180: 68%; day 365: 36%; day 545: 23%; day 730: 10%; day 1,095 or later: 0%. Harrell's C weights an event by the number of patients still at risk, which falls much more slowly (74% at day 365 and 58% at day 730 in the synthetic data). The three-horizon target therefore under-weights an event at day 365 about twofold and an event at day 730 about sixfold relative to the metric, and treats every event after day 1,095 as "no event". With five horizons to day 1,825 the same figures are 51% (day 365), 26% (day 730), 12% (day 1,095) and 4% (day 1,460).

### Gaps

- I found no published comparison of RMST pseudo-value regression against Cox on the **C-index** with about 1,000 patients. The RMST papers report error in days.
- Not read: Andersen & Perme's review, Overgaard, Parner & Pedersen 2019 on covariate-dependent censoring, Mogensen & Gerds 2013 (pseudo-value forests for competing risks), and Zhao 2021 on networks for RMST at several horizons ([doi 10.1093/bioinformatics/btaa1082](https://doi.org/10.1093/bioinformatics/btaa1082); abstract-level snippet only, which says joint prediction at several horizons improves accuracy by sharing information). PubMed Central blocked automated access to Binder 2014.
- The doubly robust transformation of Sandqvist has no evidence below 1,000 patients or with more than one covariate, and I did not reach the appendix that compares it with jackknife pseudo-values.

## 2. Alternatives that also reduce survival to regression or classification: which rank best near 1,000 patients

### Takeaway

No reduction wins consistently. In the one neutral benchmark that includes them, boosted discrete-time and piecewise-exponential models beat XGBoost Cox by about 0.01 C but sit 0.003 to 0.009 below ridge Cox and the survival forest; a logistic model on stacked data reproduces Cox to within 0.001; tree learners on stacked data trail Cox by 0.01 to 0.02 on small data sets. Pseudo-values use the data more efficiently than IPCW-weighted yes/no targets.

### Cited Findings

- **[LIT, most of the text]** Benchmark of reductions against survival learners on 9 tasks (176 to 12,588 patients; four tasks have 776 to 2,257), nested tuning, Harrell's C × 100, mean (SD) over tasks: survival forest 69.11 (10.28); ridge Cox 68.67 (9.51); XGBoost piecewise-exponential 68.40 (11.31); XGBoost discrete-time 68.19 (11.44); random forest discrete-time 67.98 (11.36); XGBoost Cox 67.12 (12.31); tuned elastic net 61.89 (14.12). The authors say the XGBoost reductions beat XGBoost Cox and that the random-forest reduction underperformed the survival forest on many tasks. IPCW and pseudo-value reductions are described but were not in the result tables I read. No significance tests in the part I read. — [Piller et al. 2025](https://arxiv.org/abs/2508.05715)
- **[LIT, full text]** Survival stacking (one block of rows per event time, a 0/1 column per risk set, label 1 for the patient who had the event): a plain logistic regression on the stacked data gave coefficients equal to Cox to two decimals (Rotterdam breast cancer, 1,546 patients for training, 686 for testing). The approximation is least accurate for events near the end of follow-up, when risk sets are small. The stacked data has on the order of n² rows. Interactions between time and features, which trees or interaction-learning models can find, relax proportional hazards. Results are AUC and Brier score in figures only; the paper deliberately reports no C-index. — [Craig, Zhong & Tibshirani 2021, arXiv 2107.13480](https://arxiv.org/abs/2107.13480)
- **[LIT, full post]** Independent re-run of survival stacking with a 50-point time grid, time entered as a spline, risk score = minus RMST, 5 small public data sets, 5 random 70/30 splits each, test C-index against Cox on the same splits: logistic regression +0.000 (beats Cox in 15 of 25 splits), lasso-type +0.001, boosted trees −0.009 (but +0.011 on the 686-patient breast cancer set), neural net −0.018, random forest −0.019, bagged trees −0.048. Cox itself averaged 0.698. All learners at default settings. — [Moudiki, R-bloggers, December 2026](https://www.r-bloggers.com/2026/12/survival-stacking-turns-right-censored-data-into-a-binary-classification-problem-with-carets3-classifiers-vs-cox/)
- **[LIT, full text]** Discrete-time networks: with few training patients a coarse grid is better, cut points at Kaplan-Meier quantiles are slightly better than equal spacing, and interpolating between cut points makes results less sensitive to the grid. Five cut points worked only with interpolation. On METABRIC (1,904 patients) time-dependent concordance was 0.626 for Cox, 0.651 for a survival forest, 0.655 to 0.660 for discrete-time hazard models and 0.675 for DeepHit; on a 2,232-patient breast cancer set 0.664, 0.668, 0.670 to 0.679 and 0.675. This concordance lets the ranking change over time, so it is not Harrell's C. — [Kvamme & Borgan 2021, arXiv 1910.06724](https://arxiv.org/abs/1910.06724)
- **[LIT, snippet]** The global stacking routine in R's `survML` pools yes/no regressions over a time grid; its documentation reports that a grid of 40 time points performed like a grid of every observed time. — [survML `stackG`](https://search.r-project.org/CRAN/refmans/survML/html/stackG.html)
- **[LIT, snippet]** IPCW horizon classification (Vock 2016): drop patients censored before the horizon, weight the rest by the inverse probability of remaining uncensored, then use any classifier. One horizon per model. I could not open the full text, so I have no C-index figures from it. — [Vock et al. 2016, J Biomed Inform](https://pmc.ncbi.nlm.nih.gov/articles/PMC4893987)
- **[LIT, full text]** In the registry study above, the IPCW yes/no version of the ensemble scored AUC 0.50 on the hold-out half where the pseudo-observation version scored 0.64 (36% of patients had an unknown yes/no label at the horizon). — [Sachs et al. 2019](https://arxiv.org/abs/1902.02533)
- **[LIT, first two-thirds of the text]** Efficiency: with the same Kaplan-Meier censoring weights, pseudo-observation regression had 10% to 18% lower variance than the two IPCW forms in the large-sample scenarios quoted in section 1. — [Overgaard 2024](https://arxiv.org/abs/2412.07495)
- **[LIT, snippet]** IPCW bagging (resample patients in proportion to their censoring weights, then use unweighted classifiers) gave predictions similar to natively weighted classifiers in a registry case study. — [Gonzalez Ginestet et al. 2021, JRSS C](https://academic.oup.com/jrsssc/article/70/1/51/7033916)
- **[LIT, abstract]** Censoring unbiased transformations for trees and forests: Buckley-James (replace a censored time by its expected value given survival so far) and doubly robust versions can be run with ordinary CART and random forest software, and "improve upon, or remain competitive with" survival forests, conditional inference forests and recursively imputed survival trees in simulations and four data sets. No numbers in the part I could read. — [Steingrimsson, Diao & Strawderman 2019, JASA](https://pmc.ncbi.nlm.nih.gov/articles/PMC6561730)
- **[LIT, full page]** CIBMTR 2025 public baseline (about 28,800 synthetic patients, C-index stratified by group): boosted trees on a Kaplan-Meier target 0.6725 to 0.674; XGBoost with Cox loss 0.672; CatBoost with Cox loss 0.671; rank-sum of all five 0.681. Target type moved a single model by 0.002 to 0.003; mixing target types added about 0.007. — [annotated copy of the "GPU LightGBM baseline" notebook](https://dongsunseng.tistory.com/entry/CIBMTR-Equity-in-post-HCT-Survival-Predictions-4-GPU-LightGBM-Baseline-CV-681-LB-685)
- **[LIT, snippet]** A tutorial on discrete-time prediction models reports that some discrete-time classifiers predicted better than Cox, and that survival forests were sometimes beaten by them, using time-dependent AUC and Brier score. The page returned an error, so I have no numbers. — [Suresh, Severn & Ghosh 2022, BMC Med Res Methodol](https://link.springer.com/doi/10.1186/s12874-022-01679-6)

### Inferences

- **[SIM]** Stand-alone test C-index of each family in two synthetic worlds (section 7; 10 runs; ρ is the correlation between the features that drive early and late risk):

| Model | ρ = 1.0: all pairs | year 1 | year 2 | later | ρ = 0.5: all pairs | year 1 | year 2 | later |
|---|---|---|---|---|---|---|---|---|
| Ridge Cox | 0.6643 | 0.702 | 0.609 | 0.601 | 0.6437 | 0.683 | 0.590 | 0.580 |
| RMST member as we run it (365/730/1,095) | 0.6646 | 0.703 | 0.608 | 0.602 | 0.6432 | 0.700 | 0.562 | 0.556 |
| RMST member, 5 horizons to day 1,825 | 0.6659 | 0.704 | 0.610 | 0.602 | 0.6452 | 0.698 | 0.572 | 0.562 |
| Survival-probability pseudo-values, 6 times | 0.6661 | 0.704 | 0.610 | 0.603 | 0.6455 | 0.695 | 0.576 | 0.566 |
| IPCW horizon classifiers (150/300/540 days; logistic + shallow XGBoost) | 0.6677 | 0.707 | 0.609 | 0.605 | 0.6443 | 0.706 | 0.556 | 0.551 |
| Two-period logistic hazard on person-period rows, scored by minus RMST to day 1,095 | 0.6656 | 0.704 | 0.608 | 0.603 | 0.6466 | 0.691 | 0.586 | 0.575 |
| Interval hazard, XGBoost depth 1 | 0.6649 | 0.703 | 0.610 | 0.601 | 0.6408 | 0.683 | 0.585 | 0.571 |
| Interval hazard, XGBoost depth 2 | 0.6619 | 0.700 | 0.607 | 0.598 | 0.6382 | 0.678 | 0.584 | 0.573 |
| XGBoost Cox depth 2 | 0.6605 | 0.698 | 0.606 | 0.598 | 0.6378 | 0.678 | 0.583 | 0.572 |
| Stand-in blend (Cox + RMST member + XGBoost Cox) | 0.6697 | 0.709 | 0.613 | 0.605 | 0.6493 | 0.697 | 0.584 | 0.573 |
| Best possible single score (true coefficients) | 0.6981 | 0.740 | 0.633 | 0.634 | 0.6756 | 0.726 | 0.606 | 0.592 |

- **[SIM]** Reading. Every family lands within 0.007 of ridge Cox. Paired standard errors of these differences are 0.001 to 0.002, so most gaps are within noise. The single horizon at day 150 was poor on its own (0.012 to 0.014 below Cox; few patients have had an event by then); day 540 was the best single horizon (+0.002 to +0.003).
- **[SIM]** Effect of adding each one to the stand-in blend (difference in test C, paired SE):

| Change to the blend | ρ = 1.0 | ρ = 0.5 |
|---|---|---|
| Add IPCW horizon classifiers | +0.0007 (0.0004) | +0.0006 (0.0003) |
| Swap the RMST member for the 5-horizon version | −0.0001 (0.0002) | −0.0003 (0.0001) |
| Add the two-period logistic hazard model | −0.0003 (0.0002) | −0.0001 (0.0002) |
| Add the XGBoost interval hazard (depth 2) | −0.0002 (0.0004) | −0.0009 (0.0002) |
| Add a stopped-Cox plus landmark-Cox merge | −0.0002 (0.0003) | 0.0000 (0.0003) |

- **[OWN]** These results match our own history (GuanRank, Student-t AFT, two foundation models: no useful gain) and the public notebooks (0.647 to 0.658 for horizon classifiers and interval hazard on their own folds, against 0.645 to 0.649 for our members). The families differ mainly in how they weight early against late events (section 3), and an equal blend of a Cox model, a pair ranker, an RMST model and AFT trees already averages over those weightings.
- **[OWN]** If one more member is wanted for diversity, IPCW horizon classifiers are the candidate with the only positive sign, and pseudo-values remain the better way to use censored patients (Overgaard's variance figures; Sachs's 0.50 against 0.64).

### Gaps

- Multi-task logistic regression: I reached only the abstract of [Haider et al. 2020, JMLR](https://jmlr.org/papers/v21/18-772.html); no C-index figures. Kvamme & Borgan show it is one parameterisation of the discrete-time model, which performed slightly worse than the logistic-hazard form.
- No figures read for Vock 2016, Steingrimsson 2019, or Buckley-James boosting. PubMed Central and Europe PMC refused automated access today.
- No published head-to-head of all these families on Harrell's C at about 1,000 patients. The Piller benchmark is the closest and leaves out IPCW and pseudo-values in its tables.
- Kaggle write-ups: nothing newer than what `08_past_competitions.md` holds on martingale-residual or Nelson-Aalen targets. I found no controlled comparison by the CIBMTR winners.

## 3. Fading effects: do time-varying models raise Harrell's C, and which one-number summary of a predicted curve ranks best

### Takeaway

Published benchmarks show gains from non-proportional models under metrics that let the ranking change over time, not under Harrell's C, which accepts one number per patient. Theory names the best time-varying score (the hazard at each event time) but not the best single number. In my simulation the best single numbers are minus RMST at a horizon of about 3 years and a pair-share-weighted average of period risks; expected mortality on a coarse grid is 0.003 to 0.005 behind, and late survival probabilities or an unweighted average over intervals are 0.006 to 0.016 behind.

### Cited Findings

- **[LIT, full text]** A concordance index that compares, for each pair, the two patients' risk at the earlier event time is "proper" (maximised by the true model) only when the score orders patients like the hazard rate at that time. In a crossing-hazards simulation (2,000 patients, 100 runs) the hazard-based index picked the true model or an equivalent in 98 runs; Antolini's index (survival probability as the score) never picked it; survival at a fixed time or the mean survival time as the score mostly picked wrong models. — [Gandy & Matcham 2022, arXiv 2208.03213](https://arxiv.org/abs/2208.03213)
- **[LIT, full text; most numbers in figures]** Eight models on three synthetic and three real data sets. On a synthetic non-proportional data set Cox and elastic-net Cox scored 0.66 and a transformer 0.90 on Antolini's C; under Harrell's C the transformer looked no better than gradient boosting. On METABRIC (1,903 patients) non-proportional models led only under Antolini's C. — [Beyond Cox Models, arXiv 2504.17568](https://arxiv.org/abs/2504.17568)
- **[LIT, most of the text]** On a synthetic task built with strongly time-varying effects (2,000 patients, 1,508 events), Harrell's C × 100 was 85.46 for XGBoost Cox, 85.25 for the random-forest discrete-time model, 84.79 and 84.28 for the two XGBoost reductions and 84.47 for the survival forest: no advantage for the models that can represent the time-varying effect. — [Piller et al. 2025](https://arxiv.org/abs/2508.05715)
- **[LIT, full text]** Recommended summary when a model outputs a curve: "expected mortality", the sum of the predicted cumulative hazard over time points, because it needs no assumption about the shape of the distribution. Example on a small data set: a survival forest scored 0.878 with expected mortality, 0.851 with survival at a random time, between 0.500 and 0.897 depending on which single time was chosen, and 0.104 with a naive mean survival time. — [Sonabend, Bender & Vollmer 2022, arXiv 2112.04828](https://arxiv.org/abs/2112.04828)
- **[LIT, first five-sixths of the text]** A 2025 study of implementation choices recommends RMST instead as the more robust summary: expected mortality becomes numerically unstable where predicted survival is near zero, and the two summaries "were not consistent with each other". On METABRIC (1,937 patients, 5-fold CV) a survival forest scored 0.640 with RMST at 10 years and 0.659 under Antolini's C. — [The C-index Multiverse, arXiv 2508.14821](https://arxiv.org/abs/2508.14821)
- **[LIT, snippet]** Harrell-type concordance equals a weighted average over time of the AUC for "event at t" against "still event-free after t", with weights proportional to 2 × f(t) × S(t), the chance that a pair's earlier event falls at t. — [Heagerty & Zheng 2005, as implemented in risksetROC](https://search.r-project.org/CRAN/refmans/risksetROC/html/IntegrateAUC.html)
- **[LIT, snippet]** Weighted Cox regression gives an "average hazard ratio" under non-proportional hazards that approximates the odds of concordance. — [coxphw, CRAN](https://search.r-project.org/CRAN/packages/coxphw/index.html). The sister note treats this in detail.

### Inferences

- **[OWN]** Because the metric is a weighted average of per-time AUCs with weights equal to the pair shares, the best single score is, to first order, the pair-share-weighted sum of the period-specific risk scores **measured in log-hazard units** (not after z-scoring each one, which would throw away the fact that late effects are weaker). For us that means roughly 0.56 × year-1 score + 0.27 × year-2 score + 0.16 × later score.
- **[SIM]** This holds with true coefficients. With ρ = 0.75 the early-only score reached 0.6823, the best mix 0.6872 (at 50% to 60% weight on the early score; the year-1 pair share was 60%). With ρ = 0.5: 0.6681 against 0.6773. With ρ = 1.0 every mix gives the same ranking. So knowing the late drivers perfectly is worth +0.005 to +0.009; estimated from about 320 late events it is worth far less (section 5).
- **[OWN]** Each member of our blend carries a different implicit time weighting. Cox counts each event once: in the synthetic data about 47% / 27% / 25% of events fall in year 1 / year 2 / later, against pair shares of 60% / 26% / 13%, so Cox leans late relative to the metric. A pair ranker matches the metric by construction. The three-horizon RMST target leans far more to early events than the metric (section 1). This is probably most of the reason the RMST member is "among the most different", and why it is strong in year 1 and weak later.
- **[SIM]** Re-weighting Cox events by risk-set size, so that it matches the metric's weighting, changed C by +0.0004 (ρ = 1), +0.0005 (ρ = 0.75) and +0.0008 (ρ = 0.5), each with SE 0.0005 to 0.0007. A stopped Cox (follow-up cut at day 365) merged with a landmark Cox (patients at risk at day 365), weighted by pair shares in log-hazard units, gave +0.0017, +0.0021 and +0.0025 (SE 0.0005 to 0.0007) over the plain Cox, while its late-pair C fell by 0.005 to 0.011 when ρ < 1. The gain comes from leaning towards early pairs, not from ranking late pairs better.
- **[SIM]** Which summary of one fitted time-varying model ranks best (two-period logistic hazard model; difference to ridge Cox, paired SE, 10 runs):

| Summary used as the risk score | ρ = 1.0 | ρ = 0.5 |
|---|---|---|
| Minus RMST to day 1,095 | +0.0013 (0.0003) | +0.0029 (0.0005) |
| Pair-share-weighted mean of the interval log-odds | +0.0010 (0.0003) | +0.0013 (0.0003) |
| Probability of an event by day 365 | +0.0006 (0.0013) | −0.0019 (0.0008) |
| Expected mortality (cumulative hazard summed over the 7 interval ends) | −0.0016 (0.0005) | −0.0021 (0.0006) |
| Probability of an event by day 1,460 | −0.0052 (0.0009) | −0.0087 (0.0009) |
| Unweighted mean of the interval log-odds | −0.0069 (0.0011) | −0.0130 (0.0011) |

- **[SIM]** Reading. The spread between summaries of the same model (0.008 to 0.016) is larger than the spread between model families in section 2. Summaries that give late intervals as much say as early ones lose, even when the true late effects point the same way (ρ = 1), because late coefficients are estimated from fewer events and are noisier. My expected-mortality grid is coarse and late-heavy; summed over all training event times, as scikit-survival does for forests, it would lean earlier and probably do better. The sister note reaches the same ordering with true coefficients (minus RMST at 3 to 4 years best).

### Gaps

- No published study asks which single summary maximises Harrell's C when effects fade. Sonabend and the Multiverse paper recommend different defaults (expected mortality, RMST) on grounds of robustness, not ranking accuracy.
- Not read beyond the abstract: Longato et al. 2020 on the implicit time dependence of the C-index ([record](https://www.research.unipd.it/handle/11577/3356481)).

## 4. How should several horizons be combined

### Takeaway

Published guidance says a handful of time points is enough and that one pooled model across time points is better than separate ones; nothing published tells us how to weight horizons for ranking. In my simulation an equal average of standardised predictions over horizons from 1 or 2 years out to 5 years is as good as any weighting, pair-share weights add nothing, more than about 5 horizons adds nothing, and a single short horizon is the worst choice.

### Cited Findings

- **[LIT, full text]** One network trained on all time points with the time point as indicator inputs; five intervals sufficed. — [Zhao & Feng 2020](https://arxiv.org/abs/1908.02337)
- **[LIT, snippet]** Predicting RMST at several horizons in one model is reported to improve accuracy by sharing information. — [Zhao 2021, Bioinformatics](https://doi.org/10.1093/bioinformatics/btaa1082)
- **[LIT, full text]** The stacked pseudo-observation ensemble used a grid of four time points around the target horizon, chosen "somewhat arbitrarily"; the authors list grid choice as an open question. Ensemble weights were fitted by cross-validated AUC on 4,800 training patients: XGBoost 0.46, lasso 0.20, random forest 0.20, GAM 0.19, GLM 0.15. — [Sachs et al. 2019](https://arxiv.org/abs/1902.02533)
- **[LIT, full text]** For discrete-time models, fewer cut points for smaller training sets and cut points at quantiles of the event distribution. — [Kvamme & Borgan 2021](https://arxiv.org/abs/1910.06724)
- **[LIT, snippet]** The metric's own weights over time are 2 × f(t) × S(t), which is the pair share. — [risksetROC documentation](https://search.r-project.org/CRAN/refmans/risksetROC/html/IntegrateAUC.html)

### Inferences

- **[SIM]** Horizon sets for the RMST member (ridge + extra trees as we run it; difference in test C to the current 365/730/1,095 set, paired SE, 16 runs per world):

| Horizons (days after day 99) | ρ = 1.0: all pairs | later pairs | ρ = 0.75: all pairs | later pairs | ρ = 0.5: all pairs | later pairs |
|---|---|---|---|---|---|---|
| 730 only | −0.0003 (0.0002) | +0.0001 | −0.0009 (0.0003) | −0.0012 | −0.0010 (0.0003) | −0.0007 |
| 1,095 only | +0.0008 (0.0004) | +0.0008 | +0.0010 (0.0004) | +0.0051 | +0.0018 (0.0004) | +0.0093 |
| 1,460 only | +0.0013 (0.0007) | +0.0014 | +0.0017 (0.0007) | +0.0086 | +0.0019 (0.0008) | +0.0155 |
| 1,825 only | +0.0012 (0.0009) | +0.0012 | +0.0015 (0.0009) | +0.0104 | +0.0015 (0.0012) | +0.0199 |
| 730, 1,095 | +0.0006 (0.0003) | +0.0005 | +0.0004 (0.0003) | +0.0023 | +0.0008 (0.0003) | +0.0046 |
| 730, 1,095, 1,460 | +0.0010 (0.0003) | +0.0008 | +0.0014 (0.0004) | +0.0046 | +0.0020 (0.0004) | +0.0084 |
| 1,095, 1,460, 1,825 | +0.0013 (0.0006) | +0.0012 | +0.0019 (0.0007) | +0.0084 | +0.0024 (0.0008) | +0.0149 |
| 730, 1,095, 1,460, 1,825 | +0.0015 (0.0005) | +0.0014 | +0.0019 (0.0004) | +0.0067 | +0.0025 (0.0006) | +0.0115 |
| **365, 730, 1,095, 1,460, 1,825** | **+0.0015 (0.0003)** | +0.0017 | **+0.0018 (0.0003)** | +0.0050 | **+0.0023 (0.0004)** | +0.0087 |
| 180, 365, 545, 730, 1,095, 1,460, 1,825 | +0.0008 (0.0003) | +0.0009 | +0.0010 (0.0002) | +0.0023 | +0.0011 (0.0002) | +0.0043 |
| Survival probability at 365, 730, 1,095 | +0.0005 (0.0006) | +0.0007 | +0.0013 (0.0007) | +0.0071 | +0.0018 (0.0007) | +0.0115 |
| Survival probability at 180, 365, 545, 730, 1,095, 1,460 | +0.0014 (0.0005) | +0.0015 | +0.0018 (0.0006) | +0.0069 | +0.0024 (0.0005) | +0.0114 |
| 5 RMST + 6 survival-probability targets in one multi-output fit | +0.0016 (0.0005) | +0.0014 | +0.0019 (0.0005) | +0.0059 | +0.0025 (0.0004) | +0.0100 |

- **[SIM]** The larger script (10 runs per world, different random draws) agrees: five horizons +0.0013 (SE 0.0005) at ρ = 1.0 and +0.0020 (0.0004) at ρ = 0.5; day 365 only −0.0054 (0.0005) and −0.0083 (0.0006).
- **[SIM]** Reading. (a) Adding horizons at 4 and 5 years is a small, consistent gain for the member: +0.0015 to +0.0023 across the three worlds, SE 0.0003 to 0.0004. Dropping day 365 from the five gives the same result (+0.0015 to +0.0025). (b) The 1-year horizon alone is clearly the worst target, and adding a 180-day and a 545-day horizon dilutes the gain. (c) Long single horizons rank late pairs best but are noisier overall (their SE is two to three times larger); averaging several is steadier. (d) Survival-probability targets do as well as RMST targets, so the two are substitutes, not complements.
- **[SIM]** Pair-share weighting of horizon-specific targets was no better than equal weights: three RMST "windows" (0 to 365, 365 to 730, 730 to 1,460) weighted by pair shares gave +0.0008 (ρ = 1) and +0.0004 (ρ = 0.5) against the current member. Unconditional windows still mostly measure early events, because a patient who progresses in year 1 has zero time in every later window.
- **[OWN]** One model per horizon, stacked: not tested. Stacking weights fitted on 1,146 patients mostly fit noise (`05_small_data_survival_models.md`, `10_public_notebooks.md`), and the differences between horizon sets above are 0.001 to 0.002, far below what stacking could detect. Equal weights on standardised predictions are the defensible default.
- **[OWN]** The gain for the member does not carry to the blend (section 2 table: −0.0001 to −0.0003). Lengthening the horizons makes the member more like Cox in its time weighting, so it becomes a better model and a less different one. Whether that trade is neutral on our data needs one paired run.
- **[OWN]** Practical limit on the longest horizon: the pseudo-value at τ is only informative while enough patients are still followed at τ. With a median censored follow-up of about 1,320 days after day 99, a 1,825-day horizon probably still has on the order of 100 to 200 patients at risk; check the count and stop at the last horizon with at least about 100.

### Gaps

- No published evidence on horizon weights for ranking. The only published numbers are for coefficient estimates and Brier scores.
- I did not test stacking horizon-specific models or learned horizon weights.

## 5. Ranking patients who all survive the first year: a second model on those still at risk, and how to merge it

### Takeaway

Landmark models are the principled tool, and "stopped Cox plus landmark" is standard practice for dynamic prediction, but I found no published evidence that merging a late landmark model into one static score raises Harrell's C. In simulation a late-only model ranks late pairs better by 0.01 to 0.04 only when late risk is driven by different features, ranks them worse when it is not, and once merged it lowers overall C unless its weight is small (about 15% on a z-score scale); the best merged gain was +0.002 for the RMST member and nothing for the blend.

### Cited Findings

- **[LIT, full text]** Landmarking: select the patients alive and under follow-up at the landmark time s, fit a model to predict the window (s, s + w], and censor everyone at s + w ("stopped Cox") to make the model robust to non-proportional hazards; for long windows time-varying effects can still bias it. The same authors warn that modelling time-varying effects without overfitting is hard. Their example (488 patients) reports Brier scores only. — [Putter & van Houwelingen 2022, "Landmarking 2.0", arXiv 2103.16252](https://arxiv.org/abs/2103.16252)
- **[LIT, full text]** The C-index is a weighted harmonic mean of a C-index over event-event pairs and one over event-censored pairs. Every model on every data set ranked event-censored pairs better: METABRIC (1,981 patients, 45% events) Cox 56.0 against 68.7, survival forest 61.4 against 71.8; SUPPORT (9,105 patients, 68% events) Cox 82.3 against 86.6. Deep models used additional observed events better than Cox or forests did. — [Alabdallah et al. 2024, arXiv 2203.00144](https://arxiv.org/abs/2203.00144)
- **[LIT, already in our notes]** Prostate DREAM: separate models for high-risk and low-risk patients gave +0.003 and 0 (`08_past_competitions.md`, Kondofersky 2016). Public notebook in this competition: about 66% of pairs ordered correctly when the earlier event is before day 500, about 59% after (`10_public_notebooks.md`).

### Inferences

- **[OWN]** The size of the late weak spot is what the hazard ratios predict. For a normally distributed score with a constant hazard ratio per SD, the expected concordance is the average of 1/(1 + exp(−|d|)) over score differences d. That gives 0.676 for a hazard ratio of 2.04 and 0.604 for 1.47. We measured 0.685 in year 1 and a pair-weighted 0.603 afterwards (0.611 and 0.589). So the C by period and the hazard ratio by period are one finding, not two: the score is less strongly tied to late progression. This is a consistency check, not independent evidence, because both numbers describe the same score. It does not say whether a better late score exists; the diagnostic further down does.
- **[SIM]** What a late-only model can do, test C on pairs whose earlier event is after day 730:

| World | Ridge Cox, all patients | Ridge Cox on patients at risk at day 365 | RMST member | RMST landmark member (at risk at day 365) | Best single score with true coefficients |
|---|---|---|---|---|---|
| ρ = 1.0 (same drivers, weaker) | 0.601 | 0.577 | 0.602 | 0.569 | 0.634 |
| ρ = 0.5 (half-different drivers) | 0.580 | 0.594 | 0.556 | 0.583 | 0.592 (0.626 if the score ignored year 1) |

  With ρ = 0.75 (20 runs) the landmark Cox was 0.004 below the full Cox on late pairs (SE 0.003). The landmark model has about 850 patients and 310 to 330 events to learn from, so it loses more from the smaller sample than it gains from being late-specific unless the late drivers really differ.
- **[SIM]** Merging. Weight w on the late model's normal scores, 1 − w on the main model's:

| Merge | ρ = 1.0: all pairs | later pairs | ρ = 0.5: all pairs | later pairs |
|---|---|---|---|---|
| RMST member + RMST landmark member, w = 0.15 | −0.0003 (0.0003) | −0.0005 | +0.0019 (0.0004) | +0.0103 |
| same, w = 0.30 | −0.0035 (0.0009) | −0.0029 | −0.0005 (0.0008) | +0.0199 |
| same, w = 0.45 | −0.0098 (0.0018) | −0.0070 | −0.0089 (0.0014) | +0.0275 |
| Three-stage RMST (day 0, 365, 730 landmarks), pair-share weights | −0.0036 (0.0013) | −0.0033 | −0.0018 (0.0011) | +0.0212 |
| Stand-in blend tilted 10% towards (landmark Cox + landmark RMST) | −0.0010 (0.0003) | −0.0008 | −0.0009 (0.0002) | +0.0050 |
| same, 20% | −0.0028 (0.0006) | −0.0021 | −0.0032 (0.0005) | +0.0097 |
| Landmark RMST member added to the blend as an equal vote | −0.0051 (0.0009) | −0.0038 | −0.0059 (0.0007) | +0.0110 |

  (Differences are to the model being modified: the current RMST member in rows 1 to 4, the stand-in blend in rows 5 to 7.)
- **[OWN]** Why the merge cannot win much. Year-2 and later pairs are 43% of the score. A late model that lifts their C by 0.02 at no cost would add about +0.009. But one number per patient has to serve both periods: every bit of weight moved to the late model disorders some early pairs, which count for 56% and carry the stronger signal. The best trade is the pair-share-weighted mix in log-hazard units (section 3), and a Cox model fitted to all patients is already close to it.
- **[OWN]** How to merge, if the diagnostic below says late drivers differ: keep the main score, add the late model's normal score with a weight of 0.10 to 0.15, and choose that single weight by paired repeated CV. On a z-score scale the weight must be below the late pair share (0.43) because the late model's effects are weaker (ratio of log hazard ratios 0.385/0.713 = 0.54) and its estimate noisier: 0.43 × 0.54 ≈ 0.23 before any allowance for noise.
- **[OWN]** A cheap diagnostic for "do late drivers differ" (the unknown ρ): out-of-fold, compare C on pairs whose earlier event is after day 365 for (a) the blend and (b) a ridge Cox trained only on patients at risk at day 365. In the simulation (b) beat the full Cox on pairs after day 730 only when ρ was 0.5 (+0.014, SE 0.003), and lost by 0.004 at ρ = 0.75 and 0.024 at ρ = 1; year-2 pairs showed the same pattern. If (b) does not win on our data, there is nothing for a late model to add. The sister note describes a similar check and finds it turns positive only when late effects are both different and strong.
- **[OWN]** A second diagnostic from Alabdallah's decomposition: split our late-pair C into event-event and event-censored pairs. If the shortfall sits in event-event pairs (two patients who both progress late), it is a timing problem that no baseline feature may solve; if it sits in event-censored pairs, it is a who-progresses-at-all problem, where a model of long-term non-progression could help.

### Gaps

- No published study merges a late landmark model into a single static score and reports Harrell's C. The landmark literature evaluates dynamic predictions at each landmark separately.
- I did not read van Houwelingen & Putter's book on landmark "supermodels" (one model over many stacked landmark data sets), and could not test it in the time available.
- Whether late progression in our data is driven by different features is unknown. Our RMST member's measured profile (0.679 / 0.615 / 0.569) does not match either simulated world closely.

## 6. Overfitting: learners and regularisation for noisy pseudo-value targets at this size

### Takeaway

Published evidence is thin but consistent: on pseudo-value targets, penalised linear models and boosting did as well as or better than random forests and single trees, and ensembles that mix a linear learner with a forest did best when the truth was non-linear. In my simulation the ridge half carries our RMST member; the extra-trees half is 0.015 to 0.017 worse on its own, and neither the ridge penalty (30 to 3,000) nor the leaf size (5 to 40) moves the result by more than 0.003.

### Cited Findings

- **[LIT, full text]** Cross-validated AUC of single learners on pseudo-observations (4,800 training patients, 29 covariates): lasso 0.64, XGBoost 0.63, GLM 0.63, GAM 0.63, stepwise 0.63, splines 0.61, random forest 0.59, kernel SVM 0.59, single tree 0.57. — [Sachs et al. 2019](https://arxiv.org/abs/1902.02533)
- **[LIT, first five-sixths of the text]** Weights chosen by the RMST super learner at n = 500: in the linear scenario the neural net took 0.76; in the non-linear scenario random forest 0.47, linear model 0.35, neural net 0.07. The ensemble was only slightly worse than the best possible weighting. — [Cwiling et al. 2025](https://arxiv.org/abs/2404.17211)
- **[LIT, most of the text]** Pseudo-value forests were grown with 500 trees on subsamples drawn without replacement, with the number of candidate columns chosen by 5-fold CV. Conditional-inference forests are recommended over CART forests when columns are of mixed types (CART favours columns with many split points); on real data the CART forest was the worst of the three models (1.00 against 0.95). Minimum node size was not stated in the part I read. — [Schenk et al. 2025](https://arxiv.org/abs/2411.01381)
- **[LIT, first two-thirds of the text]** Pseudo-observations degrade when the Kaplan-Meier curve behind them rests on few patients (variance tripled with 2 patients per stratum). — [Overgaard 2024](https://arxiv.org/abs/2412.07495)
- **[LIT, full text]** Boosted trees for a discrete-time or pseudo-value target need the usual small-data care; the benchmark that tuned them properly used early stopping and five tuned settings per learner. — [Piller et al. 2025](https://arxiv.org/abs/2508.05715)

### Inferences

- **[SIM]** Halves of the RMST member, test C minus ridge Cox (10 runs; ρ = 1.0 / ρ = 0.5): ridge half alone −0.0002 / −0.0014; extra-trees half alone −0.0167 / −0.0149; the 50/50 normal-score average +0.0003 / −0.0005. Ridge penalty 30: −0.0003 / −0.0016; 300: −0.0002 / −0.0014; 3,000: −0.0016 / −0.0023. Extra-trees minimum leaf 5: −0.0192 / −0.0164; 12: −0.0167 / −0.0149; 40: −0.0165 / −0.0150.
- **[SIM]** Reading. The synthetic worlds are nearly linear (one interaction carrying 15% of the early risk variance), so they are unkind to trees; the real data may reward the extra-trees half more. What does transfer: settings matter little once the leaf has at least 12 patients, and averaging the two halves costs nothing even when one half is 0.015 worse.
- **[OWN]** The large gap between training C (0.731) and out-of-fold C (0.645) for the RMST member is expected and mostly harmless. Extra trees with 12 patients per leaf reproduce a good part of each patient's own noisy pseudo-value on the training data. Training C measures that memorising, not what the member knows. The out-of-fold figure is the only one to act on.
- **[OWN]** A check worth one run: out-of-fold C of the ridge half alone and of the extra-trees half alone on our data. If the extra-trees half is more than about 0.01 below the ridge half, give it one third of the weight instead of one half; if they are level, leave it.
- **[OWN]** Pseudo-values are computed once on the full training fold and are correlated across patients (Cwiling). Inside cross-validation they must be recomputed from the training folds only, which the IJ formula makes cheap. If ours are computed once on all 1,146 patients before the folds are split, the out-of-fold score is slightly optimistic for this member only.

### Gaps

- No published tuning study for forests or boosting on RMST pseudo-values at about 1,000 patients, and no published C-index for it.
- I did not test histogram gradient boosting, monotone constraints or bagged ridge on pseudo-values.

## 7. Own check on synthetic data: design and limits (not published evidence)

### Takeaway

The simulations reproduce our headline numbers (53% events, pair shares 60/26/13 against our 56/27/16, Cox-type models at about 0.70 / 0.61 / 0.60 by period) and say the same thing from every angle: within this family of targets, differences are 0.001 to 0.003, and the stand-in blend moves by less than 0.001.

### Cited Findings

- None. This section describes my own work. Published sources are in sections 1 to 6.

### Inferences

- **[SIM] Design.** 1,146 training patients and 2,500 test patients per run; 60 columns (12 continuous, 48 yes/no with prevalence 5% to 50%); 16 true effects plus one interaction that carries 15% of the early risk variance; all effects redrawn in every run. Hazard is piecewise constant with breaks at days 365 and 730 (0.0006, 0.0006, 0.0004 per day at average risk). The true log hazard ratio per SD of risk is 1.4 × log 2.04 in year 1 and 1.4 × log 1.47 afterwards; the factor 1.4 was chosen so that *fitted* models show roughly our C by period. ρ is the correlation between the early and the late risk score: 1.0 (same features, weaker effect), 0.75, 0.5. Censoring is uniform between days 700 and 2,200 and independent of everything, except in the censoring test. Result: 53% events, 26% with an event by day 365, median event time about 390 days, median censored follow-up about 1,345 days, about 850 patients and 320 events left after day 365, about 670 and 150 after day 730.
- **[SIM] Models.** Ridge Cox (penalty 30 on z-scored columns). RMST member exactly as described in our brief (multi-output ridge, penalty 300, plus 300 extra trees, at least 12 per leaf, 35% of columns; horizons averaged, then the two learners averaged as normal scores), with IJ pseudo-values. XGBoost Cox, depth 2, 300 rounds, as the tree member. Stand-in blend: equal normal-score average of those three. Discrete-time models on 7 intervals (cuts at 180, 365, 545, 730, 1,095, 1,460 days). IPCW classifiers: ridge logistic plus depth-2 XGBoost at days 150, 300 and 540 (the public notebooks' 249/399/639 counted from day 99). No tuning; all settings fixed in advance.
- **[SIM] Runs.** Main script: 10 runs per world (ρ = 1.0 and 0.5). Horizon sets: 16 runs per world. Weighted Cox and oracle mixes: 20 runs per world. Censoring test: 16 runs per setting. Standard errors are for paired differences across runs.
- **[SIM] Limits.** (1) Synthetic and nearly linear: trees are disadvantaged. (2) One change point at one year, which the two-period models were told. (3) The stand-in blend has three members, not our four, and no pair ranker. (4) Ten runs give SEs of 0.0002 to 0.002; differences below 0.001 are not established. (5) The true ρ for our data is unknown. (6) Nothing here tests the clinical-trial half, whose censoring pattern and pair shares may differ.

### Gaps

- The simulation cannot tell us whether real late progression has its own drivers, or whether real data rewards trees on pseudo-values more than a near-linear world does. Both need the diagnostics in sections 5 and 6 on our own out-of-fold predictions.

## 8. Ranked list: what to change in the RMST member, and which new members to add

### Takeaway

Ranked by expected effect on the blend, honestly stated: nothing here is expected to reach +0.005. Items 1 and 2 are hygiene with no downside, items 3 and 4 are the only ones with a positive expected sign for the blend (+0.001 or less), and items 6 to 9 are tested ideas to leave alone. All code uses numpy, scikit-learn and xgboost only; nothing needs scikit-survival, pretrained weights or internet, and nothing touches the meaning of a masked column.

### Cited Findings

- The sources for each row are named in the table and cited in sections 1 to 6. One licence note: scikit-survival is GPL-3.0 and lifelines is MIT, both from memory and not re-checked today; neither is required by anything below.

### Inferences

**Ranked table**

| # | Change | Expected C gain | Source of the number | Effort | How sure |
|---|---|---|---|---|---|
| 1 | **Compute pseudo-values with the IJ formula, inside each training fold.** Removes any leak of held-out outcomes into the targets and makes extra horizons free. | 0 on the true score; our out-of-fold figure for the member may drop slightly if targets are now computed on all patients at once | [LIT] Bouaziz 2023 (14 to 27 times faster, same estimates); Cwiling 2025 (pseudo-values depend on the whole sample). [SIM] correlation with exact jackknife 1.0000 | Code block A | High |
| 2 | **Report every member and the blend by period** (year 1 / year 2 / later) and run the two diagnostics: (a) landmark ridge Cox at day 365 against the blend on late pairs; (b) C-index of a ridge Cox fitted to censoring. | None directly; decides items 5 and 7 | [SIM] (a) is positive only if late drivers differ: +0.014 at ρ = 0.5, −0.004 at 0.75, −0.024 at 1.0. (b) matters only above about 0.6 | 20 lines with existing functions | High that it is informative |
| 3 | **Add IPCW horizon classifiers as a fifth member**: ridge logistic plus depth-2 XGBoost at 300 and 540 days after day 99 (drop the shortest public horizon). | Blend +0.0006 to +0.0007 (SE 0.0003 to 0.0004); stand-alone +0.001 to +0.003 over ridge Cox | [SIM] section 2. [LIT] public notebooks 0.642 to 0.658 on their own folds; Sachs 2019 warns the IPCW form can fail outright (0.50) when many labels are unknown | Code block C | Low to medium on the sign; high that it is below our bar |
| 4 | **RMST member: horizons 365, 730, 1,095, 1,460, 1,825** (or drop 365), equal weights, as long as about 100 patients are still followed at the last one. | Member +0.0015 to +0.0023 (SE 0.0003 to 0.0004), late pairs +0.002 to +0.009; blend −0.0003 to −0.0001 | [SIM] section 4, three worlds. [LIT] 5 to 10 time points suffice (Piller 2025); too small a horizon discards information (Schenk 2025). No published C figure | One line after block A | Medium to high for the member; expect no blend gain |
| 5 | **If diagnostic 2(a) is positive: add a landmark RMST score at weight 0.10 to 0.15** inside the RMST member, weight chosen by paired repeated CV. | Member +0.002 (SE 0.0004) and late pairs +0.010 if late drivers differ; member −0.0003 if not; blend −0.001 | [SIM] section 5. [LIT] landmarking is standard (Putter & van Houwelingen 2022) but has no published C gain | Code block D | Low |
| 6 | **Two-period logistic hazard model on person-period rows, scored by minus RMST to day 1,095**, as a possible replacement for (not addition to) the ridge Cox member. | Stand-alone +0.0013 to +0.0029 over ridge Cox (SE 0.0003 to 0.0005); added to the blend −0.0003 to −0.0001 | [SIM] sections 2 and 3. [LIT] logistic on stacked data equals Cox (Craig 2021; Moudiki 2026) | Code block B | Medium stand-alone; low for the blend |
| 7 | **If diagnostic 2(b) exceeds about 0.6: compute pseudo-values within 3 strata of the censoring score.** | 0 to +0.001 | [SIM] +0.0003 to +0.0012. [LIT] Overgaard 2024; Therneau; DNNSurv (C unchanged by the IPCW fix) | 4 lines after block A | Medium that it is harmless; low that it gains |
| 8 | **For any member that outputs a curve, score by minus RMST at about 3 years or by pair-share-weighted period risks.** Never by a late survival probability or an unweighted average over intervals. | Avoids a loss of 0.005 to 0.016; no gain if already done | [SIM] section 3; the sister note finds the same with true coefficients. [LIT] Sonabend 2022 and the C-index Multiverse 2025 disagree on the default | Configuration | Medium |
| 9 | **Extra-trees half: keep leaf ≥ 12; down-weight to one third only if its own out-of-fold C is more than 0.01 below the ridge half.** | 0 to +0.002 | [SIM] section 6. [LIT] Sachs 2019 (forest 0.59 against lasso 0.64 on pseudo-observations) | One run | Low |

**Tested and not recommended**

| Idea | Result |
|---|---|
| Boosted interval hazard (XGBoost on person-period rows) as a new member | Blend −0.0002 to −0.0009; stand-alone 0.001 to 0.006 below ridge Cox at depth 2 [SIM]. Published: 0.3 to 0.5 points below ridge Cox on average, about 1 point above XGBoost Cox (Piller 2025). We already have AFT trees |
| Late landmark model as an equal vote, or a blend tilt of 20% or more towards late models | Blend −0.003 to −0.006, even though late pairs improve by 0.01 [SIM] |
| Three-stage model (landmarks at day 0, 365, 730) merged by pair shares on z-scores | −0.002 to −0.004 [SIM]; the day-730 model has about 150 events |
| A single short horizon (365 days) for RMST or a 150-day horizon classifier | −0.005 to −0.008 for the member; −0.012 to −0.014 for the classifier [SIM] |
| More than about 5 horizons, or pair-share weights over horizons | No better than 5 equal-weight horizons [SIM] |
| Replacing RMST targets by survival-probability targets | Same ranking (+0.0014 to +0.0024 against +0.0015 to +0.0023); 26% to 37% of late values fall outside 0 to 1 [SIM] |
| Doubly robust censoring unbiased transformation | No evidence below 1,000 patients or beyond one covariate; adds two nuisance models and variance (Sandqvist 2024) |

**Code block A: IJ pseudo-values of RMST (tested against the exact jackknife)**

```python
import numpy as np
from scipy.stats import rankdata, norm

def nscore(s):                                            # normal scores, as in our blend
    return norm.ppf((rankdata(s) - 0.5) / len(s))

def km_table(t, e):                                       # t = days after day 99, e = True if progressed
    u, inv = np.unique(t, return_inverse=True)
    d = np.bincount(inv, weights=e.astype(float), minlength=len(u))
    cnt = np.bincount(inv, minlength=len(u)).astype(float)
    Y = len(t) - np.concatenate([[0.0], np.cumsum(cnt)[:-1]])       # at risk just before each time
    return u, d, Y, np.cumprod(1.0 - d / Y), inv

def int_S(u, S, x):                                       # area under the Kaplan-Meier curve from 0 to x
    x = np.atleast_1d(x).astype(float)
    grid = np.concatenate([[0.0], u]); val = np.concatenate([[1.0], S])
    cum = np.concatenate([[0.0], np.cumsum(np.diff(grid) * val[:-1])])
    k = np.searchsorted(grid, x, side="right") - 1
    return cum[k] + (x - grid[k]) * val[k]

def pv_rmst_ij(t, e, taus):                               # returns n x len(taus) pseudo-values
    n = len(t); u, d, Y, S, inv = km_table(t, e); H = Y / n; dL = d / Y
    out = np.empty((n, len(taus)))
    for j, tau in enumerate(taus):
        A = np.where(u <= tau, int_S(u, S, tau) - int_S(u, S, u), 0.0)
        G = np.cumsum(A * dL / H)
        out[:, j] = int_S(u, S, tau)[0] - e * (t <= tau) * A[inv] / H[inv] + G[inv]
    return out

# item 4: inside each training fold
TAUS = (365.0, 730.0, 1095.0, 1460.0, 1825.0)
TAUS = tuple(h for h in TAUS if (t_train > h).sum() >= 100)          # enough patients still followed
P = pv_rmst_ij(t_train, e_train, TAUS)                    # then standardise columns and fit ridge + extra trees as now
# item 7: strata of a censoring score cs (ridge Cox fitted with event = ~e_train)
# strat = np.digitize(cs, np.quantile(cs, [1/3, 2/3]))
# for q in range(3): P[strat == q] = pv_rmst_ij(t_train[strat == q], e_train[strat == q], TAUS)
```

**Code block B: two-period logistic hazard on person-period rows, scored by minus RMST to day 1,095**

```python
from sklearn.linear_model import LogisticRegression
EDGES = np.array([0, 180, 365, 545, 730, 1095, 1460, 6600.0])       # last edge lies beyond all follow-up
K = len(EDGES) - 1

def person_period(t, e):
    rows, kk, yy = [], [], []
    for k in range(K):
        a, b = EDGES[k], EDGES[k + 1]
        ev = e & (t > a) & (t <= b); keep = ev | (t > b)   # the interval in which a patient is censored is dropped
        rows.append(np.where(keep)[0]); kk.append(np.full(keep.sum(), k)); yy.append(ev[keep].astype(float))
    return np.concatenate(rows), np.concatenate(kk), np.concatenate(yy)

def design(Z, k):                                         # early coefficients, a shift after day 365, one baseline per interval
    return np.hstack([Z, Z * (k >= 2)[:, None], np.eye(K)[k]])

i, k, y = person_period(t_train, e_train)                 # Z_* = z-scored feature matrices
lr = LogisticRegression(C=0.02, max_iter=500).fit(design(Z_train[i], k), y)     # tune C by repeated CV
ti, tk = np.repeat(np.arange(len(Z_test)), K), np.tile(np.arange(K), len(Z_test))
h = lr.predict_proba(design(Z_test[ti], tk))[:, 1].reshape(len(Z_test), K)      # hazard per patient and interval
S = np.cumprod(1 - h, 1); Sprev = np.hstack([np.ones((len(h), 1)), S[:, :-1]])
risk = -(((Sprev + S) / 2) * np.diff(EDGES))[:, :5].sum(1)                      # minus RMST to day 1,095
```

**Code block C: IPCW horizon classifiers**

```python
import xgboost as xgb

def cens_G(t, e):                                         # Kaplan-Meier of censoring, evaluated just before x
    u, d, Y, S, _ = km_table(t, ~e)
    def G(x):
        k = np.searchsorted(u, x, side="left") - 1
        return np.where(k >= 0, S[np.maximum(k, 0)], 1.0)
    return G

G = cens_G(t_train, e_train); parts = []
XGBP = dict(objective="binary:logistic", max_depth=2, eta=0.05, subsample=0.8,
            colsample_bytree=0.5, min_child_weight=5, reg_lambda=5.0, verbosity=0)
for hz in (300.0, 540.0):                                 # days after day 99
    known = (e_train & (t_train <= hz)) | (t_train > hz)  # patients censored before the horizon are dropped
    yb = (e_train & (t_train <= hz))[known].astype(float)
    w = 1.0 / np.clip(G(np.minimum(t_train, hz))[known], 0.05, None)
    lg = LogisticRegression(C=0.02, max_iter=500).fit(Z_train[known], yb, sample_weight=w).decision_function(Z_test)
    bst = xgb.train(XGBP, xgb.DMatrix(X_train[known], label=yb, weight=w), 150)
    parts.append((nscore(lg) + nscore(bst.predict(xgb.DMatrix(X_test), output_margin=True))) / 2)
risk = np.mean(parts, 0)
```

**Code block D: late diagnostic and landmark merge**

```python
m = t_train > 365                                         # still progression-free one year after day 99
P_late = pv_rmst_ij(t_train[m] - 365, e_train[m], (365.0, 730.0, 1095.0))
late_risk = fit_rmst_member(X_train[m], P_late, X_test)   # our existing ridge + extra-trees fit, returning risk
merged = 0.85 * nscore(main_risk) + 0.15 * nscore(late_risk)
# diagnostic 2(a): on out-of-fold predictions, compute C over pairs whose earlier event is after day 365,
# once for main_risk and once for late_risk. Merge only if late_risk wins there in most CV repeats.
```

**How to test any of this on our data.** The expected differences are 0.001 to 0.002, and our own measurements put fold-reshuffling noise at 0.004 to 0.005 per repeat. Use the same folds for both arms, at least 20 repeats, and judge the paired difference and the share of repeats won, by period as well as overall.

### Gaps

- The code blocks are drafts. The functions in block A come from the script that I checked against the exact jackknife, but I shortened them for this note and did not re-run the shortened text. Blocks B, C and D restate what the simulation scripts do and were not run in exactly this form.
- Every gain in the table comes from my simulation; no published study reports a C-index gain for any of these changes at about 1,000 patients.
- Items 3 to 6 were tested against a three-member stand-in, not our four-member blend.
- The trial half is untested throughout. A member tuned to late registry events is the riskier choice there if trial follow-up is shorter; an early-weighted member is the safer one.
