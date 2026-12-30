# Ridge Cox for ranking on small survival data: fading effects, penalty structure, and what is worth changing

Written 28 Dec 2026. Three kinds of evidence are kept apart in every section:

- **[LIT]** published work. Each item says how much I read: *full text*, *tables only*, *abstract*, or *snippet* (search-result text only).
- **[OWN]** my own reasoning from the published facts. Not tested by anyone else.
- **[SIM]** small simulations I ran today on synthetic data shaped like ours (1,146 training patients, about 55% events, 56% of comparable pairs with the earlier event in year 1). No competition data was opened. Scripts and raw results: `C:\Projects\breast_cancer_dectetion\research\research_notes\Survival model drawbacks and fixes\cox_time_varying_sim\` (`sim.py` fading effects, `sim2.py` block penalties, `horizon.py`, `diag_test.py`, `snippets.py` with the code of section 7, `run.py`, `agg.py`, `rows_*.jsonl`, `agg_*.txt`).

Terms, once each:

- **Proportional hazards (PH):** the assumption inside a Cox model that each feature multiplies the risk by the same factor at every follow-up time. **Non-proportional hazards** means the factor changes, for example an effect that is strong in year 1 and weak later.
- **Harrell's C:** the share of comparable patient pairs ranked in the right order. A pair is comparable when the patient with the shorter time had an observed event.
- **Linear predictor (lp):** the weighted sum of features that a Cox model gives each patient. Higher means higher risk.
- **Risk set:** the patients still being followed, without an event, just before a given event time. Its size is written n(t).
- **Partial likelihood:** the quantity a Cox model maximises. It has one term per event.
- **Antolini's C (C^td):** a version of C that lets the model use a *different* risk order at each event time. Our competition metric does not allow that: it takes one number per patient.

What was already in our reviews and is not repeated here: model-family benchmarks, the advice not to z-score rare 0/1 columns, the fast Newton ridge Cox with penalty factors, priors from published hazard ratios (`05_small_data_survival_models.md`); the real-world-to-trial transfer table (`07_domain_shift.md`); ePCR and CIBMTR write-ups (`08_past_competitions.md`). None of the three reviews covers fading effects, the choice of risk summary, or block-wise penalties beyond one row on Herrmann 2020.

## 1. Non-proportional hazards: which Cox-family approaches improve ranking when effects fade over time?

### Takeaway

I found no published study, at any sample size, in which period-specific coefficients, time-varying coefficients, landmark supermodels or weighted Cox regression raised **Harrell's C** over a plain Cox model. The one change with a theoretical basis for our metric is to weight each event in the Cox likelihood by time (by the size of its risk set, or by the steadier Kaplan-Meier survival), because Harrell's C is exactly the risk-set-weighted version of the Cox score statistic. My simulation puts the value of such weights at **−0.003 to +0.003** C for the Cox member: a small loss if hazards really are proportional, nothing to +0.001 if effects only fade, and +0.001 to +0.003 if different features matter late.

### Cited Findings

- **[LIT, full text]** The numerator of Harrell's C can be rewritten as a sum over events of n(t) times the centred rank of the failing patient's score in the risk set. This "is exactly the score statistic for a Cox model with a single time-dependent covariate n(t)r(t)". With weights n(t) it matches the Gehan-Wilcoxon test; "replacing n(t) with weights of 1 will yield the log-rank statistic", which is what the ordinary Cox partial likelihood uses. — [Therneau & Atkinson, concordance vignette, survival package](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- **[LIT, full text]** The same vignette lists four time weights: n(t) (Harrell, the default), S(t) (Peto-Wilcoxon), S(t)/G(t) (Schemper) and n/G² (Uno), where S is the survival curve and G the censoring curve. It finds n(t) = n(0)·S(t-)·G(t-) exactly, so Schemper's and Uno's weights are identical. — [same vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- **[LIT, full text]** How much the time weight moves C on real data: colon cancer trial, 929 patients, 0.65559 (n), 0.65437 (S), 0.65357 (S/G). NAFLD cohort with early non-proportionality for age: 0.823254 (n), 0.821457 (S), 0.805438 (S/G). The authors write that they "have never found an example where the effect is large". — [same vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- **[LIT, snippet]** Weighted Cox regression (Schemper, Wakounig & Heinze 2009; R package `coxphw`) keeps one coefficient per feature and "provides unbiased estimates of average hazard ratios also in case of non-proportional hazards". The JSS paper calls it "a parsimonious alternative" to adding time-varying terms. Its `concord` function turns the weighted estimate into a concordance probability. No prediction benchmark was found. — [coxphw on CRAN](https://search.r-project.org/CRAN/packages/coxphw/index.html); [Dunkler et al. 2018, J Stat Softw](https://doaj.org/article/97053f1161d04405904bcae39513d056)
- **[LIT, snippet]** "Under PH, the concordance index is most efficiently estimated by COX. Under NPH, it can be obtained by weighted Cox regression (WHE) or a novel method, concordance regression (CON)." Concordance regression (R package `concreg`) is a conditional logistic regression over all patient pairs with inverse-probability-of-censoring weights. — [Dunkler, Schemper & Heinze 2010, technical report](https://www.meduniwien.ac.at/user/daniela.dunkler/downloads/bioinformatics_2010_technicalreport_dunkler.pdf); [concreg](https://github.com/georgheinze/concreg)
- **[LIT, introduction only]** Landmarking with administrative censoring at the prediction horizon ("stopped Cox") is used "to make the procedure robust against violations of proportional hazards", but for long horizons "time-varying effects might lead to some bias". The same authors warn that modelling time-varying effects to repair this risks overfitting. No C-index numbers in the part I could read. — [Putter & van Houwelingen 2022, Stat Med, "Landmarking 2.0"](https://arxiv.org/abs/2103.16252)
- **[LIT, snippet]** Cox models with ridge penalties on time-varying effects exist: flexible time functions (B-splines) per feature, with a "dynamic ridge" penalty that includes the time functions (Perperoglou 2014, Stat Med 33:170-180; R package `CoxRidge`). I could not retrieve any prediction-accuracy numbers. — [Essex repository record](https://repository.essex.ac.uk/8525/); [CoxRidge](https://rdrr.io/cran/CoxRidge/)
- **[LIT, full text]** Simulation, 2,000 patients per dataset split into 1,000 for fitting and 1,000 for testing, 1,000 repetitions, log hazard ratio of one feature linear in time over 5 years. When the hazard ratio **fell** with time, discrimination of the plain Cox model went **up**; when it rose, discrimination fell (1-year AUC about 0.55 at the strongest rising violation against about 0.70 under PH). An accelerated failure time model, a Royston-Parmar spline model and pseudo-observation models "did not result in estimates with improved discrimination". A Cox model with time-varying coefficients was not among the alternatives tested. — [Austin & Giardiello 2026, Diagn Progn Res 10:7](https://europepmc.org/articles/PMC12895773)
- **[LIT, tables]** A neural Cox model that lets effects change with time (Cox-Time) against the same network under PH (Cox-CC), scored with **Antolini's** C^td, not Harrell's: METABRIC (n = 1,904) 0.662 vs 0.643; Rotterdam+GBSG (n = 2,232) 0.677 vs 0.669; SUPPORT (n = 8,873) 0.629 vs 0.613; FLCHAIN (n = 6,524) 0.790 vs 0.793. — [Kvamme, Borgan & Scheel 2019](https://arxiv.org/abs/1907.00825)
- **[LIT, full text; numbers only in figures]** Benchmark of 8 models on 3 synthetic and 3 real datasets: on METABRIC (n = 1,903) "the non-PH methods are the best performing", but "this advantage is appreciable only when using Antolini's C-index"; with Harrell's C the methods were comparable. On a synthetic non-PH dataset Cox and elastic-net Cox both scored 0.66 while a transformer reached 0.9 on Antolini's C. — [Beyond Cox Models, arXiv 2504.17568](https://arxiv.org/abs/2504.17568)
- **[LIT, docs]** Software: lifelines `CoxPHFitter` has `strata` ("useful if a categorical covariate does not obey the proportional hazard assumption"), per-subject `weights_col`, and a `penalizer` that may be "an array equal in size to the number of parameters". `CoxTimeVaryingFitter` takes start-stop data and a single float penalty. lifelines is MIT-licensed. — [CoxPHFitter docs](https://lifelines.readthedocs.io/en/latest/fitters/regression/CoxPHFitter.html); [CoxTimeVaryingFitter docs](https://lifelines.readthedocs.io/en/latest/fitters/regression/CoxTimeVaryingFitter.html); [lifelines repository](https://github.com/CamDavidsonPilon/lifelines)

### Inferences

- **[OWN]** Therneau's identity gives a direct recipe. Our Cox member maximises a likelihood that counts every event once. The metric counts every event n(t) times. If effects are the same at all times this mismatch is harmless. If they change, the plain Cox model returns an event-weighted average of early and late effects, while the metric wants a risk-set-weighted average, which leans further towards early effects. Multiplying each event's term in the partial likelihood by n(t) (scaled to mean 1) removes the mismatch. This is a three-line change to a hand-written Cox fitter. lifelines' `weights_col` does **not** do this: it weights patients, not event times.
- **[OWN]** A **stratified** Cox model is the wrong tool for our metric. It gives each stratum its own baseline hazard and drops the stratum's main effect from the lp, so scores are not comparable between strata, yet Harrell's C compares all patients with each other.
- **[OWN]** Period-specific coefficients cut the events per column. With 606 events and about 60 columns we have about 10 events per column. In the simulation layout about 40% of events fall in year 1 and 60% later, so two separate models have about 4 and 6 events per column. Any gain from modelling the change has to beat that extra noise.
- **[SIM]** Results in the table below (test C, difference to the plain ridge Cox, paired standard error across repetitions). Two-period world: effects in year 1 are β_early; afterwards they are k × a vector whose cosine with β_early is ρ. ρ = 1 means the effects only fade (same direction); ρ < 1 means different features matter later.

| Model → single score per patient | A. PH (ρ = 1, k = 1) | B. Fade only (ρ = 1, k = 0.55) | C. Fade, mild change (ρ = 0.7, k = 0.55) | D. Fade, strong change (ρ = 0.3, k = 0.55) | E. Other features late (ρ = 0, k = 0.8) |
|---|---|---|---|---|---|
| **Plain ridge Cox, lp (reference, absolute C)** | 0.674 | 0.635 | 0.623 | 0.606 | 0.603 |
| Same model: C on year-1 pairs / on later pairs | 0.681 / 0.664 | 0.669 / 0.591 | 0.654 / 0.583 | 0.634 / 0.570 | 0.605 / 0.601 |
| Cox with events weighted by n(t) (Gehan) | −0.0030 (0.0003) | +0.0001 (0.0003) | +0.0012 (0.0005) | +0.0031 (0.0006) | +0.0029 (0.0007) |
| Cox with events weighted by S(t) (Peto) | −0.0014 (0.0002) | +0.0008 (0.0002) | +0.0017 (0.0003) | +0.0031 (0.0004) | +0.0034 (0.0005) |
| Stopped Cox, follow-up cut at 1 year | −0.0180 (0.0010) | −0.0062 (0.0010) | −0.0058 (0.0013) | −0.0040 (0.0014) | −0.0134 (0.0017) |
| Stopped Cox, follow-up cut at 2 years | −0.0064 (0.0005) | −0.0037 (0.0006) | −0.0021 (0.0008) | −0.0002 (0.0009) | −0.0002 (0.0011) |
| Two separate period models → risk-set-weighted average of the two coefficient vectors | −0.0014 (0.0003) | −0.0001 (0.0004) | +0.0013 (0.0005) | +0.0030 (0.0008) | +0.0018 (0.0009) |
| Two separate period models → average weighted by event counts | −0.0014 (0.0003) | −0.0033 (0.0007) | −0.0025 (0.0009) | −0.0023 (0.0011) | −0.0027 (0.0014) |
| **Fused two-period model** (common β plus heavily penalised late deviation) → risk-set-weighted β | −0.0000 (0.0001) | +0.0009 (0.0002) | +0.0017 (0.0004) | +0.0031 (0.0005) | +0.0033 (0.0005) |
| Fused two-period model → minus RMST at 3 years | −0.0001 (0.0001) | +0.0007 (0.0002) | +0.0016 (0.0004) | +0.0035 (0.0005) | +0.0055 (0.0006) |
| Fused two-period model → expected mortality | −0.0000 (0.0001) | −0.0003 (0.0002) | +0.0001 (0.0002) | +0.0010 (0.0003) | +0.0030 (0.0004) |
| Fused two-period model → cumulative hazard at end of follow-up | −0.0008 (0.0003) | −0.0066 (0.0010) | −0.0090 (0.0014) | −0.0143 (0.0016) | −0.0151 (0.0015) |
| Ceiling: true coefficients, best single summary | +0.0152 | +0.0206 | +0.0233 | +0.0274 | +0.0305 |

Set-up: 60 columns (20 with early effects, 30 partly overlapping columns carry the late direction), 1,146 training patients, about 55% events, 56 to 57% of comparable pairs with the earlier event in year 1, change point at 1 year, follow-up to 7 years. Columns B to E: 31 repetitions with 2,400 test patients; column A: 40 repetitions with 3,000 test patients from an earlier run of the same code. True effects were redrawn in every repetition.

- **[SIM]** Reading of the table:
  - **Pure fading reproduces our symptom.** In world B the plain Cox model scores 0.669 on year-1 pairs and 0.591 on later pairs. Our blend shows 0.685, 0.611 and 0.589. So the early/late gap in our data does not show that a time-varying model is needed.
  - **Under pure fading nothing gains more than 0.001.** The true-coefficient ceiling is identical for every summary in world B (0.6558 for all), as theory says.
  - **Time-weighting the events is the cheapest robust change.** S(t) weights were at least as good as n(t) weights in every world and cost only 0.0014 when hazards really were proportional.
  - **The fused model never lost** (−0.0000 under PH) and gained 0.001 to 0.005, but only with the right summary. The same model summarised by cumulative hazard at the end of follow-up lost 0.007 to 0.015.
  - **Cutting follow-up at 1 year is harmful** (−0.004 to −0.018): it discards about 60% of the events. Cutting at 2 years is neutral at best.
  - **Two fully separate models are worse than the fused one**, and averaging them by event counts instead of risk-set weights turns a gain into a loss.
  - **The ceiling row matters most.** The gap between a fitted Cox model and the true coefficients is 0.015 to 0.030. Every modelling change in this table is worth a fifth of that or less. Estimation noise at 1,146 patients is the main limit, not the form of the likelihood.
- **[SIM] Limits.** One change point, known to the fitter. Independent normal features. Penalties were picked on a separate validation sample of 1,200 patients (1,500 in column A), which is more generous than cross-validation; the fused model had 12 candidate settings against 4 for the others. All of these flatter the more complex models.

### Gaps

- No published head-to-head of time-varying-coefficient Cox, landmark supermodel, weighted Cox and plain Cox on Harrell's C or time-dependent AUC at n near 1,000. The one candidate (a penalised landmark supermodel, BMC Med Res Methodol 2024, doi 10.1186/s12874-024-02418-9) could not be fetched (HTTP 503).
- van Houwelingen & Putter's book chapters on reduced-rank and time-varying models for breast cancer were not accessible; I cannot quote their prediction-error gains.
- Schemper 2009 and Perperoglou 2014 were seen only through package pages and repository records.

## 2. Under non-proportional hazards, which single per-patient summary ranks best on Harrell's C with censoring?

### Takeaway

There is published theory for a *time-varying* score (rank by the hazard at each event time) but none that names the best *single* score; the literature only recommends "expected mortality" (sum of the predicted cumulative hazard over time points) as the most robust choice. In my simulation the ranking of summaries, when the direction of effects changes over time, is: minus RMST at a 3 to 4 year horizon ≥ expected mortality ≈ risk-set-weighted coefficient average > predicted median > cumulative hazard at 3 years > early-period lp > cumulative hazard at the end of follow-up. When effects only fade, all summaries tie.

### Cited Findings

- **[LIT, formula read in appendix]** The C-index "can also be expressed as a weighted average of the area under time-specific ROC curves": C = ∫ AUC(t)·w(t) dt with w(t) = 2·f(t)·S(t), where AUC(t) compares the patient who fails at t with those still event-free, f is the density of event times and S the survival curve. The accompanying code truncates at τ with weights 2·f·S / (1 − S(τ)²). Originally Heagerty & Zheng 2005. — [Bansal & Heagerty 2018, tutorial appendix](https://si.biostat.washington.edu/sites/default/files/modules/BansalHeagerty2018_MDM_Tutorial_Appendix.pdf); [risksetROC::IntegrateAUC](https://rdrr.io/cran/risksetROC/man/IntegrateAUC.html)
- **[LIT, full text]** A concordance index is "proper" (maximised by the true model) "if and only if the risk score used is concordant with the hazard rate". In a crossing-hazards simulation (two groups, 2,000 patients, 100 repetitions) time-constant scores did badly: a score based on the median and one based on survival at a fixed time each chose a wrong model in 96 of 100 runs, and Antolini's C^td never chose the true model. The paper does not identify an optimal time-constant score. — [Gandy & Matcham 2022](https://arxiv.org/abs/2208.03213)
- **[LIT, full text]** "The most robust method of reducing a distribution to a risk is to sum over the predicted cumulative hazard" (expected mortality, as in random survival forests). Mean and median are called problematic because predicted survival curves usually do not reach zero, so they need an arbitrary extrapolation. The argument is about robustness and comparability, not about maximising C. — [Sonabend, Bender & Vollmer 2022, "Avoiding C-hacking"](https://arxiv.org/abs/2112.04828)
- **[LIT, full text]** The same paper's worked example (rats data, 2/3 for training): Cox beats a survival forest on Antolini's C (0.852 vs 0.757), the forest beats Cox on Harrell's C with expected mortality (0.878 vs 0.859). The summary and the index together can flip which model looks better. — [Sonabend et al. 2022](https://arxiv.org/abs/2112.04828)
- **[LIT, most of full text]** "The limiting value of Harrell's C-Index depends on the censoring distribution"; Uno's version removes that dependence with inverse-probability weights. The C-index "is dominated by comparisons of patients with similar underlying risks". On the German breast cancer data (686 patients) the paper's two example models scored 0.679 and 0.682. — [Hartman, Kim, He & Kalbfleisch 2023, Stat Med](https://pmc.ncbi.nlm.nih.gov/articles/PMC10219847)
- **[LIT, full text]** Time weights are evaluated just before each event; n(t) = n(0)·S(t-)·G(t-). — [Therneau & Atkinson vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- **[LIT, snippet]** Harrell's, Uno's and Antolini's C can differ between R and Python implementations, mostly through tie handling. — [The C-index Multiverse, arXiv 2508.14821](https://arxiv.org/abs/2508.14821)

### Inferences

- **[OWN]** Combining the two identities: with censoring, the weight Harrell's C puts on event time t is proportional to f(t)·S(t)·G(t)², because both patients in a pair must still be uncensored at t. Censoring therefore pushes the metric further towards early events than the 2·f·S weights of the uncensored case. This is consistent with our measured 56% of comparable pairs in year 1.
- **[OWN]** If the effects only fade (later effects = a positive multiple of early effects), **every** sensible summary gives the same ranking as the early lp, because Harrell's C only uses the order of the scores. No summary and no time-varying model can then beat a plain Cox model, apart from estimation noise. A gain exists only if the *direction* of the effects changes, meaning different features matter late.
- **[OWN]** When the direction does change, the single linear score that maximises the risk-set-weighted sum of per-event AUCs is, to first order, x'β̄ with β̄ = Σ_k W_k β_k / Σ_k W_k, where β_k is the coefficient vector of period k and W_k is the sum of n(t) over the events in period k. This is also what a Gehan-weighted Cox fit estimates directly.
- **[OWN]** The standard summaries are implicit weightings of early and late effects:
  - *Cumulative hazard at horizon τ:* each period counts by its share of baseline hazard up to τ. A late τ over-weights late effects relative to the metric.
  - *Expected mortality* (sum of cumulative hazard over the training event times): a hazard increment at time u is counted once for every later event time, so early periods count more. Close to the metric's weighting.
  - *Minus RMST up to τ:* a hazard increment at time u is weighted by the remaining restricted survival after u. Also early-weighted.
  - *Predicted median:* uses the hazard only up to each patient's median; low-risk patients whose curve never reaches 50% are tied.
- **[SIM]** Harrell's C of each summary computed from the **true** coefficients, so that only the choice of summary differs (31 repetitions, 2,400 censored test patients; worlds as in section 1):

| Summary (one number per patient) | B. Fade only | C. Fade, mild change | D. Fade, strong change | E. Other features late |
|---|---|---|---|---|
| Minus RMST at 3 years | 0.6558 | **0.6466** | **0.6335** | **0.6338** |
| Expected mortality (sum of cumulative hazard over event times) | 0.6558 | 0.6463 | 0.6327 | 0.6317 |
| Risk-set-weighted average of period coefficients | 0.6558 | 0.6461 | 0.6318 | 0.6292 |
| Predicted median | 0.6558 | 0.6450 | 0.6300 | 0.6283 |
| Event-count-weighted average of period coefficients | 0.6558 | 0.6452 | 0.6291 | 0.6224 |
| Cumulative hazard at 3 years | 0.6558 | 0.6441 | 0.6274 | 0.6223 |
| Early-period lp (= any summary at 1 year) | 0.6558 | 0.6415 | 0.6225 | 0.6073 |
| Cumulative hazard at end of follow-up (7 years) | 0.6558 | 0.6366 | 0.6098 | 0.5981 |
| Late-period lp | 0.6558 | 0.6244 | 0.5819 | 0.5700 |

- **[SIM]** The horizon matters as much as the type of summary (true coefficients, 16 repetitions):

| Horizon | 1 y | 1.5 y | 2 y | 3 y | 4 y | 5.5 y |
|---|---|---|---|---|---|---|
| Minus RMST, world D | 0.6211 | 0.6252 | 0.6293 | **0.6324** | 0.6321 | 0.6297 |
| Cumulative hazard, world D | 0.6211 | 0.6316 | **0.6320** | 0.6261 | 0.6196 | 0.6124 |
| Minus RMST, world E | 0.6060 | 0.6170 | 0.6269 | **0.6330** | 0.6317 | 0.6271 |
| Cumulative hazard, world E | 0.6060 | **0.6317** | 0.6312 | 0.6207 | 0.6114 | 0.6021 |

- **[SIM]** Reading: RMST is best at a horizon of about 3 to 4 years here (the change point is at 1 year and about 43% of the metric's weight lies after it). Cumulative hazard, or equivalently survival probability, is best at 1.5 to 2 years and falls off quickly at longer horizons. A 1-year horizon is the worst choice for both whenever late effects differ. In world B every cell is 0.6540. With fitted models the order is the same but the gaps shrink (table in section 1): minus RMST at 3 years and the risk-set-weighted coefficient average lead, expected mortality is 0.000 to 0.002 behind, the median 0.003 to 0.005 behind, and cumulative hazard at 3 years 0.003 to 0.008 behind.
- **[OWN]** Consequence for our blend. Our third member already predicts RMST at 1, 2 and 3 years, which is the best-ranked family of summaries here. If it combines the three horizons, the 1-year part is the weakest whenever late effects differ and harmless when they only fade. Scoring that member on the 3-year horizon alone is a one-line test.

### Gaps

- I found no theorem and no published simulation that ranks single-number summaries by Harrell's C under non-proportional hazards with censoring. The ranking above rests on my derivation and one two-period simulation.
- The simulation uses a hazard that changes once, at one year. A smooth fade may behave slightly differently.

## 3. Does a model with time-varying effects help Harrell's C at all, or mainly calibration and time-dependent measures?

### Takeaway

The published gains from time-varying effects are on measures that let the ranking change over time (Antolini's C^td, time-dependent AUC) or on calibration; where the same study also reports Harrell's C with one score per patient, the gain disappears. Our own symptom (C of 0.685 for year-1 pairs, about 0.60 later; hazard ratio per SD 2.04 then 1.47) is what pure fading produces and is not, by itself, evidence of recoverable signal.

### Cited Findings

- **[LIT, full text]** METABRIC (n = 1,903): the advantage of non-PH methods "is appreciable only when using Antolini's C-index"; under Harrell's C the methods are comparable. — [Beyond Cox Models, arXiv 2504.17568](https://arxiv.org/abs/2504.17568)
- **[LIT, tables]** Time-varying neural Cox against its PH twin: +0.008 to +0.019 Antolini C^td on three datasets of 1,904 to 8,873 patients, −0.003 on a fourth where PH is reasonable. — [Kvamme et al. 2019](https://arxiv.org/abs/1907.00825)
- **[LIT, full text]** When hazard ratios fall with time, the plain Cox model's discrimination (time-varying AUC; Harrell's and Uno's C move the same way) rises instead of falling; three alternative model families did not improve it. — [Austin & Giardiello 2026](https://europepmc.org/articles/PMC12895773)
- **[LIT, abstract]** Maximising the Cox partial likelihood "also ends up (approximately) maximizing" the concordance index; directly optimising a bound on C gave results "very similar", "slightly better". — [Raykar, Steck et al., NeurIPS 2007](https://papers.neurips.cc/paper/2007/hash/33e8075e9970de0cfea955afd4644bb2-Abstract.html)
- **[LIT, full text]** Concordance is well defined for a time-dependent risk score: "at each event time the current risk score of the subject who failed is compared to the current (time dependent) scores of all those still at risk". That is the quantity a time-varying model improves, and it is not our metric. — [Therneau & Atkinson vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- **[LIT, full text]** A companion study by the same authors found PH violation had "generally a negligible impact on the calibration" of Cox predictions (reported in the 2026 paper's background). — [Austin & Giardiello 2026](https://europepmc.org/articles/PMC12895773)

### Inferences

- **[SIM]** In the fade-only world (later effects = 0.55 × early effects, the ratio implied by our hazard ratios of 2.04 and 1.47 per SD) a plain ridge Cox model scores 0.669 on year-1 pairs and 0.591 on later pairs, against our measured 0.685 and 0.611 / 0.589. In that world the true-coefficient ceiling is the same for every summary, and the best time-varying fit gains +0.0009 (SE 0.0002).
- **[SIM]** I tested the diagnostic described in the next bullet on synthetic data (6 datasets per world, 3 cross-validation seeds each). Gain in out-of-fold C on late pairs from adding a late-specific ridge correction to an honest out-of-fold Cox score, at correction penalties 300 / 1,000 / 3,000: fade only −0.028 / −0.015 / −0.007; mild change (ρ = 0.7) −0.017 / −0.009 / −0.004; strong change with fading (ρ = 0.3) −0.000 / +0.001 / −0.000; other features late with little fading (ρ = 0, k = 0.8) **+0.017 / +0.013 / +0.006** (SE 0.0002 to 0.004). So the check turns positive only when late effects are both different and strong. In the worlds where it stays at or below zero, a late-specific model cannot be learned from about 380 late events, and the small gains in section 1 come from down-weighting late events, not from modelling them.
- **[OWN]** A cheap test tells us which world we are in. Take the patients still at risk at one year after day 99. Fit, with cross-validation, (a) a Cox model with the blend's out-of-fold score as the only column and (b) the same plus a ridge-penalised set of the 60 columns. If (b) does not raise the out-of-fold C on late pairs by a clear margin, effects only fade and no time-varying model can help. Only if (b) wins is the fused two-period model of section 7 worth building.
- **[OWN]** Upper bound for us. Late pairs are 44% of comparable pairs. If a dedicated late model lifted late-pair C by 0.02 with no cost to early pairs, the overall gain would be at most 0.44 × 0.02 ≈ 0.009. A single score has to compromise between early and late, and the late model is fitted on fewer events, so a realistic ceiling is about +0.003 to +0.005 on the Cox member and less on the blend, whose other three members (RMST at 1, 2 and 3 years, AFT trees, pair ranker) already weight time differently.

### Gaps

- No study reports Harrell's C for the same data with and without time-varying coefficients in a penalised linear Cox model. The two benchmarks above compare neural or tree models.
- Austin & Giardiello give no exact Harrell's C values in the text, only the direction.

## 4. Penalty structure: per-group penalties, elastic net against ridge, adaptive ridge, and how to tune

### Takeaway

Block-wise penalties reliably stop a weak block from *hurting* (worth +0.03 to +0.07 C over one shared penalty in published benchmarks), but in no benchmark did a weak block then *add* more than noise to a well-fitted core model. In the one Cox study that brackets our 10 events per column (it has 3.3 and 23), ridge, lasso and elastic net stay within 0.007 C of each other. Tune by cross-validated partial likelihood on pooled out-of-fold linear predictors, not by C.

### Cited Findings

- **[LIT, full text, Table 4]** 18 TCGA cancers (n = 35 to 735), clinical block plus four or five molecular blocks, Uno's C averaged over datasets: clinical-only Cox **0.618**; block forest 0.620; CoxBoost with clinical columns mandatory 0.618; priority-lasso with clinical block first and unpenalised 0.607; priority-lasso 0.591; group ridge (GRridge) 0.587; two-step IPF-lasso 0.578; plain forests 0.562 to 0.567; CoxBoost 0.552; lasso with one penalty **0.546**. Block-aware methods recover 0.03 to 0.07 over a single penalty. No penalised regression beats clinical-only; the block forest is ahead of it by 0.002. — [Herrmann et al. 2020](https://arxiv.org/abs/2003.03621)
- **[LIT, full text]** 14 TCGA datasets, all 31 combinations of five molecular blocks, clinical columns always included and exempt from the penalty (or split first in forests): "the introduction of more data types most often resulted in a decline in performance". For the C-index, the best combinations tended to use few blocks. Forest predictions were reduced to one score by expected mortality. — [Li, Herold, Mansmann & Hornung 2024, BMC Med Inform Decis Mak](https://doi.org/10.1186/s12911-024-02642-9)
- **[LIT, most of full text]** IPF-lasso gives each block its own penalty, chosen by cross-validation over ratios (1, 2^k), k = −3 to 3, with 5-fold CV repeated 10 times. In the simulated "useless omics" setting (100 columns with 20 real effects plus 1,000 pure-noise columns) it "yields a better performance than the standard LASSO", and CV "is able to recognize which modality should be penalized more". Real data: AML, 163 patients, integrated Brier 0.196 against 0.211 for standard lasso and 0.217 for the null model; breast cancer, 283 training patients with 58 events, validation Brier 0.129 against 0.134 (lasso) and 0.136 (null), chosen ratio (1, 32). On a binary outcome it lost to separate models (AUC 0.663 vs 0.712), which the authors call an "unfavorable result". No C-index is reported, and there is no clinical-only comparator. — [Boulesteix et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5435977)
- **[LIT, methods only]** Priority-lasso fits the blocks in a fixed order; "the fitted values from each step enter the next step as an offset", optionally cross-validated to reduce optimism. AML: 447 training and 250 validation patients; with the clinical score first and unpenalised and no cross-validated offsets, no gene-expression column was selected at all. The authors' summary: it "is able to keep pace with Lasso in terms of prediction accuracy". I could not read the validation C values. — [Klau et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6134797)
- **[LIT, most of full text]** Multi-penalty ridge (`multiridge`), four TCGA survival sets (n = 84 to 506): "We generally recommend to use cross-validated (partial) likelihood as the utility criterion"; AUC and C are allowed but are non-smooth and harder to optimise. Ridge-based fits beat elastic net in at least two of four tumour types. C values are only in a figure, and there is no single-penalty against multi-penalty survival comparison. — [van de Wiel, van Nee & Rauschenberger 2021](https://arxiv.org/abs/2005.09301)
- **[LIT, snippet]** `ecpc` and `squeezy` learn group penalties from "co-data" by empirical Bayes and support Cox models. The performance examples I could see are binary outcomes (ecpc beat GRridge, ridge and a forest on cross-validated AUC in one cancer example). No survival C-index was found. — [van Nee et al. 2021](https://arxiv.org/abs/2005.04010); [ecpc package paper](https://arxiv.org/abs/2205.07640)
- **[LIT, full tables]** Ridge against lasso against elastic net with few events, heart disease cohort, 1,731 patients, 209 events, bootstrap-corrected C. Nine columns (23 events per column): full model 0.599, backward elimination 0.586 to 0.596, ridge 0.601, lasso 0.600, elastic net 0.600. Sixty-four columns (3.3 events per column): full 0.601, backward elimination 0.574 to 0.577, ridge 0.607, lasso 0.603, elastic net 0.600. Calibration slopes at 3.3 events per column: full 0.50, ridge 1.16, lasso 0.86, elastic net 0.89. All tuned by 10-fold cross-validated partial likelihood. — [Ojeda et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4996851)
- **[LIT, abstract]** Binary outcomes, low dimension, few events: ridge "performed well, except in scenarios with many noise predictors"; lasso was better with many noise predictors and worse with correlated ones; elastic net "performed well in all scenarios". — [Pavlou et al. 2016, Stat Med](https://pmc.ncbi.nlm.nih.gov/articles/PMC4982098)
- **[LIT, full text]** Four ways to cross-validate a penalised Cox model. Test C at n = 150, p = 50, 30% censoring: 0.610 to 0.614 (weak signal) and 0.749 to 0.751 (strong signal) across methods, so the choice barely matters in low dimension. At n = 400, p = 10,000 the spread is 0.589 to 0.603 and 0.763 to 0.780. The authors recommend computing one partial likelihood from the pooled out-of-fold linear predictors, for "an attractive balance of performance and numerical stability"; the per-fold version breaks down when folds have few events. — [Dai & Breheny 2019](https://arxiv.org/abs/1905.10432)
- **[LIT, docs/snippet]** Software: scikit-survival's `CoxnetSurvivalAnalysis` has a per-column `penalty_factor` (0 = never shrunk) and `CoxPHSurvivalAnalysis` accepts a per-column ridge `alpha` since v0.12; scikit-survival is GPL-3.0, which is not permissive. lifelines (MIT) accepts a per-column `penalizer` array. — [CoxnetSurvivalAnalysis docs](https://scikit-survival.readthedocs.io/en/v0.17.0/api/generated/sksurv.linear_model.CoxnetSurvivalAnalysis.html); [scikit-survival repository](https://github.com/sebp/scikit-survival); [lifelines CoxPHFitter docs](https://lifelines.readthedocs.io/en/latest/fitters/regression/CoxPHFitter.html)

### Inferences

- **[OWN]** The published block-penalty gains are all measured against a model that was drowning in thousands of noise columns. Our core model is not in that state, so the realistic outcome for our 300 sparse columns is "no harm, near-zero gain". The mechanism still matters: with a separate penalty the worst case is the current model (penalty ratio → ∞), which a single shared penalty cannot guarantee.
- **[SIM]** Simulation 2: 60 informative core columns, 300 rare 0/1 columns (prevalence 1% to 15%), all z-scored as in our pipeline, PH world, 1,146 training patients. The sparse block carries a stated share of the core block's signal variance. Core-only ridge is the reference; κ is the ratio of the sparse-block penalty to the core penalty.

| Model (difference in test C to core-only ridge, paired SE) | Sparse block is pure noise | Block adds 15% signal, spread over all 300 columns | Block adds 15% signal, in 15 columns only |
|---|---|---|---|
| **Core-only ridge, 60 columns (reference, absolute C)** | 0.663 | 0.658 | 0.658 |
| All 360 columns, one shared penalty | **−0.047** (0.003) | **−0.033** (0.002) | **−0.039** (0.001) |
| Two penalties, κ fixed at 3 | −0.030 (0.003) | −0.019 (0.002) | −0.021 (0.002) |
| Two penalties, κ fixed at 10 | −0.010 (0.001) | −0.003 (0.001) | −0.003 (0.001) |
| Two penalties, κ fixed at 30 | −0.0020 (0.0005) | +0.0019 (0.0004) | +0.0016 (0.0003) |
| Two penalties, κ fixed at 100 | −0.0002 (0.0001) | +0.0013 (0.0001) | +0.0011 (0.0002) |
| Two penalties, κ chosen by pooled out-of-fold partial likelihood | −0.0005 (0.0003) | +0.0018 (0.0004) | +0.0011 (0.0005) |
| Two penalties, κ chosen by out-of-fold C | −0.0002 (0.0002) | +0.0012 (0.0004) | +0.0010 (0.0005) |
| Priority style: sparse block fitted on top of the out-of-fold core score (offset) | −0.0010 (0.0005) | +0.0017 (0.0004) | +0.0008 (0.0005) |
| Ceiling: what the block would add if its true coefficients were known | 0 | +0.015 | +0.013 |

10 or 11 repetitions per column, 2,400 test patients. κ picked by partial likelihood: 30 in 10 of 11 runs when the block had spread-out signal; 1,000 (the largest on the grid, close to dropping the block) in 6 of 11 runs when it was noise.

- **[SIM]** Reading:
  - The simulation reproduces what we measured: adding the sparse block under the shared penalty costs 0.03 to 0.05 C, even when the block holds real signal.
  - A separate penalty of 30 to 100 times the core penalty removes the damage. It then adds +0.001 to +0.002 when the block truly holds 15% extra signal, and costs 0.0002 to 0.0005 when it holds none.
  - Only about a tenth of the block's true value (+0.013 to +0.015) is recovered at 1,146 patients. A weak block of 300 columns is mostly unlearnable at our size, with any penalty structure.
  - κ below 10 is harmful. If the ratio is fixed instead of tuned, 100 is the safe value.
  - Choosing κ by out-of-fold C did no better than choosing it by partial likelihood (+0.0012 against +0.0018).
  - The priority/offset variant performed like the two-penalty ridge, not better.
- **[SIM] Limits.** Few repetitions. Independent columns. The 15% figure is an assumption; our own tests found no gain from any sparse block, which suggests the real share is smaller or the signal is already carried by the engineered side-effect totals.
- **[OWN]** Elastic net against ridge: the Ojeda numbers bracket our situation (3.3 and 23 events per column; we have about 10) and the three penalties stay within 0.007 C, ridge on top. Our earlier simulation (`05_small_data_survival_models.md`, section 2c) found elastic net ahead by 0.03 only when about 15 columns carry all the signal. Since we already found no gain from stronger shrinkage, I expect 0.000 ± 0.005 from switching, and at most a small diversity benefit from adding an elastic-net fit as a fifth voter.
- **[OWN]** Tuning by C instead of partial likelihood: C is a step function of the coefficients and noisy at our size, and partial likelihood of pooled out-of-fold lp is smooth. Dai & Breheny and van de Wiel point the same way. Our earlier review found tuning on Brier instead of C moved C by −0.009 to +0.009 with no consistent sign (Dening et al.). I expect no gain from changing the criterion.

### Gaps

- **Adaptive or iterated ridge.** Broken adaptive ridge (repeated re-weighted ridge fits that approach best-subset selection) has been extended to Cox models, and one censored-data simulation reports sparser and more accurate models than lasso, SCAD and MCP. I saw only snippets ([search hit 1](https://arxiv.org/abs/1712.00561), [search hit 2](https://link.springer.com/article/10.1007/s10463-021-00794-3); the match of these links to the quoted claims is unverified) and found no C-index comparison against plain ridge at about 10 events per column.
- No published C-index for IPF-lasso, priority-lasso or group ridge on a *low-dimensional clinical core plus a few hundred sparse clinical columns*. All benchmarks are clinical plus omics.
- No survival C-index for ecpc or squeezy.
- Block forests were not examined beyond the Herrmann row (0.620 against 0.618 for clinical-only); they need an R package.

## 5. Variance reduction for the Cox member: bagging, averaging over penalties, g-prior ridge

### Takeaway

Theory says bagging or subsampling a ridge-type estimator is equivalent to using a larger ridge penalty, which we have already tested without gain; I found no study showing a C-index gain from bagging a penalised Cox model at n near 1,000. The 0.038 gap between training and out-of-fold C is the size to expect from fitting 60 coefficients on about 600 events (in my simulation estimation noise alone costs 0.015 to 0.03 of test C), not a sign of a fixable flaw.

### Cited Findings

- **[LIT, abstract/snippet]** For ridge regression ensembles fitted on subsamples, "the explicit ridge regularization is unnecessary when considering optimal bagging": a full ensemble of unpenalised fits at the best subsample size has the same risk as the best single ridge fit. — [Du, Patil & Kuchibhotla, ICML 2023](https://proceedings.mlr.press/v202/du23d.html)
- **[LIT, snippet]** The equivalence holds beyond isotropic features: "subsampling a smaller number of observations has the same effect as adding an appropriately larger level of ridge penalty". — [Patil & Du, NeurIPS 2023](https://arxiv.org/abs/2305.18496)
- **[LIT, snippet]** The winning Prostate Cancer DREAM model was an ensemble of penalised Cox models (ePCR): integrated AUC 0.791 against 0.743 for the reference model, and 0.768 on a further trial. Its members are separately tuned penalised Cox fits (ridge to lasso) averaged with equal weight across *cohorts*, with added interaction terms. The gain cannot be attributed to bagging. — [Guinney et al. 2017, Lancet Oncol](https://pubmed.ncbi.nlm.nih.gov/27864015/); [ePCR package](https://cran.r-project.org/web/packages/ePCR/index.html)
- **[LIT, snippet]** A 2023 paper adds bagging to an ensemble penalised Cox model for absolute cancer risk; the search result gives no C-index or AUC difference. — [China CDC Weekly 2023](https://weekly.chinacdc.cn/en/article/doi/10.46234/ccdcw2023.037)

### Inferences

- **[OWN]** Because bagging ridge ≈ more ridge, and we measured no gain from stronger shrinkage, bagging the Cox member should give 0.000 to +0.001. Bagging helps unstable learners (trees, lasso selection), not a smooth linear fit.
- **[OWN]** A "g-prior" ridge penalises β'X'Xβ instead of β'β. In a linear model that is a uniform rescaling of the unpenalised fit, so the ranking equals that of the unpenalised model; for Cox the same holds approximately. It can therefore only rank as well as an unpenalised Cox model. Our earlier review computed unpenalised Cox at +0.009 (SE 0.007) against elastic-net Cox on ordinary clinical-size data, so the two are within noise there. Expected gain: none.
- **[OWN]** Averaging the lp over a grid of penalties (a poor man's Bayesian average) is a fit at an intermediate effective penalty. Same conclusion.
- **[SIM]** In the PH scenario of simulation 1 (60 columns, 20 real effects, 1,146 patients), the tuned ridge Cox scored 0.674 and the true coefficients 0.689. So about 0.015 C is lost purely to estimating 60 coefficients from about 620 events. No re-weighting of the same data recovers that; only more patients or outside information can. This is consistent with our learning curve still rising at 917 patients.

### Gaps

- No empirical study of bagged or subsampled ridge Cox reporting C at n near 1,000.
- No study of stacking or Bayesian averaging over Cox penalties with a ranking metric; the super-learner result already in our review (Brier 0.196 against 0.196) is the nearest.

## 6. Which of these choices transfers better or worse to a different population (registry-trained, trial-scored)?

### Takeaway

Under non-proportional hazards the coefficients of a plain Cox model, and the value of Harrell's C itself, depend on the follow-up and censoring pattern of the cohort, which differs between registry and trial. Fewer, more heavily shared parameters transfer better; period-specific effects and data-tuned block penalties add parameters that are estimated only on registry patients.

### Cited Findings

- **[LIT, snippet; original not checked]** When the Cox model is misspecified, the limit of its coefficients "is dependent upon the observed censoring distribution and the maximum follow-up time" (attributed to Struthers & Kalbfleisch 1986); Xu & O'Quigley (2000) proposed a censoring-free average effect. — search-result summary only; the result list it drew on included [PMC7079760](https://pmc.ncbi.nlm.nih.gov/articles/PMC7079760)
- **[LIT, full text]** Harrell's C uses weights n(t) = n(0)·S(t-)·G(t-), so its value changes with the censoring curve G; Schemper's and Uno's S/G weights remove G but "explode" in the tail when few patients remain. — [Therneau & Atkinson vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf)
- **[LIT, most of full text]** "The limiting value of Harrell's C-Index depends on the censoring distribution." — [Hartman et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10219847)
- **[LIT, introduction]** Stopping follow-up at a fixed horizon makes a Cox model's predictions up to that horizon robust to non-proportional hazards. — [Putter & van Houwelingen 2022](https://arxiv.org/abs/2103.16252)
- **[LIT, already in our review 07]** Models trained on real-world data and tested on a trial: gradient boosting beat ridge Cox at home (0.721 vs 0.710) and trailed it on the trial (0.660 vs 0.675). US real-world patients (about 136,000) to the OAK lung trial (n = 1,187), overall survival. — [Loureiro et al. 2021](https://www.frontiersin.org/articles/10.3389/frai.2021.625573/full), as tabulated in `C:\Projects\breast_cancer_dectetion\research\literature\07_domain_shift.md` (not re-read today)

### Inferences

- **[OWN]** The trial half is scored with the trial's own censoring pattern. Trials usually have scheduled scans and a data cut-off, so their comparable pairs may be even more concentrated early than the registry's 56%. A score that leans towards early events through S(t) or risk-set weights is the lower-risk choice for the trial half; a score tuned to late registry events is the higher-risk one. A hard cut of follow-up is not the way to get there: it cost 0.004 to 0.018 in the simulation.
- **[OWN]** Time-varying coefficients double the number of free parameters and are estimated from registry follow-up only. If the reason effects fade in the registry is partly registry-specific (irregular assessment dates, treatment switches), the late coefficients will not transfer. Prefer the fused form (common β plus a heavily penalised late deviation) over separate period models, and prefer no time-varying part at all for the trial half.
- **[OWN]** A per-block penalty tuned on registry cross-validation can only say whether the sparse block helps registry patients. Review 07 already notes that adverse-event, co-medication and history detail is recorded more completely in trials. So even a positive registry result for the sparse block should not be carried to the trial half without the shift check described there.

### Gaps

- I found no study that compares the transportability of weighted Cox, time-varying Cox or landmark models across populations with a ranking metric.
- The Struthers & Kalbfleisch statement was read only as a search summary.
- The trial's follow-up and censoring pattern is hidden from us; the direction of the first inference is an assumption about trials in general.

## 7. Ranked list of concrete changes to our model

### Takeaway

Nothing in the Cox family is supported, by literature or by my simulations, as a +0.005 gain on our blend. The list below is ordered by expected value per hour: two cheap diagnostics first, then five small changes to keep only if repeated cross-validation confirms them, then ideas to stop considering.

### Cited Findings

- **[LIT]** The sources behind each expected gain are cited in sections 1 to 6: [Therneau & Atkinson vignette](https://cran.r-project.org/web/packages/survival/vignettes/concordance.pdf) for the weighting identity; [Austin & Giardiello 2026](https://europepmc.org/articles/PMC12895773) and [Beyond Cox Models](https://arxiv.org/abs/2504.17568) for the absence of a Harrell's C gain from non-PH models; [Herrmann et al. 2020](https://arxiv.org/abs/2003.03621), [Li et al. 2024](https://doi.org/10.1186/s12911-024-02642-9) and [Boulesteix et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5435977) for block penalties; [Ojeda et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4996851) for ridge against elastic net; [Dai & Breheny 2019](https://arxiv.org/abs/1905.10432) for the tuning criterion; [Du et al. 2023](https://proceedings.mlr.press/v202/du23d.html) for bagging.

### Inferences

All gains are for the **Cox member's** out-of-fold C, not the blend. "Fade only" is the world our measurements are most consistent with; "late features differ" is the optimistic case.

| # | Change | Expected gain (Cox member) | Where the number comes from | Effort | How sure |
|---|---|---|---|---|---|
| 1 | **Run two diagnostics first.** (a) `late_signal_check`: among patients still at risk one year after day 99, does a late-specific ridge correction beat the blend's out-of-fold score on late pairs? (b) Refit the Cox member with `time_wt="S"` in the existing repeated CV. | None directly. Decides items 2 and 3. | [SIM]: check (a) is positive (+0.006 to +0.017) only when late effects are different and strong; at or below zero otherwise | 1 hour | High that the answer is informative |
| 2 | **Weight each event in the Cox likelihood by the Kaplan-Meier survival just before it** (Peto weights; n(t) weights are the exact Harrell match but did no better). | −0.0014 if hazards are proportional; +0.0008 fade only; +0.002 to +0.003 if late features differ | [LIT] Therneau: Harrell's C is the n(t)-weighted Cox score; S(t) is the "safer" weight. [SIM] section 1 | 3 changed lines; `cox_fit` below | Medium on the sign, low on reaching +0.003 |
| 3 | **Fused two-period Cox** (one coefficient vector plus a heavily penalised late deviation), scored by the risk-set-weighted coefficient vector or by minus RMST at about 3 years. Only if diagnostic (a) or (b) is positive. | 0.000 if proportional; +0.001 fade only; +0.002 to +0.005 if late features differ | [SIM] section 1. [LIT] Putter & van Houwelingen warn that time-varying effects overfit; no published C gain exists | 30 lines; tune change point (9, 12, 15 months) and deviation penalty (3, 10, 30 × core) | Low to medium |
| 4 | **For any member that outputs a curve or several horizons** (the RMST member; a Cox survival curve): score by minus RMST at the longest well-followed horizon (3 years here) or by expected mortality. Do not use cumulative hazard or survival at the end of follow-up, the predicted median, or the 1-year horizon alone. | 0 if effects only fade. If late features differ, the best-to-worst spread between horizons is 0.005 to 0.03 with true coefficients | [SIM] section 2. [LIT] Sonabend 2022 (expected mortality is the robust default); Gandy & Matcham 2022 (fixed-time and median scores picked wrong models) | A configuration test | Medium |
| 5 | **Give the 300 sparse columns their own ridge penalty**, 30 to 100 times the core penalty, ratio chosen by pooled out-of-fold partial likelihood. Registry half only. | −0.0005 if the block is noise; +0.001 to +0.002 if it holds 15% extra signal | [SIM] section 4. [LIT] Herrmann 2020 (best block-aware method 0.620 against 0.618 clinical-only); Li 2024 (more blocks usually lowered C); Boulesteix 2017 | 15 lines; `block_cv` below | High that it does no harm; low that it gains 0.002 |
| 6 | **Elastic-net Cox as a fifth voter** | 0.000 ± 0.005 | [LIT] Ojeda 2016: ridge, lasso and elastic net within 0.007 at 3 to 23 events per column | lifelines `CoxPHFitter(penalizer=…, l1_ratio=…)` (MIT). scikit-survival's `CoxnetSurvivalAnalysis` is faster but GPL-3.0 | Low |

**Not worth building**, with the measured or published reason:

| Idea | Why not |
|---|---|
| Cox with follow-up cut at 1 year, as a replacement | −0.004 to −0.018 in every simulated world; it discards about 60% of events [SIM] |
| Stratified Cox (by de novo status, age group, …) | Drops the stratum effect from the score; the metric compares patients across strata [OWN] |
| Separate early and late models averaged by event counts | −0.001 to −0.003; the fused form with risk-set weights is better in every world [SIM] |
| Cumulative hazard or survival probability at the end of follow-up as the score | −0.007 to −0.024 against the plain lp whenever effects fade or change [SIM] |
| Predicted median as the score | −0.001 to −0.006 in the fading worlds [SIM]; ties among low-risk patients [OWN]; needs extrapolation [LIT, Sonabend] |
| Bagging or subsampling the ridge Cox | Equivalent to a larger ridge penalty [LIT, Du 2023; Patil & Du 2023]; we already tested stronger shrinkage |
| g-prior ridge, averaging over penalties | Same ranking as an unpenalised or intermediate-penalty fit [OWN] |
| Tuning penalties by C instead of partial likelihood | No gain: +0.0012 against +0.0018 in [SIM]; Dai & Breheny 2019 and van de Wiel 2021 recommend partial likelihood |
| Switching to AFT, spline (Royston-Parmar) or pseudo-value models *because* hazards are non-proportional | They "did not result in estimates with improved discrimination" [LIT, Austin & Giardiello 2026]. We already hold an AFT and an RMST member for diversity |

**Acceptance rule** (from `05_small_data_survival_models.md`, section 3e): keep a change to an existing member only at +0.003 or more with at least 80% of CV repeats agreeing. By that rule items 2, 3 and 5 are each more likely to be a tie than a keep.

**Code.** numpy and scipy only; no extra package. Tested today on synthetic data with whole-day times: `cox_fit(..., time_wt="1")` matches scikit-survival's Breslow ridge Cox to 1e-5 on every coefficient. Penalties are on the summed log-likelihood, so our current value of 100 on standardised columns keeps its meaning; the event weights are rescaled to mean 1 for the same reason. `t` and `e` must be numpy float arrays.

```python
import numpy as np
from scipy.optimize import minimize

def _prep(X, t, e):
    o = np.argsort(-t, kind="stable"); ts = t[o]
    return X[o], e[o], np.searchsorted(-ts, -ts, side="right") - 1, o   # last row with the same time (Breslow ties)

def _nll(b, Xs, w, last, off=0.0):
    eta = Xs @ b + off; m = eta.max(); r = np.exp(eta - m)
    S0 = np.cumsum(r)[last]; S1 = np.cumsum(Xs * r[:, None], 0)[last]
    return -(w * (eta - m - np.log(S0))).sum(), -(w[:, None] * (Xs - S1 / S0[:, None])).sum(0)

def km_left(t, e):
    """Kaplan-Meier survival just before each patient's own time."""
    ut, inv = np.unique(t, return_inverse=True); d = np.bincount(inv, weights=e); cnt = np.bincount(inv)
    S = np.cumprod(1 - d / (len(t) - np.r_[0, np.cumsum(cnt)[:-1]])); return np.r_[1.0, S[:-1]][inv]

def cox_fit(X, t, e, pen, time_wt="S", offset=None, stop=None):
    """Ridge Cox. pen: scalar or one penalty per column. time_wt="1": ordinary Cox; "n": each event weighted by its
    risk-set size (what Harrell's C does); "S": by Kaplan-Meier survival just before it (Peto; steadier).
    stop: censor everyone at this time (stopped Cox)."""
    t = np.asarray(t, float).copy(); e = np.asarray(e, float).copy()
    if stop is not None: e[t > stop] = 0.0; t = np.minimum(t, stop)
    Xs, es, last, o = _prep(X, t, e); off = 0.0 if offset is None else np.asarray(offset, float)[o]
    tw = last + 1.0 if time_wt == "n" else km_left(t[o], es) if time_wt == "S" else 1.0
    w = es * tw; w = w / w[es > 0].mean()
    pen = np.broadcast_to(np.asarray(pen, float), (X.shape[1],))
    def f(b):
        v, g = _nll(b, Xs, w, last, off); return v + 0.5 * (pen * b) @ b, g + pen * b
    return minimize(f, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B", options=dict(maxiter=500)).x

def cvpl(t, e, lp):
    """Partial likelihood of pooled out-of-fold linear predictors (higher = better). Use it to pick penalties."""
    _, es, last, o = _prep(lp[:, None], t, e); l = lp[o] - lp.max()
    return (es * (l - np.log(np.cumsum(np.exp(l))[last]))).sum()

def block_cv(Xcore, Xsparse, t, e, lam, kappas=(3, 10, 30, 100, 1e6), seed=0):                       # item 5
    """Out-of-fold partial likelihood for each ratio kappa = sparse-block penalty / core penalty. 1e6 = drop the block."""
    X = np.hstack([Xcore, Xsparse]); p1, p2 = Xcore.shape[1], Xsparse.shape[1]
    folds = np.random.default_rng(seed).permutation(len(t)) % 5; score = {}
    for k in kappas:
        pen = np.r_[np.full(p1, lam), np.full(p2, lam * k)]; lp = np.zeros(len(t))
        for f in range(5):
            tr = folds != f; lp[~tr] = X[~tr] @ cox_fit(X[tr], t[tr], e[tr], pen, time_wt="1")
        score[k] = cvpl(t, e, lp)
    return score

def fused_two_period(X, t, e, lam, lam_d, tau):                                                       # item 3
    """lp = x'b up to tau and x'(b+d) afterwards; ridge lam on b, lam_d (3-30 x lam) on d.
    Returns the single coefficient vector that weights the two periods as Harrell's C does, plus b and d."""
    A = _prep(X, np.minimum(t, tau), e * (t <= tau))[:3]; late = t > tau; B = _prep(X[late], t[late], e[late])[:3]; p = X.shape[1]
    def f(z):
        b, d = z[:p], z[p:]; v1, g1 = _nll(b, *A); v2, g2 = _nll(b + d, *B)
        return v1 + v2 + 0.5 * lam * b @ b + 0.5 * lam_d * d @ d, np.r_[g1 + g2 + lam * b, g2 + lam_d * d]
    z = minimize(f, np.zeros(2 * p), jac=True, method="L-BFGS-B", options=dict(maxiter=500)).x; b, d = z[:p], z[p:]
    n_at = len(t) - np.argsort(np.argsort(t, kind="stable"))            # risk-set size at each patient's time
    W1, W2 = n_at[(e > 0) & (t <= tau)].sum(), n_at[(e > 0) & (t > tau)].sum()
    return b + d * W2 / (W1 + W2), b, d

def neg_rmst_two_period(X, t, e, b, d, tau, Xnew, hor, grid=120):                                     # items 3 and 4
    """Minus restricted mean survival time up to `hor` under the two-period model (higher = riskier)."""
    def base(Xs, ts, es, beta):                                   # Breslow baseline hazard jumps at the event times
        Xo, eo, last, o = _prep(Xs, ts, es); S0 = np.cumsum(np.exp(Xo @ beta))[last]; ev = eo > 0
        return ts[o][ev], 1.0 / S0[ev]
    t1, h1 = base(X, np.minimum(t, tau), e * (t <= tau), b); late = t > tau; t2, h2 = base(X[late], t[late], e[late], b + d)
    g = np.linspace(0, hor, grid + 1); A1 = np.array([h1[t1 <= u].sum() for u in g]); A2 = np.array([h2[t2 <= u].sum() for u in g])
    S = np.exp(-(np.outer(np.exp(Xnew @ b), A1) + np.outer(np.exp(Xnew @ (b + d)), A2)))
    return -(getattr(np, "trapezoid", None) or np.trapz)(S, g, axis=1)

def late_signal_check(X, t, e, blend_oof, tau, lam, cindex, seeds=range(10)):                          # item 1a
    """Among patients still at risk at tau: out-of-fold C for (a) the blend score alone and (b) the blend score
    plus a ridge correction fitted on late events only. If (b) is not clearly above (a), effects only fade."""
    late = t > tau; Xl, tl, el = X[late], t[late], e[late]; s = blend_oof[late]; s = (s - s.mean()) / s.std(); out = []
    for sd in seeds:
        folds = np.random.default_rng(sd).permutation(late.sum()) % 5; lp = np.zeros(late.sum())
        for f in range(5):
            tr = folds != f; a = cox_fit(s[tr, None], tl[tr], el[tr], 0.0, time_wt="1")[0]
            lp[~tr] = a * s[~tr] + Xl[~tr] @ cox_fit(Xl[tr], tl[tr], el[tr], lam, time_wt="1", offset=a * s[tr])
        out.append((cindex(tl, el, s), cindex(tl, el, lp)))
    return np.mean(out, 0)
```

Usage: item 2 is `beta = cox_fit(X, t, e, 100.0, time_wt="S")`. Item 3 is `beta_h, b, d = fused_two_period(X, t, e, 100.0, 1000.0, tau=365.0)`, then score `X_new @ beta_h` or `neg_rmst_two_period(X, t, e, b, d, 365.0, X_new, hor=3 * 365.0)`. For item 1a pass the blend's out-of-fold score, `tau=365.0`, `lam` of 1,000 to 3,000 and our own C-index function; times are days after day 99. In `late_signal_check` the `blend_oof` score must come from models that never saw the patient.

### Gaps

- Every expected gain for items 2 to 5 comes from my simulations, which assume a two-period hazard, independent features and a known share of signal in the sparse block. Real gains can be smaller.
- The gains are stated for the Cox member alone. Its rank correlation with the pair ranker is 0.95 and the blend has four members, so expect roughly a quarter to a half of any Cox-member gain to reach the blend.
- None of this addresses the largest measured weak spots that are not about time: de novo patients (0.614), patients without a treatment-history record (0.609) and the youngest age groups (0.604). Those need features or outside information, not a different Cox likelihood.
