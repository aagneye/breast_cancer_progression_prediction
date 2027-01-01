# Invariance, robust training and missingness shift: what can make a small survival ranker hold up on trial patients with no trial labels

Written 1 Jan 2027. This note goes beyond `research/literature/07_domain_shift.md` (called "the prior note" below). It does not repeat that note's tables; where a finding is carried over, it says so.

**The question.** A ranking model is trained on about 1,150 registry patients (606 events, 60 to 340 columns with many gaps) and scored by Harrell's C-index, half on trial patients. Which training-side methods have evidence that they raise *discrimination* (C-index or AUC) in an unseen population at this sample size, and how can each be tested with registry data only?

**Short answer.** I found no method in this family with verified evidence of a gain in external C-index over a penalised all-feature baseline at a sample size near 1,000. Several have verified evidence of a *loss*. The two places where the literature points to something concrete and untested by the team are both about the missing-data shift: how sparsely observed columns are scaled and shrunk, and how the registry gaps are imputed when the target is complete.

**How each claim is marked**

| Mark | Meaning |
|---|---|
| **[V-text]** | I read the paper's own text or tables directly in this session (PDF converted to text). |
| **[V]** | I read the source page in this session through a page-reading tool that returns a summary and extracted numbers. Numbers come from that extraction. Where the page was long, only the first part was read, and I say so. |
| **[A]** | Abstract page only. |
| **[U]** | Unverified: a search-engine summary, a description in another paper, or my memory of the paper. |
| **[prior note]** | Carried from `07_domain_shift.md`, with the status recorded there. |

**Terms**

- **Environment**: a subgroup of registry patients defined from documented columns (de novo or recurrent disease, age band, ECOG 0 or higher, prior drugs or none, a trial-like subset). The team has seven.
- **Internal-external cross-validation (IECV)**: hold out one whole environment, train on the rest, score the held-out one, and repeat for each environment.
- **Linear predictor (LP)**: the model's risk score before any transformation, the sum of coefficient times feature.
- **Case-mix**: how spread out the patients are on the prognostic features. A narrower case-mix gives a lower C-index even for a perfect model.
- **DRO** (distributionally robust optimisation): training to do well on the worst subgroup or worst nearby distribution, not on the average.

---

## 1. Invariance-based feature selection (ICP, stabilised regression, anchor regression, IRM, stable learning)

### Takeaway
Survival versions exist (an invariant-causal-prediction package for Cox models, a reweighted "Stable Cox", anchor regression for censored outcomes), but none has verified evidence of a higher external C-index at n near 1,000 on clinical tabular data. The largest tabular benchmark found that feature sets chosen for invariance never beat using all features out of domain. At this sample size the invariance tests cannot separate an unstable effect from noise, so these methods act as aggressive feature deletion.

### Cited Findings

**Invariant causal prediction (ICP) and its Cox version**

- ICP (Peters, Bühlmann, Meinshausen 2016) selects the feature sets whose relationship with the outcome does not differ between environments, and returns their intersection. It is built for causal discovery, not prediction. **[U]** (search summary of the paper) — [arXiv 1501.01332](https://arxiv.org/abs/1501.01332)
- Kook et al. extend ICP to Cox and other transformation models with censoring (R package `tramicp`). The invariance test uses score residuals (which extend to censored responses) or a Wald test on environment terms. The procedure computes a p-value for every subset of predictors. **[V]** (first 200,000 characters of the HTML) — [arXiv 2309.12833](https://arxiv.org/abs/2309.12833)
- Their survival case study (SUPPORT2, 9,105 critically ill adults, environment = number of comorbidities) returns only two features, cancer and age. Under added informative censoring the output becomes the empty set. Simulations use n = 100 to 3,000 and report that power rises with n. **The paper reports no out-of-sample prediction result.** **[V]** — [arXiv 2309.12833](https://arxiv.org/abs/2309.12833)
- A second R package, `ICPSurv`, exists. **[U]** (package listing only) — [rdrr.io](https://rdrr.io/github/Laksafoss/ICPSurv)
- In a benchmark of 16 tabular tasks (seven of them health tasks), ICP and two other causal discovery methods "rarely returned any causal parents", and when they did, those features were outperformed by a hand-picked causal set. **[V]** (first 100,000 characters) — [Nastl and Hardt, arXiv 2402.09891](https://arxiv.org/abs/2402.09891)

**Stabilised regression**

- Pfister et al. average over regressions on feature subsets that pass both a stability test across environments and a predictiveness cut-off. The theory says a regression on the "stable blanket" is the best predictor *among those that generalise to all environments*. **[V-text]** — [arXiv 1911.01850](https://arxiv.org/abs/1911.01850)
- Their low-dimensional simulation is close to our sample size but far from our setting: 11 variables, 5 training environments of 250 observations each, with test environments shifted up to ten times more strongly than training ones (mean shifts drawn from (-10, 10) against (-1, 1)). Stabilised regression beat ordinary least squares only in the 458 of 1,000 repetitions where an unstable predictor was present; in the other 542 all methods performed alike. Results are shown as a figure of squared error, with no C-index or AUC. **[V-text]** — [arXiv 1911.01850](https://arxiv.org/abs/1911.01850)
- The real application is a gene-function study (n = 315, 3,939 proteins), used for hypothesis generation, not prediction. **[V-text]** — [arXiv 1911.01850](https://arxiv.org/abs/1911.01850)

**Anchor regression**

- In the same simulation, anchor regression "does not generalize" when test shifts are stronger than those seen in training. **[V-text]** — [arXiv 1911.01850](https://arxiv.org/abs/1911.01850)
- Distributional anchor regression (Kook, Sick, Bühlmann) extends anchor regression to censored responses. The abstract reports one example application and simulations showing "the extent to which" out-of-distribution generalisation is possible; no discrimination results are given there. **[A]** — [arXiv 2101.08224](https://arxiv.org/abs/2101.08224)

**Invariant risk minimisation (IRM) and relatives**

- Rosenfeld et al. give the first formal analysis: in the linear case the IRM solution succeeds or "more often" fails to recover the invariant predictor, and in the non-linear case IRM "can fail catastrophically" unless test data resemble training data. They conclude IRM and its variants "fundamentally do not improve over" ordinary training in that setting. **[A]** — [arXiv 2010.05761](https://arxiv.org/abs/2010.05761)
- Further theory papers reach similar conclusions: IRM can fail to capture natural invariances on very simple problems (Kamath et al.), and under covariate shift IRM and ordinary training reach the same solution with similar finite-sample behaviour (Ahuja et al.). **[U]** (search summaries) — [arXiv 2101.01134](https://arxiv.org/abs/2101.01134), [arXiv 2010.16412](https://arxiv.org/abs/2010.16412)
- In the 16-task tabular benchmark, IRM, REx, IB-IRM, CausIRL and AND-Mask did not improve on standard models using hand-picked causal features in any of the 8 tasks with enough domains. **[V]** — [arXiv 2402.09891](https://arxiv.org/abs/2402.09891)
- On survival models moved between oncology cohorts (source n = 1,060), IRM and a related method scored 0.345 and 0.364, far below a plain Cox model at 0.695. **[prior note, full text read]** — [Pfisterer 2022](https://proceedings.mlr.press/v174/pfisterer22a.html)
- Across four intensive-care databases (334,812 stays), AUROC fell by up to 0.200 at a new hospital. Training on several hospitals reduced the drop. Dedicated generalisation methods "did not noticeably improve" performance. **[A]** — [Rockenschaub 2023, arXiv 2303.15354](https://arxiv.org/abs/2303.15354)

**Do invariant or "causal" feature subsets predict better out of domain?**

- No, in the largest test found. Across all 16 tasks, models using all features had better in-domain *and* out-of-domain accuracy than models restricted to causal features. Causal-feature models often predicted little more than the majority class (7 of 16 tasks), and their drop under shift was often larger, not smaller. Adding "anti-causal" features improved out-of-domain accuracy in all 5 tasks where they were defined. **[V]** — [arXiv 2402.09891](https://arxiv.org/abs/2402.09891)

**Stable learning by sample reweighting**

- Xu et al. (ICML 2022) show that independence-driven reweighting acts as a *feature selection* process: under "ideal conditions" it identifies a minimal stable variable set. The analysis is asymptotic. **[A]** — [arXiv 2111.02355](https://arxiv.org/abs/2111.02355)
- "Stable Cox" (Fan et al., Nature Machine Intelligence 2024) trains reweighting and a weighted Cox model together. The abstract claims good generalisation on simulated data and on real omics and clinical data, including independent test cohorts. Its code runs breast and lung clinical cohorts and three omics cohorts against a plain Cox baseline. **I could not read the paper's numbers** (the publisher page needs a login), so the size of any gain on clinical data is unknown to me. **[U]** for the paper — [DOI 10.1038/s42256-024-00932-5](https://doi.org/10.1038/s42256-024-00932-5); **[V]** for the code listing — [github.com/googlebaba/StableCox](https://github.com/googlebaba/StableCox)
- An earlier method from the same line, DGBCox, was tested on breast cancer but on *gene expression*: trained on METABRIC, tested on 12 other cohorts (13 datasets, 5,668 patients), average C-index 0.662. Baseline values appear only in a figure. **[V]** (first 100,000 characters) — [bioRxiv 2021.09.13.460002](https://www.biorxiv.org/content/10.1101/2021.09.13.460002.full)

### Inferences

- **These methods answer a different question from ours.** They protect against a feature whose *relationship with the outcome* flips or vanishes in the target. They pay for that protection by discarding features whose relationship is merely estimated imprecisely. The prior note's simulation showed the same cost from the other direction: dropping every feature that differed between studies lost 0.014 to 0.037.
- **The tests have no power here.** For a standardised feature in a Cox model, the standard error of its log hazard ratio is roughly 1 divided by the square root of the number of events (a standard approximation, ignoring correlation with other features, which makes things worse). With 606 events split evenly over two environments, the standard error of the *difference* in effect is about 0.08. A difference must then be about 0.23 log-hazard units per standard deviation to be found 80% of the time at the 5% level, about 0.34 after correcting for 60 features, and about 0.38 for 340 features. For a 15%/85% split (a trial-like subset against the rest) the figures are about 0.32 and 0.48. Real prognostic effects here are of that same size. So only a sign flip in a strong predictor is detectable. *This is my arithmetic, not a sourced result.*
- **With few, overlapping environments from one registry, "unstable" mostly means "noisy".** The stabilised-regression simulation needed interventions ten times stronger in test than in training to show a gain. Our environments are mild re-cuts of one population.
- The one survival-specific, peer-reviewed positive claim (Stable Cox) is worth one cheap test because it exists, not because the evidence I could verify supports a gain.

### Gaps

- I could not read the Stable Cox paper's tables, so I cannot say whether its clinical-cohort gain is 0.005 or 0.05, or what the baseline was (an unpenalised Cox baseline would overstate it).
- I found no registry-to-trial or multi-hospital study in which selecting features by stability of effect raised external C-index over a ridge-penalised model using all features.
- The exact condition in Rosenfeld et al. on the number of environments needed relative to the number of spurious features is not in the abstract; I did not read the full text.
- I did not find power figures for the Cox ICP test at n = 1,000 (the paper gives them only in a figure).

---

## 2. Effect-heterogeneity screening and internal-external cross-validation

### Takeaway
The clinical prediction literature treats IECV as the right way to *measure* and *compare* modelling strategies across settings, and there is one formal method that selects predictors by it. That method's own examples show the risk clearly: selecting for low heterogeneity alone lowered the C-statistic from 0.62 to 0.58. There is no verified example where shrinking or dropping heterogeneous predictor effects raised held-out discrimination over a standard penalised model.

### Cited Findings

- De Jong et al. (Statistics in Medicine 2021) propose stepwise predictor selection inside IECV. The criterion is a weighted sum: lambda times the meta-analytic mean of held-out-cluster error, plus (1 minus lambda) times the between-cluster heterogeneity (tau). Lambda = 1 optimises the mean only; lambda = 0 the heterogeneity only. Implemented in the R package `metamisc`. **[V]** (first 100,000 characters) — [PMC8252590](https://pmc.ncbi.nlm.nih.gov/articles/PMC8252590/)
- Atrial fibrillation example (20 cohorts, N = 10,873). Held-out C-statistic by criterion: mean-only 0.62 (95% CI 0.58 to 0.65; prediction interval 0.46 to 0.75); equal weighting 0.62; **heterogeneity-only 0.58** (0.56 to 0.60; prediction interval 0.51 to 0.65). Stability was bought with discrimination. No comparison with conventional selection is reported for this example. **[V]** — [PMC8252590](https://pmc.ncbi.nlm.nih.gov/articles/PMC8252590/)
- Deep vein thrombosis example (11 studies, N = 10,014). Held-out C-statistic rose from 0.68 for a predefined model without selection to about 0.81 for every IECV criterion. The comparator is a fixed smaller model, not conventional selection, so this shows that adding predictors helped, not that heterogeneity-aware selection did. Heterogeneity of the calibration slope fell, while heterogeneity of calibration-in-the-large rose. **[V]** — [PMC8252590](https://pmc.ncbi.nlm.nih.gov/articles/PMC8252590/)
- The authors' own limits: the method's impact is small when few predictors relate to heterogeneity; gains in one measure can cost another; it "is only likely to lead to stable estimates" in large data sets; selection itself can overfit; intercept updating is still needed. **[V]** — [PMC8252590](https://pmc.ncbi.nlm.nih.gov/articles/PMC8252590/)
- Steyerberg, Nieboer, Debray and van Houwelingen (Statistics in Medicine 2019) set out methods to assess heterogeneity in predictor effects and predictions across studies, illustrated on 15 traumatic brain injury studies (n = 11,022). They state that meta-analysis needs a reasonable degree of similarity between studies. **[A]** — [DOI 10.1002/sim.8296](https://doi.org/10.1002/sim.8296)
- Takada et al. 2021: holding out one general practice at a time (225 practices), the simplest Cox model ranked about as well as complex ones, and added complexity increased variation between practices. **[prior note, abstract only]** — [DOI 10.1016/j.jclinepi.2021.03.025](https://doi.org/10.1016/j.jclinepi.2021.03.025)
- Guan, Parmigiani and Patil show analytically (ridge regression) that *merging* all studies into one training set beats *ensembling* per-study models when predictor-outcome relationships are similar across studies, and that there is a transition point in between-study heterogeneity beyond which ensembling wins. **[A]** — [arXiv 1905.07382](https://arxiv.org/abs/1905.07382)
- Reps et al. 2022 trained one model per healthcare database (five databases) and combined them. Simple fusion ensembles generally outperformed single-database models on an unseen database for discrimination; calibration stayed poor; stacking did poorly when labels in the unseen database were limited. **[U]** (as described in the scoping review below, which I read, and a search summary; AUROC values not seen) — [DOI 10.1186/s12911-022-01879-6](https://doi.org/10.1186/s12911-022-01879-6)
- A scoping review of methods for building transportable clinical prediction models (1,761 records screened, 172 read in full, 18 included) concludes that it is rare for a model to be developed with such methods, and calls for comparisons of the methods on simulated and real data, meaning these comparisons mostly do not exist yet. On regularisation it notes there is "no guarantee" that shrunken coefficients improve performance in a target population. **[V-text]** — [Ploddi et al., arXiv 2412.04275](https://arxiv.org/abs/2412.04275)

### Inferences

- **Use IECV to judge strategies, and weight the mean, not the heterogeneity.** The atrial fibrillation example is direct evidence that optimising for sameness across environments costs discrimination. If the team builds a single selection number, de Jong's lambda should be at or near 1, with heterogeneity reported beside it and used as a veto.
- **"Shrink, don't drop."** Given the power arithmetic in section 1, an interaction test will flag mostly noise. The defensible use is to raise the ridge penalty on a feature in proportion to the *evidence* that its effect varies, so a noisy flag costs little.
- **Merging beats ensembling here.** Our environments come from one registry with low true heterogeneity and small size, which is the side of Guan's transition point where pooling wins. Per-environment models, maximin aggregation and similar schemes would trade a small bias for a large variance.
- **What registry environments cannot show.** Every environment shares the registry's recording habits. IECV over them tests robustness to a change of patient mix, not to a change in how data are recorded. The team's own record says the same from experience: registry folds could not rank trial models (project memory note of 29 Dec 2026; I did not re-open the report).

### Gaps

- I could not read Steyerberg 2019 beyond the abstract (publisher and archive pages blocked automated reading). My recollection is that heterogeneity in predictor effects was small next to heterogeneity in baseline risk in that case study, which would support the view that predictor effects transport better than absolute risk. Treat that as **unverified**.
- No study found that compares "drop or shrink heterogeneous predictors" against plain ridge on held-out discrimination at n near 1,000.
- AUROC values in Reps 2022 were not retrieved.

---

## 3. Distributionally robust optimisation for survival

### Takeaway
Worst-group training for Cox models exists in several forms. In the one paper whose tables I read in full, it lowered overall concordance on all three datasets. Newer papers claim better worst-group performance and only "competitive" overall performance. I found no evidence that it raises *average* C-index in an external population.

### Cited Findings

- Hu and Chen (JMLR 2024) apply DRO to Cox models. The Cox loss couples patients through risk sets, so they use sample splitting, and also derive an exact DRO Cox. All evaluation is on a random 80/20 split of the same dataset; there is no external test. **[V-text]** — [arXiv 2409.10538](https://arxiv.org/abs/2409.10538)
- Test-set time-dependent concordance, plain Cox against DRO Cox (heuristic / split / exact), mean of 10 repeats. **[V-text]** — [arXiv 2409.10538](https://arxiv.org/abs/2409.10538)

| Dataset (n) | Cox | DRO Cox | DRO Cox (split) | Exact DRO Cox |
|---|---|---|---|---|
| FLC (7,874) | 0.8032 | 0.7959 | 0.7964 | 0.7821 |
| SUPPORT (9,105) | 0.6025 | 0.5734 | 0.5701 | 0.5884 |
| SEER breast (28,018) | 0.7025 | 0.6927 | 0.6872 | 0.6833 |

- Their tuning rule accepted up to a 5% loss in validation concordance in exchange for fairness, and they describe "a tradeoff between accuracy and fairness". The unpenalised Cox model "often" had among the highest accuracy scores. **[V-text]** — [arXiv 2409.10538](https://arxiv.org/abs/2409.10538)
- Jin, Wise and Paschalidis derive a Wasserstein DRO Cox model whose tractable form is a Cox-type loss with a norm penalty on the coefficients. On a cohort of 8,739 with artificially added outliers it beat ridge Cox by about 0.005 to 0.007 in C-index (for example 0.5675 against 0.5622), with no confidence intervals or tests. Covariate-shift results on a 500-patient dataset appear only as a figure. The introduction's claim of gains "by more than 5%" is not supported by those tables. **[V]** — [arXiv 2506.01348](https://arxiv.org/abs/2506.01348)
- Kim, Jo and Chae (October 2026) propose DRO for survival under hidden subgroup shift plus outliers, keeping the risk-set structure of the Cox loss. The abstract claims substantially better *worst-group* performance and overall performance that is "competitive and sometimes" better. **[A]** — [arXiv 2610.02868](https://arxiv.org/abs/2610.02868)
- Wang, Bühlmann and Guo define a robust model for several labelled sources plus unlabelled target data; it is a weighted average of the per-source outcome models, chosen to maximise worst-case explained variance. **[A]** — [arXiv 2309.02211](https://arxiv.org/abs/2309.02211)
- Maximin effects (Meinshausen and Bühlmann, Annals of Statistics 2015) seek one linear model that predicts well across all data regimes. **[A]** — [arXiv 1406.0596](https://arxiv.org/abs/1406.0596)
- Benchmarks already in the prior note: on five oncology shifts, robust methods chosen by validation data lost 0.02 to 0.05 against the hindsight choice; on 172 tabular shifts robust methods did no better than plain ones. **[prior note]** — [Pfisterer 2022](https://proceedings.mlr.press/v174/pfisterer22a.html), [WhyShift](https://arxiv.org/abs/2307.05284)

### Inferences

- **Worst-group training helps the worst group and costs the average.** The Hu and Chen tables show a drop of 0.007 to 0.03 in overall concordance at sample sizes 7 to 24 times ours. At 1,150 patients the extra variance of optimising on the hardest fraction would be larger.
- **A Wasserstein DRO Cox is close to what the team already has.** Its tractable form is a norm-penalised Cox model. Ridge Cox is a member of that family, which may be part of why ridge transports well.
- **Our metric is an average, not a worst case.** The trial half is scored as one pooled C-index. DRO optimises a different target.
- Group DRO would only be attractive if one environment were both clearly harder and clearly more trial-like. Even then the cheaper equivalent is to check that the pooled model does not collapse in that environment, which the team's seven-group test already does.

### Gaps

- The Kim et al. (2026) numbers were not read; I do not know the size of the overall-performance cost or gain.
- No DRO survival paper found that evaluates on a truly external cohort, and none at n near 1,000 with 60 or more features.
- The formal definition of the maximin effect was not on the abstract page. My recollection, **unverified**, is that it maximises the minimum explained variance across groups and sets to zero any coefficient whose sign differs between groups.

---

## 4. Importance weighting when unlabelled target features are available

### Takeaway
Theory says weighting helps only a misspecified model and otherwise just adds variance. For a ranking metric under proportional hazards there is a sharper statement: the true risk score is the best ranker inside every subpopulation, so no reweighting can improve a correctly specified model. I found no evidence specific to C-index or AUC that weighting helps a low-capacity model at this sample size.

### Cited Findings

- Gogolashvili et al. review and extend the theory: importance weighting is needed when a parametric model is misspecified; it may be unnecessary when a non-parametric model is well specified; it is needed again when a non-parametric model is misspecified. **[A]** — [arXiv 2303.04020](https://arxiv.org/abs/2303.04020)
- Ge et al.: for a well-specified model, unweighted maximum likelihood needs no bounded density ratio and is provably more sample-efficient than the weighted version. **[prior note, abstract]** — [arXiv 2311.15961](https://arxiv.org/abs/2311.15961)
- Patil, Du and Tibshirani: for ridge regression under covariate shift or a shift in the regression function, the best penalty depends on how the train and test covariance and signal align, and differs markedly from the in-distribution optimum (it can even be negative). **[A]** — [arXiv 2404.01233](https://arxiv.org/abs/2404.01233)
- The scoping review lists density-ratio weighting (Gao 2021, Steingrimsson 2022, Dockès 2021) as the main way to tailor a clinical model to a named target, and notes the assumptions: same outcome mechanism given covariates, and overlap between populations. **[V-text]** — [arXiv 2412.04275](https://arxiv.org/abs/2412.04275)
- The only AUC-specific work found concerns a different problem (learning from positive and unlabelled data); its authors state that importance weighting reduces test risk but does not by itself maximise AUC. **[U]** (search summary) — [Kumagai et al., ICML 2025](https://proceedings.mlr.press/v267/kumagai25a.html)
- The prior note's simulation: weights fitted on 346 target patients cut the effective sample from 1,146 to about 290; full weighting cost 0.003 to 0.018 in C-index; softened weights ranged from -0.003 to +0.008. **[prior note, synthetic data]**

### Inferences

- **Why weighting cannot help a correct ranking model.** Under proportional hazards with a shared baseline hazard, for any two patients the one with the higher true linear predictor fails first with probability above one half, whatever the values involved. Ranking by the true linear predictor is therefore optimal pair by pair, and so optimal in every subpopulation defined by covariates. Weighting changes which patients the fit listens to; it cannot beat that optimum. It can only help if the linear form is wrong in a way that matters in the target region, and it always costs effective sample size. *This is a standard property of the model, written out by me; I did not find a paper stating it for C-index under covariate shift.*
- **The useful test is for misspecification, not for shift.** Before any weighting, test whether effects differ in the trial-like region (feature by trial-like interaction). Section 1 shows that test is weak at this sample size, so the default answer is "no detectable misspecification, do not weight".
- **The Patil result points to a better use of target covariates than weighting patients:** adjust *how strongly each coefficient is shrunk* according to how much that feature varies in the target. Section 6 turns this into a concrete recipe for sparsely observed columns.
- The team's one experiment that adapted to unlabelled target patients found no gain, which matches the theory.

### Gaps

- No paper found that derives or tests importance weighting for Harrell's C or AUC under pure covariate shift with a low-capacity scorer.
- The Kumagai paper was not read.

---

## 5. Range restriction: a target population that is narrower on strong predictors

### Takeaway
A narrower case-mix lowers the C-index of even a perfect model, and the size of that effect is well documented. But the literature offers ways to *measure* discrimination within a restricted group, not ways to *train* for it. Under a correct model the same risk score is optimal in the restricted group, so re-weighting toward secondary predictors is justified only by evidence that effects differ there.

### Cited Findings

- Nieboer et al. (PLoS ONE 2016): the C-statistic in external data depends on the correctness of the coefficients *and* on case-mix heterogeneity, measured by the standard deviation of the linear predictor. In simulation with identical predictor effects but a narrower validation population (standard deviation of the linear predictor 3.22 falling to 2.42, a ratio of 0.75) the C-statistic fell from 0.92 to 0.88. **[V]** — [DOI 10.1371/journal.pone.0148820](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0148820)
- The opposite case hides a real problem: a *wider* validation population with *weaker* predictor effects gave the same C-statistic as development (0.92 and 0.92), while the benchmark for correct coefficients was 0.96. **[V]** — same source
- They describe two benchmarks: a permutation test, and the "model-based concordance", the C-statistic expected in the validation case-mix if the model were exactly right. It is computed from the validation patients' predictions without their outcomes. In 14 external validations of a brain-injury model (development C 0.71) the external C ranged from 0.64 to 0.85; in three studies the drop was attributed mainly to a narrower case-mix and in eight to incorrect coefficients. **[V]** — same source
- White and Rapsomaniki (Biometrical Journal 2015) define a covariate-adjusted C-index that compares only pairs of patients who match on an adjustment covariate. In 82 cardiovascular cohorts, the unadjusted C-index tracked each study's spread of age; the age-adjusted one did not. Adjusting for age lowered the C-index by up to 0.21 in 77 of 82 studies. They recommend adjusting for design variables whenever discrimination is compared between populations. **[V]** — [PMC4666552](https://pmc.ncbi.nlm.nih.gov/articles/PMC4666552/)
- Madjar and Rahnenführer propose a penalised Cox model with a weighted partial likelihood for predicting in one subgroup: all patients are used, and those more likely to belong to the subgroup of interest get more weight. The abstract reports better prediction and variable selection than "standard approaches" in simulations and lung cancer cohorts with high-dimensional molecular data. **[A]** — [arXiv 2003.08965](https://arxiv.org/abs/2003.08965)
- From the prior note: in real-world-to-trial validation (Loureiro 2021), every model lost 0.034 to 0.061 in C-index on the trial, and the simplest lost least. **[prior note, tables read]** — [Loureiro 2021](https://www.frontiersin.org/articles/10.3389/frai.2021.625573/full)

### Inferences

- **Which features drive the ranking inside the trial.** A feature's contribution to the ranking is its coefficient squared times its variance *in the target*. Features that are nearly constant in the trial (ECOG above 1, for example) drop out. The ranking then rests on the secondary predictors, and on how precisely their coefficients were estimated.
- **Should the model be re-weighted toward secondary predictors? Not by default.** By the pairwise argument in section 4, if the model is right the full-population coefficients are also the best within the restricted group, and they are estimated with the most data. Re-fitting on, or weighting toward, the trial-like subset swaps a possible bias for a certain loss of precision. It is justified only if the secondary predictors' effects are shown to differ within the trial-like subset.
- **What should change is the yardstick.** A registry C-index credits the model for separating ECOG 0 from ECOG 2, which is worth little in the trial. A within-stratum C-index (pairs compared only when they share ECOG class and pretreatment status) measures what the trial will reward. Two variants of a model can tie on the ordinary C-index and differ on this one.
- **Rough size of the case-mix effect at our level.** Under proportional hazards with a roughly normal linear predictor, C is about 0.5 plus 0.28 times the standard deviation of the true linear predictor (a small-effect approximation I derived, not from a source). A 25% narrower spread would then lower a C of 0.65 to about 0.61 with no fault in the model. The team's own reading that the trial half scores *higher* than the registry half (project memory note of 29 Dec 2026) therefore suggests the trial data carry more usable signal per patient, which fits the cleaner recording, and that range restriction is not the dominant effect.

### Gaps

- I found no paper on *training* a survival model to maximise discrimination within a covariate-restricted subpopulation using only data from the wider one, apart from the subgroup-weighting idea above, which I read only as an abstract and which targets high-dimensional molecular data.
- The formula for the model-based concordance (van Klaveren et al. 2016, Statistics in Medicine) was not retrieved; the Nieboer text describes it but is ambiguous in one sentence about whether validation outcomes are used.
- Search summaries mentioned a 2019 study in which eight kidney cancer prognostic models lost discrimination when validated on prospective trial data, and a trial-emulation study attributing the gap between trial and real-world survival to prognostic risk more than to eligibility rules ([news summary](https://www.news-medical.net/news/20250110/Machine-learning-reveals-why-cancer-trials-fall-short-in-real-world-patients.aspx)). I did not read either paper and could not pin the first to a URL. **[U]**

---

## 6. Missingness shift: many informative gaps in training, nearly complete data in the target

### Takeaway
This is where the literature is most useful for us. Three points are well supported: models that are *given the missingness pattern* are the least robust when the pattern changes; when the target is complete, the right goal is the complete-data model, and imputing the development data with the outcome included is the recommended way to estimate it; and masking-style augmentation protects against *more* gaps at test time, which is the opposite of our shift. A fourth point is my inference from the theory: columns that are sparse in the registry but complete in the trial gain influence in the trial while their coefficients are the noisiest, so how they are scaled and shrunk matters.

### Cited Findings

**Theory and robustness comparisons**

- Rockenschaub et al. (2024) define missingness shift formally. If missingness in both source and target depends only on observed data ("ignorable shift"), the best predictor for each missingness pattern is unchanged. If target missingness depends on the outcome differently from the source, it can change. Even when the best predictors are equal, performance can differ because the patterns occur with different frequencies. **[V]** (first 100,000 characters) — [arXiv 2406.16484](https://arxiv.org/abs/2406.16484)
- In their experiments (100,000 training rows, 50 features, source 50% missing, target 25% or 0%), the method given the missingness mask (imputation plus mask) was generally a little less robust than multiple imputation, particularly poor when missingness depended on the unseen value, and the least robust on their semi-real dataset. When missingness depended on the outcome, mask-using methods beat the complete-data predictor without shift but were often worse than predicting the mean under shift. One neural method built around the mask fell below a mean model on complete target data. **[V]** — same source
- Their discussion: unbiased multiple imputation was most beneficial when missingness was extremely informative, "because it avoided learning a signal that disappeared" in the target. If the target is fully observed and source missingness depends on the outcome, imputing conditional on the outcome gives an unbiased estimate of the target's best predictor. They present this as a strategy, not a tested recommendation. Complete-case analysis is unbiased when missingness depends only on covariates. **[V]** — same source
- Zhou et al. 2023: if missingness flags are recorded, missingness shift is a form of covariate shift; their proposed corrections did not help on real hospital data. **[prior note, partly read]** — [arXiv 2211.02093](https://arxiv.org/abs/2211.02093)

**Clinical prediction guidance**

- Sisk et al. (simulation study): if complete data will be required at deployment, use the outcome when multiply imputing the development data; if data will be imputed at deployment, leave the outcome out. Missing indicators helped in some cases and "can be harmful when missingness is dependent on the outcome". The method should be chosen by whether missing data are allowed at deployment. **[A]** — [arXiv 2206.12295](https://arxiv.org/abs/2206.12295)
- The same group notes that a missing indicator adds the assumption that the missingness mechanism stays the same at deployment, and that their simulations held it constant. **[U]** (search summary of the full text) — [arXiv 2206.12295](https://arxiv.org/abs/2206.12295)
- Groenwold (2020): a missing test can signal that a clinician judged the patient low risk, and an indicator lets a model use that. The value of that signal is a transportability question, because it depends on recording behaviour. In his simulation, zero and mean imputation did well while the mechanism stayed the same and poorly once missingness became random; multiple imputation did better then. No method was best throughout. **[V]** — [PMC7371469](https://pmc.ncbi.nlm.nih.gov/articles/PMC7371469/)
- A 2025 study of infection prediction from hospital records cautions that missing indicators assume a consistent missingness mechanism through the whole pipeline. **[U]** (search summary) — [arXiv 2506.06707](https://arxiv.org/abs/2506.06707)

**Missing indicators and pattern models without shift**

- Van Ness et al.: for linear models the indicator captures informative missingness and is harmless in large samples when missingness is uninformative; many uninformative indicators can overfit in finite samples, so they propose keeping only indicators that pass a test. Gradient-boosted trees with mean imputation were "largely unaffected" by adding indicators. The paper does not study a change of missingness between train and test. **[V]** — [arXiv 2211.09259](https://arxiv.org/abs/2211.09259)
- Mercaldo and Blume (Biostatistics 2020): pattern submodels fit one model per missingness pattern and outperformed zero, mean and multiple imputation in their tests, including when data were missing not at random. The abstract does not address a change of mechanism at prediction time. **[A]** — [DOI 10.1093/biostatistics/kxy040](https://doi.org/10.1093/biostatistics/kxy040)

**Masking augmentation**

- Knockout: randomly replace features with an out-of-range placeholder during training so that one network learns the prediction for every missingness pattern. The rate is set so about half of mini-batches are untouched. The theory assumes a high-capacity non-linear model and large data; there are no experiments with linear models or trees; robustness to distribution shift is named as future work. Cost on complete inputs in their classification simulations was small (error 0.0007 against 0.0003; 0.0031 against 0.0032). **[V]** (first 100,000 characters) — [arXiv 2405.20448](https://arxiv.org/abs/2405.20448)
- MIRRAMS: a transformer trained with 20% extra masking and consistency losses. Trained on complete data and tested with 15% missing, it reached an average AUC of 89.26 against 82.33 for XGBoost over 10 datasets; with nothing missing in train or test, 91.88 against 91.17. The datasets include three with 200 to 1,055 rows, with mixed results. Three random seeds. **[V]** (first 100,000 characters) — [arXiv 2507.08280](https://arxiv.org/abs/2507.08280)

### Inferences

- **Our shift runs the "easy" way for pattern models, the "hard" way for coefficients.** With a complete target, every patient falls in the complete pattern. A flexible model that was given missingness (a neural mask, or trees using native missing-value routing) has learned its complete-pattern behaviour from the few complete registry patients, so it is at its least reliable exactly there. An additive linear model does not have this problem, because every pattern shares the same slopes. This is a further reason, on top of the prior note's, that the ridge Cox member transports best.
- **Indicators in a linear model are harmless to the trial ranking, and may help the slopes.** In the trial the indicators are constant, so their coefficients do not affect the order of patients. Keeping them during training lets them absorb the "not measured because judged well" signal, which would otherwise leak into the slope of the mean-imputed feature. So for the *linear trial model* the question is not "indicators or not" but "are the slopes on observed values right for patients who would not have been measured in the registry". Counts of missing values used as features are different: they are process features and the team has already dropped that class.
- **Sparse columns are amplified in a complete target.** Take a feature observed in a fraction p of registry patients and mean-imputed elsewhere. Its coefficient is learned from a fraction p of the events, so its variance is about 1/p times that of a complete feature. In the registry it can only move the score of a fraction p of patients; in the trial it moves everyone's. So at the trial it adds about 1/p times the ranking noise of a complete feature with the same true effect. In-registry cross-validation does not see this, because it scores patients among whom the feature is still mostly missing. *This is my derivation from standard variance formulas, in the spirit of the Patil result in section 4; I found no paper stating it for survival ranking.*
- **The scaling step decides whether ridge corrects for this.** If each column is standardised by the standard deviation of its *observed* values and then mean-imputed, a ridge penalty automatically shrinks a sparse column more (its information is proportional to p). If the column is imputed first and then standardised, the imputed zeros shrink the standard deviation, the observed values are stretched, and ridge shrinks a 20%-observed column no more than a complete one. The second order (impute, then scale) is the common default in library pipelines.
- **Masking augmentation is the wrong tool for this direction.** It teaches a model to cope with *fewer* inputs than it trained on. Our target has *more*. It also needs a high-capacity model and far more data than we have.
- **"Complete-case-like" training, done properly, is multiple imputation.** Filling registry gaps with draws from a model of the other features (and, per Sisk and Rockenschaub, the outcome) makes training rows look like complete trial rows with realistic spread, where mean imputation makes them look like nobody.

### Gaps

- No study found that tests these ideas for *ranking* (C-index or AUC) when the target is complete and the source has heavy informative missingness at n near 1,000. Rockenschaub reports squared error on 100,000 rows; Sisk's and Groenwold's numerical differences in discrimination were not retrieved.
- I could not read the full text of Sisk et al. (archive page blocked), so the size of the effects and the exact wording on mechanism change are unverified.
- I found nothing on how tree learners with native missing-value handling behave when moved to complete data, beyond the general "mask-using methods are less robust" result.
- Whether the registry's gaps depend on the outcome beyond the observed features cannot be settled from literature; it is a property of this dataset.

---

## 7. Practical guidance on moving models between real-world data and trials in oncology

### Takeaway
The published guidance is about design and measurement, not about a training algorithm: develop on heterogeneous data, keep the model simple, quantify how the populations differ before reading a performance change, and make predictors mean the same thing in both places. The direct oncology evidence (already in the prior note) says simple penalised Cox models lose least when moved to a trial.

### Cited Findings

- The scoping review groups methods into data-driven ones that need no target data (training on heterogeneous data, IECV-based selection, ensembles across databases), data-driven ones that use target covariates (density-ratio weighting, adversarial validation, which means choosing the validation set or weights by a "which population is this?" classifier), and knowledge-driven causal ones (selection diagrams, graph surgery, dropping "shortcut" predictors that are tied to a site). It notes that the causal methods rest on strong assumptions about a correctly specified causal structure. **[V-text]** — [arXiv 2412.04275](https://arxiv.org/abs/2412.04275)
- The same review reports Pajouheshnia et al.'s point that different *measurement error* patterns between development and target can degrade performance even with no other shift, and that making measurement procedures consistent is itself a transportability method. It draws the parallel with imputing development data to narrow the gap. **[V-text]** — same source
- Shortcut predictors (Bellamy et al.): a predictor that is associated with the outcome only through something site-specific should be removed before training; identifying them needs expert knowledge, not a data-driven test. **[V-text]** (as described in the review) — same source
- Real-world-to-trial benchmark in lung cancer: ridge Cox 0.710 at home and 0.675 on the trial; gradient boosting 0.721 at home and 0.660 on the trial; going from 27 to 88 covariates did not help on the trial. **[prior note, tables read]** — [Loureiro 2021](https://www.frontiersin.org/articles/10.3389/frai.2021.625573/full)
- Trial-to-real-world benchmark in lymphoma (source 1,060, target 733): Cox 0.695 against 0.703 for a model trained on the target itself. **[prior note, full text read]** — [Pfisterer 2022](https://proceedings.mlr.press/v174/pfisterer22a.html)
- Nieboer et al. and White and Rapsomaniki (section 5) give the standard advice for reading a change in C-index between populations: separate the case-mix effect from coefficient error before concluding anything about the model. **[V]** — [Nieboer 2016](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0148820), [White 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4666552/)
- The developers of the ROPRO real-world prognostic score report validation in more than 20 independent clinical studies. **[U]** (conference abstract listing, not read) — [ESMO 2021 abstract](https://oncologypro.esmo.org/meeting-resources/esmo-congress-2021/ropro-real-world-data-prognostic-score-a-novel-tool-to-assess-patients-performance-status)

### Inferences

- The literature's "remove shortcut predictors by expert judgement" is what the team did when it dropped the study-procedure column groups. The literature offers no automatic test that would have found them, which matches the prior note's finding that cross-validation prefers them.
- "Make the measurement process consistent" is the general principle behind every missing-data recommendation in section 6. The registry rows should be made to look like trial rows (complete, with realistic spread), because the reverse cannot be done at scoring time without throwing trial information away.
- Nothing in this literature supports a specific training algorithm for registry-to-trial transport beyond a simple penalised model on predictors that mean the same thing in both settings.

### Gaps

- I found no published registry-to-trial transport study in metastatic breast cancer with a survival ranking outcome. The closest matches remain lung cancer and lymphoma.
- The ROPRO multi-trial validation numbers were not retrieved.

---

## Ranked shortlist (at most five), with registry-only tests

**Read this first.** Every expected gain below is small, and "probably zero" is the honest central estimate for each. The ranking is by expected value per hour of work and by how little can go wrong. None of these re-proposes what the team has already done (dropping study-procedure columns, ridge Cox, monotone trees, published hazard ratios as priors, a fixed offset for pretreated patients, a covariate-shift classifier check, one unlabelled-target adaptation experiment).

**Shared test protocol (IECV over the seven environments).** For each held-out group: fit the current trial-half model and the candidate on all registry patients *outside* the group, with every data-dependent step (imputation, scaling, penalty choice, any screening) done inside that training part only. Score the held-out group with both. Record three numbers: the paired difference in C-index on the same patients with a bootstrap standard error; the same difference for a **within-stratum C-index** that compares only pairs sharing ECOG class and pretreatment status (section 5); and the worst group's difference. Summarise the seven paired differences by their mean and spread (a random-effects summary in the style of de Jong, with the weight on the mean). The groups overlap, so treat the pooled interval as descriptive. For methods 1 and 2 add one more held-out group, fixed before looking at results: the **most complete fifth** of patients by share of non-missing cells among the model's columns. That group is the closest registry stand-in for trial recording. From the prior note's noise table, a paired difference on one group of about 350 patients has a standard deviation near 0.01, and on the whole registry near 0.005, so true effects below about 0.004 cannot be seen. A pass means "not shown to be fragile". By the team's own finding, registry folds cannot rank trial models; only a submission with the registry half held fixed can, and that is a decision for the user.

### 1. Observed-fraction-aware scaling and shrinkage of sparse columns (trial-half model)

**What to implement.** First check the order of operations in the ridge Cox pipeline. If columns are imputed and then standardised, change it: centre and scale each column by the mean and standard deviation of its *observed* values, then fill gaps with zero (the observed mean), then fit the ridge Cox with one common penalty. Keep missing indicators as nuisance terms in the fit if they are there now; they are constant in a complete target. Then try one extra knob: multiply the ridge penalty of column j by (1 / p_j) raised to a power a, where p_j is the observed fraction, with a in {0, 0.5, 1}, fixed by the test below and not tuned further. For the tree member, down-weight sparse columns by the same factor through the library's per-feature sampling weight or split-gain penalty (XGBoost `feature_weights` with column subsampling, LightGBM `feature_contri`; check the current library documentation for the exact names). Apply to the trial-half pipeline only.

**How to test.** Shared protocol, with the most-complete-fifth group as the primary read-out: train on the other four fifths (where sparse columns are sparser still) and score the complete fifth. Also report, with no outcomes needed, each column's share of the variance of the linear predictor among the complete fifth against its share among the training patients. A sparse column whose share multiplies is the mechanism at work.

**Honest expected gain on the trial half.** Probably zero if sparse columns carry little weight today or the pipeline already scales on observed values. Plausible range -0.003 to +0.006.

**Main way it could backfire.** Some sparsely recorded measurements are ordered only for patients in whom they matter, and are strongly prognostic when present. Shrinking them harder throws away real signal that the complete trial data would have delivered in full. The complete-fifth test is the guard; if it is flat or negative, stop.

### 2. Multiple imputation of registry gaps with the outcome included, no indicators (trial-half ridge Cox)

**What to implement.** For the trial-half ridge Cox only, replace mean imputation by chained-equation multiple imputation of the registry's gaps, with the event indicator and the cumulative baseline hazard (Nelson-Aalen estimate at each patient's time) included as predictors in the imputation models. (Including those two terms is the standard recipe for Cox models from White and Royston 2009, which I cite from memory, **unverified**.) Use ridge or Bayesian-ridge imputation models so that 60 to 340 columns do not overfit, create 10 to 20 completed copies, stack them, fit one ridge Cox on the stack with each row weighted by one over the number of copies, and leave out missing indicators. At scoring time fill the trial's few gaps by regression imputation from the other features *without* the outcome. This follows the Sisk recommendation for deployment on complete data and the Rockenschaub suggestion for a fully observed target.

**How to test.** Shared protocol. The imputation models must be fitted inside each training part and the held-out group imputed without its outcomes; otherwise the outcome leaks into the held-out features and every score is inflated. Primary read-out: the most-complete-fifth group, and the trial-like group.

**Honest expected gain on the trial half.** Probably zero. Plausible range -0.005 to +0.006. It is most likely to help if a few moderately sparse columns are strongly prognostic and currently attenuated by mean imputation.

**Main way it could backfire.** Outcome leakage through a mistake in nesting gives a false pass. Apart from that, with many columns and 1,150 patients the imputation models are themselves noisy, and if the registry's gaps depend on the outcome in ways the features do not capture, the imputed values are biased in a way no registry test will reveal.

### 3. Evidence-weighted shrinkage of effects that vary between environments ("shrink, don't drop")

**What to implement.** For each of three or four two-level environment splits fixed in advance (de novo or recurrent, ECOG 0 or higher, pretreated or not, trial-like or not), estimate each feature's effect separately in the two levels: fit the ridge Cox on all patients, then for feature j refit with the other features' combined score as a fixed offset and a feature-by-level interaction, giving two log hazard ratios and their standard errors. Pool across splits into one instability score per feature: the estimated between-level variance of its effect, floored at zero (a method-of-moments estimate, as in a random-effects meta-analysis). Set the ridge penalty factor of feature j to 1 + k times (between-level variance divided by the squared pooled standard error), capped at 4, with k in {0.5, 1}. Refit. Do not remove any feature on this evidence. Treat any feature with a sign flip between levels at a false-discovery rate of 10% as a candidate for human review, not for automatic deletion.

**How to test.** Shared protocol, with the whole screening step repeated inside each training part. Here the held-out environment must not be one of the splits used for screening in that round, otherwise the test is circular. Read the mean paired difference and the worst group.

**Honest expected gain on the trial half.** Probably zero; plausible range -0.004 to +0.004. By the power arithmetic in section 1, almost all flags will be noise, and the scheme is built so that noise flags cost little.

**Main way it could backfire.** The features that differ most between environments tend to be the ones the environments are defined on or close relatives of them, and those are often the prognostic ones. Shrinking them is a mild form of the "drop every shifted feature" mistake that cost 0.014 to 0.037 in the prior note's simulation. The atrial fibrillation example in de Jong et al. (0.62 falling to 0.58) is the published version of this failure.

### 4. Make the within-stratum IECV score the deciding yardstick for the trial half, and gate any weighting on a misspecification test

**What to implement.** No new model. Add the within-stratum C-index (pairs compared only within the same ECOG class and pretreatment status) to every trial-half comparison, summarised across the seven held-out groups with the weight on the mean and the spread reported beside it. Use it to re-read the existing candidates: penalty strength, tree share in the blend, and column-group choices. Separately, fix one rule: no patient weighting toward trial-like patients and no re-fit on a trial-like subset unless a feature-by-trial-like interaction test, corrected for the number of features, finds an effect difference. Section 4 explains why weighting cannot help otherwise.

**How to test.** It is the test. The check on the yardstick itself is whether it ever disagrees with the ordinary held-out C-index by more than noise on existing variants. If it never does, it adds nothing and can be dropped.

**Honest expected gain on the trial half.** Zero directly. Its value is in avoiding a wrong choice between variants that tie on the ordinary score; such choices are worth perhaps 0.000 to 0.005.

**Main way it could backfire.** The within-stratum score uses fewer comparable pairs, so it is noisier, and a noisier yardstick invites over-reading. The trial half also still needs patients ranked *across* strata, so this score must sit beside the ordinary one, not replace it.

### 5. One cheap test of Stable Cox style decorrelation weights

**What to implement.** On the current trial-half feature set, compute sample weights that make the features approximately independent of each other: build a second copy of the feature matrix in which every column is permuted independently, train a classifier to tell real rows from permuted rows, and weight each real row by the odds that it came from the permuted copy. Clip weights at the 1st and 99th percentiles and rescale them to mean one. Fit the ridge Cox with these weights. Report the effective sample size (squared sum of weights over sum of squared weights). Use the published code only after its licence has been checked against the competition rules; the weighting step needs nothing beyond standard libraries. (This description of the weighting step is from my memory of the "SRDO" method of Shen et al. 2020, **unverified**; the repository confirms only that Stable Cox is run with an option of that name.)

**How to test.** Shared protocol, weights computed inside each training part. Stop at once if the effective sample size falls below about half the patients, because the ridge Cox is then being fitted on too few.

**Honest expected gain on the trial half.** Probably zero or slightly negative; plausible range -0.010 to +0.005. It is on the list because it is the only invariance method with a survival-specific, peer-reviewed claim on clinical breast and lung cohorts, and it takes about an hour. I could not verify the size of that claim.

**Main way it could backfire.** With 60 to 340 correlated columns and 1,150 patients the weights concentrate on a few unusual patients, the effective sample collapses, and the fit gets noisier everywhere, the same failure the prior note's simulation showed for full importance weighting.

### Not shortlisted, and why

| Method | Reason |
|---|---|
| ICP or stabilised regression as a feature selector | Returns very few or no features at this sample size; no prediction evidence for the Cox version; all-feature models won out of domain in all 16 benchmark tasks. |
| IRM and relatives | Formal failure results; scored below 0.5 on an oncology survival shift of our size. |
| Anchor regression | Needs an outside variable that drives the shift and protects only against shifts of the kind and size seen in training. |
| Group DRO or worst-group Cox | Lowered overall concordance by 0.007 to 0.03 in the tables I read; our metric is a pooled average. |
| Per-environment models, maximin aggregation, stacking across environments | Low heterogeneity and small environments put us where pooling beats ensembling. |
| Full importance weighting toward the trial | Cannot help a correctly specified ranker; cost 0.003 to 0.018 in the prior note's simulation; the team's adaptation experiment found no gain. |
| Masking augmentation (Knockout, MIRRAMS) | Protects against more gaps at test time, not fewer; needs a high-capacity network and much more data. |
| Pattern submodels | The complete pattern is rare in the registry, so the one submodel the trial would use is the worst estimated. |

### Where I could be wrong

- The sparse-column argument behind method 1 is my derivation, not a tested result in the literature. If the registry's sparse columns are already near zero weight, it changes nothing.
- All marked **[V]** numbers came through a page-reading tool, not my own reading of the tables, except the three papers marked **[V-text]**.
- I did not see the project's data, code or outputs, so I do not know how the current pipeline imputes and scales. Method 1 starts with that check for this reason.
