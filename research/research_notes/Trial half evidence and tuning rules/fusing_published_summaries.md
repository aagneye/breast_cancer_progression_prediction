# Fusing published subgroup survival results into a model fitted on individual data

Written 30 Dec 2026. Scope: statistical methods that combine individual patient data from one population (the registry) with published summary results from another (the trial), so that the model ranks patients well in the second. The earlier reviews `research/literature/07_domain_shift.md` and `05_small_data_survival_models.md` were read first and are not repeated.

**Labels on every claim**

- **[PUB]** a published result, with link. "Snippet" means I saw only an abstract or a search summary, not the full text.
- **[DER]** my own derivation. The steps and a worked number are shown.
- **[SIM]** my own simulation on synthetic data. No competition data was opened. Scripts are in the temporary folder `C:\Users\aagne\AppData\Local\Temp\claude\s\515072228596\scratchpad\fuse_sim\` (`analytic.py`, `calib_sim.py`, `calib_sim2.py`, `sens.py`, `tailored.py`). The folder may be cleared.
- **[ASM]** an assumption.
- **[REPORT]** a number copied from `research/REPORT.md`.

**Symbols**

- z = 1 for a patient already treated for advanced disease ("the subgroup"), otherwise 0.
- p = share of the subgroup. Registry: 27 of 1,146 = 0.024. Trial: about 0.32.
- b = the true log hazard ratio of the subgroup in the trial, given the other features. HR = exp(b).
- δ = the amount added to the score of subgroup patients (the "offset"), on the log-hazard scale.
- C = Harrell's C-index.

**Short answer** (sources and steps are in the sections)

1. Only one kind of post-hoc change can move a ranking: a shift for one group against the rest. Intercept and slope recalibration cannot. So the tool is an offset: score = model score + δ·z, with the model score first put on the log-hazard scale (sections 3 and 6).
2. The best-supported way to get δ from published subgroup medians is a two-equation version of the Huang, Qin and Tsai constraint with a free baseline scale. Pick δ so that the model, averaged over the covariates of the hidden trial patients, reproduces the published medians. It needs two bisection searches in numpy (section 1).
3. In the trial 43.5% of patient pairs mix the two groups. In the registry 4.6% do. Registry cross-validation and registry rank correlations therefore cannot see this change. In my simulation the right offset moved the target C by +0.010 to +0.029 and the source C by -0.001 to +0.004 (sections 1 and 5).
4. With the numbers in REPORT.md: the registry itself gives a log HR of 0.64 (SE 0.23). The published medians give 0.91 under an exponential assumption. A precision-weighted mix is 0.70 to 0.85 (HR 2.0 to 2.3). The current trial model already carries about 0.49. So the extra offset is about +0.2 to +0.4, and the expected gain is small: about +0.003 to +0.006 trial C if the truth is 0.8 to 0.9, and about -0.002 to -0.005 if the truth is what the model already has (sections 2 and 5).
5. The loss is flat near the right value: an offset 25% too small or 50% too large costs under 0.003. It is steep only when the model has none of the effect (0.02 to 0.05 lost at HR 2.5). Over-correcting is the cheaper mistake when the model ranks weakly inside groups and the dearer one when it ranks strongly (section 5).
6. The published medians are counted from treatment start. Our clock starts at day 99. Under proportional hazards this changes nothing. If the subgroup's hazard is front-loaded, the hazard ratio after day 99 is lower: 0.85 falls to 0.59 in my example. This is the main reason not to take 0.91 at face value (section 4).
7. The covariates of the hidden trial patients cannot reveal a change in outcome for a subgroup. They are useful for two things only: they give p, and they let us average the model over the trial's own patient mix (section 7).

---

## 1. Constrained and empirical-likelihood methods for Cox models with auxiliary subgroup survival information

### Takeaway

All these methods turn "survival at time t in subgroup k equals a published number" into an equation the Cox model must satisfy. In simulations they cut the variance of the coefficient that separates the published subgroups by a factor of 5 to 10, and give almost nothing for other coefficients. If the external population differs and the constraint is forced anyway, the coefficient moves to the external value: a bias for the internal population, and exactly what we want for the trial half.

### Cited Findings

What each method needs and does:

| Method | Input | When the external population differs | Read |
|---|---|---|---|
| Huang, Qin and Tsai 2016, "double empirical likelihood" (DEL) | Survival probability at one time t* for K subgroups defined by covariates. No external sample size is used. | Extension: external hazard = ρ × internal hazard, with ρ estimated. A likelihood-ratio test checks consistency. | Full text |
| Chen, Ning, Shen and Qin 2021, "adaptive" DEL (ADEL) | The same | One gap parameter τ_k per subgroup, penalised (SCAD). If the data say the external number does not fit, τ_k becomes non-zero and that constraint is switched off. | Full text except the last tables |
| Sheng, Sun, Huang and Kim 2021 | External aggregates written as estimating equations, with many internal covariates | A density-ratio model for the difference between populations, a test for heterogeneity, and a variance formula that includes the uncertainty of the external numbers | Abstract only |
| Chatterjee, Chen, Maas and Carroll 2016, constrained maximum likelihood | Coefficients of a smaller external regression model | Assumes the same population. A "synthetic" version takes an external estimate of the covariate distribution. | Snippet |
| Han and Lawless 2019 | External summary information | Allows a different covariate distribution. Gain is guaranteed only when the uncertainty of the external information is small enough. | Abstract only |
| Phillippo et al. 2024, multilevel network meta-regression | Individual data from some studies, aggregate data (including survival) from others | The individual-level model is integrated over the covariate distribution of the aggregate study | Abstract only |

- **[PUB]** Huang, Qin and Tsai write the published information as E[ I(X in subgroup k) · { exp(−α·exp(β'X)) − φ_k } ] = 0, where φ_k is the published survival probability at t* and α is the cumulative baseline hazard at t*. — [Huang 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157123)
- **[PUB]** Their extension for a different external population replaces α by ρ·α. ρ = 1 means the two sources share one model. — [Huang 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157123)
- **[PUB]** Simulation: n = 100 and 400, 0% to 50% censoring, true coefficients (−0.5, 0.5), two subgroups split on the first covariate. Variance of the ordinary Cox estimate divided by variance of the new estimate:

| Quantity | DEL (ρ fixed at 1) | DEL with ρ estimated |
|---|---|---|
| Coefficient of the covariate that separates the two subgroups | 4.96 to 9.66 | 4.86 to 9.61 |
| Coefficient of the other covariate | 1.47 to 1.84 | 1.02 to 1.04 |
| Cumulative baseline hazard | 1.67 to 2.59 | 1.01 to 1.05 |

  Source: [Huang 2016, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157123).
- **[PUB]** With ρ estimated, its bias was 0.06 to 0.07 at n = 100 and 0.01 at n = 400 (empirical SD 0.26 to 0.32, and 0.11 to 0.14). — [Huang 2016, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157123)
- **[PUB]** When the external hazard was truly 1.5 times the internal one, the version with ρ fixed gave biased estimates and the version with ρ estimated did not. In the pancreatic cancer example (209 patients) ρ was estimated at 0.8. — [Huang 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157123)
- **[PUB]** The authors expect minimal gains for coefficients of covariates that do not define the subgroups. They treat the published numbers as exact, on the argument that external sources are much larger, and leave the other case for later work. — [Huang 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5157123)
- **[PUB]** Chen et al. simulate what happens when the external subgroup survival rates are off by only 0.04 in opposite directions (0.64 and 0.88 instead of 0.68 and 0.84). Results at n = 100, no censoring, true coefficient −0.5:

| Method | Bias | Coverage of 95% interval | RMSE relative to ordinary Cox |
|---|---|---|---|
| Ordinary Cox | −0.013 | 95.4% | 1.00 |
| DEL, external numbers fit | −0.007 | 95.4% | 0.44 |
| ADEL, external numbers fit | −0.013 | 95.0% | 0.87 |
| DEL, external numbers off by 0.04 | −0.213 | 3.0% | 1.99 |
| ADEL, external numbers off by 0.04 | −0.028 | 93.0% | 1.01 |

  Source: [Chen 2021, Tables 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8166575). The last column is the paper's "RE" column; it matches the ratio of RMSEs (4.96/11.15 = 0.44).
- **[PUB]** At n = 200 the DEL bias stayed at −0.206 and coverage fell to 0.2%. The bias does not shrink with sample size. — [Chen 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8166575)
- **[PUB]** In their breast cancer example (257 patients, external database of 10,197) one of two gap parameters was estimated as non-zero (−0.1125) and the other as zero. — [Chen 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8166575)
- **[PUB]** Chen et al. state that their method is not directly applicable when the external numbers carry non-negligible uncertainty. — [Chen 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8166575)
- **[PUB]** Sheng et al. account for both heterogeneity and uncertainty of the external information and report estimators that are asymptotically more efficient than penalised Cox without the external information. — [Sheng 2021, abstract](https://pubmed.ncbi.nlm.nih.gov/34134178/)
- **[PUB]** Chatterjee et al. build the constraints from an external regression model, so the internal model may contain more covariates than the external one. — [Chatterjee 2016, snippet](https://pmc.ncbi.nlm.nih.gov/articles/PMC4994914)
- **[PUB]** Han and Lawless treat the case where the sample and the external population have different covariate distributions. — [Han and Lawless 2019, abstract](https://www3.stat.sinica.edu.tw/statistica/J29N3/j29n311/j29n311.html)
- **[PUB]** A review of these methods separates two cases: external sample much larger (treat the summary as known) and comparable size (its variation must be carried through). It also shows that adding a constraint can give no gain at all for some parameters. — [Qin et al. review](https://arxiv.org/abs/2101.00105)
- **[PUB]** Phillippo et al. fit aggregate data by integrating the individual-level likelihood over the aggregate study's covariate distribution, now also for survival outcomes. In a simulated comparison this lost little precision against having all individual data. — [Phillippo 2024, abstract](https://arxiv.org/abs/2401.12640)
- **[PUB]** A 2026 Bayesian proposal turns external risk predictions into an informative prior through a Kullback-Leibler term, and notes that DEL loses information when individual predictions are collapsed into subgroup summaries. — [Jeon et al. 2026, abstract and snippet](https://arxiv.org/abs/2608.28887)
- **[PUB]** An extension to transformation models with external subgroup survival probabilities and a density-ratio model exists. — [Cheng et al. 2023, snippet](https://ideas.repec.org/a/bla/biomet/v79y2023i3p1996-2009.html)

### Inferences

**1. How our case maps onto these methods.** [DER]

- The two published medians are two subgroup survival statements about the trial: S(8.8 months | pretreated) = 0.5 and S(21.8 months | first line) = 0.5.
- Huang's result with ρ estimated is our situation. A free ρ absorbs any overall difference between trial and registry. What survives is the contrast between the two published subgroups, and that is the one coefficient we care about (their gain of 4.9 to 9.6 stayed; every other gain vanished).
- Chen's result shows how strongly a hard constraint pulls. A gap of 0.04 in survival probability moved a coefficient of −0.5 by −0.21. So a hard constraint makes the coefficient follow the published number almost completely.
- For the registry half that pull is a bias, and ADEL exists to stop it. For the trial half it is the aim: the published numbers come from the population we are scored on. So use the plain (non-adaptive) constraint, and use it in the trial pipeline only.

**2. The constraint collapses to two root-finds.** [DER]

- Keep the registry coefficients for all other features. Add two free numbers for the trial: a (log of ρ, the baseline shift) and δ (the subgroup's coefficient in the trial).
- Two constraints, two unknowns. The system is exactly identified, so no empirical-likelihood weights are needed: the solution simply satisfies both equations.
- Evaluate the constraints on the covariates of the hidden trial patients. This is the "integrate over the target covariate distribution" step of Phillippo et al., and it removes the need for a density-ratio model.

Equations, with η_i the model's log-hazard score of trial patient i without the subgroup term, and H0(t) the registry's Breslow cumulative baseline hazard:

- first line: mean over trial patients with z = 0 of exp(−H0(t_A)·exp(a + η_i)) = 0.5
- pretreated: mean over trial patients with z = 1 of exp(−H0(t_B)·exp(c + η_i)) = 0.5
- δ = c − a

t_A and t_B are the published medians on the model's own time axis (see section 4 for the day-99 shift). For a published survival rate S at time t, replace 0.5 by S.

```python
import numpy as np

def breslow(lp, t, e):
    """lp = fitted log-hazard score of registry patients; returns event-time grid and cumulative baseline hazard."""
    o = np.argsort(-t, kind="stable")
    S0 = np.cumsum(np.exp(lp[o]))                 # risk-set sums, latest time first
    return t[o][::-1], np.cumsum((e[o] / S0)[::-1])

def cumhaz_at(ts, H, t0):
    i = np.searchsorted(ts, t0, side="right") - 1
    return 0.0 if i < 0 else H[i]

def solve_shift(eta, H_t, target=0.5):
    """a such that mean(exp(-H_t * exp(a + eta))) = target. The mean falls as a rises, so bisection works."""
    lo, hi = -8.0, 8.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if np.mean(np.exp(-H_t * np.exp(mid + eta))) > target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

ts, H = breslow(lp_registry, t_registry, e_registry)
a = solve_shift(eta_trial[z_trial == 0], cumhaz_at(ts, H, t_A))   # absorbs the baseline difference
c = solve_shift(eta_trial[z_trial == 1], cumhaz_at(ts, H, t_B))
delta = c - a                                                      # total subgroup coefficient for the trial
```

This code is the one used in the simulation below. Practical guards [DER, judgement]:

- The hidden test set cannot be inspected, so clip δ to a range fixed in advance (for example 0.5 to 1.1) and fall back to a fixed value if a subgroup has fewer than about 20 patients.
- H0 must be estimated well at t_A. If few registry patients are followed to 21.8 months, use an earlier survival rate read from the published curve.
- Uncertainty: repeat the calculation on bootstrap copies of the registry, each time drawing the published medians from their confidence intervals on the log scale. The spread of δ is its standard error.

**3. Test on synthetic data.** [SIM]

Set-up: 1,150 source patients with 2.4% in the subgroup; target with 32%. Eight covariates, five with effects (score SD 0.59). Subgroup patients are also worse on one covariate. Weibull baseline, target baseline hazard 20% lower, target covariates shifted. "Published" medians come from a separate target sample of 700. The offset is calibrated on the covariates of 350 target patients. C is measured on 1,500 to 1,800 fresh target patients, 100 to 120 repetitions. The base model is a ridge Cox whose penalty keeps about a quarter of the subgroup coefficient.

Change in target C against the base model (standard errors 0.0002 to 0.0010):

| Scenario (true subgroup log HR, source / target) | Base C | Subgroup column unpenalised | Naive offset ln(m0/m1) | Calibrated offset (code above) | Precision-weighted mix | Oracle |
|---|---|---|---|---|---|---|
| Same effect (0.9 / 0.9) | 0.676 | +0.017 | +0.018 | +0.017 | +0.018 | +0.018 |
| Weaker in source (0.3 / 0.9) | 0.665 | +0.013 | +0.029 | +0.029 | +0.028 | +0.029 |
| Stronger in source (1.5 / 0.9) | 0.682 | +0.007 | +0.011 | +0.010 | +0.010 | +0.011 |
| Weaker in source, steep baseline (shape 1.6) | 0.664 | +0.013 | +0.026 | +0.028 | +0.027 | +0.028 |
| Weaker in source, flat baseline (shape 0.8), subgroup much worse on a covariate | 0.676 | +0.011 | +0.023 | +0.025 | +0.025 | +0.026 |
| Subgroup hazard front-loaded (not proportional) | 0.682 | +0.022 | +0.023 | +0.022 | +0.022 | +0.022 |
| Published numbers from a population with too strong an effect (1.5, truth 0.9) | 0.675 | +0.017 | +0.015 | +0.014 | +0.016 | +0.018 |
| Published numbers from a population with too weak an effect (0.3, truth 0.9) | 0.675 | +0.017 | +0.007 | +0.001 | +0.011 | +0.018 |
| No effect anywhere | 0.652 | −0.002 | −0.001 | −0.001 | −0.001 | 0.000 |

Mean offset found (truth 0.9 unless noted):

| Scenario | Naive ln(m0/m1) | Calibrated | SD of calibrated |
|---|---|---|---|
| Baseline shape 1.2 | 0.90 | 0.90 | 0.16 |
| Baseline shape 1.6 | 0.67 | 0.87 | 0.15 |
| Baseline shape 0.8, subgroup much worse on a covariate | 1.52 | 0.92 | 0.17 |
| No effect (truth 0) | 0.13 | 0.00 | 0.15 |

Readings:

- If the effect is the same in both populations, taking the penalty off the subgroup column gets nearly the whole gain. The source's own 27 subgroup patients gave an SE of 0.21 to 0.23.
- Published numbers earn their keep when the effect differs between populations (+0.029 against +0.013).
- The naive conversion is biased (0.67 to 1.52 for a truth of 0.9). In the first row it is right only because two errors cancel. The calibrated offset stays within 0.03 of the truth. The cost of the naive bias in C is small (0.001 to 0.003), because the loss is flat near the optimum (section 5).
- Published numbers that are too strong cost 0.003 to 0.004. Published numbers that are too weak cost 0.011 to 0.017. A precision-weighted mix with the source estimate (section 2) halves the worst case.
- The source C moved by −0.001 to +0.004 when the calibrated offset was applied. A registry check cannot see what the trial gains.

**4. What I would not build.** [DER] The full empirical-likelihood machinery (Lagrange multipliers, SCAD penalty on gaps, density-ratio model). With two published numbers and one coefficient of interest, the two root-finds give the same answer.

### Gaps

- Sheng 2021, Chatterjee 2016, Han and Lawless 2019, Cheng 2023 and Phillippo 2024 were not read in full. Their simulation numbers are not reported here.
- Huang's tables for the inconsistent case (ρ = 1.5) and Chen's settings 3 and 4 were cut off in what I could read. Only the text statements are used.
- No published method that I found evaluates these estimators by C-index in the target population. All report bias and variance of coefficients. The C results above are my simulation only.
- I found no published treatment of external medians at two different time points with a landmark time origin. The equations above are my adaptation.

---

## 2. Bayesian routes: informative priors, power priors, commensurate priors, robust mixtures

### Takeaway

For one coefficient, every one of these methods ends in the same weighted average of the data estimate and the prior mean. They differ only in how the weight is set. The 27 registry patients are less weak than they look: their coefficient has an SE of about 0.23, which is worth about 19 subgroup events, so a prior needs an SD near 0.2 to 0.3 to matter and should not be tighter than its documented uncertainty.

### Cited Findings

- **[PUB]** Power prior: the likelihood of the historical data is raised to a power a0 between 0 and 1 and multiplied by an initial prior. For a normal linear model this multiplies the historical precision by a0, so a0 acts as a fraction of the historical sample size. — [Ibrahim et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4626399)
- **[PUB]** The same review recommends sensitivity analyses that include a0 = 0 (no borrowing) and a0 = 1 (full borrowing). a0 can also be given a Beta prior. — [Ibrahim et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4626399)
- **[PUB]** For roughly Gaussian likelihoods a fixed a0 might be set at "say, 1/2 or 1/3", read as the importance of one historical patient relative to one new patient. a0·n0 is the effective number of historical patients. — [Hobbs et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3134568)
- **[PUB]** Commensurate prior: the current parameter gets a normal prior centred at the historical parameter with precision τ. After integrating out the historical mean, the prior for the current mean is normal around the historical estimate with variance 1/τ + (historical sampling variance). The two sources are not assumed exchangeable. — [Hobbs et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3134568)
- **[PUB]** Hobbs et al. use vague priors on log τ, and note that standard borrowing from a single historical study can give drastic errors when the sources conflict. — [Hobbs et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3134568)
- **[PUB]** Robust meta-analytic-predictive prior: a mixture of an informative component and a vague component. The vague component makes the prior heavy-tailed. After the data arrive, each component's weight is multiplied by how well it predicted the data. One application gave the vague part 10% weight. — [Schmidli et al. 2014, snippet](https://ideas.repec.org/a/bla/biomet/v70y2014i4p1023-1032.html)
- **[PUB]** The variance of a log hazard ratio from a two-group comparison is 1/V with V = O1·O0/(O1 + O0), where O1 and O0 are the events in the two groups. That equals 1/O1 + 1/O0. — [Tierney et al. 2007, equations 3 and 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC1920534)
- **[REPORT]** Registry estimate for earlier therapy for advanced disease: HR 1.90 (95% interval 1.21 to 2.99), 27 patients. The published HR used so far was 1.73. After the current trial model's score, the leftover HR is 1.16 (0.74 to 1.83). The 27 patients sit on average at risk percentile 77 with the published effects and 74 without. — `research/REPORT.md`

### Inferences

**1. Posterior mean for one coefficient under a normal prior.** [DER]

- Prior: β ~ N(μ0, τ²). Data: β̂ ~ N(β, se²).
- Multiply the two densities and complete the square in β.
- Posterior mean = w·β̂ + (1 − w)·μ0, with w = τ² / (τ² + se²). Posterior variance = 1 / (1/se² + 1/τ²).
- w is the share of the data. 1 − w is the share of the prior.

Worked number [REPORT values]: β̂ = ln 1.90 = 0.642. se = (ln 2.99 − ln 1.21)/3.92 = 0.231. Prior from the medians: μ0 = 0.907, τ = 0.3 [ASM]. Then w = 0.09/(0.09 + 0.053) = 0.63 and the posterior mean is 0.63·0.642 + 0.37·0.907 = 0.74 (HR 2.10), posterior SD 0.18.

Share of the data, w, for other values:

| se of the data estimate | τ = 0.10 | τ = 0.15 | τ = 0.30 | τ = 0.60 |
|---|---|---|---|---|
| 0.22 | 0.17 | 0.32 | 0.65 | 0.88 |
| 0.30 | 0.10 | 0.20 | 0.50 | 0.80 |
| 0.50 | 0.04 | 0.08 | 0.26 | 0.59 |

**2. Prior strength in "events".** [DER] For a rare subgroup, se² ≈ 1/O1 (the second term 1/O0 is tiny). So a prior with SD τ is worth about 1/τ² subgroup events.

| Prior SD τ | Worth about this many subgroup events |
|---|---|
| 0.15 | 44 |
| 0.20 | 25 |
| 0.30 | 11 |
| 0.45 | 5 |

The registry estimate has 1/0.231² = 19 event-equivalents [REPORT-based]. A prior with τ = 0.3 therefore gets about a third of the weight. A prior with τ = 0.15 would overrule the data, and section 4 shows the published number does not deserve that precision.

**3. A ridge penalty is a prior centred at zero.** [DER]

- A ridge penalty λ on a coefficient is a normal prior with mean 0 and SD 1/√λ. The fitted value is about I/(I + λ) of the unpenalised one, where I = 1/se² is the data information.
- If the 0/1 column is multiplied by 2.5 before fitting (as in `05_small_data_survival_models.md`), λ on the raw coefficient is alpha × penalty factor / 6.25.

| alpha | Penalty factor | Prior SD on the raw coefficient | Share of the data estimate kept (I = 19) |
|---|---|---|---|
| 300 | 1 | 0.14 | 0.28 |
| 1,000 | 1 | 0.08 | 0.11 |
| 300 | 0.1 | 0.46 | 0.80 |
| any | 0 | no prior | 1.00 |

- So the first thing to check is the penalty on this one column. With a full penalty most of the subgroup effect is thrown away, whatever prior mean is used later.
- The leftover HR of 1.16 [REPORT] says the current trial model keeps about ln(1.90/1.16) = 0.49 of the 0.64, about three quarters. That fits a small penalty factor, or other features carrying part of the effect.

**4. Which source is "current" depends on the half.** [DER]

- For the trial half the target is the trial's coefficient b. The published trial result is the direct evidence. The registry's 27 patients are the outside source that should be discounted. This is the reverse of the usual set-up.
- Commensurate form: the registry estimate informs b with variance se² + τ_het², where τ_het is how far the two populations may differ. A power prior does the same job with variance se²/a0.
- Combined estimate: b = [ μ_pub/τ_pub² + β̂/(se² + τ_het²) ] / [ 1/τ_pub² + 1/(se² + τ_het²) ].

Worked numbers with β̂ = 0.642 and se = 0.231 [REPORT], and published 0.907 [ASM exponential]:

| SD of published value τ_pub | τ_het | Combined log HR | HR | Weight on the published value |
|---|---|---|---|---|
| 0.30 | 0 | 0.74 | 2.10 | 0.37 |
| 0.30 | 0.30 | 0.81 | 2.24 | 0.61 |
| 0.20 | 0 | 0.79 | 2.21 | 0.57 |
| 0.20 | 0.30 | 0.85 | 2.34 | 0.78 |
| 0.45 | 0 | 0.70 | 2.01 | 0.21 |
| 0.45 | 0.30 | 0.75 | 2.12 | 0.41 |
| 0.30, but prior mean 0.548 (the HR of 1.73 used so far) | 0 | 0.61 | 1.83 | 0.37 |

- Every reasonable setting lands between 0.70 and 0.85. The answer is not sensitive to the prior weight because the two sources are only 0.27 apart.
- The last row explains why the earlier attempt "changed the ranking very little" [REPORT]. Its prior mean (0.548) was below the data estimate (0.642), so it could only pull the subgroup down slightly. It did not test the larger effect that the medians suggest.

**5. Robust mixture prior.** [DER, standard conjugate algebra]

- Prior: weight w0 on N(μ1, τ1²) and 1 − w0 on a vague N(μ2, τ2²).
- New weight of the informative part: w1 = w0·N(β̂; μ1, τ1² + se²) / [ w0·N(β̂; μ1, τ1² + se²) + (1 − w0)·N(β̂; μ2, τ2² + se²) ].
- Posterior mean = w1·m1 + (1 − w1)·m2, where m1 and m2 are the two single-prior posterior means from item 1.

Worked numbers: informative N(0.9, 0.2²) with weight 0.8, vague N(0, 1²), se = 0.25 [ASM]:

| Data estimate β̂ | New weight of informative part | Mixture posterior mean | Plain normal-prior posterior mean |
|---|---|---|---|
| 0.90 | 0.95 | 0.90 | 0.90 |
| 0.50 | 0.87 | 0.71 | 0.74 |
| 0.20 | 0.55 | 0.43 | 0.63 |
| −0.20 | 0.03 | −0.17 | 0.47 |

- With the REPORT values (β̂ = 0.642, se = 0.231) and an informative N(0.907, 0.3²) at weight 0.8, the informative part keeps a weight of 0.91 and the posterior mean is 0.73. The data and the prior do not conflict, so the mixture changes nothing.
- Use the robust mixture for the registry half, where the data should win a conflict. Do not use it for the trial half: there a conflict between registry data and a trial-based prior is the very shift we want to follow.

**6. How to set prior strength with 27 subgroup patients.** [DER, judgement]

1. Read se from the fitted model (0.23 here).
2. Build τ from a written uncertainty budget (section 4). With what we know, 0.3 is defensible and below 0.2 is not.
3. For the trial half add τ_het of about 0.3 to the registry estimate. This is the same as a power prior with a0 = se²/(se² + τ_het²) = 0.37, close to the "1/2 or 1/3" quoted above.
4. Report the result at a0 = 0, the chosen value and 1.

### Gaps

- I could not read the Schmidli 2014 paper itself. The 10% vague weight is from a secondary description.
- I found no published guidance specific to a prior on one rare binary covariate in a Cox model. The "events" translation is my derivation.
- The origin of the published HR of 1.73 used so far is not known to me. It does not match the ratio of the medians (2.48 under an exponential model). A Weibull shape of 0.60 would be needed to reconcile them, which is implausible. It may be an adjusted estimate or come from another trial. This should be traced.
- τ_het cannot be estimated from one registry and one trial. It is a judgement.

---

## 3. Offsets, model updating and transportability: which suit ranking

### Takeaway

Recalibration of the intercept or the slope leaves every ranking unchanged, so the classical "simple updating" methods are useless for C. The one simple update that changes a ranking is a group-specific shift, which is the offset. The updating literature's main lesson still applies: with little data in the new setting, change as few parameters as possible.

### Cited Findings

- **[PUB]** Updating methods range from re-estimating the intercept, to intercept and slope, to re-estimating some or all coefficients with shrinkage toward the recalibrated values. In samples from 200 patients (14 events) to 10,000 (700 events), the parsimonious methods were preferable. Full revision should be tried only with large samples and shrinkage. — [Steyerberg et al. 2004, snippet](https://repub.eur.nl/pub/67652)
- **[PUB]** A closed testing procedure steps from the original model, to a new intercept, to intercept and slope, to full revision, and stops at the first level the data support. In the example it chose the intercept-only update, while a direct test of full revision was significant but overfitted. — [Vergouwe et al. 2017, snippet](https://research.utwente.nl/en/publications/a-closed-testing-procedure-to-select-an-appropriate-method-for-up/)
- **[PUB]** Janssen et al. compared five updating methods on one model and concluded that updating is preferable to building a new model when performance in new patients is poor. — [Janssen et al. 2008, snippet](https://researchinformation.umcutrecht.nl/en/publications/updating-methods-improved-the-performance-of-a-clinical-predictio/)
- **[PUB]** For survival models, a published model is validated by embedding its prognostic index in a new model. The coefficient of the index is the calibration slope. — [van Houwelingen 2000, snippet](https://scilit.com/publications/c008578b24227f67c955c8a41d9fc66c); see also [Royston and Altman 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3667097) (title seen only)
- **[PUB]** The individual-level model can be averaged over a target population's covariate distribution to give predictions for that population. — [Phillippo 2024, abstract](https://arxiv.org/abs/2401.12640)
- **[PUB]** Methods that transport a model using only target covariates assume the outcome model is the same in both populations. These were covered in `07_domain_shift.md`, section 2.4, and are not repeated.

### Inferences

**1. What each update does to a ranking.** [DER] C depends only on the order of the scores. Any change that is increasing in the old score keeps the order.

| Update | Change to the score | Changes the ranking inside one population? | Use for the trial half |
|---|---|---|---|
| New intercept or baseline hazard | Same constant for everyone | No | None |
| Calibration slope | Multiplies the score | No | None by itself. Needed before adding an offset or blending (section 6) |
| Group-specific intercept: offset δ·z | Shifts one group | Yes, for every pair that mixes the groups | The method of choice |
| Re-estimate a few coefficients | Changes weights | Yes | Possible only with outside numbers, since there are no trial outcomes |
| Full revision | Everything | Yes | Not possible |

**2. How to apply a fixed offset without counting the subgroup twice.** [DER]

- If the fitted model already has a coefficient β_z for the subgroup, the trial score needs δ_trial − β_z added, not δ_trial.
- Other features can carry part of the subgroup effect. Removing the z column does not remove that part.
- The calibration in section 1 handles both: η excludes the z term, the other features stay in, and the δ it returns is what is still missing.
- Do not refit the registry model with the trial's δ as a fixed offset. If the registry's own effect is smaller, correlated features would be bent to compensate, and those features also rank first-line patients.

**3. Target covariates alone.** [DER] They allow averaging over the trial's patient mix and they give p. They say nothing about whether the subgroup's outcome differs. Only outside outcome information (the published medians) does.

**4. Lesson carried over from the updating literature.** [DER] We have, in effect, two published numbers about the trial. That supports one or two parameters: a baseline shift (irrelevant to ranking) and one subgroup offset. It does not support re-weighting other features for the trial.

### Gaps

- Janssen 2008 could not be opened. I cannot confirm what it reports for discrimination under each method.
- Steyerberg's and Harrell's textbooks were not consulted directly.
- I found no published study of updating a survival model for a subgroup using only published summaries from the new setting and judging it by C.

---

## 4. Turning published medians, landmark survival rates or digitised curves into a hazard ratio and its uncertainty

### Takeaway

The ratio of medians gives a log HR of 0.91 only if hazards are constant. Reasonable alternatives move it between about 0.6 and 1.1, and the day-99 landmark matters if the subgroup's hazard is front-loaded. An honest SD for the published value is about 0.3.

### Cited Findings

- **[PUB]** From a reported HR with 95% interval: variance of ln HR = [ (ln upper − ln lower) / 3.92 ]². — [Tierney et al. 2007, equation 10](https://pmc.ncbi.nlm.nih.gov/articles/PMC1920534)
- **[PUB]** From events: V = O1·O0/(O1 + O0), or total events/4 with equal groups, or total events × n1 × n0/(n1 + n0)² otherwise. Variance of ln HR = 1/V. Use numbers analysed, or precision is overstated. — [Tierney et al. 2007, equations 3, 11, 12, 13](https://pmc.ncbi.nlm.nih.gov/articles/PMC1920534)
- **[PUB]** From curves: read the event-free share in each time interval, estimate censoring from follow-up or numbers at risk, and combine interval results. Without follow-up information the estimate is "erroneously precise". These methods cannot remove the biases of relying on published data. — [Tierney et al. 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC1920534)
- **[PUB]** Guyot's algorithm rebuilds approximate patient-level data from digitised curve coordinates, numbers at risk and total events. Accuracy against the original publications:

| Information available | Mean absolute error of HR | Mean error of SE of ln HR |
|---|---|---|
| Numbers at risk and total events | 0.017 | 0.002 |
| No numbers at risk | 0.036 | −0.010 |
| No total events | 0.028 | −0.022 |
| Neither | 0.198 | −0.143 |

  Source: [Guyot et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3313891). The authors call the result adequate with full information and unusable with neither. Accuracy falls as hazards depart from proportionality. Reconstructed medians had a mean absolute error of 0.011.
- **[PUB]** A standard error for a published median can be taken from its confidence interval by treating the interval as Wald-type. The log ratio of two medians then gets its SE by the delta method. This worked about as well as the true SEs when each study had more than about 50 patients. — [McGrath et al. 2025](https://arxiv.org/abs/2503.03065)
- **[PUB]** Meta-analyses built on median survival or on survival rates at one time were not a reasonable substitute for hazard ratios from individual data. — [Michiels et al. 2005, abstract](https://resolve.cambridge.org/core/journals/international-journal-of-technology-assessment-in-health-care/article/metaanalysis-when-only-the-median-survival-times-are-known-a-comparison-with-individual-patient-data-results/CEADCE539D51BD9EBF68FA58EA072745)
- **[PUB]** A hazard ratio can change over time and has a built-in selection effect: the higher-risk group loses its most susceptible members first, so later hazard ratios are pulled toward 1. — [Hernán 2010, snippet](https://pmc.ncbi.nlm.nih.gov/articles/PMC3653612)
- **[PUB]** The trial named in REPORT.md as the likely source (RIBECCA) is a single-arm phase IIIb study with 502 participants in three groups, one of them pretreated patients. Progression-free survival was a secondary endpoint. — [trial registry entry, snippet](https://ctv.veeva.com/study/study-for-women-and-men-with-hormone-receptor-positive-locally-advanced-or-metastatic-breast-cancer)
- **[REPORT]** Features are known up to day 99 and the model's score separates risk more in the first year after day 99 (2.04 per SD) than later (1.47). — `research/REPORT.md`

### Inferences

**1. Conversion formulas.** [DER]

| Published item | Log HR (subgroup against reference) | SE |
|---|---|---|
| Medians m1, m0, constant hazards | ln(m0/m1) | √(s1² + s0²), with s = (ln upper − ln lower)/3.92 from each median's interval. Without intervals and without censoring: √(2.08/n1 + 2.08/n0) |
| Medians, Weibull with common shape k | k·ln(m0/m1) | k times the above, plus the uncertainty of k |
| Survival rates S1, S0 at the same time, proportional hazards | ln(−ln S1) − ln(−ln S0) | √(v1 + v0), with v = (1 − S)/(n·S·(ln S)²) without censoring, or [SE(S)/(S·ln S)]² with a published SE |
| Digitised curve with numbers at risk | Rebuild data (Guyot), fit a Cox model | From the fit |

Steps:

- Constant hazard λ: S(t) = exp(−λt), so the median is ln 2/λ and λ1/λ0 = m0/m1.
- Weibull: S(t) = exp(−λt^k), so median^k = ln 2/λ and λ1/λ0 = (m0/m1)^k.
- Proportional hazards: S1(t) = S0(t)^HR, so HR = ln S1/ln S0.
- SE of a log median: Var(median) ≈ Var(S at the median)/density². Without censoring Var(S) = 0.25/n. With a constant hazard the density at the median is λ/2 and the median is ln 2/λ. So Var(ln median) = 0.25/(n·(ln 2/2)²) = 2.08/n. Check [SIM]: n = 150 gives 0.1177 simulated against 0.1178.

Worked number:

| Assumption | HR | Log HR |
|---|---|---|
| Constant hazards: 21.8/8.8 | 2.48 | 0.907 |
| Weibull shape 0.8 | 2.07 | 0.726 |
| Weibull shape 1.2 | 2.97 | 1.089 |
| Weibull shape 1.5 | 3.90 | 1.361 |

Sampling SE [ASM: 502 patients × 32% gives about 160 and 340, no censoring]: √(2.08/160 + 2.08/340) = 0.138. The real value is somewhat larger because of censoring.

**2. The day-99 landmark.** [DER] L = 99 days = 3.25 months.

- Proportional hazards with any common shape: conditioning on being event-free at L does not change the HR. Only the medians move. With shape 1.2 the medians after day 99 become 7.7 and 20.4 months. Formula: time after L = m·[1 + (L/m)^k]^(1/k) − L.
- Different shapes in the two groups: the HR changes with time, and the ranking-relevant value after the landmark differs from the value from time zero. I measure it as the HR that would give the same probability that a subgroup patient progresses before a reference patient.

| Shape, subgroup / reference (medians fixed at 8.8 and 21.8) | HR at 1, 3.25, 12, 24 months | Equivalent log HR from time 0 | Equivalent log HR after day 99 |
|---|---|---|---|
| 1.0 / 1.0 | 2.48 throughout | 0.91 | 0.91 |
| 1.2 / 1.2 | 2.97 throughout | 1.09 | 1.09 |
| 0.8 / 1.2 (subgroup front-loaded) | 4.73, 2.95, 1.75, 1.33 | 0.85 | 0.59 |
| 0.7 / 1.3 (more so) | 6.46, 3.18, 1.45, 0.96 | 0.78 | 0.39 |
| 1.3 / 0.9 (subgroup back-loaded) | 1.37, 2.19, 3.70, 4.88 | 0.94 | 1.18 |

- Front-loading is the plausible direction [ASM]: patients whose disease resists hormone therapy tend to progress at the first scans, and those scans fall before day 99. If so, the patients who reach day 99 are a selected, better group, and 0.91 is too high for our clock.
- Share of the subgroup among patients still event-free at day 99, under constant hazards [DER]: survival to day 99 is 0.774 and 0.902, so 32% at start becomes 29%.

**3. Unmeasured differences between patients.** [DER, gamma frailty model] If patients differ in ways no covariate records (variance θ), the HR seen in a whole group at time t is HR_c·(1 + θ·H0)/(1 + θ·HR_c·H0), where HR_c is the HR for like-for-like patients and H0 the reference cumulative hazard. Steps: group survival is (1 + θH)^(−1/θ), so the group hazard is h/(1 + θH); take the ratio.

| θ | HR_c | Group HR when reference survival is 0.9 | 0.7 | 0.5 |
|---|---|---|---|---|
| 0.5 | 2.5 | 2.33 | 2.04 | 1.80 |
| 1.0 | 2.5 | 2.19 | 1.79 | 1.55 |

So a published group-level contrast understates the like-for-like effect, more so later in follow-up. This pushes in the opposite direction to the landmark point. A model with good covariates sits between the two.

**4. Unadjusted against adjusted.** [DER] The median ratio compares whole subgroups. Our offset is added to a score that already contains other features. If subgroup patients are also worse on those features, the right offset is smaller than the unadjusted log HR. In my simulation the naive value was 1.52 where the right one was 0.90. The calibration in section 1 corrects this, because it holds the other features at the trial patients' own values.

**5. An uncertainty budget for the published value.** [DER, judgement]

| Source of error | Size on the log HR scale | Basis |
|---|---|---|
| Sampling error of two medians | 0.14 | Formula above, n about 160 and 340 |
| Shape of the hazard (0.8 to 1.2) | ±0.18, SD about 0.10 | Table above |
| Landmark with non-proportional hazards | −0.3 to +0.25 in my examples | Table above |
| Subgroup defined differently in trial and registry; other population differences | about 0.15 | Judgement |
| Unadjusted against adjusted | Removed by the calibration in section 1; otherwise up to +0.6 | Simulation |

- First two rows combined: √(0.138² + 0.105²) = 0.17. Adding two further components of 0.15 gives 0.27.
- So τ_pub ≈ 0.3 is a fair setting. A value below 0.2 claims more than is known.
- If the curve can be digitised, most of rows 2 and 3 disappear: read S(L + t)/S(L) for each subgroup at several t and use those as targets in the calibration.

### Gaps

- I did not find confidence intervals for the two medians or the exact subgroup sizes. The SE of 0.138 rests on 502 × 32%.
- I did not verify the medians 8.8 and 21.8 myself. They are taken from the brief and REPORT.md.
- The timing of the first tumour assessment in the trial is unknown to me. It decides how much early progression falls before day 99.
- Whether the test set contains only patients event-free at day 99 is my reading of REPORT.md, not a confirmed fact.
- The part of Tierney 2007 on curves was cut off in what I could read, and I could not check whether it discusses medians.

---

## 5. Ranking consequences: prevalence, hazard ratio and C-index

### Takeaway

For a binary marker, C = 0.5 + p(1 − p)(HR − 1)/(HR + 1). The subgroup decides 43.5% of pairs in the trial and 4.6% in the registry, so the same offset is worth about ten times more C in the trial. The loss from a wrong offset is flat near the optimum and steep only near zero.

### Cited Findings

- **[PUB]** Under proportional hazards, the probability that patient 2 outlives patient 1 is 1/(1 + exp(η2 − η1)), where η is the log-hazard score. The concordance probability is the average of this over pairs. — [Heller and Mo 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4886856), which attributes it to [Gönen and Heller 2005](https://ideas.repec.org/a/oup/biomet/v92y2005i4p965-970.html)
- **[PUB]** With discrete risk groups, pairs in the same group can be excluded, or counted as one half. The second version is a mix of the first and 0.5, pulled toward 0.5 as ties grow. — [Heller and Mo 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4886856)
- **[PUB]** Harrell's C has a limit that depends on the censoring pattern and on study length. — [Heller and Mo 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4886856)
- **[PUB]** In simulations with Cox models, the gain in discrimination from adding a binary risk factor grew with its hazard ratio and with its prevalence. — [Austin, Pencina and Steyerberg, snippet](https://pmc.ncbi.nlm.nih.gov/articles/PMC5499735)
- **[PUB]** For a single binary predictor the area under the curve depends on how ties are handled, and software differs. — [Muschelli 2019, abstract](https://arxiv.org/abs/1903.04881)
- **[REPORT]** Teams that probed the leaderboard report about 0.74 to 0.76 on the trial half. Our registry cross-validation is about 0.65. — `research/REPORT.md`

### Inferences

**1. Formula for a binary marker used alone.** [DER]

1. A random pair has both patients outside the subgroup with probability (1 − p)², both inside with p², and one of each with 2p(1 − p).
2. Same-group pairs have tied scores and count one half, as in Harrell's C.
3. In a mixed pair the subgroup patient progresses first with probability HR/(1 + HR) (the pairwise formula above).
4. C = 2p(1 − p)·HR/(1 + HR) + [1 − 2p(1 − p)]·0.5 = 0.5 + p(1 − p)·(HR − 1)/(HR + 1).

This is the two-group case of Heller and Mo's discrete formula. I have not seen it printed in this form.

| Population | p | Share of mixed pairs | C of the marker alone at HR 2.48 |
|---|---|---|---|
| Registry | 0.024 | 4.6% | 0.510 |
| Trial | 0.32 | 43.5% | 0.592 |

Check [SIM], 1,500 patients, 60 runs: 0.5928 without censoring against 0.5924 from the formula. With about half the patients censored, Harrell's C read 0.600, slightly higher, because early events get more weight.

**2. Formula when the model also ranks inside groups.** [DER]

- C(δ) = [1 − 2p(1 − p)]·C_within + 2p(1 − p)·C_mixed(δ). Only the second part depends on δ.
- For a mixed pair let Q be the difference in model scores and R the difference in true remaining log hazards. Then C_mixed(δ) = E[ P(b + R)·1(δ + Q > 0) + (1 − P(b + R))·1(δ + Q < 0) ], with P(x) = 1/(1 + exp(−x)).
- Slope: dC_mixed/dδ = density of Q at −δ × E[ tanh((b + R)/2) | Q = −δ ]. It is zero when b = κ·δ, where κ is the calibration slope of the score for the remaining risk.
- So the best offset is δ* = b/κ. If the score is on the true log-hazard scale (κ = 1), the best offset is the true log HR.
- Limits: δ = 0 ranks mixed pairs by the other features only. δ very large ranks every subgroup patient first, which is still right with probability about HR/(1 + HR).

**3. How much C is lost by a wrong offset.** [DER, numerical integration; normal scores, calibrated score, no censoring, p = 0.32]

Loss in C × 1,000 against the best offset. Within-group C is 0.62.

| True log HR b | δ = 0 | 0.25·b | 0.5·b | 0.75·b | b | 1.5·b | 2·b | 3·b | very large |
|---|---|---|---|---|---|---|---|---|---|
| 0.3 | 4.9 | 2.7 | 1.2 | 0.3 | 0 | 1.1 | 3.9 | 12.0 | 29.4 |
| 0.5 | 13.1 | 7.2 | 3.1 | 0.7 | 0 | 2.2 | 6.9 | 15.0 | 18.8 |
| 0.9 | 38.5 | 19.9 | 7.7 | 1.6 | 0 | 2.7 | 5.4 | 6.5 | 6.5 |
| 1.2 | 61.7 | 30.0 | 10.4 | 1.8 | 0 | 1.7 | 2.4 | 2.5 | 2.5 |

The same table at registry prevalence (p = 0.024) is about ten times smaller: 4.1 at δ = 0 for b = 0.9.

Loss × 1,000 for a fixed applied offset against several truths, for three strengths of the model inside groups:

| Applied δ | Within-group C | b = 0 | b = 0.3 | b = 0.6 | b = 0.9 | b = 1.2 | b = 1.5 |
|---|---|---|---|---|---|---|---|
| 0 | 0.62 | 0 | 4.9 | 18.5 | 38.5 | 61.7 | 85.4 |
| 0.45 | 0.62 | 10.0 | 1.1 | 1.0 | 7.7 | 18.7 | 31.5 |
| 0.9 | 0.62 | 30.0 | 12.0 | 2.6 | 0 | 1.8 | 6.0 |
| 1.8 | 0.62 | 50.4 | 27.8 | 13.4 | 5.4 | 1.7 | 0.3 |
| 0 | 0.68 | 0 | 3.1 | 12.0 | 25.9 | 43.5 | 63.3 |
| 0.45 | 0.68 | 6.7 | 0.7 | 0.7 | 6.0 | 15.6 | 28.2 |
| 0.9 | 0.68 | 23.4 | 10.1 | 2.4 | 0 | 2.1 | 7.6 |
| 1.8 | 0.68 | 58.9 | 38.3 | 22.5 | 11.5 | 4.5 | 1.0 |
| 0 | 0.73 | 0 | 2.2 | 8.8 | 19.3 | 32.9 | 48.9 |
| 0.45 | 0.73 | 4.9 | 0.5 | 0.5 | 4.7 | 12.5 | 23.2 |
| 0.9 | 0.73 | 18.2 | 8.0 | 1.9 | 0 | 1.9 | 7.0 |
| 1.8 | 0.73 | 54.5 | 37.1 | 23.0 | 12.4 | 5.2 | 1.2 |

Readings:

- **Flat near the optimum.** Being 25% low costs under 0.002. Being 50% high costs under 0.003.
- **Steep near zero.** No offset at all costs 0.019 to 0.039 when b = 0.9.
- **Asymmetry depends on the model.** With a weak model inside groups (0.62), a doubled offset costs 0.005 and no offset costs 0.039: over-correcting is seven times cheaper. With a strong model (0.73) the two costs are 0.012 and 0.019: nearly even. The rule: compare b with the SD of the score difference between two random patients (√2 × score SD). When b is larger, over-correction is cheap.
- **Break-even.** Applying δ instead of nothing pays off when the true b is above about half of δ (for δ = 0.9: gain at b = 0.6, loss at b = 0.3).
- **Under uncertainty the prior mean is the best single choice.** With b ~ N(0.9, τ²) the offset that maximised expected C was 0.90 for τ = 0.2, 0.4 and 0.6 (grid step 0.05). The expected loss from not knowing b was 0.001, 0.004 and 0.009.

**4. What this implies with the REPORT numbers.** [DER on REPORT values]

- The current trial model's subgroup contrast is about 0.49 (item 3 of section 2). On normal scores the mean percentile of subgroup patients among the others is Φ(δ/(√2·SD)). A percentile of 77 [REPORT] with δ = 0.49 implies a score SD of 0.47.
- The same formula turns a target contrast into a target percentile, which is easy to check on the 27 registry patients:

| Total subgroup contrast δ | Mean risk percentile of the subgroup (score SD 0.47) |
|---|---|
| 0.49 (now) | 77 |
| 0.64 (registry's own estimate) | 83 |
| 0.75 | 87 |
| 0.80 | 89 |
| 0.91 (medians, constant hazards) | 91 |

- Change in trial C × 1,000 from raising the total contrast from 0.49 (within-group C 0.68, p = 0.32):

| New total contrast | Truth 0.3 | 0.49 | 0.64 | 0.8 | 0.91 | 1.09 |
|---|---|---|---|---|---|---|
| 0.64 | −2.4 | −0.7 | +0.7 | +2.1 | +3.1 | +4.7 |
| 0.75 | −4.8 | −2.0 | +0.3 | +2.8 | +4.5 | +7.2 |
| 0.80 | −6.2 | −2.7 | 0.0 | +2.9 | +4.8 | +8.0 |
| 0.91 | −9.2 | −4.8 | −1.2 | +2.6 | +5.2 | +9.4 |
| 0 (drop the effect) | −1.9 | −8.1 | −12.9 | −17.9 | −21.3 | −26.5 |

- A total of 0.75 to 0.80 gains about 0.003 to 0.005 if the truth is 0.8 to 0.9, is neutral at 0.64, and loses 0.002 to 0.003 if the model is already right. The values are within 20% of these at within-group C of 0.62 and 0.73.
- This is a small gain. The reason is that the model is not at zero: it already carries more than half of the effect. The size of the "blind spot" is 0.3 on the log-hazard scale, not 0.9.
- The earlier comparison in REPORT.md (rank correlation 0.98 with and without published effects in a 32% mix) changed the contrast only from about 0.45 to 0.49 (percentile 74 to 77). It could not have moved the ranking.

### Gaps

- All numbers in items 2 to 4 assume normal scores, a calibrated score, proportional hazards and no censoring. Harrell's C under censoring weights early events more; my check with censoring showed the same pattern but slightly larger effects.
- I found no published closed formula for C as a function of a mis-set subgroup offset. The tables are my computation.
- The within-group C of the trial model in the trial is unknown. The reported 0.74 to 0.76 includes the mixed pairs.
- The Gönen and Heller 2005 paper itself could not be read (the file would not open). The pairwise formula is quoted from Heller and Mo 2016.

---

## 6. Combining a subgroup offset with flexible models (trees, rankers, blends)

### Takeaway

An offset only has meaning on the log-hazard scale. Put the model's out-of-fold score on that scale with a one-covariate Cox fit, then add δ·z once, after any blending. A score whose spread is wrong by a factor of 2 to 4 wastes 0.005 to 0.020 of the 0.039 the offset could give.

### Cited Findings

- **[PUB]** Regressing the outcome on a model's prognostic index in a Cox model gives the calibration slope, the factor that puts the index on the log-hazard scale of the new data. — [van Houwelingen 2000, snippet](https://scilit.com/publications/c008578b24227f67c955c8a41d9fc66c)
- **[PUB]** In XGBoost a per-row `base_margin` overrides `base_score` and acts like the offset of a generalised linear model. The documentation's example is a log-exposure offset for count data. — [XGBoost intercept tutorial](https://xgboost.readthedocs.io/en/stable/tutorials/intercept.html)
- **[PUB]** XGBoost's Cox objective returns a linear predictor (log relative hazard); survival curves need a separate Breslow step. — [Dening et al. 2026, snippet](https://arxiv.org/abs/2611.24837)
- **[REPORT]** After the trial model's score, the leftover HR of the subgroup in the registry is 1.16 (0.74 to 1.83). One SD of the risk score multiplies the hazard by 2.04 in year 1 and by 1.47 later. — `research/REPORT.md`

### Inferences

**1. Recipe.** [DER]

1. Produce out-of-fold scores s for the registry patients from the model or blend. In-sample scores are too spread out.
2. Fit a Cox model of the registry outcome on s alone. Its coefficient γ is the calibration slope. γ·s is on the log-hazard scale. If the relation is curved (rank-type scores), replace s by its normal score first, using the registry distribution as the reference for both studies.
3. For trial patients compute γ·s with the same mapping. Do not re-rank inside the trial before this step.
4. Final trial score = γ·s + (δ_total − contrast already present)·z.
5. For the calibration in section 1, use η = γ·s and the Breslow baseline from the fit in step 2. Then δ comes out directly as the missing part, and step 4 needs no subtraction.

**2. Measuring the contrast already present.** [DER] Two quick checks on the registry:

- Leftover HR: a Cox fit of the outcome on z with γ·s as a fixed offset. Contrast present = (unadjusted log HR of z) − (leftover log HR). With REPORT values: 0.642 − ln 1.16 = 0.49.
- Percentile: mean risk percentile of the 27 patients, converted with the table in section 5.

**3. Cost of a wrong scale.** [DER, same model as section 5, b = 0.9, p = 0.32] The score is c times the calibrated one and δ = 0.9 is added without rescaling.

| c (spread of score relative to calibrated) | Best offset on that scale | C with δ = 0.9 added blindly | C at best offset | Loss |
|---|---|---|---|---|
| 0.25 | 0.23 | 0.6458 | 0.6523 | 0.0065 |
| 0.5 | 0.45 | 0.6469 | 0.6523 | 0.0054 |
| 1 | 0.90 | 0.6523 | 0.6523 | 0 |
| 2 | 1.80 | 0.6445 | 0.6523 | 0.0078 |
| 4 | 3.60 | 0.6323 | 0.6523 | 0.0200 |

Without any offset C was 0.6138. So even a badly scaled offset beat none here, but a score four times too wide lost half the gain.

**4. Pitfalls.**

- **Rank averaging dilutes an offset** given to one member. Add the offset after the blend. [DER]
- **Double counting.** A tree may have split on z or on a near-copy. Measure the contrast present (item 2) and add only the rest. [DER]
- **Ranking losses have no natural scale.** Pairwise rankers and boosted trees with a rank objective need step 2 without exception. [DER]
- **The slope may be lower in the trial than in the registry.** If the score separates trial patients less than registry patients (κ below 1), the best offset is b/κ, larger than b (section 5, item 2). REPORT.md shows the score's strength already fades over follow-up. This is an argument against shading the offset downward "to be safe". [DER]
- **XGBoost.** Adding δ·z to the predicted margin after training is the same as predicting with `base_margin` = δ·z, because the Cox objective's output is additive on the log-hazard scale. Training with a `base_margin` is a different thing: the trees then fit what the offset leaves over, in the registry. Do not train the registry model with the trial's δ (section 3, item 2). [DER]
- **Scores from one-covariate Cox fits on tiny subsets are noisy.** γ should come from all registry patients, not from the 27. [DER]

### Gaps

- I did not find XGBoost documentation that shows `base_margin` with the Cox objective. The equivalence stated above is by reasoning and should be tested on a toy case.
- I found no published study of adding a literature-based subgroup offset to a tree or ranking model.
- Royston and Altman 2013 and van Houwelingen 2000 were not read in full.

---

## 7. Semi-supervised and transductive ideas that use the target covariates

### Takeaway

Target covariates can correct for a different patient mix. They cannot reveal that the same patient has a different outcome in the trial. The only "semi-supervised" device that touches an outcome shift is one that brings in outcome information about the target from outside, which is what the published medians do.

### Cited Findings

- **[PUB]** When the features cause the outcome, the distribution of the features and the rule linking features to outcome are independent mechanisms. Knowing the feature distribution better (from unlabelled data) then does not help to learn the rule. Unlabelled data can help in the reverse direction, when the outcome causes the features. The same argument is made for transfer and domain adaptation. — [Schölkopf et al. 2012](https://arxiv.org/abs/1206.6471)
- **[PUB]** Later work refines this: with both causes and effects among the features, the useful part of unlabelled data is the distribution of effect features given cause features. — [search summary of follow-up work](https://arxiv.org/abs/1905.12081)
- **[PUB]** Empirical results on adaptation methods, importance weighting and self-training under shift are in `07_domain_shift.md` (sections 2.3, 2.4 and 3.1): no reliable gain from adaptation methods, and self-training lost up to 0.008 in that review's simulation. Not repeated here.
- **[PUB]** Averaging an individual-level model over another study's covariate distribution is an established way to use that study's covariates together with its published outcomes. — [Phillippo 2024, abstract](https://arxiv.org/abs/2401.12640)

### Inferences

What each transductive idea can and cannot do for the subgroup problem. [DER]

| Idea | Uses | Helps with a different patient mix? | Helps with a different subgroup effect? |
|---|---|---|---|
| Importance weighting toward trial-like patients | Target covariates | Sometimes, if the model form is wrong (see 07) | No. The 27 patients carry about 19 events of information however they are weighted. Weighting them up acts like lowering the penalty on z, which can be done directly. |
| Self-training or pseudo-labels | Target covariates and the model's own predictions | Little | No. The pseudo-labels repeat the model's current subgroup contrast. An added offset is simply copied back. |
| Feature alignment (CORAL and similar) | Target covariates | No reliable gain (see 07) | No |
| Clustering or mixture models on the trial patients | Target covariates | Describes the mix | No. Without outcomes the hazard of a cluster is not identified. |
| Knowing p = 0.32 at prediction time | Target covariates | Not needed for the ranking itself | Indirectly: it tells how many pairs the offset affects, so how much care the offset deserves (section 5). |
| Averaging the model over the trial patients to match published medians (section 1) | Target covariates and published outcomes | Yes | Yes. This is the only row that brings in outcome information from the target. |

- The published medians act as two weak labels for the whole trial. The calibration in section 1 is semi-supervised learning from those two labels.
- Use of unlabelled test features inside the notebook is acceptable under the host's ruling quoted in `07_domain_shift.md`. Use of published results with citation is acceptable under the ruling quoted in the brief. I did not find a ruling on combining the two in one step. [ASM that it is allowed]

### Gaps

- I found no survival-specific study showing that a transductive method recovers a subgroup's outcome shift without target outcomes. The argument above is by logic and by the causal-direction result.
- The Schölkopf argument is stated for clean causal and anticausal cases. Our features mix causes of progression with early effects of the disease (for example early laboratory changes). In principle unlabelled data could carry a little information through the effect features. I found nothing that quantifies this for survival ranking, and I would not rely on it.
- I did not search for methods that learn from several published aggregates at once (for example subgroup medians from several trials). That would be the natural next step if more published subgroup results are collected.
