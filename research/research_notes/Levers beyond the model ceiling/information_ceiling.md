# Information ceiling: how well can PFS on a CDK4/6 inhibitor be ranked from clinical data?

Written 1 Jan 2027. Companion to `research/literature/02_prognostic_factors.md` and `04_ml_for_pfs.md`; facts already in those two notes are referred to, not repeated.

**Terms, once.** *PFS*: time until the cancer grows or the patient dies. *C-index (C)*: share of comparable patient pairs that a model ranks in the right order; 0.5 is chance. *HR*: hazard ratio, how much faster events happen in one group. *Prognostic index (PI)*: the single risk number a Cox model gives each patient (the sum of log-HRs). *SD*: standard deviation. *Landmark*: only patients still progression-free at a set day are followed, from that day. *TFI*: treatment-free interval, the gap between the end of adjuvant (post-surgery) endocrine therapy and relapse. *Case mix*: how different the patients in a cohort are from each other. *Oracle C*: the C a model would get if it knew every patient's true risk exactly; no real model can beat it.

**How each claim is marked.**
- **[V]** I opened the source in this session and the number was extracted from its text (through a page-reading tool, so check any figure before it goes into a write-up).
- **[V-prior]** Verified in notes 02 or 04, not re-read now.
- **[U]** Unverified: search snippet, abstract, secondary source, or recalled.
- **[SIM]** My own calculation on synthetic data. No project data was read. Monte Carlo error is about ±0.004 per figure. The two scripts (`ceiling_sim.js`, `budget.js`, run with Node) sit in a temporary folder, `sims\`, and are not saved in the project; copy them if the figures need to be reproduced.

---

## 1. Published models for PFS on CDK4/6 inhibitors or first-line endocrine therapy: what C do they reach, and what is the best externally validated clinical-only value?

### Takeaway
No clinical-only PFS model in this disease has an external C above 0.65. The higher published figures (0.71 to 0.74) are internal, start the clock at treatment start, and lean on liver metastases, Ki-67, line of therapy and primary endocrine resistance.

### Cited Findings
Only rows that add to the table in note 04 (section 2a) are listed.

| Model | Data, n | Predictors | Validation | C-index | Mark |
|---|---|---|---|---|---|
| PADA-1 ancillary ctDNA analysis (first-line palbociclib + aromatase inhibitor) | 369 with paired plasma, second sample at a median of 28 days | Clinical model, then clinical + baseline and early ctDNA | Internal | PFS: clinical only **0.593**, with ctDNA **0.647**. Overall survival: 0.603 to 0.700 | [V] of a secondary source, [OncoDaily summary](https://oncodaily.com/oncolibrary/breast-oncology/ctdna-dynamics); the journal paper was not opened |
| MONALEESA-2/-3/-7 multimodal preprint | 1,355 train, 382 test | Clinical + gene expression + ctDNA | Held-out part of the same trials (internal) | Late fusion **0.727 (0.641-0.799)**, early fusion 0.718 (0.631-0.791); "slightly outperforming" single-modality models; risk groups HR 0.28 (0.20-0.38). Top 40 features: 18 clinical, 20 expression, 2 ctDNA. Higher risk with liver involvement, higher grade, early relapse | [V] abstract only, [Sciety record](https://sciety.org/articles/activity/10.64898/2026.10.09.26364892). **Clinical-only C still not found** |
| Nine older survival models for de novo metastatic breast cancer, tested on a registry | 642 (Singapore-Malaysia registry) | Performance status, ER status, metastatic sites, disease-free interval | **External** | **0.50 (0.48-0.53) to 0.63 (0.60-0.66)**. Endpoint is overall survival, before the CDK4/6 era | [V] [Miao 2014, PLoS ONE](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0093755) |
| Palbociclib nomogram (second source for the row in note 04) | 214 | Baseline clinical | Internal | C 69.7% and 72.1% for 6- and 12-month PFS | [U] [listing](https://search.bvsalud.org/gim/resource/en/wpr-984729) |
| Flatiron "rapid progression" models (ASCO 2026) | more than 10,800 | Demographics, clinical, **laboratory values** | Not described | No C reported. Listed predictors include abnormal liver enzymes, stage IV at first diagnosis, shorter time from metastatic diagnosis, higher disease burden, bone-only disease | [U] [Flatiron summary](https://resources.flatiron.com/publications/using-ml-to-predict-rapid-progression-for-patients-pts-with-hr/her2-metastatic-breast-cancer-mbc-treated-with-frontline-1l-cdk-4/6-inhibitors-cdk-4/6i) |
| Multimodal survival models across cancers, review | many | Pathology images + omics | External | 0.583 to 0.778 | [U] [arXiv 2507.16876](https://arxiv.org/pdf/2507.16876) |

From note 04, for the ranking that follows: Polley 0.58 (internal, n=891), Zhao 0.681 internal and **0.649 / 0.634 external**, Merzhevich (RIBANNA + RIBECCA pooled) 0.728 at month 6 falling to 0.664 at month 36, Pannunzio 0.74 (0.67-0.80) on 138 patients, Liu 0.714, Badaoui 0.54 to 0.55 for ECOG or physical function alone. [V-prior]

### Inferences
- **Best externally validated, clinical-only C: about 0.63 to 0.65** (Zhao, health-record features, abstract only), with the older survival models at 0.50 to 0.63 (Miao). Everything above 0.70 is internal.
- Two independent clinical-only baselines sit at **0.58 to 0.59** (Polley, PADA-1) even though they include progesterone receptor status, site of disease and disease-free interval in the clear. A cross-validated 0.65 on landmark data with masked sites is therefore above the typical published clinical baseline, not below it.
- Adding gene expression and ctDNA inside the MONALEESA trials reached only 0.727, with an interval from 0.64 to 0.80. Molecular data do not open a large gap over good clinical models.

### Gaps
- Clinical-only C of the MONALEESA preprint (full text not reachable).
- No C-index found for any model from PRAEGNANT, ESME, SONABRE or pooled PALOMA. My searches returned nothing for these registries; they publish hazard ratios, not prediction models.
- CDKPredict (Research Square, 10.21203/rs.3.rs-10176871/v1): the page returned only its title, "a clinicogenomic model", so no numbers.
- PALMARES-2 multivariable table (403) and the Catalano 2025 dose-reduction landmark paper (403) could not be opened.

---

## 2. Landmark effect: what changes when every patient is already progression-free at about 3 months?

### Takeaway
A day-99 landmark removes the patients who are easiest to rank (early progressors) and so lowers the attainable C by roughly 0.04 to 0.08 against models scored from treatment start (0.04 to 0.09 in my simulation, 0.06 between Merzhevich's 6-month and 36-month scores); the baseline predictors that remain keep about the same hazard ratios, and TFI is the one that lasts longest.

### Cited Findings
- RIBANNA conditional PFS, ribociclib + aromatase inhibitor or fulvestrant, **n = 1,852**. Landmarks at 12, 24 and 36 months. Median PFS 35 months (32.3-38.4); conditional median 40.5 months (35.0-45.5) at 12 months and 53.6 months (42.7-not reached) at 24 months. Chance of two more progression-free years: 61.75% at start, 62.95%, 65.65% and 72.74% at the three landmarks. [V] [PMC12146538](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/), read through the Europe PMC full text
- Same paper, by subgroup (point estimates only; **no hazard ratios or tests are reported**): liver metastases and grade 3 start worse and approach the other patients by 24 to 36 months; internal-organ metastases fade less clearly; age ≥75 starts better and the difference is gone at 36 months; **TFI ≤12 months stays worse at every landmark**; menopausal status makes no difference. Bone-only disease, de novo status, ECOG, number of sites and endocrine partner were not analysed. [V] same source
- The paper does not say how or how often progression was assessed. [V] same source
- French ESME cohort, 6-month landmark: grade 3 HR 1.26 (1.13-1.40), ≥3 sites 1.38 (1.22-1.55), de novo 0.86 (0.79-0.94), against 1.31, 1.32 and 0.81 at baseline. [V-prior] note 02
- Merzhevich's pooled ribociclib model loses discrimination as the horizon lengthens: 0.728 at month 6, 0.699 at 12, 0.682 at 24, 0.664 at 36. [V-prior] note 04
- MONALEESA pooled long-term responders (PFS over 4 years) had lower baseline ctDNA fraction and fewer CCND1 or TP53 alterations, i.e. the signal for very long benefit is molecular. [U] [Pharmacy Times report](https://www.pharmacytimes.com/view/monaleesa-data-reveal-robust-long-term-disease-control-with-ribociclib)
- Simulation: same prognostic index, true C 0.65 from the landmark onward. If the risk factors act 2 or 3 times more strongly (on the log scale) during the first 99 days, C measured from treatment start is **0.684 or 0.720**, while C from the landmark is **0.646 or 0.634**. With no extra early effect both are 0.65. [SIM]

### Inferences
- The landmark does not change *which* baseline factors matter within the first year (ESME: hazard ratios at 6 months equal those at baseline within error). It changes *how much total signal is left*, because the primary-resistant patients who progress at the first scan are gone.
- Published Cs scored from baseline at short horizons (Merzhevich 0.728 at month 6; Pannunzio 0.74) are therefore not targets for a day-99 task. The like-for-like figure is the long-horizon 0.66 to 0.68.
- Factors that fade with time (liver, grade) lose value the longer the follow-up; TFI and endocrine-resistance history keep theirs. For a landmark model this argues for weighting treatment-history features above disease-extent features.

### Gaps
- No published C-index for any CDK4/6 model fitted or scored from a 3-month landmark.
- The share of patients who progress before day 99 in ribociclib registries was not found, so the size of the "removed easy group" is not known from the literature.

---

## 3. Why might trial patients be easier to rank than registry patients?

### Takeaway
A trial C of 0.74 to 0.76 next to a registry C of 0.65 does not need better biology: a more mixed trial population, a shorter follow-up window, cleaner event recording and small-sample luck can each add 0.01 to 0.07. Random error in progression *dates* costs little; wrongly recorded *events* cost more.

### Cited Findings
**Outcome recording in routine care versus trials**
- Flatiron versus PALOMA-2 (letrozole alone): trial scans were CT or MRI every 12 weeks (±7 days) under RECIST 1.1; in routine care assessments were at the physician's discretion, RECIST was generally not used, and **22.4% of patients had no recorded tumour assessment** during a mean 5.8 months of first-line therapy. Real-world progression is the clinician's documented judgement; its date is the earliest evidence the clinician cites, or the note date. Deaths were known only to the month. Median PFS after weighting 18.4 (12.8-23.3) versus 16.6 (13.7-22.2) months; HR 1.04 (0.69-1.56). n = 107 versus 222. [V] [Bartlett 2020, PLoS ONE](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0227256)
- So group-level medians agree, but the study says nothing about agreement patient by patient, which is what a ranking metric needs. [V] same source (my reading of what it does not report)
- Simulation study of real-world endpoint error (multiple myeloma, 365 patients per run, true median PFS 34.2 months): irregular assessment timing alone biased median PFS by +0.67 months (2%); missing half of true progressions (sensitivity 0.5) by +13 months (38%); 20% false progressions (specificity 0.8) by -6.4 months (-18.7%). **Effect on hazard ratios or on discrimination was not studied.** The sensitivity and specificity values are assumptions, not measurements. [V] [Ackerman 2024, Frontiers](https://www.frontiersin.org/articles/10.3389/fdsfr.2024.1423493/full)
- Lung cancer record studies: RECIST could be applied to only 6 of 26 patients; radiology-anchored and clinician-anchored progression dates matched 90% of the time; inter-abstractor agreement on the date 0.85 (0.81-0.89). [U] [Griffith 2019](https://link.springer.com/article/10.1007/s12325-019-00970-1), [PMC6822856](https://pmc.ncbi.nlm.nih.gov/articles/PMC6822856)
- Clinician-assessed response versus central RECIST review, 100 patients: agreement 71% (61%-80%). [U] [Ma 2022, PMC9099424](https://pmc.ncbi.nlm.nih.gov/articles/PMC9099424)
- Scheduled assessment makes progression interval-censored; using the detection date overestimates median PFS, and the bias grows with the gap between scans. [U] [Panageas 2007, abstract](https://synapse.mskcc.org/synapse/works/18005)

**Case mix**
- The C-statistic at validation depends on the coefficients *and* on how varied the patients are: "A population with a more heterogeneous case-mix has a higher SD of the linear predictor." In a 14-cohort case study one model's C ran from 0.64 to 0.85 (0.71 at development), and part of that spread was case mix, not wrong coefficients. [V] [Nieboer 2016, PLoS ONE](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0148820)
- Line of therapy is a large between-patient difference: first line versus later, HR 2.65 (2.02-3.46) in 392 patients on ribociclib or palbociclib. [V] [PMC11674770](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/) (this paper's tables contain internal inconsistencies, see section 5)

**Censoring and horizon**
- Harrell's C is not a fixed property of a model: its limiting value depends on the censoring pattern, and it is a weighted average of time-specific discrimination with weights set by the study's follow-up. [U] [arXiv 2504.05630](https://arxiv.org/html/2504.05630v1), [scikit-survival guide](https://scikit-survival.readthedocs.io/en/latest/user_guide/evaluating-survival-models.html)

**My simulations of each mechanism** [SIM] (oracle C after a day-99 landmark, about 50% events)

| Mechanism | Setting | Change in C when the clean value is 0.75 | when it is 0.65 |
|---|---|---|---|
| Scan timing only | Trial scans every 12 weeks, or irregular visits (median gap 4 months), all progressions found | +0.003 to +0.009 (noise) | -0.003 to -0.001 (noise) |
| Late detection | Irregular visits, each visit finds only 70% of existing progressions | +0.004 to +0.006 (noise) | +0.003 to +0.005 (noise) |
| Random date error | Each date off by a random factor, log-SD 0.3 (about ±30%) | -0.003 to -0.012 | -0.007 to -0.010 |
|  | log-SD 0.5 | -0.015 to -0.020 | -0.015 to -0.021 |
|  | log-SD 0.8 (dates often wrong by a factor of 2) | -0.036 to -0.057 | -0.030 to -0.041 |
|  | log-SD 1.2 | -0.064 to -0.094 | -0.048 to -0.064 |
| Spurious events | 10% of patients get a false "progression" within 36 months, plus 70% detection | -0.020 to -0.030 | -0.022 |
|  | 20% spurious | -0.047 to -0.056 | -0.037 to -0.041 |
|  | 40% spurious, otherwise clean | -0.086 to -0.088 | -0.058 to -0.059 |

Ranges cover two shapes of the hazard over time (Weibull shape 1.0 and 1.4).

| Mechanism | Setting | C |
|---|---|---|
| Case mix (model at 0.65 inside each subgroup) | One subgroup | 0.650 |
|  | Two subgroups 60/40 whose hazards differ by HR 1.8 | 0.664 |
|  | Two subgroups 60/40, HR 2.5 | 0.682 |
|  | Two subgroups 50/50, HR 3.0 | 0.695 |
|  | Three subgroups 40/30/30, HR 1 / 2 / 4 | 0.698 |
|  | Three subgroups 40/30/30, HR 1 / 2.5 / 6 | 0.721 |
| Follow-up window, constant effects | Scored to 6 months / to 60 months after landmark | 0.658 / 0.651 |
| Follow-up window, effects that halve after month 12 | Scored to 6 / 12 / 24 / 60 months | 0.655 / 0.643 / 0.619 / 0.606 |
| Sampling spread of C (true value 0.70) | 80 / 120 / 200 / 400 test patients | SD 0.044 / 0.034 / 0.027 / 0.018 |

### Inferences
- **Date noise is not the explanation.** Scan schedules and late detection move C by less than 0.01. To pull a true 0.75 down to 0.65 by random date error alone, dates would have to be wrong by a typical factor of 3 or more, or 40% of patients would need a false event. Neither fits the 90% date agreement reported for record abstraction. A realistic registry penalty is **0.01 to 0.04**, mostly from events that are not true progressions (for example a switch of therapy recorded as progression) rather than from timing.
- **Case mix is the largest plausible lever.** If the trial mixes first-line and pretreated patients, or cohorts with median PFS as far apart as the 21.8 and 11.0 months quoted in note 04, a model that is no better *within* each group gains 0.015 to 0.07 on the pooled trial. This gain comes only if the model gets the between-group ordering right, which makes line of therapy and endocrine-resistance history the features that matter most for the trial half.
- **Follow-up length matters when effects fade.** RIBANNA shows liver and grade effects fading by 24 to 36 months. Under that pattern, the same model scores about 0.04 to 0.05 higher on a cohort followed for 6 to 12 months than on one followed for 5 years. A trial with a short, uniform follow-up is easier to rank than a registry with long follow-up.
- **Luck is not negligible.** With about 120 trial test patients the SD of C is 0.034, so an observed 0.75 is compatible with a true 0.70.
- Adding these: 0.65 (registry) + case mix 0.02 to 0.05 + cleaner events 0.01 to 0.03 + shorter window 0.00 to 0.04 gives 0.68 to 0.77 with no new predictor. The observed 0.74 to 0.76 is inside that range. This is my reconstruction, not a measured decomposition.

### Gaps
- No study measures patient-level agreement between real-world and RECIST progression dates in breast cancer, and none reports sensitivity or specificity of clinician-reported progression. The noise levels in my table are scenarios.
- No published work quantifies the effect of progression-date error on the C-index; the figures above are my simulation only.
- How progression was ascertained in RIBANNA, and the scan schedule of the trial behind the test set, were not found.

---

## 4. Theory: how much risk separation does a given C-index need?

### Takeaway
A prognostic index with a hazard ratio of 2 per SD gives C = 0.672. C = 0.65 corresponds to about 1.8 per SD, 0.70 to 2.3, and 0.75 to 3.2; moving from 0.65 to 0.70 means doubling the explained variance in log-hazard, and to 0.75 quadrupling it.

### Cited Findings
- Under proportional hazards the chance that the higher-risk patient of a pair fails first is exp(a)/(exp(a)+exp(b)) for log-hazards a and b. For a normally distributed index with SD s, C is the average of that quantity over pairs, with the difference distributed N(0, 2s²). Evaluated numerically: [SIM]

| HR per SD of the index | C | HR, upper half vs lower half of patients |
|---|---|---|
| 1.2 | 0.551 | 1.3 |
| 1.5 | 0.609 | 1.9 |
| 1.75 | 0.644 | 2.4 |
| **2.0** | **0.672** | 3.0 |
| 2.5 | 0.712 | 4.3 |
| 3.0 | 0.740 | 5.8 |
| 4.0 | 0.775 | 9.1 |
| 5.0 | 0.797 | 13.0 |

| Target C | HR per SD needed | Variance of the index | Relative to C = 0.65 |
|---|---|---|---|
| 0.60 | 1.45 | 0.137 | 0.4x |
| 0.65 | 1.80 | 0.343 | 1.0x |
| 0.68 | 2.08 | 0.539 | 1.6x |
| 0.70 | 2.33 | 0.713 | 2.1x |
| 0.72 | 2.63 | 0.933 | 2.7x |
| 0.75 | 3.24 | 1.384 | 4.0x |
| 0.80 | 5.16 | 2.690 | 7.8x |

- Royston and Sauerbrei's D measure is the log hazard ratio between the upper and lower halves of the risk distribution, and Jinks, Royston and Parmar built an empirical formula converting Harrell's C to D from a literature review of prognostic models. [U] [Jinks 2015, PMC4603804](https://pmc.ncbi.nlm.nih.gov/articles/PMC4603804/). The formula as I recall it, **not confirmed in this session**, is D = 5.50(C - 0.5) + 10.26(C - 0.5)³, which gives HR per SD of 1.71 at C = 0.65, 2.10 at 0.70 and 2.62 at 0.75: slightly lower requirements than my table, because censoring tends to raise Harrell's C a little.
- A single yes/no factor with prevalence p and hazard ratio h gives C = 0.5 + p(1-p)(h-1)/(h+1) when used alone. A factor in 20% of patients with HR 2.2 gives 0.560; one in 25% with HR 1.3 gives 0.524. [SIM] (algebra)
- Variance budget from published hazard ratios (prevalences are my assumptions): prior line for advanced disease, TFI ≤12 months, ECOG ≥1, ≥3 sites, grade 3, de novo, prior chemotherapy and fulvestrant together explain a log-hazard variance of 0.152, which is **C ≈ 0.605**. Adding liver metastases, low progesterone receptor and high Ki-67 gives 0.290, **C ≈ 0.640**. Adding raised LDH gives 0.380, **C ≈ 0.657**. [SIM], hazard ratios from note 02 and section 5
- A model whose score correlates r with the true risk: if perfect knowledge would give 0.75, then r = 0.8 gives 0.690 and r = 0.7 gives 0.663; if perfect knowledge would give 0.70, r = 0.8 gives 0.655. [SIM]
- External C of older survival models in metastatic breast cancer: 0.50 to 0.63. [V] [Miao 2014](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0093755)

### Inferences
- The textbook clinical factors, even with liver, receptor level and Ki-67 in the clear, add up to about 0.64. A cross-validated 0.65 means the current models already extract everything those factors can give, presumably through the anonymous flags and the on-treatment data. This bottom-up figure agrees with the published clinical-only models at 0.58 to 0.65.
- Because C grows with the square root of explained variance and then flattens, late gains are expensive: each +0.01 near 0.65 needs roughly 17% more explained variance. Nothing in the list of documented predictors is large enough to double it.
- The budget assumes the factors are independent; in reality they overlap (note 02, "do not add univariable HRs"), so the true totals are lower.

### Gaps
- Jinks' equation and the typical D values from their review could not be opened (PMC served a browser check; Europe PMC timed out).
- Benchmarks from other metastatic tumours (kidney, prostate) were not verified. From memory, survival models there that include laboratory values sit around 0.66 to 0.73; treat as unverified.

---

## 5. Strong predictors, their size under CDK4/6 inhibition, and what can be built from the available columns

### Takeaway
The factors with hazard ratios near 2 are line of therapy, primary endocrine resistance or short TFI, and liver involvement. The first two can be built from the prior-treatment records; the third cannot be decoded. Everything else available is 1.1 to 1.4 and worth at most +0.005 each.

### Cited Findings
Hazard ratios already tabulated in note 02 are cited as [V-prior] without their confidence intervals repeated unless needed.

- **Line of therapy.** First line versus later: HR 2.65 (2.02-3.46) multivariable, n = 392, ribociclib 62% and palbociclib 38%. [V] [PMC11674770](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/). Pooled earlier estimates about 1.8 to 2.5. [V-prior] Survives adjustment in every cohort that reports it.
- **Endocrine resistance and TFI.** Primary resistance versus endocrine-naive 2.35 (1.33-4.18); secondary resistance 1.10 (0.70-1.73); pooled TFI ≤12 months about 1.6; RIBANNA medians 17.9 versus 40.1 months. [V-prior] Persists at 12-, 24- and 36-month landmarks. [V] [PMC12146538](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/). ESMO-style definition used in MONARCH 2: primary = relapse within the first 2 years of adjuvant endocrine therapy, or progression within 6 months of first-line endocrine therapy for advanced disease; secondary = the rest. [U] [PMC9411029](https://pmc.ncbi.nlm.nih.gov/articles/PMC9411029)
- **Liver and visceral disease.** Liver 2.17 and 2.68 adjusted; non-visceral 0.82. [V-prior] Top feature in Pannunzio and in the MONALEESA multimodal model. [V] [Sciety record](https://sciety.org/articles/activity/10.64898/2026.10.09.26364892). Effect fades by 24 to 36 months. [V] PMC12146538
- **Number of metastatic sites.** ≥3 versus fewer 1.32 at baseline and 1.38 at a 6-month landmark, adjusted. [V-prior]
- **De novo versus recurrent.** 0.81 baseline, 0.86 at landmark; mostly explained by short-TFI patients inside the recurrent group. [V-prior]
- **Disease-free interval.** ≥5 versus <5 years 0.68 (0.49-0.94). [V-prior]
- **Bone-only disease.** Protective in MONARCH 2/3 (p = 0.0007), no hazard ratio given. [V-prior]
- **Grade 3.** 1.31 baseline, 1.26 at landmark; fades by 24 to 36 months in RIBANNA. [V-prior], [V] PMC12146538
- **ECOG.** About 1.4 to 1.7 in trials and small cohorts, near nothing in RIBANNA; C of 0.54 alone. [V-prior]
- **Age.** 0.98 (0.91-1.05) in ESME; age ≥75 looks better early in RIBANNA and the difference is gone by 36 months. [V-prior], [V] PMC12146538
- **Prior chemotherapy.** Adjuvant 1.06 to 1.43, not significant in MONARCH 2/3; for advanced disease about 1.3. [V-prior]
- **Endocrine partner.** Fulvestrant versus letrozole 1.13 (0.89-1.45) when randomised. [V-prior]
- **Body mass index.** 1.00 (0.81-1.25). [V-prior]
- **Early dose reduction (on-treatment, before 3 months).** Median PFS 14.26 months (10.51-18) with a reduction in the first 3 months, 20.6 (14.45-26.74) with none, 33.12 (27.25-39) with a late reduction; univariable HR for early reduction 2.91 (1.91-4.43); n = 392 after excluding patients treated for under 3 months. The multivariable row is printed as 0.53 (0.37-0.76) with no reference stated, and other rows have estimates outside their own intervals, so only the medians and the univariable figure are usable. Immortal-time bias is not discussed; the "late" group is biased by design, the "early versus none" comparison less so. [V] [PMC11674770](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/)
- Against that: in MONALEESA-2, a landmark comparison of patients with at least one dose reduction by 3 months versus none gave an overall-survival HR of 0.96 (0.68-1.36). [U] [OncLive report](https://www.onclive.com/view/ribociclib-dose-reductions-do-not-affect-survival-outcomes-in-hr-her2--advanced-breast-cancer). Pooled MONALEESA median PFS by relative dose intensity: 24.8, 24.9 and 29.6 months for ≤71%, 72-96% and 97-100%; n = 818, about 42% needed a reduction. [U] [PMC8405616](https://pmc.ncbi.nlm.nih.gov/articles/PMC8405616)
- **Early neutropenia.** Grade 3-4 neutropenia in the first 56 days on palbociclib: PFS HR 0.87 (0.51-1.47) in the breast cohort, so no clear signal. [U] [PMC7492243](https://pmc.ncbi.nlm.nih.gov/articles/PMC7492243)
- **Early change in ECOG, weight or quality of life.** No landmark study found. Baseline patient-reported function, pain, fatigue and appetite loss are associated with PFS on abemaciclib. [V-prior] note 04 (Badaoui). Weight loss of 5% or more at 6, 12 or 18 months was not linked to PFS in MONARCH 2/3. [V-prior] note 02

### Inferences
- **Most valuable buildable predictor: an endocrine-history category.** From prior-treatment start and end days, setting and reason for stopping, assign each patient to: de novo; no prior endocrine therapy; relapse during adjuvant endocrine therapy in its first 2 years; relapse later on therapy or within 12 months of its end; relapse more than 12 months after its end; progression on endocrine therapy for advanced disease within 6 months; after 6 months. Keep the continuous TFI too. This is the one factor shown to survive both adjustment and long landmarks.
- **Second: line and pretreatment in the advanced setting.** Any prior systemic therapy for advanced disease, number of such lines, prior chemotherapy for advanced disease, last therapy stopped for progression, best response progressive disease. Its value is small where nearly everyone is first line and large where cohorts are mixed, so it mainly serves the trial half.
- **Third: day 0 to 99 trajectory.** Dose reduction or interruption before day 99, adverse-event count to day 99, change in ECOG, percent weight change, change in each questionnaire score. Because the landmark is day 99, using events before it carries no immortal-time bias. Evidence is one confounded registry signal against one null trial result, so enter these with shrinkage and test them by ablation.
- Counting the masked site flags (and a "single site" indicator) is allowed and carries the ≥3-sites effect; any liver-like effect can only enter as an anonymous flag whose weight the training labels decide.
- De novo status and disease-free interval follow directly from stage at first diagnosis and time since first diagnosis.

### Gaps
- No published estimate of how much any of these adds to the C-index of a CDK4/6 model; the "expected gain" column in section 7 is my calculation.
- No ribociclib-specific landmark analysis of early neutropenia, early ECOG change or early weight change was found.
- PALMARES-2 hazard ratios for ECOG and endocrine-resistance category (n about 1,980) remain unread.

---

## 6. Which single missing variable would add the most?

### Takeaway
Early on-treatment tumour information adds the most: early ctDNA change lifted C by 0.054 and serial CT by 0.06 in the only studies that report it. Among baseline variables, liver involvement and LDH are the largest single items, each worth about +0.015 to +0.03. None is in the available columns, so the gap to the best published models cannot be closed by modelling.

### Cited Findings
- Early ctDNA (baseline plus about day 28): PFS C from 0.593 to 0.647, overall survival from 0.603 to 0.700; baseline mean allele fraction HR 1.07 per 1% for PFS. [V] of a secondary source, [OncoDaily](https://oncodaily.com/oncolibrary/breast-oncology/ctdna-dynamics)
- Serial CT features at weeks 8, 16 and 24 in MONALEESA-3/-7: 0.58 to 0.64. [V-prior] note 04
- LDH: low-to-high change during first-line treatment HR 3.96 (2.00-7.82) for PFS, not a CDK4/6 cohort. [U] [Pelizzari 2019](https://pubmed.ncbi.nlm.nih.gov/31450641/). High LDH above 300 U/L on palbociclib HR 2.58 (1.49-4.26); source-to-claim link not confirmed. [U] [PMC10692150](https://pmc.ncbi.nlm.nih.gov/articles/PMC10692150). High LDH and low albumin independent predictors of PFS on palbociclib, n = 79. [U] [PMC11759466](https://pmc.ncbi.nlm.nih.gov/articles/PMC11759466/)
- Flatiron's large model lists abnormal liver enzymes among its predictors. [U] [Flatiron summary](https://resources.flatiron.com/publications/using-ml-to-predict-rapid-progression-for-patients-pts-with-hr/her2-metastatic-breast-cancer-mbc-treated-with-frontline-1l-cdk-4/6-inhibitors-cdk-4/6i)
- Liver 2.17 to 2.68; progesterone receptor ≥20% 0.77; Ki-67 a main predictor in Pannunzio. [V-prior]
- Gain when one independent factor is added to a model already at C = 0.65: liver (20%, HR 2.2) **+0.017**; LDH (25%, HR 2.0 to 2.6) **+0.015 to +0.027**; primary endocrine resistance (12%, HR 2.3) +0.012; prior line (20%, HR 1.8) +0.010; TFI ≤12 months (20%, HR 1.6) +0.006; Ki-67 (35%, HR 1.4) +0.005; ECOG ≥1 (40%, HR 1.4) +0.005; ≥3 sites +0.003; grade 3, low progesterone receptor, de novo +0.002 each; fulvestrant +0.000. Prevalences are my assumptions, and independence makes these upper bounds. [SIM]

### Inferences
- Ranking of missing information by expected value: early molecular or imaging response (+0.05 to +0.06) > LDH and liver-function tests (+0.015 to +0.03) ≈ decoded liver involvement (+0.01 to +0.02) > Ki-67 (+0.005) > progesterone receptor level (+0.002).
- Even with all of them, published models stop at 0.73 to 0.74 from baseline. On landmark registry data the equivalent would be about 0.68 to 0.70.
- The day-99 data are the only available stand-in for "early response". They contain toxicity and patient condition, not tumour burden, which is why I expect far less than the ctDNA or CT gain.

### Gaps
- LDH effect on a CDK4/6 inhibitor from a large cohort: only small single-centre studies found, none opened in full.
- No head-to-head study of which single variable adds most C to a clinical model.
- Blood-count ratios (neutrophil-to-lymphocyte, monocyte-to-lymphocyte) were described in a search summary as independent predictors of shorter PFS on CDK4/6 inhibitors, but I could not pin the statement to a source, so it is not counted above.

---

## 7. Verdict, predictor table, and what I could not find

### (1) Verdict on the ceiling
A cross-validated C of about 0.65 is at or very near the ceiling for this kind of data, and I put the realistic headroom at +0.01 to +0.02 (to roughly 0.66 to 0.67). Three lines of evidence agree. First, clinical-only PFS models that see liver status, receptor level and disease-free interval in the clear score 0.58 to 0.59 internally (Polley, PADA-1), the only externally validated one scores 0.63 to 0.65, and the pooled ribociclib registry-plus-trial model falls to 0.66 once the horizon reaches three years; the 0.71 to 0.74 figures are internal, scored from treatment start, and rely on early progressors, mixed lines, liver metastases and Ki-67. Second, a C of 0.65 already needs a hazard ratio of 1.8 per SD of the risk score, and the documented clinical factors add up to only about 0.61 without liver and laboratory data and 0.64 to 0.66 with them; reaching 0.70 would need twice the explained variance, and no available or buildable predictor is that large. Third, the day-99 landmark removes the easy cases, which by itself accounts for 0.04 to 0.08 of the distance to baseline-origin models. The 0.74 to 0.76 seen on trial patients does not contradict this: a more mixed trial population, a shorter follow-up window and cleaner event recording can together lift the same model by 0.03 to 0.12, and a test set of about a hundred patients adds a sampling SD of about 0.03 on top. Random error in progression dates is a minor part (under 0.02 unless events themselves are wrong). The practical consequence is that remaining effort should go to features that order patients *between* trial subgroups (line of therapy, endocrine-resistance category), not to squeezing the registry cross-validation score. Confidence: about 80% that registry-type C cannot exceed 0.68 with these columns; moderate (about 60%) on the split of the trial-registry gap between case mix, horizon and noise, which rests on my simulations.

### (2) Predictor table
"Expected gain" is the increase in C when the factor is added to a model already at 0.65, assuming it is not yet represented and is independent of what is (so an upper bound). All gains are [SIM]; effect sizes are from the sources in sections 5 and 6.

| Predictor | Effect on PFS under CDK4/6 inhibition | Status | How to build the proxy | Expected gain in C |
|---|---|---|---|---|
| Endocrine-resistance category and TFI | Primary resistance 2.35 (1.33-4.18); TFI ≤12 months about 1.6; persists at 3-year landmark | **Proxy possible** | End day of last adjuvant endocrine medicine to baseline; relapse on therapy (stop reason, overlap with baseline); split at 2 years on therapy and 12 months after; separate class for no prior endocrine therapy and for de novo | +0.006 to +0.012 |
| Line of therapy, pretreatment for advanced disease | 1.8 to 2.65 (2.02-3.46) | **Available** | Any prior medicine in the advanced setting; count of such lines; prior chemotherapy for advanced disease; last therapy stopped for progression; best response progressive disease | +0.010 pooled; +0.014 to +0.032 on a cohort that is 40% pretreated; about 0 where all are first line |
| Day 0 to 99 trajectory | Early dose reduction: 14.3 vs 20.6 months, univariable HR 2.91 (1.91-4.43), confounded; trial landmark null 0.96 (0.68-1.36, overall survival) | **Available** | Dose reduction, interruption or stop before day 99; adverse-event count to day 99; ECOG change; % weight change; change in each questionnaire score | 0 to +0.015, unproven |
| Number of metastatic sites | ≥3 vs fewer 1.32 (1.20-1.46); 1.38 at landmark | **Proxy allowed (count)** | Sum of the six masked flags; indicators for count = 1 and count ≥3 | +0.003 |
| Liver or visceral involvement | Liver 2.17 to 2.68; non-visceral 0.82; fades after 2 years | **Cannot be decoded** | Keep each masked flag as an anonymous column and let training labels set its weight; no mapping | +0.008 to +0.017 if a flag carries it; likely already in the model |
| Bone-only disease | Protective, size not published | **Cannot be decoded** | Count = 1 indicator is the only permitted stand-in | under +0.005 |
| De novo vs recurrent; disease-free interval | De novo 0.81 to 0.86; interval ≥5 years 0.68 (0.49-0.94) | **Available** | Stage IV at first diagnosis; time since first diagnosis among recurrent patients (continuous, plus 5- and 10-year cuts) | +0.002 to +0.005 |
| Locally advanced only | No published HR | **Available** | Metastatic = no | unknown, small |
| Grade 3 | 1.31; 1.26 at landmark | **Available** | As is | +0.002 |
| ECOG | 1.4 to 1.7 in trials, weak in registry; C alone 0.54 | **Available** | Baseline value and last value before day 99 | +0.005 |
| Questionnaire scores | C alone 0.55 (physical function) | **Available (anonymous)** | Baseline and change to day 99 | +0.003 |
| Prior (neo)adjuvant chemotherapy, radiotherapy, surgery | 1.06 to 1.43; null in MONARCH | **Available** | Flags; residual disease after surgery | +0.001 |
| Endocrine partner | Fulvestrant 1.13 (0.89-1.45), randomised | **Available if the combination flags name it, otherwise anonymous** | Flag | 0.000 |
| Age, menopausal status, ethnicity, body mass index | About 1.0 | **Available** | As is | 0 |
| LDH, liver enzymes, albumin, blood-count ratios | LDH about 2.0 to 2.6 (small studies, unverified) | **Missing** | None. Medical-history and concomitant-medicine counts are not a substitute | +0.015 to +0.027 |
| Early ctDNA change | C +0.054 (0.593 to 0.647) | **Missing** | None | about +0.05 |
| Early imaging response | C 0.58 to 0.64 with serial CT | **Missing** | None | about +0.05 |
| Ki-67 | Main predictor in one model; HR about 1.4 assumed | **Missing** | None | +0.005 |
| Progesterone receptor level | ≥20% vs <20% 0.77 (0.71-0.84) | **Missing (masked flags stay anonymous)** | None | +0.002 |

### (3) What I could not find
- The clinical-only C-index of the MONALEESA multimodal preprint.
- Any C-index from PRAEGNANT, ESME, SONABRE, Flatiron or pooled PALOMA prediction models.
- Any externally validated, clinical-only PFS model for CDK4/6 inhibitors other than the Zhao preprint (abstract only).
- Any landmark-origin C-index in this setting, or the share of patients progressing before 3 months.
- Patient-level agreement, sensitivity or specificity of clinician-reported versus RECIST progression in breast cancer; any published estimate of how outcome-date error lowers C.
- How progression was ascertained in RIBANNA.
- The Jinks C-to-D conversion in its original (quoted from memory); benchmark Cs from other metastatic tumours.
- Full texts behind access blocks: PALMARES-2 (403), Catalano 2025 dose-reduction landmarks (403), CDKPredict (title only), Pelizzari LDH cohort and the Jinks paper (PMC browser check, Europe PMC timeouts). Several numbers marked [U] come from search summaries and should be opened by a person before they are quoted.
- Simulation limits: proportional hazards and a normal risk score are assumed; prevalences in the gain calculations are my assumptions; noise scenarios are not calibrated to any measured error rate.
