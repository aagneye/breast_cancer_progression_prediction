# Questionnaire scores and ECOG over the first 99 days as predictors of progression-free survival

Written 1 Jan 2027. Scope: how much signal patient questionnaires and ECOG really carry for PFS on a CDK4/6 inhibitor, which summaries carry it, and how to use five unnamed scores that are filled in for only part of the registry but for almost everyone in the trial. This file does not repeat `02_prognostic_factors.md` (baseline ECOG hazard ratios) or `03_early_on_treatment_signals.md` (section 2.6 and 2.8); it adds to them.

**Terms.** *PRO*: patient-reported outcome, a questionnaire the patient fills in. *PFS*: time to progression or death. *OS*: overall survival. *HR*: hazard ratio. *C-index* (C): share of patient pairs ranked in the right order; 0.5 is chance. *Completer*: a patient who has the questionnaire scores. *Landmark*: only data up to a fixed day are used and only later events are predicted (ours is day 99). *Linear predictor*: the risk score a Cox model adds up per patient.

**How each claim is marked.**
- **[V-full]** I fetched the full text and the numbers come from it.
- **[V-abs]** I fetched and read the abstract only.
- **[U-snip]** seen in a search-result snippet only; not verified.
- **[calc]** my own arithmetic, not a published number.
- **[known]** textbook knowledge stated from memory, not checked here.

**Limits of the reading.** PubMed Central blocked most direct page loads. Full texts were read through the Europe PMC and NCBI text interfaces by an automated page reader, so tables that exist only as images and all supplementary tables were not seen. No project data were opened and no code was run.

**Rule check to raise with the team.** Section 3.2 of `03_early_on_treatment_signals.md` assigns directions and meanings to the five scores (for example "function up = better" and a `qol_index` that subtracts a "symptom" score), based on a public notebook. That is a guessed clinical meaning. Everything below treats the scores as anonymous numbers and lets the data set the sign of each weight.

## 1. Baseline questionnaire scores as independent prognostic factors for PFS and OS

### Takeaway
Baseline questionnaire scores are a real but small signal for PFS: the best single scale reaches C of about 0.55 on its own, the same size as ECOG (0.54), and it adds to ECOG. The signal is clearly stronger for overall survival (C 0.58 to 0.60 alone) than for PFS, and one breast cancer trial found no PFS link at all.

### Cited Findings
**PFS in advanced breast cancer**
- Abemaciclib trials pooled (MONARCH 1, 2, 3; 900 on abemaciclib, 384 on comparator; QLQ-C30): low physical function (below 73.3) versus not, PFS HR 1.41 (1.16-1.72), and 1.31 (1.07-1.60) after adjusting for ECOG. C alone: physical function 0.55, pain 0.54, role function 0.54, ECOG (1+ vs 0) 0.54. Pain, role function, fatigue and appetite loss were also significant; their HRs sit in a supplement I did not see. The paper does not report the C of a clinical model with and without the questionnaire. Missing scores were handled by dropping patients ("minimal missing data"). ECOG 0 in 59%, ECOG 1+ in 41%. **[V-full]** — [Badaoui 2021, PMC8265347](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347)
- HER2-positive advanced breast cancer, three trials pooled (n = 2,894; FACT-B): physical well-being, PFS, poor vs good HR 1.73 (1.50-2.00), adjusted 1.59 (1.37-1.84); intermediate vs good 1.30 (1.15-1.47), adjusted 1.27 (1.12-1.43). ECOG 1+ vs 0 for PFS: 1.34 (1.22-1.47), adjusted 1.23 (1.11-1.35). C for PFS: physical well-being 0.55, ECOG 0.54. Different disease subtype and drugs, so this supports size and direction only. **[V-full]** — [Modi 2022, PMC9271483](https://pmc.ncbi.nlm.nih.gov/articles/PMC9271483/)
- Same study, overall survival: physical well-being poor vs good HR 2.40 (2.03-2.84), adjusted 2.10 (1.76-2.49); C 0.58 to 0.60 against 0.56 for ECOG. The same scale is therefore weaker for PFS (C 0.55) than for OS. **[V-full]** — [Modi 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9271483/)
- Same study: among patients the doctor rated ECOG 0, 12% reported poor and 58% intermediate physical well-being. Questionnaires spread patients out inside a single ECOG level. **[V-full]** — [Modi 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9271483/)
- TEX chemotherapy trial, metastatic breast cancer (252 of 287 had a baseline QLQ-C30, 88%): no questionnaire variable was significantly related to PFS; several were related to survival in single-variable analysis, and only fatigue after adjustment. **[V-abs]** — [Svensson 2012](https://pubmed.ncbi.nlm.nih.gov/21298494/)
- Three Australian and New Zealand chemotherapy trials (n = 378, single-item self-rating scales): good physical well-being went with longer PFS by log-rank test, but no PFS hazard ratio is reported. For OS, poor vs good physical well-being HR 2.04 (1.50-2.78), adjusted 1.64 (1.12-2.40); appetite 2.10 (1.50-2.93), adjusted 1.49 (0.98-2.24). **[V-full]** — [Lee 2010, PMC2865758](https://pmc.ncbi.nlm.nih.gov/articles/PMC2865758/)

**Overall survival, breast cancer and pooled cancers**
- 30 EORTC trials, 11 cancer sites, 7,417 patients with a baseline QLQ-C30: physical functioning HR 0.94 (0.92-0.96), pain 1.04 (1.02-1.06), appetite loss 1.05 (1.03-1.06). Doctor-rated performance status was no longer significant once these were in the model: 1.07 (0.97-1.19). C rose from 0.68 to 0.72. The unit of the HRs is not stated in the text I read. **[V-abs]** — [Quinten 2009](https://pubmed.ncbi.nlm.nih.gov/19695956/)
- Same data split by cancer site: in breast cancer the prognostic scales were physical functioning, emotional functioning, global health status and nausea/vomiting. No HRs in the abstract. **[U-snip]** — [Quinten 2014](https://pubmed.ncbi.nlm.nih.gov/24127333/)
- 46 trials, 17 cancer types, 16,210 patients (3,466 breast, 21.4%): per 10 points, physical functioning 0.940 (0.926-0.955), pain 1.023 (1.013-1.034), appetite loss 1.042 (1.033-1.052), global health 0.964 (0.950-0.977), dyspnoea 1.014 (1.004-1.023). Emotional and cognitive functioning came out with the "wrong" sign (1.025 and 1.034) inside the multi-scale model, which the authors put down to overlap between scales. C rose from 0.72 to 0.74. No breast-only result in the main text. **[V-full]** (first 100,000 characters) — [Velikova 2025, PMC11976232](https://pmc.ncbi.nlm.nih.gov/articles/PMC11976232)
- First-line chemotherapy trial, 275 women with metastatic breast cancer: appetite loss was the only questionnaire factor that independently predicted survival, next to performance status. **[U-snip]** — [Efficace 2004](https://documentserver.uhasselt.be/handle/1942/2246)
- Paclitaxel vs doxorubicin trial, 187 women: pain predicted poor survival (P = 0.003); the choice of questionnaire factors changed with the selection method, and the authors call them possibly unstable. **[V-abs]** — [Kramer 2000](https://pubmed.ncbi.nlm.nih.gov/10930797/)
- Review of 44 trial-based studies (2006-2018): 41 (93%) found at least one questionnaire domain independently prognostic; physical functioning in 17 (39%), global health in 15 (34%). **[U-snip]** — [Mierzynska 2019](https://eprints.whiterose.ac.uk/156417/)
- 8,024 early breast cancer trial patients, 3,247 of whom relapsed: self-ratings taken 1 to 3 months *before* relapse did not predict later survival. Ratings taken after relapse did, and more strongly the later they were taken: physical well-being HR per point 1.006 (1.004-1.008) at a median 1.2 months, 1.008 (1.005-1.011) at 6.8 months, 1.013 at 17.8 months. **[V-full]** — [Lee 2018, PMC5767023](https://pmc.ncbi.nlm.nih.gov/articles/PMC5767023/)

### Inferences
- **Rule of thumb for scale [calc].** For a roughly normal risk score under proportional hazards and no censoring, C is about 0.5 + 0.28 x SD of the linear predictor. So C = 0.55 means an SD of about 0.18, and C = 0.54 about 0.14.
- **Expected gain for PFS when every patient has the scores [calc].** Adjustment shrinks the questionnaire log-HR by roughly 15 to 20% (1.41 to 1.31; 1.73 to 1.59). Adding an independent component with SD 0.145 to 0.18 to a model already at C = 0.65 to 0.70 gives about **+0.004 to +0.008**. The same arithmetic applied to OS (C 0.58 to 0.60 alone) gives about +0.02, which matches the published +0.02 to +0.04. The method is therefore consistent with the literature.
- **When only a share f of patients has the scores [calc],** the gain shrinks about in proportion to f. With half the registry filled in, the registry-half gain is about +0.002 to +0.004.
- **Why cross-validation showed nothing.** A true gain of a few thousandths is below what cross-validation on about 1,150 patients can resolve, and the existing column group spends about 25 columns (5 scores x 5 summaries) on a signal worth one or two weights. Noise from the extra columns can cancel the gain. "No gain in cross-validation" is what the literature predicts; it does not show the scores are useless, and it does not show they are safe.
- The scores may matter relatively more in the trial half, where ECOG is almost only 0 or 1 and the questionnaires still separate patients inside each ECOG level (12% poor and 58% intermediate among ECOG 0 in Modi 2022).

### Gaps
- No paper reports how much a questionnaire raises the C of a *full clinical model for PFS* in advanced breast cancer. The two best sources give only single-variable C values.
- No real-world registry study of baseline questionnaire scores and PFS on a CDK4/6 inhibitor turned up; only a protocol for a palbociclib registry ([POLARIS](https://www.tandfonline.com/doi/10.2217/fon-2020-0573), **[U-snip]**).
- No MONALEESA or PALOMA paper analyses baseline scores as predictors of PFS (checked in the MONALEESA-7, PALOMA-2 and PALOMA-3 questionnaire papers, **[V-full]**).
- The per-scale PFS hazard ratios in the abemaciclib and HER2 papers are in supplements I could not read.

## 2. Early change in scores and "time to deterioration" as predictors of later progression

### Takeaway
The most recent score before the landmark carries the signal; once it is in the model, the baseline score and the change add little, and change scores flip sign between studies. "Time to deterioration" results from the CDK4/6 trials show that quality of life and progression move together, not that an early drop predicts a later progression, and in breast cancer the drop around progression is small.

### Cited Findings
- Advanced breast cancer chemotherapy trial: baseline self-ratings predicted survival, and changes over the first three cycles (before day 180) in physical well-being, mood and pain predicted survival *beyond* day 180. This is a landmark design like ours, for OS, and the abstract gives no effect sizes. The authors suggest patients sense progression before it is clinically evident. **[V-abs]** — [Coates 1992](https://pubmed.ncbi.nlm.nih.gov/1453197/)
- Relapsed breast cancer: when the second post-relapse rating was in the model, the first one no longer mattered (P = 0.85). The latest value absorbs the earlier one. **[V-full]** — [Lee 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5767023/)
- Advanced lung cancer, 573 patients: six-week change in physical well-being predicted response, progression and survival beyond baseline; patients who started low and then declined did worst. No effect sizes for change in the abstract. **[V-abs]** — [Eton 2003](https://pubmed.ncbi.nlm.nih.gov/12697878/)
- Advanced lung cancer, 391 patients (81.5% of 480 had a valid baseline form): of all QLQ-C30 change scores tested at cycles 1, 2 and 3, only two were significant after adjusting for baseline: pain at cycle 1, HR 1.08 (1.02-1.15) per 10 points, and social functioning at cycle 2, HR 0.91 (0.84-0.98). None at cycle 3. **[V-full]** — [Ediebah 2014, PMC4021536](https://pmc.ncbi.nlm.nih.gov/articles/PMC4021536/)
- Stage III-IV colorectal cancer, 396 patients, change from baseline to 3 months: physical function improvement HR 0.86 (0.78-0.94) per 10 points, but social function improvement HR 1.08 (1.02-1.13), a result the authors call surprising. **[V-abs]** — [Braun 2011, PMC3162879](https://pmc.ncbi.nlm.nih.gov/articles/PMC3162879/)
- 400 patients on chemoradiotherapy, mixed cancers: *worsening* pain six weeks after therapy went with *longer* survival, HR 0.36 (0.19-0.67). The authors guess that stronger treatment effect brings more side effects. It shows that a change score can mean "treatment is biting" as well as "disease is growing". **[V-full]** — [PMC7448240](https://pmc.ncbi.nlm.nih.gov/articles/PMC7448240/)
- Two Japanese chemotherapy trials in metastatic breast cancer (n = 543): a 10-point worsening in physical functioning went with stopping treatment, HR 3.1 (1.6-6.2); global health 2.1 (1.03-4.3); dyspnoea 2.6 (1.2-5.4). Stops caused by progression were censored and 74% of stops were for side effects, so this is about tolerability, not PFS. Forms were available for 543 patients at baseline, 398 at 6 months and 318 at 12 months. **[V-full]** — [PMC9512887](https://pmc.ncbi.nlm.nih.gov/articles/PMC9512887/)
- German routine-care registries, 2,314 patients (464 breast): first progression lowered global quality of life by 2.4 points (1.0-3.9) in breast cancer, against 6.7 in lung and 5.4 in pancreatic cancer. **[V-abs]** — [JAMA Netw Open 2020, PMC7064873](https://pmc.ncbi.nlm.nih.gov/articles/PMC7064873)
- PALOMA-2: time to a 7-point drop in FACT-B came later in patients without progression than with, HR 0.53 (both arms, one-sided P < 0.001, no CI given), and later in responders than non-responders, HR 0.45. Mean change from baseline over treatment was -0.11 (-1.42 to 1.21) on palbociclib. Forms were scheduled at baseline, day 1 of cycles 2 and 3, then every other cycle. **[V-full]** — [Rugo 2018, PMC5913649](https://pmc.ncbi.nlm.nih.gov/articles/PMC5913649)
- PALOMA-3: forms at day 1 of cycles 1 to 4, then every other cycle. Time to deterioration in global quality of life HR 0.64 (0.45-0.91) and pain 0.64 (0.49-0.85), palbociclib vs placebo. No analysis by progression status and none of baseline score against PFS. **[V-full]** — [Harbeck 2016, PMC4880065](https://pmc.ncbi.nlm.nih.gov/articles/PMC4880065)

### Inferences
- The MONALEESA-7 figure already in file 03 (HR 0.31) and the PALOMA-2 figure compare patients *with* and *without* progression over the whole follow-up. Progression itself lowers the scores, so these do not show prediction.
- The average change on a CDK4/6 inhibitor is close to zero (PALOMA-2) and the drop at progression in breast cancer is about 2 points on a 100-point scale. A per-patient change score built from two noisy readings is therefore mostly measurement noise. Expect the change feature to add nothing measurable.
- Early changes on treatment mix two opposite things: side effects (which can go with better drug exposure) and disease. This explains the sign flips above and argues against forcing a direction.
- "Time to deterioration" needs a direction and a threshold in named units (7 or 10 points). With anonymous scores it cannot be built as published. A signed change with a data-fitted sign is the only faithful version, and see the point above.
- Best single summary: the last value on or before day 99. If baseline is also kept, let a penalised model decide; do not add worst, mean and slope as well.

### Gaps
- No hazard ratio for change in a questionnaire score over the first 8 to 12 weeks against later PFS on a CDK4/6 inhibitor. This repeats the gap in file 03 after further searching.
- No study shows scores falling *before* documented progression in this disease with a measured lead time.

## 3. ECOG: baseline value, early change, reliability, and trial versus real-world range

### Takeaway
ECOG is a coarse and noisy rating (agreement between raters is only moderate), worth about C = 0.54 alone for PFS, and no published landmark result exists for early ECOG change in this disease. In a trial almost everyone is ECOG 0 or 1, and a narrower patient mix lowers the C-index by itself, so the trial half will score lower than registry cross-validation even if the model is perfectly correct.

### Cited Findings
- ECOG 1+ vs 0 alone gives C = 0.54 for PFS in both the abemaciclib and the HER2 pooled trial analyses. **[V-full]** — [Badaoui 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347); [Modi 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9271483/)
- Agreement between health professionals rating the same patient, 14 studies, 2,808 patients: pooled correlation for ECOG 0.705 (0.536-0.819), against 0.787 for the Karnofsky scale. **[V-abs]** — [Chow 2020](https://pubmed.ncbi.nlm.nih.gov/31900613/)
- Earlier review of 15 studies: kappa between raters ranged from 0.19 to 0.92. **[U-snip]** — [Chow 2016](https://pubmed.ncbi.nlm.nih.gov/27121736/)
- Doctor versus patient rating of ECOG: kappa 0.27 in 441 patients with advanced cancer on chemotherapy; for death, doctor-rated PS 1+ vs 0 HR 2.05 and patient-rated 1.41, and after adjustment only the doctor's rating stayed (HR 1.75). **[V-abs]** — [Wood 2021, PMC8257920](https://pmc.ncbi.nlm.nih.gov/articles/PMC8257920)
- 949 palliative-clinic patients: weighted kappa 0.32 (0.28-0.36); patients rated themselves 0.31 points worse (0.25-0.37). C for survival: doctor's ECOG 0.604, patient's own rating 0.596, the average of the two 0.619. **[V-abs]** — [J Pain Symptom Manage 2018](https://pubmed.ncbi.nlm.nih.gov/29496534/)
- 1,418 patients with blood cancers: weighted kappa 0.41 (0.37-0.44); mean score 0.60 from doctors and 0.81 from patients; both predicted survival, the doctor's better. **[V-abs]** — [Br J Cancer 2016, PMC5046210](https://pmc.ncbi.nlm.nih.gov/articles/PMC5046210/)
- Trial population: 59% ECOG 0 and 41% ECOG 1+ in the pooled abemaciclib trials. **[V-full]** — [Badaoui 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347)
- A narrower patient mix lowers the C-statistic even when every coefficient is right. In simulation, cutting the SD of the linear predictor to 75% took C from 0.92 to 0.88; in a case study, an SD ratio of 0.89 took C from 0.71 to 0.68, and the authors attribute the drop mainly to the less varied patient mix. **[V-full]** — [Nieboer 2016, PMC4755533](https://pmc.ncbi.nlm.nih.gov/articles/PMC4755533/)
- A "model-based concordance" gives the C expected in a new population if the model were exactly right there, which separates patient-mix effects from model error. **[U-snip]** — [van Klaveren 2016, summary](https://synapse.mskcc.org/synapse/works/100533)
- Worsening ECOG after chemoradiotherapy in 99 lung cancer patients (35% worsened) went with shorter survival; no hazard ratio seen. **[U-snip]** — [Anticancer Research 2019](https://ar.iiarjournals.org/content/anticanres/39/9/5077.full.pdf)
- Trial analysis plans count ECOG deterioration as a rise of 1 point, and as "definitive" only if it does not recover at a later visit. **[U-snip]** — [example protocol](https://cdn.clinicaltrials.gov/large-docs/96/NCT04305496/Prot_003.pdf)

### Inferences
- **Averaging repeated ECOG readings should reduce rating noise [known + calc].** With a reliability of about 0.7 for one reading, the mean of three independent readings would have about 0.875 (Spearman-Brown). Readings by the same doctor are not independent, so the real gain is smaller. Standalone this moves C from about 0.54 to at most 0.545; inside a full model the gain is about +0.001 to +0.002.
- A single-visit jump of one ECOG point is within rating noise. If a worsening feature is used, require it at the last reading or at two readings, following the "definitive deterioration" convention.
- **Range restriction.** In the trial half an "ECOG 2 or more" split is nearly empty, so only 0 versus 1 and worsening can rank patients. Expect a lower C on the trial half than in registry cross-validation for reasons unrelated to model quality. A registry cross-validation score restricted to ECOG 0-1 patients is a fairer forecast of the trial half.
- Because doctor and patient ratings agree poorly yet each predicts outcome, and their average predicted best (0.619 vs 0.604), ECOG and the questionnaire scores are complementary measurements of the same thing. That supports one combined "function" factor (section 5).

### Gaps
- No landmark hazard ratio for early ECOG worsening or improvement against PFS in metastatic breast cancer or on a CDK4/6 inhibitor, after three differently worded searches.
- No study quantifies how much averaging repeated ECOG readings improves prediction.
- I did not find a direct comparison of how ECOG is rated in a registry versus a trial for the same kind of patient.

## 4. Informative missingness: does not filling in a questionnaire predict outcome, and how should the model treat the gaps?

### Takeaway
In routine care, patients who do not return questionnaires tend to do worse, but the effect is confounded by who gets asked and by which clinic; in trials nearly everyone completes the forms, so "has a questionnaire" carries no information there. A model must not learn anything from the fact that the scores are missing; fit the questionnaire weights on completers only and give non-completers a contribution of exactly zero.

### Cited Findings
**Completion in trials**
- PALOMA-2: 95 to 100% completion in each arm through cycle 37. **[V-full]** — [Rugo 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5913649)
- PALOMA-3: at least 96.9% and 95.8% answered at least one QLQ-C30 question from baseline to cycle 14. **[V-full]** — [Harbeck 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4880065)
- MONALEESA-7: "Adherence rates at baseline and ≥1 postbaseline time point were 90% and 83%". **[V-full]** — [Harbeck 2020, PMC7385843](https://pmc.ncbi.nlm.nih.gov/articles/PMC7385843/)
- 46-trial pooled analysis: 624 patients (4%) excluded for a missing baseline scale. **[V-full]** — [Velikova 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11976232)
- Across oncology trials, mean completion about 91% at baseline and about 82% at the first later assessment; reasons for missing forms documented in 18% of trials. **[U-snip]**; the search did not make clear which of two records these numbers belong to — [scoping review record](https://cronfa.swansea.ac.uk/Record/cronfa71179); [second candidate](https://eprints.whiterose.ac.uk/id/eprint/218503/)

**Non-completion and outcome in routine care**
- Dutch population registry, 14,011 invited, 9,684 (69%) returned the questionnaire: the abstract reports better survival in participants than non-participants, HR 1.47; the table prints the reciprocal, 0.68 (0.63-0.73) after adjusting for age, sex, stage, comorbidity and treatment; 0.75 in stage 4. The text of the paper is inconsistent about direction in places; the abstract and conclusion say non-participants died sooner. No breast cancer patients. Filling in missing scores changed mean quality of life by about 1 point. **[V-full]** — [de Rooij 2018, PMC6244797](https://pmc.ncbi.nlm.nih.gov/articles/PMC6244797)
- Ontario, 128,893 matched pairs: patients who completed a routine symptom questionnaire at least once had lower mortality, HR 0.48 (0.47-0.49); one-year survival 81.9% vs 76.4%, but five-year survival 61.9% vs 61.4%. An effect that large and that short-lived points to who gets screened, not to the questionnaire. **[V-abs]** — [Barbera 2020, PMC7541161](https://pmc.ncbi.nlm.nih.gov/articles/PMC7541161/)
- A later population study in lung, breast and colorectal cancer found no survival difference: median 51.5 vs 50.6 months. **[U-snip]** — [Yan 2023](https://doaj.org/article/0eb0ab4a266643498f088ade8730d60f)
- Advanced cancer, longitudinal: worsening global health, physical functioning and fatigue preceded missing forms, and worse scores went with early death. **[U-snip]** — [Freie Universität Berlin repository](https://refubium.fu-berlin.de/handle/fub188/37558)
- Missing ECOG in routine records of advanced lung cancer: 21% missing at first treatment in one database **[U-snip]** — [JCO CCI 2024](https://ascopubs.org/doi/10.1200/CCI-24-00185); in a student thesis, patients with missing ECOG survived worse than those recorded as ECOG 2-4 (odds ratio 0.53 for two-year survival) **[U-snip]** — [Yale thesis](https://elischolar.library.yale.edu/ysphtdl/2573)

**Methods when missingness differs between training and use**
- Missingness patterns can carry predictive information, but if missing data are handled differently at development and at use, performance estimates become over-optimistic. **[V-abs]** — [Sperrin 2020](https://pubmed.ncbi.nlm.nih.gov/32540389/)
- A missing-value indicator works only as far as the reason for missingness stays the same where the model is used; performance "may be compromised once the model is deployed in practice". **[V-abs]** — [Groenwold 2020, PMC7371469](https://pmc.ncbi.nlm.nih.gov/articles/PMC7371469/)
- Simulation study: missing indicators helped in some cases but can harm when missingness depends on the outcome and the data are complete at the point of use; when values are imputed at use, leave the outcome out of the imputation model. **[V-abs]** — [Sisk 2023](https://arxiv.org/abs/2206.12295)
- Pattern submodels fit a separate model for each missing-data pattern using only that pattern's patients. They need no assumption about why data are missing, but the simulations "forced the missingness data mechanism to be consistent" between training and test data, and patterns with few patients may not fit. **[V-full]** — [Mercaldo and Blume 2020, PMC7868046](https://pmc.ncbi.nlm.nih.gov/articles/PMC7868046/)
- Theory of "missingness shift": if missingness in both settings depends only on observed data, the best predictor for each pattern stays the same across settings; if it depends on unseen values or on the outcome, it can change. Equal predictors still do not mean equal performance, because the share of each pattern changes. **[V-full]** (first 100,000 characters) — [arXiv 2406.16484](https://arxiv.org/html/2406.16484v1)
- Pattern submodels that share coefficients across patterns use the data more efficiently than fully separate ones. **[U-snip]** — [Stempfle 2023](https://arxiv.org/abs/2206.11161)

### Inferences
- **Our setting is the harmful case in the simulation literature:** missingness in the registry may depend on the outcome (sicker patients, or particular clinics), and the trial half arrives almost complete. A "has questionnaire" flag, a count of questionnaires, or any statistic that grows with the number of forms will be learned from the registry and then applied to a population where it is a constant.
- **Gradient-boosted trees treat a blank as information [known].** XGBoost and LightGBM learn a default branch for missing values at every split, which is a hidden missing-indicator. Leaving the scores blank for a tree model, as file 03 suggests, therefore lets the model learn from missingness. Filling blanks with the median leaves a visible spike that trees can also isolate.
- **Recommended design: two-stage, completers only.**
  1. Fit the base model on all registry patients without any questionnaire column.
  2. On registry completers only, fit a small Cox model for the questionnaire feature(s) with the base risk score as a fixed offset and strong shrinkage.
  3. Centre each questionnaire feature on the completers' mean, so a non-completer's contribution is exactly 0 and completers as a group are neither raised nor lowered.
  4. Final score = base score + questionnaire increment (0 if missing). No flag, no count.
  This is a pattern submodel with shared base coefficients. Trial patients are scored by weights learned from registry completers, who are the registry patients most like them in data completeness.
- **What this costs:** any real information in "did not fill in the form" is thrown away for the registry half. Given the evidence above that this information is confounded and does not transfer, that is the right trade when half the score comes from a population with no gaps.
- **If the leaderboard C-index pools registry and trial patients into one ranking,** a learned missingness effect would shift all trial patients against all registry patients at once. If it is computed within each study and averaged, a flag cannot change the trial ranking but still cannot help it. Either way the flag has no upside on the trial half. Which of the two applies is a question for the host's metric description.
- **Checks to run on our own data before trusting any of this** (I did not run them): share of registry patients with each score; PFS of completers vs non-completers after adjusting for the base risk score (a hazard ratio far from 1 means completers are a selected group and even completer-only weights may transfer poorly); the questionnaire increment tested by repeated, paired cross-validation among completers only.

### Gaps
- No study reports a hazard ratio for PFS by questionnaire completion in metastatic breast cancer, in a registry or a trial.
- The breast cancer trial result mentioned in file 03 (more missing forms in the arm with faster deaths) remains snippet-only.
- No published worked example matches our exact case (training data with many gaps, half of the test data complete, survival outcome). The design above is reasoned from the method papers, not copied from one.
- Three sources could not be opened (the Berlin study, the trial completion review, and the Ontario full text), so their numbers rest on a snippet or an abstract.

## 5. Anonymous scores: using several unnamed scales without knowing direction or meaning

### Takeaway
A single combined score built from all scales is about as prognostic as the best pair of named scales and far more stable, but it is not better than the best physical scale alone, and totals that mix in emotional or social scales do worse. With unnamed scores, the safe options are one data-driven composite (first principal component) or a heavily shrunk weight per score; the sign never has to be known in advance because the model fits it.

### Cited Findings
- QLQ-C30 summary score (the mean of 13 scales), five EORTC trials, n = 1,863, OS: C rose from 0.603 (clinical factors) to 0.637 with the summary score, 0.622 with the single global question, and 0.641 with physical functioning plus appetite loss. In 500 bootstrap resamples the summary score was selected 96.6% of the time and the global question 9.0%. **[V-abs]** — [EJC 2026](https://doi.org/10.1016/j.ejca.2026.116774)
- Dutch population registry, n = 6,895 (12 cancer types, no breast), all-cause death per 10 points: summary score HR 0.77 (99% CI 0.71-0.82) with clinical factors in the model, against 0.82 (0.77-0.86) for the global question and 0.81 (0.77-0.85) for physical functioning. A search snippet gives the first interval as 0.72-0.82. The summary score is only computed when all 13 scales are present; 2,686 of 9,590 responders were dropped for incomplete scores. **[V-full]** (first 100,000 characters) — [Husson 2020, PMC7160310](https://pmc.ncbi.nlm.nih.gov/articles/PMC7160310)
- Factor analysis of pre-treatment QLQ-C30 data (N = 3,282): a single higher-order factor fits acceptably, and the resulting summary score was as good as or better than the separate scales at separating known groups and detecting change. **[U-snip]** — [Giesinger 2016](https://eprints.whiterose.ac.uk/90153/)
- Counter-example, HER2-positive breast cancer, OS, C alone: physical well-being 0.60, a physical-plus-functional-plus-breast index 0.59, total FACT-B 0.57, functional well-being 0.56, breast subscale 0.55, emotional 0.52, social 0.51. The total was worse than the physical scale, because it averages in scales with almost no signal. **[V-full]** — [Modi 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9271483/)
- With several correlated scales in one model, two scales took the "wrong" sign (emotional and cognitive functioning), attributed to overlap between scales. **[V-full]** — [Velikova 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11976232)
- Adding patient ratings of symptoms to doctor ratings raised C for survival by 0.01 to 0.04 (fatigue 0.67 vs 0.63), 14 EORTC trials, n = 2,279. **[V-abs]** — [Quinten 2011, PMC3243678](https://pmc.ncbi.nlm.nih.gov/articles/PMC3243678)
- Five patient-reported domains in 282 patients with metastatic cancers, including breast, correlated 0.40 to 0.79 with each other; physical function was the most strongly tied to survival. **[V-abs]** — [Kerrigan 2020, PMC7846047](https://pmc.ncbi.nlm.nih.gov/articles/PMC7846047)
- Equal-weight composites often predict as well as fitted regression weights in small samples (for example r = 0.48 vs 0.47 in one cross-validated comparison), though one simulation paper disputes this as a general rule. **[U-snip]** — [summary](https://en.wikipedia.org/wiki/Unit-weighted_regression); [Dawes 1979](https://www.cmu.edu/dietrich/sds/docs/dawes/the-robust-beauty-of-improper-linear-models-in-decision-making.pdf)

### Inferences
- **Direction is not needed for modelling.** A Cox model, a ridge model or a tree fits the sign itself. Direction is only needed to *add scores together by hand* or to set monotone constraints. Do neither from a guessed meaning.
- **Option A, one weight: first principal component.** Standardise the five last-value scores with the registry completers' mean and SD, take the first principal component fitted on completers (outcomes not used), and give it one Cox weight. The component's own loadings line the scores up by how they correlate with each other, which is a statistical fact about the numbers, not a clinical label. This is the anonymous counterpart of the summary score and inherits its stability.
- **Option B, five shrunk weights: ridge.** One ridge-penalised weight per standardised score. If one of the five behaves like a physical scale, ridge can lean on it, which Option A cannot. The cost is variance and the sign flips seen with overlapping scales. Choose between A and B by repeated cross-validation among completers, and prefer A unless B is clearly ahead.
- **Option C, add ECOG to the composite.** Because the doctor's and the patient's ratings each add to the other (0.619 vs 0.604), a composite of mean ECOG and the first component is reasonable. ECOG is a named variable, so using it to orient the composite does not decode any score.
- **Standardising inside each study:** this protects against a scale being coded differently in the trial, but it erases any real difference in level between trial and registry patients. Use the registry completers' mean and SD as the fixed transform, as file 03 advises, and switch to within-study ranks only if the rerun audit shows the trial scores on a visibly different scale.
- **Rank or normal-score transforms:** tree models ignore monotone transforms, so they change nothing there; for a Cox model they tame skew and ceiling effects. Harmless, small.
- **"Sum of standardised deteriorations":** needs to know which way is worse for every score. Not available without decoding. The signed change of the first principal component is the nearest allowed version, and section 2 gives little reason to expect a gain.
- **Latent-factor models:** with five indicators a one-factor model gives nearly the same ordering as the first principal component. No reason to expect more.
- **Partial profiles:** the published summary score is only computed from complete profiles. If a patient has some of the five scores, compute the component from those present only when at least three are there; otherwise treat as missing (contribution 0).

### Gaps
- No study tests prediction from questionnaire scales whose identity and direction are hidden; everything above is transferred from named-scale evidence.
- No evidence on whether a "general factor" beats single scales for *PFS* specifically; all comparisons found are for overall survival.
- The equal-weights literature was seen only through a secondary summary.

## 6. Published prognostic models that include questionnaires: how much did the C-index rise?

### Takeaway
Every published increment is for overall survival and lies between +0.01 and +0.04. None is for PFS in advanced breast cancer, where the single-scale C (0.55) implies an increment several times smaller.

### Cited Findings

| Source | Patients | Outcome | C without | C with | Rise | Mark |
|---|---|---|---|---|---|---|
| [Quinten 2009](https://pubmed.ncbi.nlm.nih.gov/19695956/) | 7,417, 11 cancers, 30 trials | OS | 0.68 | 0.72 | +0.04 | V-abs |
| [Velikova 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11976232) | 16,210, 17 cancers, 46 trials | OS | 0.72 | 0.74 | +0.02 | V-full |
| [EORTC summary score 2026](https://doi.org/10.1016/j.ejca.2026.116774) | 1,863, 5 trials | OS | 0.603 | 0.637 | +0.034 | V-abs |
| [Quinten 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3243678) | 2,279, 14 trials; doctor rating alone vs doctor + patient rating of one symptom | OS | 0.61-0.63 | 0.62-0.67 | +0.01 to +0.04 | V-abs |
| [J Pain Symptom Manage 2018](https://pubmed.ncbi.nlm.nih.gov/29496534/) | 949, palliative clinic; ECOG alone vs average of ECOG and patient rating | OS | 0.604 | 0.619 | +0.015 | V-abs |
| [Badaoui 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347) | 1,284, abemaciclib trials | PFS | not reported | not reported | single scale alone 0.55 | V-full |
| [Modi 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9271483/) | 2,894, HER2-positive | PFS / OS | not reported | not reported | single scale alone 0.55 / 0.58-0.60 | V-full |

- An Ontario model using symptoms and performance status over time reports C of about 0.90 to 0.91, but for death in all cancers and all stages together, and with no version without the patient-reported items. It says nothing about our increment. **[V-abs]** — [Seow 2020, PMC7113728](https://pmc.ncbi.nlm.nih.gov/articles/PMC7113728/)

### Inferences
- Scaling the OS increments by the ratio of the single-scale signal for PFS versus OS gives +0.004 to +0.008 for PFS with complete data **[calc]**, as derived in section 1.
- These studies start the clock at day 0 and include early deaths and early progressions, where poor function predicts best. Our patients have all passed day 99, so the worst cases are gone. That pushes the gain down. The last value at day 99 is more recent than a baseline value, which pushes it up (Lee 2018). The net direction is unknown.

### Gaps
- No PFS increment for a questionnaire on top of a clinical model, in any breast cancer population.
- A palliative radiotherapy model reported in a search snippet (C 0.706 with performance status, 0.717 to 0.718 with a patient-reported measure) could not be traced to a confirmed source.

## 7. Summary table and build order

### Takeaway
The honest expectation for this whole block is a gain of zero to about +0.005 in C, with the main value being protection against a loss on the trial half. The three things most worth doing are: the completers-only two-stage design with no missingness signal, one composite of the last-value scores, and a denoised ECOG summary.

### Cited Findings
Evidence for each row is in the sections named in the second column.

| Feature or method | Evidence strength (section) | Works with anonymous scores? | Robust to registry-to-trial difference in completeness? | Honest expected gain in C |
|---|---|---|---|---|
| Two-stage design: base model on everyone, questionnaire increment fitted on completers with base score as offset, increment = 0 when missing, no flag | Medium, from method papers and simulations; no worked example of our case (4) | Yes | **Yes, by construction** | 0 by itself; removes the downside of every row below |
| First principal component of the five last-value scores (day 99 or before), one weight | Medium-high for OS, medium for PFS (1, 5) | Yes; sign is fitted | Yes inside the two-stage design | Full data: +0.004 to +0.008. Registry half: that times the share with scores. Overall about **+0.002 to +0.005**; may read as zero in cross-validation |
| Ridge weight per score, five last values | Medium (1, 5) | Yes | Yes inside the two-stage design | Same as the row above, up to +0.002 more if one score is strongly physical; more noise |
| Composite of mean ECOG and the first component | Low-medium; one OS study (3, 5) | Yes; oriented by ECOG, a named variable | Yes | +0.000 to +0.003 on top of the two rows above |
| Baseline score kept next to the last value | Low; the later value absorbs the earlier one (2) | Yes | Needs two forms, so fewer patients | Probably zero |
| Early change (last minus baseline), sign fitted | Low and inconsistent; sign flips between studies (2) | Yes | Needs two forms | Probably zero |
| Time to deterioration, or a "deteriorated by day 99" flag | Low as a predictor; published results are concurrent, not predictive (2) | **No**; needs direction and named thresholds | No | Probably zero |
| Worst, mean and slope of each score (the current column group) | None specific; adds columns, not signal (1, 2) | Yes | Partly; slope and worst depend on the number of forms | Zero to slightly negative |
| "Has questionnaire" flag, number of forms, day of last form | Medium that it predicts in routine care; strong that it is confounded (4) | Yes | **No** | Registry half: small, sign unknown. Trial half: zero or harmful. Net **zero to negative** |
| Leaving scores blank for a tree model, or median fill plus flag | Method papers warn against it under this kind of shift (4) | Yes | **No**; a blank acts as a hidden flag | Zero to negative on the trial half |
| Mean of all ECOG readings up to day 99 | Medium for ECOG itself; averaging benefit is reasoned, not shown (3) | Not applicable (ECOG is named) | Yes; range is narrower in the trial | +0.000 to +0.002 |
| Last ECOG, and worsening confirmed at the last or at two readings | Low; no landmark result in this disease (3) | Not applicable | Yes | Probably zero to +0.003 |
| "ECOG 2 or more" flag | Medium in registries (file 02) | Not applicable | Empty in the trial | Registry half only; zero on the trial half |
| Standardising or ranking scores inside each study | None found; reasoning only (5) | Yes | Yes for coding differences; erases real level differences | Zero; keep as a fallback |
| Joint or latent-factor models of the score paths | Low (5; file 03 section 2.9) | Yes | Unclear | Probably zero |

### Inferences
**Build order.**
1. Audit first, on our own data: share of registry patients with each score and with a form in days 22 to 99; PFS of completers vs non-completers given the base score; and at rerun, the same shares for the trial rows.
2. Put the two-stage design in place and remove every flag, count and blank-as-signal path for the questionnaire columns.
3. Inside it, compare the first principal component (one weight) with ridge on five scores, by repeated paired cross-validation among completers, and also on the ECOG 0-1 subset as a stand-in for the trial.
4. Replace single-visit ECOG features with the mean of readings, the last reading and a confirmed-worsening flag.
5. Drop the worst, mean and slope columns for the five scores unless step 3 shows they help among completers.

**How to judge success.** A gain of +0.003 cannot be told from zero in ordinary cross-validation here. Judge the block by whether it is neutral or better among completers and among ECOG 0-1 patients and leaves non-completers' ranking untouched, not by the overall cross-validated C.

**For the human decision layer.**
- Whether fitting a sign to an anonymous score, or orienting a composite by its correlation with ECOG, counts as "decoding" under the host's rules. My reading is that it does not, since no score is named, but the host decides.
- Whether the leaderboard C-index is pooled across the two studies or computed within each. It changes how much a study-level shift can hurt.
- Whether to delete the direction and meaning assumptions in section 3.2 of file 03.

### Gaps
- The share of registry patients with scores is the number that sets the size of every gain above, and I was not allowed to look at the data to get it.
- All expected gains are my arithmetic from single-scale C values in other trials, not measurements on this task.
