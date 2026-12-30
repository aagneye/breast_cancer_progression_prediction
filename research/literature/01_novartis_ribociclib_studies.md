# 01. Novartis ribociclib studies: what the registry and the trial look like

Written 2026-12-27. Scope: published, study-level (aggregate) information only.

**Terms used once and then assumed**
- **PFS** (progression-free survival): time from treatment start until the cancer grows or the patient dies.
- **HR** (hazard ratio): how many times faster events happen in one group than in another. HR 1.5 = 50% faster.
- **Censored**: the patient had no recorded event before observation stopped, so we only know "longer than X".
- **C-index**: share of comparable patient pairs that a model puts in the right order. 0.5 = coin flip, 1.0 = perfect.
- **ECOG**: 0 = fully active, 1 = restricted in hard work, 2 = up more than half the day but cannot work.
- **Line of therapy**: "first-line" = first drug treatment for advanced disease. "Pretreated" = already had at least one.
- **De novo**: cancer was already metastatic at first diagnosis. **TFI** (treatment-free interval): time from the end of adjuvant (post-surgery) therapy to relapse.
- **RECIST 1.1**: a rule book for deciding from scans whether tumours grew.
- **Landmark**: we only look at patients still event-free at day 99, and predict from there.

**About study identity.** The host says only that the data come from one controlled trial and one routine-care study. It has not named them. Forum users assume RIBANNA (registry) and RIBECCA (trial). The published designs fit the documented columns well, and Novartis Germany has already modelled those two studies together. Treat it as a strong working assumption, not a fact. I use it for study-level design only, never to match rows.

---

## 1. Bottom line (ranked by expected effect on our score)

1. **The trial very likely contains a patient group that our training labels do not cover: people already treated for advanced disease.** RIBANNA excluded them. In RIBECCA they were 154 of 487 (32%), with median PFS of 8.8 months against 21.8 months in first-line postmenopausal patients. A registry-trained model cannot learn this effect. Give it a hand-set weight for STUDYTYPE=1. *Confidence: high on direction, medium on size.*
2. **ECOG is probably under-weighted by registry training.** In RIBANNA the ECOG groups had almost the same median PFS (38.8, 33.0, 35.8 months). In RIBECCA higher ECOG was an unfavourable factor in the multivariable model. *High on direction, medium on size.*
3. **Early relapse after adjuvant therapy is the strongest documented signal in the registry** (17.9 vs 40.1 months), and it is the one factor that stayed bad even in patients who were progression-free for 3 years. That matters because we only score patients past day 99. *High.*
4. **Grade 3 is unfavourable in both studies**, so it is the safest factor to carry across. *High.*
5. **Age is a trap.** In RIBANNA patients over 65 did much better (43.6 vs 28.0 months). It is not among the unfavourable factors named in the RIBECCA abstract. Shrink it for the trial. *Medium.*
6. **Missingness means different things in the two studies.** The host's own team reported 4.6% missing baseline values in RIBECCA and 24.5% in RIBANNA. Questionnaires were due every 28 days in RIBECCA. "Has a questionnaire" or "number of visits" features learned in the registry should not drive trial ranks. *High.*
7. **Adverse-event counts are on different scales** (neutropenia 27% in RIBANNA, 50% in RIBECCA, 75% in COMPLEEMENT-1). Rank or standardise inside each study. *High.*
8. **Regularised linear models transfer more predictably.** In the host's cross-study test (a different endpoint, few events), elastic-net Cox was the most consistent. Tree models swung from 0.57-0.59 to 0.79-0.88 depending on direction. *Medium.*
9. **Realistic ceiling.** The host team's best published PFS result on these two studies is C = 0.728 at 6 months, falling to 0.66-0.70 at 12-36 months, and that included unmasked variables. Public scores near 0.82 are well above this, so do not chase them without a mechanism. *Medium.*

---

## 2. Evidence tables

### 2a. Who was in each study

| Study | Design | n | Line of therapy | ECOG | Menopause | Endocrine partner | Median PFS (months, 95% CI) | Events / follow-up | Source |
|---|---|---|---|---|---|---|---|---|---|
| **RIBANNA** (NCT06311383), ribociclib cohort | Observational, 279 German centres, women only, enrolled 2017-2021 | 1,852 in the effectiveness set | First-line only; any prior systemic treatment for advanced disease excluded | 0: 44.4%, 1: 34.7%, >1: 7.2%, **missing 13.6%** | Post 88.7%, peri 2.8%, pre 7.7% | Letrozole 67.3%, fulvestrant 21.1%, anastrozole 5.6%, exemestane 4.5% (n = 1,999) | **35.0** (32.3-38.4) | 999 events (54%); median follow-up 2.8-2.9 years | [IJC 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/) |
| **RIBECCA** (NCT03096847) | Single-arm phase 3b, Germany, enrolled from Oct 2016 | 487 efficacy, 502 safety | A: first-line, postmenopausal or men (307). B1: first-line, pre/perimenopausal (26). **B2: pretreated, any menopausal status (154)** | ≤2 allowed. ECOG 0 = 66.7% per a public notebook citing the paper (not verified by me) | Post 90.5% | **Letrozole for everyone**; goserelin (a GnRH drug) added for premenopausal women, and for men per protocol text | A **21.8** (13.9-25.3); B1 16.5 (3.2-not reached); B2 **8.8** (8.1-16.3) | Events: A 47.6%, B1 50.0%, B2 68.8% (about 54% overall) | [Registry results](https://clinicaltrials.gov/study/NCT03096847), [study report synopsis](https://portal.dimdi.de/data/ctr/O-4041622-2-0-764FFD-20210219102952.pdf), [EJC 2024 abstract](https://doi.org/10.1016/j.ejca.2023.113480) |
| **COMPLEEMENT-1** (NCT02941926) | Single-arm phase 3b, international | 3,246 | No prior endocrine therapy for advanced disease; ≤1 chemotherapy line (10.0% had one) | 0: 60.5%, 1: 35.8%, 2: 3.5% | Pre 22.2%, post 76.6%, men 1.2% | Letrozole, plus GnRH drug if premenopausal | 26.7 (24.8-30.1) | 34% had progressed; median follow-up 25.4 months | [BCRT 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/) |
| **MONALEESA-2** (NCT01958021) | Randomised, double-blind | 668 (334 ribociclib) | First-line | 0-1 | Postmenopausal | Letrozole | 25.3 vs 16.0 placebo | HR vs placebo 0.556 (0.429-0.720) at first analysis | [Registry results](https://clinicaltrials.gov/study/NCT01958021); medians quoted in [ESMO Open 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/) |
| **MONALEESA-3** (NCT02422615) | Randomised, double-blind | 726 (484 ribociclib) | First or second line | 0-1 | Postmenopausal | Fulvestrant | 20.5 (18.5-23.5) vs 12.8; first-line only: 33.6 | HR 0.593 (0.480-0.732) | [Registry results](https://clinicaltrials.gov/study/NCT02422615); first-line figure from the IJC paper |
| **MONALEESA-7** (NCT02278120) | Randomised, double-blind | 672 (335 ribociclib) | No prior endocrine therapy for advanced disease; ≤1 chemotherapy line | 0-1 only | **Pre/perimenopausal only** | Tamoxifen or a non-steroidal aromatase inhibitor, plus goserelin | 23.8 (19.2-not reached) vs 13.0 | HR 0.553 (0.441-0.694) | [Registry results](https://clinicaltrials.gov/study/NCT02278120), [protocol](https://cdn.clinicaltrials.gov/large-docs/20/NCT02278120/Prot_002.pdf) |

ECOG 0-1 for MONALEESA-2 and -3 is from general knowledge plus the pooled analysis (which compares only 1 vs 0); I read it directly only in the MONALEESA-7 protocol.

Metastatic pattern, coarse groups only:

| Study | Any metastasis | Internal-organ or visceral | Bone only |
|---|---|---|---|
| RIBANNA | 96.8% | 41.1% (its own grouping) | 29.8% |
| COMPLEEMENT-1 | 99.5% have ≥1 site | 61.4% | 21.7% |
| RIBECCA | Stage IV in 99.0% | Not found in open sources | Not found |

*I left out site-by-site frequencies on purpose. Comparing them with METALOC1-6 frequencies would be a way of unmasking those columns, which the host forbids.*

Other RIBANNA baseline facts: mean age 65.5; grade 3 in 25.7%; de novo 35.5%; TFI over 12 months 29.9%; TFI 12 months or less 22.5%; TFI missing 12.1%. RIBECCA mean age 63.8 (A 65.7, B1 46.5, B2 62.8).

### 2b. How fast events happen (my calculation from the published survival percentages)

| Period | RIBANNA | RIBECCA A (first-line, post) | RIBECCA B2 (pretreated) |
|---|---|---|---|
| First ~24 weeks | ~0.020 per month (constant to month 14) | 0.057 | 0.081 |
| Weeks 24-48 | ~0.020 | 0.030 | 0.053 |
| Weeks 48-72 | ~0.020 | 0.023 | 0.034 |

Published RIBECCA inputs: progression-free at weeks 24/48/72 was 73.1/61.9/54.5% (A), 67.0/58.7/49.6% (B1) and 63.8/47.5/39.3% (B2). RIBANNA: 75% at 14.2 months, 69.5% at 18, 61.7% at 24.

Reading:
- The trial has a burst of very early events. The day-99 landmark removes many of them, so trial patients in the test set are already a filtered, better-prognosis group.
- After week 24, B2 still progresses about 1.65-1.8 times as fast as A. **The line-of-therapy effect survives the landmark.**
- Among patients progression-free at week 24, roughly 29% would be B2 (ignoring censoring).

### 2c. Published prognostic factors, documented (unmasked) variables

| Factor | RIBANNA, median PFS in months | Crude HR I derived* | RIBECCA (PFS) | MONALEESA pooled, ribociclib arm (**overall survival, not PFS**) |
|---|---|---|---|---|
| Pretreated for advanced disease | Not in study | - | 8.8 vs 21.8 months; cumulative-hazard ratio ~1.5 (mine) | Prior chemo: 1.15 (0.84-1.59) |
| Early relapse (TFI ≤12 vs >12 months) | 17.9 (15.0-20.4) vs 40.1 (32.6-45.8) | ~2.2 | Not reported in abstract | Not directly comparable |
| De novo vs not | Not reported as a median | - | - | **0.55 (0.34-0.87)** |
| Grade 3 vs 1-2 | 26.3 (22.5-30.5) vs 38.0 (33.7-41.5) | ~1.4 | Higher grade unfavourable (HR not in abstract) | 1.41 (1.05-1.89), poorly/undifferentiated |
| ECOG 1 vs 0 | 33.0 (29.0-39.3) vs 38.8 (32.7-43.5) | ~1.2 | Higher ECOG unfavourable (HR not in abstract) | **1.73 (1.33-2.24)** |
| ECOG >1 vs 0 | 35.8 (27.6-54.9) vs 38.8 | ~1.1 | as above | Not enrolled |
| Age ≤65 vs >65 | 28.0 (24.9-30.8) vs 43.6 (39.7-49.8) | ~1.6 | Not named as a factor in the abstract | 1.01 per year (1.00-1.02) |
| ≥3 metastatic sites | - | - | - | 1.11 (0.84-1.47) |
| Relative ribociclib dose | 40.9 (lowest third), 40.5 (middle), 28.6 (full dose) | See warning below | - | - |
| "MONALEESA-3-like" subgroup vs "-2-like" | 22.9 vs 43.9 | Confounded | - | - |

*Crude HR = ratio of medians. This assumes a constant hazard and adjusts for nothing. The papers do not publish these as HRs. Use for direction and rough size only.*

Sources: [RIBANNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/); [RIBECCA abstract](https://doi.org/10.1016/j.ejca.2023.113480); [MONALEESA pooled, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10870119/).

Extra detail:
- **COMPLEEMENT-1 subgroups**, median time to progression: all 27.1 months; prior chemotherapy for advanced disease 18.4 (13.2-21.3); ECOG 2 19.5 (13.5-not reached). [The Breast 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9073296/)
- **Effects that fade.** In RIBANNA, grade 3 lost its effect after about 2 years without progression. Short TFI did not. [ESMO Open 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/)
- **Dose warning.** The dose effect is measured over the whole treatment. People who progress early never have time for a dose cut, so "full dose looks worse" is at least partly an artefact (immortal-time bias).
- **Masked variables.** Several papers also report effects for metastasis location and hormone-receptor status. Those columns are masked here, so I list no HRs for them.

### 2d. Modelling work by the host team and close collaborators

| Work | Data | Result | What it tells us | Link |
|---|---|---|---|---|
| Merzhevich ... **Kurz**, Gmeiner, Eskofier, AIME 2025 | RIBECCA 465 + RIBANNA 1,938, pooled, 40 baseline features, 5-fold CV | PFS C-index (censoring-weighted): **0.728** at 6 months (gradient boosting), 0.699 at 12, 0.682 at 24, 0.664 at 36 (survival SVM). Censored for PFS: 44% and 46% | Best public benchmark. Top predictors include prior treatment, quality of life, time since diagnosis. No external validation | [PDF on novartis.com](https://www.novartis.com/sites/novartis_de/files/Merzhevich-ML-Prediction-of-OS-PFS-in-aBC-2025.pdf) |
| Fasching et al., SABCS 2022, AI4ANNA (P4-01-05) | RIBECCA 487, RIBANNA 1,904, baseline only | PFS AUC 0.626 (RIBANNA), 0.604 (RIBECCA) | Baseline signal alone is modest | Snippet only |
| Vodencarevic (Novartis Germany) et al., DATA 2023 | RIBECCA 500, RIBANNA 1,840. **Endpoint: QT prolongation, not PFS** (37 and 61 events) | Train RIBANNA → test RIBECCA: elastic-net Cox 0.71, boosting 0.79, forest 0.88, SVM 0.60. Reverse: 0.63, 0.57, 0.59, 0.58 | Registry → trial worked better than trial → registry. Very few events, so the 0.88 is fragile | [SciTePress](https://www.scitepress.org/Papers/2023/121309/121309.pdf) |
| Howard ... **Kurz** ... Razavi, Clin Cancer Res 2026 | Early breast cancer; 7,842 real-world patients → NATALEE trial | C 0.85 internally, **0.66** on the trial; 0.70 when trained on trial data | A large drop from real-world to trial data is normal | [PMC12809111](https://pmc.ncbi.nlm.nih.gov/articles/PMC12809111/) |
| Wang et al. (Novartis + FDA), medRxiv Oct 2026 | MONALEESA-2/3/7: 1,355 train, 382 test, clinical + tumour RNA + blood DNA | C 0.727 (0.641-0.799) late fusion, 0.718 early fusion. 18 of the top 40 features were clinical. Higher grade and early relapse raised risk | Even with genomics, about 0.73 inside clean trials | [Preprint](https://doi.org/10.64898/2026.10.09.26364892) |
| Pannunzio et al., The Breast 2026 (not Novartis) | 459 Italian first-line patients, all CDK4/6 drugs | C 0.74 (0.67-0.80); boosting = elastic-net Cox | Simple models match boosting at this size; early endocrine resistance is a main predictor | [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/) |

Host team search: I found relevant papers for Christoph Kurz (above, plus tutorials on propensity scores and double robustness, and a [2020 paper on greedy stacking and domain weighting](https://doi.org/10.1186/s13104-020-4931-7)). For Ferenc Kiss I found one likely match, a [2026 paper using causal machine learning on real-world psoriatic arthritis data](https://doi.org/10.1038/s41598-026-47976-8) (name match only, UNVERIFIED). I found nothing relevant for Justina De Cesare or Paula Andrea.

---

## 3. Registry vs trial: expected difference, and what it means for features

"Trial" = RIBECCA protocol unless stated. Day numbers assume 28-day cycles with no delays.

| Topic | Registry (RIBANNA) | Trial (RIBECCA) | What it means for features |
|---|---|---|---|
| **Who gets in** | First-line only, women only; brain metastases, ECOG >1 and early relapse allowed | First-line **and pretreated** (≤1 chemo, ≤2 endocrine lines); men allowed; no CDK4/6 or mTOR drug before; brain metastases only if treated and stable; no active cardiac disease | "Prior therapy for advanced disease" is near-constant in train and informative in the trial. Set its weight by hand |
| **Endocrine partner** | Letrozole, fulvestrant, anastrozole, exemestane | Letrozole for all | Partner cannot rank trial patients. In the registry, fulvestrant partly marks poor prognosis; avoid interactions built on it |
| **GnRH drug** | Few premenopausal patients | Goserelin for premenopausal women and men | THERAPY5 is mostly a marker of age and menopause. B1 had only 26 patients, so its effect is close to unknown. Weight near zero |
| **Scan schedule** | As per site routine | Every 12 weeks ±7 days: about **day 85**, then **169**, 253, 337 | The day-99 landmark falls after scan 1. Early progressors are gone, and the first big wave of trial events should appear near day 169 |
| **Definition of progression** | Local investigator's judgement; no fixed scan rule | Investigator using RECIST 1.1; 91% (A) and 97% (B) of progressions were radiological; clinical progression also counts | Registry event dates are noisier and lean towards symptoms. Symptom features may look stronger in the registry than they are in the trial |
| **Censoring** | At the end of first-line therapy | At the last adequate scan; scans continue every 12 weeks after stopping the drug for other reasons | Registry patients who stop for toxicity are censored, which may hide risk. In the trial, 24.1% stopped ribociclib because of side effects and stayed under scan follow-up |
| **Visits** | Routine care | Days 1, 15, 29, 43, 57, 85, 113 ... | Trial patients have more rows. Use last value and change from baseline; do not use raw row counts |
| **Questionnaires (QLQ-C30, BR23)** | Paper forms; baseline and roughly every 3 months (secondary source) | Day 1 of **every** cycle to cycle 13: about days 1, 29, 57, 85 | Presence or timing of a questionnaire must not be a risk feature across studies. Define one "latest score in days 57-99" for both |
| **ECG** | Available for ~64% at baseline (1,179 of 1,840) | ~99% at baseline (497 of 500), with extra scheduled ECGs in early cycles | ECG missingness is a study marker. Impute within study |
| **ECOG** | 13.6% missing | Every cycle | ECOG change is trustworthy in the trial, patchy in the registry |
| **Overall missingness (72 shared baseline variables)** | 24.5% | 4.6% | Do not let trees split on "missing"; check that no indicator dominates trial predictions |
| **Side-effect recording** | Any AE 92.5%; neutropenia 27.1%; serious AE 43.3% (whole first line) | Any AE 99.6%; neutropenia 50.0%; serious AE ~29%; grade 3 60.8%, grade 4 15.3% | Counts are not comparable. Convert to within-study ranks |
| **Dose changes** | Reductions due to AE 11.7%; stopped due to AE 1.2% | Interruptions 68.7%; reductions 6.2%; stopped due to AE 24.1% | Dose-action codes carry different meaning. Give low weight in the trial |
| **Quality of life drift** | Not found | Median time to a 10% drop in global health: 3.0 months | About half of trial patients show a drop by the landmark, so a single drop is weak evidence. Prefer the level or an average |

How MONALEESA-7 differs from this (it was in the brief as a reference protocol): scans every **8** weeks for 18 months, then every 12; questionnaires every 8 weeks; ECOG 0-1 only; no brain metastases; premenopausal only. **Do not use its schedule as a model of the test trial.** RIBECCA's own [protocol](https://cdn.clinicaltrials.gov/large-docs/47/NCT03096847/Prot_000.pdf) and [analysis plan](https://cdn.clinicaltrials.gov/large-docs/47/NCT03096847/SAP_001.pdf) are public and fit better.

---

## 4. What to build

1. **A separate score for STUDYTYPE=1.** Only ranks inside each study count, so the two models can differ freely. Start with a small Cox-style sum with hand-set weights, then blend with the registry model.

   Suggested starting weights. **These are my proposals based on section 2, not published values.**

   | Documented feature | Starting HR for the trial | Plausible range | Confidence |
   |---|---|---|---|
   | Any prior systemic therapy that was neither adjuvant nor neoadjuvant | 1.6 | 1.4-1.8 | High direction, medium size |
   | Relapse ≤12 months after the end of adjuvant therapy | 1.8 | 1.4-2.2 | High direction, medium size |
   | Grade 3 vs grade 1-2 | 1.35 | 1.2-1.45 | High |
   | ECOG, per step | 1.3 | 1.15-1.7 | Medium |
   | De novo disease vs relapsed | 0.8 | 0.55-1.0 | Medium (from overall survival) |
   | Age, per 10 years older | 0.95 | 0.85-1.05 | Low |
   | GnRH drug | 1.0 | 0.9-1.2 | Low |

   Scale check (my arithmetic): a yes/no factor present in 30% of patients with HR 1.6 gives a C-index of only about 0.55 by itself. The gain comes from stacking several such factors.

2. **Split "time since diagnosis" into three states: de novo, early relapse, late relapse.** The host's paper found that a short time from diagnosis to treatment means worse outcome, while MONALEESA found de novo patients live longer. Both can be true, because "short time" mixes de novo and early-relapse patients. Build it from the therapy-history dates and settings. *High.*
3. **Line-of-therapy features from the history table:** any therapy for advanced disease, number of such therapies, months on the last one, and whether it ended for progression. First confirm they are almost constant in train. *High.*
4. **Harmonised landmark features:** last value and change from baseline for ECOG, weight and quality-of-life scores, using the same day window in both studies. *Medium-high.*
5. **Within-study ranks** for AE counts, serious AEs, medication counts and medical-history counts. *High.*
6. **Validation that mimics the shift.** Besides normal CV, (a) hide the features that are zero in train, (b) apply trial-like missingness, and (c) score in high-completeness registry patients. No option gives a true trial score, so prefer changes supported by at least two sources in section 2. *Medium.*
7. **Do not worry about scan timing.** I simulated 346 patients with events recorded only at 12-week scans (±7 days). The C-index did not change (0.682 vs 0.682). The random spread of C was ±0.022 (1 SD) at n = 346. By square-root scaling, that is about ±0.037 for the ~121 trial patients on the public leaderboard, so **public differences of 0.01-0.02 are noise**. *Medium: the simulation uses simple assumptions.*
8. **Model family:** elastic-net or ridge Cox as the base for the trial half, with boosting as a small blend member. *Medium.*

## 5. What not to do

- **Do not link published site or receptor frequencies to METALOC or RECSTATUS columns**, or borrow published HRs for them. The host has ruled that masked columns must stay masked. Let the model learn the codes from labels.
- **Do not copy registry age and ECOG weights to the trial unchanged.** The evidence points to different sizes there.
- **Do not use dose reduction as a strong protective factor.** Much of that published effect is a timing artefact.
- **Do not use visit counts, questionnaire presence or ECG presence as risk features for the trial.** They reflect study rules.
- **Do not treat MONALEESA HRs as PFS effects.** The multivariable table I could read is for overall survival. Treatment-vs-placebo HRs say nothing about ranking patients who all receive ribociclib.
- **Do not calibrate against the 0.88 random-forest result.** It is a different endpoint with 37 events.
- **Do not copy tables or figures from non-commercial papers into a submission.** See licences below. RIBANNA (CC BY) and the ClinicalTrials.gov records are the cleanest sources to cite for any prior weight.

## 6. Open gaps

- **RIBECCA's actual hazard ratios and baseline table.** The EJC paper returned "403 Forbidden", so I only have the abstract. This is the most valuable missing item: someone with library access should read its multivariable PFS table. Its licence is listed as CC BY-NC-ND.
- RIBANNA's supplement (visit schedule in Table S1, subgroup curves in Figure S2) was not opened.
- The MONALEESA machine-learning preprint was readable only as an abstract, so I have no per-feature HRs. Its [2023 analysis plan](https://www.medrxiv.org/content/10.1101/2023.08.30.23294367v1) also returned 403.
- The RIBECCA protocol is a scan with poor text recognition. Tumour, questionnaire, vital-sign and ECOG schedules are confirmed in the running text. The exact ECG days are not. The table and the text disagree on whether weight is taken every cycle or only when clinically indicated.

## 7. Sources

| Source | Read as | Licence |
|---|---|---|
| Fasching et al. 2026, RIBANNA PFS/OS, Int J Cancer, [10.1002/ijc.70397](https://doi.org/10.1002/ijc.70397) | Full text (no supplement) | CC BY 4.0 |
| Decker et al. 2025, RIBANNA conditional PFS, ESMO Open, [10.1016/j.esmoop.2025.105105](https://doi.org/10.1016/j.esmoop.2025.105105) | Full text (no supplement) | CC BY-NC-ND 4.0 |
| Fasching et al. 2024, RIBECCA final results, Eur J Cancer, [10.1016/j.ejca.2023.113480](https://doi.org/10.1016/j.ejca.2023.113480) | **Abstract only** | CC BY-NC-ND (Europe PMC listing) |
| RIBECCA registry record with results, [NCT03096847](https://clinicaltrials.gov/study/NCT03096847) | Full record | US government registry; check terms |
| RIBECCA protocol v4 and analysis plan v3 (links in section 3) | Relevant sections (scan) | Not stated |
| RIBECCA study report synopsis, [DIMDI portal](https://portal.dimdi.de/data/ctr/O-4041622-2-0-764FFD-20210219102952.pdf) | Synopsis text, most sections | Not stated |
| RIBANNA registry record, [NCT06311383](https://clinicaltrials.gov/study/NCT06311383) | Full record (no results posted) | As above |
| De Laurentiis et al. 2021, COMPLEEMENT-1, [PMC8505291](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/) | Full text, selected sections | CC BY 4.0 |
| Cottu et al. 2022, COMPLEEMENT-1 subgroups, [PMC9073296](https://pmc.ncbi.nlm.nih.gov/articles/PMC9073296/) | Full text, selected sections | CC BY 4.0 |
| MONALEESA-2, -3, -7 registry records | Results sections | As above |
| MONALEESA-7 protocol v7 and [analysis plan](https://cdn.clinicaltrials.gov/large-docs/20/NCT02278120/SAP_003.pdf) | Relevant sections | Not stated |
| MONALEESA pooled intrinsic-subtype analysis 2024, [PMC10870119](https://pmc.ncbi.nlm.nih.gov/articles/PMC10870119/) | Full text, selected sections | CC BY-NC-ND 4.0 |
| Merzhevich et al. 2025, AIME, [10.1007/978-3-031-95841-0_50](https://doi.org/10.1007/978-3-031-95841-0_50) | Full text (PDF on novartis.com) | Springer, exclusive licence |
| Vodencarevic et al. 2023, DATA, [10.5220/0012130900003541](https://doi.org/10.5220/0012130900003541) | Full text | CC BY-NC-ND 4.0 |
| Fasching et al., SABCS 2022, P4-01-05 (AI4ANNA) | **Snippet only** | Unknown |
| Howard et al. 2026, [PMC12809111](https://pmc.ncbi.nlm.nih.gov/articles/PMC12809111/) | Abstract only | CC BY-NC-ND 4.0 |
| Wang et al. 2026, MONALEESA multimodal ML, [10.64898/2026.10.09.26364892](https://doi.org/10.64898/2026.10.09.26364892) | **Abstract only** | Unknown |
| Pannunzio et al. 2026, [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/) | Abstract plus selected sections | CC BY-NC-ND 4.0 |
| Public notebook by dansmirnov03, "ribanna-ribecca-and-day-91" | Text cells only; source for RIBECCA ECOG 0 = 66.7% and the registry's 3-monthly questionnaires | Kaggle notebook |
