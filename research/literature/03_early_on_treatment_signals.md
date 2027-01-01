# 03. What the first ~99 days on treatment say about later progression

Written 27 Dec 2026. Scope: early on-treatment signals (labs/toxicity, dose, ECOG, weight, vitals, ECG, questionnaires, co-medication, missingness) and how to turn our tables into features.

**How far to trust this file.** PubMed Central blocked most full-text requests, so many rows rest on abstracts. Each source is marked in section 5. The `data/` folder was empty when I wrote this, so the feature definitions use column names seen in public notebooks and have **not** been run on the real tables.

## Terms used once, explained once

- **PFS** (progression-free survival): time until the cancer grows or the patient dies.
- **HR** (hazard ratio): relative event rate. HR 2 = twice the rate, HR 0.5 = half. **CI** = 95% confidence interval; if it spans 1, the effect may be zero.
- **C-index**: share of patient pairs ranked in the right order. 0.5 = coin flip, 1.0 = perfect.
- **CDK4/6 inhibitor (CDK4/6i)**: drug class of ribociclib, palbociclib and abemaciclib.
- **ECOG**: doctor-rated fitness, 0 (fully active) to 4 (bedbound).
- **PRO** (patient-reported outcome): questionnaire filled in by the patient. **QLQ-C30** is the general cancer one, **QLQ-BR23** the breast add-on; scales run 0 to 100.
- **Neutropenia**: low neutrophils (white cells). **ANC** is the neutrophil count. Grade 3-4 is severe.
- **Relative dose intensity (RDI)**: dose actually taken divided by dose planned.
- **Landmark analysis**: pick a day (ours is 99), use only data up to it, and predict only what happens after it, among people still at risk.
- **Immortal time bias**: a patient must stay progression-free long enough to *have* a dose cut or side effect. Counting such events over the whole follow-up makes them look protective even when they do nothing.

## 1. Bottom line (ranked by expected effect on our score)

1. **Expect small gains from this whole block.** In 1,284 patients pooled from the abemaciclib trials, the best questionnaire scale (physical function) alone reached C = 0.55 for PFS, and ECOG alone 0.54. Both added independent information. This is the closest published match to our task. No paper I found supports a big jump from vitals, ECG or toxicity.
2. **Function and fitness are the most reliable early signals.** Use ECOG (last value and worsening) plus the QLQ-C30 functional, symptom and global scores (last value and change). They have the same meaning in a registry and a trial, so they are the safest for the unlabelled trial half.
3. **Check that the undated columns really stop at day 99.** The SAE, CTC and CM counts and the ribociclib dose action carry no dates. If they ran past day 99, longer PFS would mean more recorded events, which is immortal time bias. It would look good in registry validation and fail on the trial. Test in section 3.4.
4. **Dose reduction is close to neutral once timing is handled.** MONALEESA-2, 3-month landmark: overall survival HR 0.96 (0.68-1.36). A real-world study reporting that reductions "help" is probably showing immortal time bias. Keep the feature, shrink it hard, do not force a direction.
5. **Severe neutropenia is a weak, inconsistent signal in breast cancer.** Grade 3-4 vs not: HR 0.87 (0.51-1.47). PALOMA-2 found similar PFS with or without it. A high grade >= 3 count is therefore *not* clearly bad, unlike a serious adverse event count.
6. **Early weight loss is worth a feature; BMI itself is not.** BMI >= 25 vs < 25 on abemaciclib: HR 1.03 (0.83-1.27). In an everolimus study, weight loss in the first 8 weeks marked higher progression risk, while weight loss measured at the end of treatment looked *protective*. That sign flip is a textbook warning about measurement windows.
7. **Missingness and visit counts are informative in routine care but will not transfer.** A registry gap can reflect the clinic or the patient; a trial gap mostly reflects the protocol. Never let the model learn "has a questionnaire" from registry rows and apply it to trial rows.
8. **Use simple summaries, not joint models.** Joint models gained about 0.01 to 0.035 in discrimination in one single-marker example. We have many sparse markers and few visits, where the same authors say landmarking is more practical.
9. **"No progression at 3 months" is not a feature here.** Every patient passed day 99, so it is constant.

## 2. Evidence tables

### 2.0 How big is an HR in C-index terms?

For a yes/no feature with prevalence p, no censoring and proportional hazards, the feature alone gives roughly:

`C = 0.5 + 2 * p * (1 - p) * (HR / (1 + HR) - 0.5)`

These are **my calculations**, for scale only:

| Feature | HR | Prevalence | C alone |
|---|---|---|---|
| ECOG >= 2 | 3.30 | 5% / 10% / 19% | 0.525 / 0.548 / 0.582 |
| Grade 3-4 neutropenia | 0.87 | 60% | 0.517 |
| Dose reduction by month 3 (OS estimate) | 0.96 | 30% | 0.504 |
| Acid-blocker use, ribociclib pooled estimate | 1.74 | 33% | 0.560 (if real; evidence conflicts) |

Lesson: a large HR in a rare group moves the ranking very little.

### 2.1 Neutropenia and adverse events

| Study | n, setting | Result | Read as |
|---|---|---|---|
| [McAndrew 2020](https://doi.org/10.1038/s41416-020-0967-7) | 61 breast + 135 other, palbociclib alone, two phase 2 trials; lowest ANC in cycles 1-2 | Breast, any grade: HR 0.29 (0.11-0.74). Breast, grade 3-4: HR 0.87 (0.51-1.47) | Any neutropenia = drug is reaching the body. Severe adds nothing clear. Small. |
| [PALOMA-2 blood safety, 2019](https://doi.org/10.1634/theoncologist.2019-0019) | 444 on palbociclib + letrozole | PFS "similar" with and without grade >= 3 (no HR in abstract). Median onset of grade >= 3: day 28 | Null in the largest trial. Most first events fall inside our window. |
| [Korean cohort 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10216558/) | 264, routine care, palbociclib; grade 3/4 in the first 3 cycles | Median PFS 29.6 vs 26.3 months, p = 0.71 | Null. Window (about 84 days) is nearly ours. |
| [Moffitt 2021](https://doi.org/10.1002/cam4.4295) | 165, routine care, first line; ANC as a time-varying value | Lower ANC: HR 0.84 (0.71-0.97) (unit not in abstract) | Weak protective signal for the lab value. We only have event counts. |

Note: in the McAndrew abstract the non-breast HRs for "any grade" and "grade 3-4" are identical (0.57, 0.38-0.85). That may be a typing error, so I do not rely on them.

I found no published PFS hazard ratio for **serious adverse event count** by day 99 on a CDK4/6i. "SAE count = worse" is clinical logic, not a cited result.

### 2.2 Dose reduction, interruption, dose intensity

| Study | n, setting | Result | Read as |
|---|---|---|---|
| [MONALEESA-2/3/7 pooled, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8405616/) | 818, first-line ribociclib | Median PFS by RDI: <= 71% 24.8 months; 72-96% 24.9; 97-100% 29.6. No CIs, no formal test, no landmark. Median time to first reduction 2.2 to 3.0 months | Slight edge for full dose, not tested |
| [MONALEESA-2, ASCO 2022](https://www.cancernetwork.com/view/ribociclib-dose-reductions-maintain-comparable-outcomes-in-hr-her2-negative-advanced-breast-cancer) | 334 | **3-month landmark** OS HR 0.96 (0.68-1.36); time-varying OS HR 0.87 (0.65-1.18) | Best-designed evidence. Neutral. OS, not PFS. |
| [AMALEE 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12464849/) | 376, randomised 400 vs 600 mg | Median PFS 26.9 (20.3-30.4) vs 25.1 (19.4-33.6) months; not formally compared | Lower dose did not visibly shorten PFS |
| [UK multicentre 2024](https://doi.org/10.1016/j.esmorw.2024.100064) | 666, routine care | Reduction linked to *longer* PFS and OS; 54-59% ever reduced | Abstract does not say it was time-adjusted. Likely immortal time bias. |
| [Korean neutropenia management 2023](https://doi.org/10.4143/crt.2022.1543) | 434, routine care | 2-year PFS 67.9% (dose kept) vs 55.3% (delayed/reduced) after grade 3 neutropenia, p = 0.036 | Points the other way |

From the pooled counts, 375 of 818 (45.8%) ever had a reduction. With a median time to first reduction of 2.2 to 3.0 months, I estimate about 20 to 25% had one by day 99.

### 2.3 ECOG and clinical status

| Study | n, setting | Result |
|---|---|---|
| [Ankara 2026](https://doi.org/10.2147/BCTT.S655936) | 245, first-line ribociclib or palbociclib, routine care | ECOG >= 2 vs 0-1: aHR 3.30 (1.65-6.59). Liver metastasis: aHR 2.15 (1.16-3.97). Exploratory. **HRs seen in a search snippet only** |
| Turkish BRCA-carrier cohort ([MDPI](https://www.mdpi.com/1718-7729/33/6/365)) | BRCA1/2 carriers, not all first line | ECOG >= 1: HR 1.85 (1.16-2.94). **Snippet only** |
| [UK multicentre 2024](https://doi.org/10.1016/j.esmorw.2024.100064) | 666 | ECOG and visceral disease independently linked to shorter PFS and OS (no HR in abstract) |
| [Abemaciclib trials 2021](https://doi.org/10.1002/onco.13806) | 1,284, three trials | ECOG alone C = 0.54 for PFS |
| [Flatiron 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9177121/) | 1,210, US routine care | ECOG 0 37.2%, 1 44.0%, 2 15.1%, 3 3.4%, 4 0.4% |

I found **no** published landmark HR for *early change* in ECOG on a CDK4/6i. The change feature is reasonable but unproven.

Trials usually enrol only ECOG 0-1 (general knowledge, not checked here). If so, the ">= 2" split that works in the registry will be nearly empty at baseline in the trial, and only 0 vs 1 and on-treatment worsening can rank trial patients.

### 2.4 Weight and BMI

| Study | n, setting | Result |
|---|---|---|
| [MONARCH 2+3 pooled, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023855/) | 1,138, two trials | BMI >= 25 vs < 25, abemaciclib: PFS HR 1.03 (0.83-1.27). Weight loss >= 5% at the 6, 12 and 18-month landmarks: no PFS association (no HR given). 27.1% on abemaciclib had lost >= 5% by month 6 |
| [BALLET 2020](https://doi.org/10.18632/oncotarget.27612) | everolimus trial, progressors only | BMI/weight drop in the **first 8 weeks**: higher risk of progression. The same drop at **end of treatment**: better PFS. No HR in abstract |

Abemaciclib causes diarrhoea, so weight loss there is partly a drug effect. With ribociclib it may track disease more closely; that is my inference.

### 2.5 Vital signs and ECG

| Study | n, setting | Result |
|---|---|---|
| [Lee 2016](https://doi.org/10.1007/s10549-016-3938-1) | 4,786, stage I-III breast cancer | Resting heart rate >= 85 vs <= 67: all-cause death HR 1.57 (1.05-2.35); recurrence HR 1.49 (0.99-2.25). Per 10 bpm, recurrence +6%, p = 0.26 |
| [Mixed cancers 2020](https://doi.org/10.1002/ejhf.1782) | 548, untreated, 33% metastatic | Per 5 bpm: death aHR 1.10 (1.04-1.16); no difference by metastatic status |
| [Advanced breast cancer 2015](https://doi.org/10.1097/PSY.0000000000000167) | 87 | Higher beat-to-beat variability: death HR 0.75 (0.60-0.92). Needs raw ECG; ours has only intervals |

- Heart rate predicts **death** more than **progression**, so expect a weak PFS effect.
- **Blood pressure:** I found no usable PFS evidence. Treat as exploratory.
- **QTc:** ribociclib lengthens QTc as its blood level rises, but trial documents report no clear link between blood level and PFS (snippet only). A QTc rise is mostly an exposure marker. I would expect about zero gain.

### 2.6 Patient-reported outcomes

| Study | n, setting | Result |
|---|---|---|
| [Abemaciclib trials 2021](https://doi.org/10.1002/onco.13806) | 1,284, **PFS**, baseline QLQ-C30 | Physical function, pain, role function, fatigue and appetite loss all linked to PFS after adjustment. Physical function C = 0.55 vs ECOG 0.54, both independent (p < 0.02). Drug benefit smaller with low physical function: HR 0.75 (0.57-1.0) vs 0.48 (0.40-0.59) |
| [ABCSG-28 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7204290/) | 79, de novo stage IV, time to distant progression | Per 1 point: global health HR 0.985 (0.973-0.998); BR23 breast symptoms, multivariable, HR 1.021 (1.001-1.041). Small, many tests |
| [EORTC summary score 2026](https://doi.org/10.1016/j.ejca.2026.116774) | 1,863, five trials, **OS** | C rose from 0.603 (clinical) to 0.637 with the summary score, 0.622 with global health, 0.641 with physical function + appetite. Summary score kept in 96.6% of bootstrap runs vs 9.0% for global health |
| [46-trial validation 2025](https://doi.org/10.1016/j.eclinm.2025.103153) | 16,210, 17 cancers, **OS** | Physical function HR 0.94 (0.93-0.96); pain 1.02 (1.01-1.03); appetite loss 1.04 (1.03-1.05). Full model C = 0.74 |
| [Meta-analysis 2025](https://doi.org/10.1001/jamaoncol.2025.3153) | 31 trials pooled, **OS** | Physical function HR 0.94 (0.92-0.96); fatigue 1.05 (1.00-1.10); pain 1.07 (1.04-1.11) |
| [MONALEESA-7 2020](https://doi.org/10.1177/1758835920943065) | 335 on ribociclib | Global score worsening by >= 10% came later in patients *without* progression: HR 0.31 (0.21-0.48). Questionnaire completion 90% at baseline, 83% at >= 1 later visit |

- The abstracts of the three OS papers do not state the unit of the HR (often per 10 points, unconfirmed).
- **Averaged function and symptom scores beat the single global question** for stability. Our table holds averaged scores, so prefer them.
- MONALEESA-7 shows change and progression move together, not that change *predicts* progression.
- I found no HR for early (<= 3 month) QLQ-C30 change and later PFS in this disease.

### 2.7 Co-medication (literature only; do not map to masked drug-class columns)

| Exposure | Study | PFS result |
|---|---|---|
| Acid blockers (PPIs) | [Meta-analysis 2024](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2024.1352224/full), 2,737 patients | All HR 2.09 (1.41-2.95), I2 73%. Palbociclib 2.25 (1.32-3.84). Ribociclib 1.74 (1.02-2.97), only 3 studies |
| PPIs + ribociclib | [Cohort 2025](https://doi.org/10.1159/000542693), 105 on ribociclib | 19.3 vs 20.7 months: no difference |
| PPIs + ribociclib | [Cohort 2025](https://doi.org/10.3390/medicina61111960), 86 on ribociclib | aHR 6.36 (3.02-13.37): too large to be believable as a drug effect; confounding likely |
| Number of medicines | Abemaciclib cohort, **snippet only** | 22 vs 17 months, p = 0.068: not significant |

I found **no** PFS hazard ratios on CDK4/6i for opioids, corticosteroids, statins, metformin, antidepressants or bisphosphonates. My searches were brief, so this means "not found", not "none exist".

### 2.8 Missing data and visit patterns

- [Agniel 2018](https://doi.org/10.1136/bmj.k1479), 669,452 hospital patients: simply *having* a lab test ordered was linked to 3-year survival for 233 of 272 tests (86%). The timing of the test predicted better than its result for 118 of 174 (68%). This is routine care, like our registry.
- Metastatic breast cancer trial E2100: more questionnaires were missing in the arm where patients died faster (snippet only, [link](https://link.springer.com/article/10.1007/s10549-011-1725-6)).
- I looked for a direct HR for "missing PRO predicts worse outcome" and **did not find one**. The idea is plausible, not proven here.
- MONALEESA-7 completion was 90% at baseline, so in a trial only about 1 in 10 patients would be missing. The registry rate may be very different. Compare the two before using any missingness flag.

### 2.9 Joint models versus simple summaries

[Rizopoulos 2013](https://arxiv.org/abs/1306.6479): 285 heart-valve patients, one marker, plus 200 simulated datasets. Overall dynamic discrimination (table read from a scrambled PDF layout, so row matching is my reading):

| Marker form | Joint model | Landmark Cox |
|---|---|---|
| Current value | 0.643 | 0.634 |
| Value + slope | 0.659 | 0.624 |

Joint models won in general, although the simulated data were generated from a joint model, which favours them. The authors note that landmarking is easier with several markers. [Ferrer 2019](https://doi.org/10.1177/0962280218811837) concludes that correct model specification matters for both approaches.

### 2.10 Early progression as a landmark

- Everyone in our data passed day 99, so 3-month PFS is constant and cannot be a feature.
- In the [Korean cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC10216558/), 6-month PFS was 84 to 91%. So few events happen soon after our landmark, and the earliest ones carry a lot of weight in pair ranking.
- Published HRs start at treatment day 0 and include patients who failed before day 99. Ours will probably be somewhat smaller for baseline features, since the worst cases have already left.

## 3. What to build

### 3.1 Windows

These are design choices to be tuned in cross-validation, not published cut-offs. Trial visits usually follow 28-day cycles, so days near 1, 29, 57 and 85 should be filled.

| Name | Days | Use |
|---|---|---|
| `bl` | last value at day <= 1; if none, first value on days 2-14, with a `bl_late` flag | starting state |
| `fu` | last value on days 22-99 | current state at the landmark |
| `mid` | days 22-56 | only where trial and registry both have data |

First confirm how day 0/1 is coded and that no table has rows after day 99.

### 3.2 Exact features per table

"Transfer" = how likely the feature means the same thing in the trial as in the registry.

| Table | Feature | Definition | Min. data | If missing | Direction to allow | Transfer | Confidence |
|---|---|---|---|---|---|---|---|
| ECOG | `ecog_fu` | last value, days 22-99; fall back to `bl` | 1 | NaN; no flag shared across studies | higher = worse | **High** | High |
| ECOG | `ecog_bl` | baseline value | 1 | NaN | higher = worse | High (narrow range in trial) | High |
| ECOG | `ecog_worse` | 1 if `fu` - `bl` >= 1 | 1 + 1 | NaN, not 0 | higher = worse | High | Medium |
| QS1 | `func_fu`, `symp_fu`, `glob_fu` | last value, days 22-99; fall back to `bl` | 1 | NaN | function and global up = better; symptoms up = worse | **High** | High (weak effect) |
| QS1 | `qol_index` | mean of function, global and (100 - symptoms), at `bl` and `fu` | 2 of 3 scores | NaN | up = better | High | Medium |
| QS1 | `qol_change` | `fu` - `bl` of `qol_index`; clip to +/-40 | 1 + 1 | NaN | up = better | Medium | Low-medium |
| QS2 | `br_symp_fu`, `br_func_fu`, plus change | as for QS1 | 1 (change: 1 + 1) | NaN | symptoms up = worse | Medium | Low |
| VS | `wt_pct` | 100 * (last weight on days 22-99 - `bl`) / `bl`; clip to +/-20 | 1 + 1, at least 21 days apart | NaN | loss = worse | High | Medium |
| VS | `wt_loss5` | 1 if `wt_pct` <= -5 | as above | NaN | 1 = worse | High | Medium (rare by day 99) |
| VS | `bmi_bl` | baseline weight / height^2 | 1 | median | none | High | Low |
| VS + ECG | `hr_mean` | median resting heart rate over all days <= 99, pooling both tables | 2 (1 allowed) | NaN | higher = worse | Medium-high | Low-medium |
| VS | `sbp_mean`, `pulse_pressure` | median, days <= 99 | 2 | NaN | none | Medium | Low |
| ECG | `qtcf_bl`, `qtcf_delta` | baseline; and max on days 8-99 minus `bl` | 1; 1 + 1 | NaN | none | Medium | Low |
| ECG | `qrs`, `pr` | median | 1 | NaN | none | Medium | Low |
| Main | `sae_any`, `sae_n` | SAECOUNT >= 1; count capped at 3 | - | keep NaN if NaN; do not assume 0 | higher = worse | Medium (trials record more fully) | Medium |
| Main | `ctc_any`, `ctc_n` | CTCCOUNT >= 1; count capped at 4 | - | as above | **none** (toxicity may mean exposure) | Low-medium | Low |
| Main | `cm_pct` | percentile rank of CMCOUNT **within study** | - | NaN | higher = worse, if constrained at all | Low as a raw count, medium as a rank | Low |
| Main | ribociclib dose action | use as given (masked), strong shrinkage | - | own category | **none** | Medium | Low |

**Not used, and not to be used (note added 1 January 2027).** The names and directions given above for `SCORE1` to `SCORE5` come from a public notebook's guess. The host has ruled that masked columns must not be given back a meaning, so our code treats the five scores as numbered scores with no direction, and no monotone constraint is set on them. The QS rows of the table are kept only as a record of what was read.

Check the official data page for the direction of SCORE1 to SCORE5. One public notebook labels them global, functional and symptom (QS1) and breast symptoms and function (QS2). I did not see the host's own wording.

### 3.3 Summary-statistic rules

1. **Order of preference:** last value, then change from baseline, then mean. The mean suits noisy vitals.
2. **Slope only with >= 3 values spanning >= 28 days.** Otherwise NaN. A two-point slope is just the change divided by time.
3. **If you want one step up from slope,** fit a random-intercept, random-slope mixed model per marker on data up to day 99 and use each patient's shrunken value and slope at day 99. It takes most of the joint-model idea at little cost. Fit it without outcomes. Confidence: medium that it is safe, low that it helps.
4. **Do not use max, min or count statistics on vitals** without fixing the number of visits. A patient with 12 readings has a higher maximum than one with 2, and trials have more readings.
5. **Use monotone constraints** where section 3.2 gives a direction. They stop the model learning registry quirks. Confidence: medium.

### 3.4 Validation steps (do these before tuning)

1. **Day-99 audit of undated columns.** In training data, correlate CTCCOUNT, SAECOUNT, CMCOUNT and the dose action with PROGRESSDAY, separately in censored patients and in patients with an event. Counts that stop at day 99 should not climb steadily with follow-up among censored patients. If they do, drop them or keep only yes/no versions. **Do this first.**
2. **Recording-intensity audit.** For each table compute rows per patient, percent with >= 1 row and median last day. At rerun, log the same for the trial rows. If they differ a lot, drop count and missingness features for both studies.
3. **Trial-like stress test.** Score cross-validation folds again only on registry patients who look like trial patients: ECOG 0-1, all tables filled, at least 3 visits. Keep an early-signal feature only if it helps, or at least does no harm, there too.
4. **Blank-out test.** Randomly remove whole tables from validation rows to check that predictions degrade smoothly.
5. **Block ablation.** Add ECOG, QS, VS, counts and ECG one block at a time with repeated folds. The literature suggests an order of about +0.01 to +0.03 in C for the whole early block. That range is my judgement, bounded by the +0.034 seen for the QLQ-C30 summary score on overall survival.

### 3.5 Priority order

1. ECOG last value and worsening, QS1 last values (high confidence, high transfer).
2. Percent weight change, SAE any/count (medium).
3. `qol_change`, pooled resting heart rate (low-medium).
4. CTC count, dose action, CM rank, only if step 3.4.1 passes (low).
5. ECG intervals, blood pressure, QS2 change (low; first to cut).

## 4. What not to do

- **Do not treat dose reduction or severe toxicity as "bad" by rule.** The landmark evidence is neutral and some studies point to benefit.
- **Do not copy HRs from studies that count dose cuts over the whole follow-up.** They carry immortal time bias.
- **Do not feed visit counts, rows per table, "last visit day" or missing-table flags to a model that scores trial rows.** The registry meaning (clinic habits, sicker or healthier patients) does not hold in a protocol-driven trial.
- **Do not fill a missing change with 0.** Zero means "measured and stable". Use NaN with a tree model, or impute with the study median for linear models.
- **Do not percentile-rank ECOG, weight change or questionnaire scores within study.** Their absolute values carry meaning. Ranking is only for counts that depend on recording effort.
- **Do not build a joint model.** Cost is high, expected gain is small, and our markers are many and sparse.
- **Do not map co-medication findings to masked drug-class columns.** That breaks the host's rule. The acid-blocker evidence is contradictory anyway.
- **Do not spend time on QTc.** It tracks drug exposure, and exposure shows no clear PFS link.
- **Do not hard-code published HRs as weights for early features.** Most are for overall survival, other drugs or day-0 baselines. Use them for sign constraints only.

## 5. Sources

Only published numbers are cited; no third-party data or models are reused, and I did not check article licences.

| Source | Read as |
|---|---|
| MONALEESA pooled dose reduction 2021, PMC8405616 | Full text via page-reader summary |
| AMALEE 2025, PMC12464849 | Full text via page-reader summary |
| MONARCH 2/3 BMI 2021, PMC8023855 | Full text via page-reader summary |
| Flatiron 2022, PMC9177121 | Full text via page-reader summary |
| ABCSG-28 QoL 2020, PMC7204290 | Full text via page-reader summary + abstract. The paper has some internal number mismatches; I used its tables |
| Korean early neutropenia 2023, PMC10216558 | Full text via page-reader summary (last part of the page not read) |
| PPI meta-analysis 2024, Frontiers | Full text via page-reader summary (last part of the page not read) |
| MONALEESA-2 landmark, ASCO 2022, CancerNetwork | News report of a conference abstract |
| Rizopoulos 2013, arXiv 1306.6479 | Selected sections of the PDF |
| Abemaciclib PRO 2021 (Badaoui) | Abstract only |
| McAndrew 2020; PALOMA-2 blood safety 2019; Moffitt 2021 | Abstract only |
| UK multicentre 2024; Korean neutropenia management 2023; BALLET 2020 | Abstract only |
| EORTC summary score 2026; 46-trial validation 2025; JAMA Oncology meta-analysis 2025; MONALEESA-7 QoL 2020 | Abstract only |
| Heart rate: Lee 2016; mixed cancers 2020; variability 2015 | Abstract only |
| PPI cohorts 2025 (Oncology; Medicina) | Abstract only |
| Agniel 2018; Ferrer 2019 | Abstract only |
| Ankara 2026 | Abstract; the ECOG and liver HRs are snippet only |
| Turkish BRCA cohort; E2100 missing questionnaires; abemaciclib medicine count; ribociclib exposure and PFS | Snippet only |

**Not found:** PFS HR for early ECOG change, early QLQ-C30 change, SAE count or missing questionnaires on a CDK4/6i; PFS HRs for opioids, steroids, statins, metformin, antidepressants or bisphosphonates on a CDK4/6i. An Italian study with 3- and 6-month dose-reduction landmarks (Catalano 2025, Cancer Chemother Pharmacol, n = 162) looked highly relevant, but its server refused access; worth opening by hand.
