# Early adverse events and dose changes (first 99 days) as predictors of PFS on CDK4/6 inhibitors, and whether they survive the registry-to-trial recording gap

Written 1 Jan 2027. Scope: does excluding the adverse-event count columns and the ribociclib dose-action column from the trial-half model throw away real signal, and is there a safe way to keep any of it.

**How to read the evidence tags**

- **[V-full]** verified: I read the full text (open-access copy, through a page-reading tool that extracts the text; I did not see the raw page layout or the figures).
- **[V-abs]** verified at abstract level only: I read the abstract from the Europe PMC record.
- **[U]** unverified: seen only in a search-result snippet or a news report. Use for orientation, not as a number to build on.
- "My calculation" marks arithmetic I did myself from published numbers.

**Terms**: PFS = progression-free survival. OS = overall survival. HR = hazard ratio (above 1 = worse). aHR = HR adjusted for other factors. Landmark analysis = classify patients by what happened before a fixed day, and count outcomes only after that day, among patients still at risk. Immortal-time bias = a patient has to stay alive and progression-free long enough to *receive* a dose cut, so counting dose cuts over the whole follow-up makes them look protective. SAE = serious adverse event (regulatory definition: death, life-threatening, hospital admission, disability). Graded AE = any adverse event with a CTC severity grade, including laboratory findings.

**Not repeated here** (already in `research/literature/01`, `03`, `07`): the MONALEESA relative-dose-intensity medians, the MONALEESA-2 3-month landmark (OS HR 0.96), AMALEE, McAndrew/PALOMA-2/Korean/Moffitt neutropenia studies, the acid-blocker meta-analysis, and the domain-shift simulation. I refer to them by file number only.

**One-paragraph answer.** The exclusion costs very little on the trial half. The best landmark evidence says an early dose reduction or interruption is neutral inside trials and mildly unfavourable in routine care, where it partly marks frailty. Early neutropenia is not a reliable marker of benefit for this drug class. Total graded-AE counts measure different things in the two settings (lab-detected drug effects in the trial, clinically noticed problems in the registry), and ranking inside each study fixes the scale but not that difference in meaning. Two pieces are worth keeping in a guarded form: a yes/no "any serious adverse event" flag, and (with a hand-set direction, as an optional bet) "ribociclib permanently withdrawn". Honest expected gain on the trial half is 0 to about +0.005 C-index, which is below what the leaderboard can measure.

---

## 1. Dose reductions, interruptions and early discontinuation: prognostic once immortal-time bias is handled?

### Takeaway
With a proper landmark, an early dose reduction is **neutral in trials** and **mildly unfavourable in routine care** (about HR 1.3 to 1.4), most likely because in routine care an early cut marks an older, less fit patient. The "dose reduction is protective" results all come from analyses without a landmark. No study gives a landmark PFS estimate for early permanent discontinuation for toxicity.

### Cited Findings

**Routine care, landmark at 12 weeks (the closest published match to our day-99 design)**
- **[V-full]** Denmark, 674 women starting a first-line CDK4/6 inhibitor in routine care (landmark cohort 546; ribociclib 25%, palbociclib 46%, abemaciclib 29%, my calculation from their Table 1). 192 of 546 (35%) had a dose reduction by 12 weeks (this includes the 7.7% who *started* on a reduced dose). Dose reduction by 12 weeks: OS aHR **1.38** (95% CI 1.01 to 1.89); treatment duration aHR **1.34** (1.04 to 1.73); chemotherapy-free survival aHR 1.31 (0.98 to 1.74). Adjusted for ECOG, visceral disease, de novo disease, age, Charlson index, BMI, LDH, endocrine partner and drug. PFS itself was not an endpoint; treatment duration is the nearest proxy. — [Bjerrum 2024, BJC Reports](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-full]** Same paper, same patients, **no landmark**: dose reduction looked strongly protective, aHR **0.53** (0.40 to 0.70). Lowest dose intensity vs full dose: aHR 0.42 (0.29 to 0.59). The sign flips from 0.53 to 1.38 purely by fixing the timing. This is the cleanest published size of the immortal-time artefact for this drug class. — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-full]** The effect fades with a later landmark: 6 months aHR 1.28 (0.89 to 1.84); 9 months aHR 1.18 (0.80 to 1.76). — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-full]** Who gets an early cut in routine care: median age 73 vs 67; ECOG 0 in 46% vs 67%; ECOG 2 in 10% vs 2.9%; prior endocrine treatment 72% vs 61%. Charlson index did not differ (p = 0.20). — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-abs]** Costa Rica, 220 patients (palbociclib 65.5%, ribociclib 34.5%), dose reduction in 15.9%, modelled as a time-dependent covariate: PFS aHR **1.04** (0.67 to 1.61); OS aHR 0.77 (0.46 to 1.30). — [Marin-Trigueros 2026, World J Oncol](https://doi.org/10.14740/wjon2846)
- **[V-full]** Italy, 162 first-line patients (ribociclib 56 or 59; the extracted per-drug counts were inconsistent). Without a landmark: dose reduction PFS HR 0.49 (0.31 to 0.78) in the multivariable model, median 38.5 vs 16.3 months. The authors say 3- and 6-month landmark analyses still showed longer PFS, but those numbers sit in a supplementary table I could not read. The reading tool also flagged that the paper contradicts itself on whether a time-dependent analysis was done. Small (65 reduced), so I give it little weight against the Danish study. — [Catalano 2025, Cancer Chemother Pharmacol](https://doi.org/10.1007/s00280-025-04836-y)
- **[U]** Earlier conference abstract of the Danish cohort (695 patients, 3-month landmark): aHR for death 1.49 (1.01 to 2.22). — [ESMO 2023, 391P](https://oncologypro.esmo.org/meeting-resources/esmo-congress-2023/detrimental-effect-on-overall-survival-of-cdk4-6-inhibitor-dose-reduction-if-immortal-time-bias-is-considered)
- **[U]** Single-centre ribociclib cohort, 356 patients, dose reduction in 28.4% (neutropenia 21.3%, liver enzymes 5.9%); no difference in 3-year PFS or OS. Method of handling timing unknown. — [ImmunoTargets Ther](https://www.tandfonline.com/doi/abs/10.2147/ITT.S479153)

**Trials, landmark or time-dependent**
- **[V-abs]** Ribociclib, MONALEESA-2/3/7 pooled, 818 patients: 41.8% needed at least one dose reduction for adverse events, most often neutropenia. Median relative dose intensity fell from about 98 to 99% without a reduction to about 66 to 68% with one. (PFS medians by dose intensity are in file 03.) — [Burris 2021, Br J Cancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC8405616/)
- **[V-full]** Abemaciclib, MONARCH 2 and 3: 42.9% and 43.4% had dose reductions for adverse events. A time-dependent analysis found "no difference in PFS" for reduced vs full dose; the hazard ratios are in a figure I could not read. — [Rugo 2021, Oncologist](https://pmc.ncbi.nlm.nih.gov/articles/PMC7794176/)
- **[U]** The conference version of that analysis lists HRs for 100 mg vs 150 mg of 1.03 (MONARCH 2) and 0.76 (MONARCH 3), and for 50 mg vs 150 mg of 0.92 and 0.99, all with intervals spanning 1. — [ASCO abstract](https://ace.asco.org/content/213863/abstract/161891)
- **[V-abs]** Different drug, same design question: T-DM1 in HER2-positive disease, 893 trial patients, **4-month landmark**. PFS: dose interrupted HR 1.13 (0.87 to 1.48); dose reduced HR 0.90 (0.62 to 1.31). OS: interrupted 1.15 (0.85 to 1.55); reduced 0.75 (0.49 to 1.14). Null. — [Tang 2019, Breast Cancer Res Treat](https://pubmed.ncbi.nlm.nih.gov/31399933/)
- **[V-abs]** Ribociclib exposure-response, pooled phase 1 to 3 data: drug exposure was not related to PFS or OS; neutropenia and QT prolongation were related to exposure. No numbers in the abstract. Sponsor analysis. — [Ji 2023, J Clin Pharmacol](https://pubmed.ncbi.nlm.nih.gov/37464901/)
- **[U]** Early breast cancer (NATALEE), landmark analysis: no significant difference in invasive disease-free survival with vs without a ribociclib dose reduction. — [OncLive report](https://www.onclive.com/view/ribociclib-efficacy-is-maintained-with-dose-reductions-in-hormone-receptor-her2-negative-early-breast-cancer)

**Early permanent discontinuation for toxicity**
- **[V-full]** Danish cohort, post hoc: stopping for adverse effects happened in 17.7% of the early-reduction group vs 11.0% of the full-dose group (aHR 1.20, 0.76 to 1.89). OS counted from the day of stopping did not differ (aHR 0.98, 0.71 to 1.36). — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-full]** Memorial Sloan Kettering, 34 patients who stopped a first-line CDK4/6 inhibitor purely for toxicity: median time on the first drug was **3.0 months** (95% CI 2.8 to 6.3), so toxicity-driven stopping clusters near our landmark. Causes: neutropenia 32%, rash 17.5%, joint pain 17%. No PFS or OS reported. — [PMC11489574](https://pmc.ncbi.nlm.nih.gov/articles/PMC11489574/)
- **[V-full]** Italian cohort, no landmark: discontinuation (28 yes vs 134 no), PFS 32.8 vs 21.5 months, p = 0.162. Carries the same immortal-time problem, so it says little. — [Catalano 2025](https://doi.org/10.1007/s00280-025-04836-y)
- **[V-full]** How often the drug is stopped for adverse events depends heavily on the study: RIBANNA registry 1.2% (24 of 1,999); COMPLEEMENT-1 trial 16.3% (528 of 3,246). — [RIBANNA, Int J Cancer 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/); [COMPLEEMENT-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/)

### Inferences
- **Why routine care and trials disagree.** In a trial, a dose cut is triggered by a protocol rule (a neutrophil count or a QT interval crossing a threshold). It reflects drug handling, and drug exposure is unrelated to PFS (Ji 2023), so the cut is neutral. In routine care the doctor also cuts the dose because the patient is old, tired or frail. The Danish baseline table shows exactly that. So the registry will probably teach the model "early dose cut = somewhat worse", and that lesson should **not** be applied to trial patients.
- **Size in our terms (my calculation, using the formula in file 03).** Dose cut by the landmark with HR 1.34 and prevalence 35% gives C = 0.533 on its own. But RIBANNA records only 11.7% of patients with a dose cut over the whole first line, so by day 99 the recorded prevalence may be around 5 to 8%; at 7% the same HR gives C = 0.509. The Danish effect was also already adjusted for age and ECOG, so the extra gain on top of a model that has those is smaller still.
- **"Interrupted" cannot rank trial patients.** Dose adjustment or interruption for an adverse event happened in 75.0% of COMPLEEMENT-1 patients, and the project's own notes (file 01) give 68.7% for RIBECCA. A code that most trial patients share carries little ranking information, and the one landmark estimate for interruption is null (T-DM1, HR 1.13, 0.87 to 1.48).
- **"Withdrawn" is the one dose-action value with a mechanism behind it.** A patient who is progression-free at day 99 but no longer takes ribociclib is, from then on, on endocrine therapy alone. The randomised trials put the PFS hazard ratio for ribociclib vs placebo near 0.55 to 0.59 (file 01), so losing the drug plausibly raises the hazard. This is my reasoning from randomised evidence, not a measured landmark result. My guess is 8 to 10% of trial patients have the drug withdrawn by day 99; at HR 1.6 and prevalence 8% that gives C = 0.517 alone (my calculation).
- **The registry may teach the wrong sign for "withdrawn".** File 01 notes that the registry censors patients at the end of first-line therapy, while the trial keeps scanning them. A registry patient who stops for toxicity mostly becomes a censored record, so the registry model can learn "withdrawn = nothing happens". If this value is used for the trial, its direction has to be set by hand, which puts it in the same category as the trial-only features in file 07 (use only if more than about 70% sure of direction). I am roughly 65 to 75% sure, so this is a borderline, optional bet.

### Gaps
- No landmark PFS hazard ratio for early dose reduction on ribociclib alone. The Danish study is 25% ribociclib and reports OS and treatment duration.
- No landmark estimate at all for early permanent discontinuation for toxicity and later PFS. A randomised trial of planned stopping (NCT06207734) has no posted results.
- The Catalano landmark numbers (supplementary Table S2) and the Rugo hazard ratios (Figure 3) were not readable.
- I do not know how the test trial handles patients who stop ribociclib and start another treatment before progression (censored or followed). That decides whether "withdrawn" can show up as earlier events at all.

---

## 2. Early neutropenia or other on-target toxicity as a marker of benefit

### Takeaway
For CDK4/6 inhibitors the "toxicity shows the drug is working" idea does not hold up. Larger and better-designed analyses are null, ribociclib-specific cohorts lean the *other* way, and the exposure-response work explains why: the standard dose sits on the flat part of the efficacy curve.

### Cited Findings
- **[V-full]** Abemaciclib, MONARCH 2 and 3, grade 3 or worse neutropenia within the first 56 days: median PFS in the abemaciclib arm was 16.6 months with vs 17.6 without (MONARCH 2) and 28.2 with vs 31.1 without (MONARCH 3). The benefit over placebo was the same in both groups (HR 0.58 vs 0.56; 0.54 vs 0.52). Caution: the subgroup sizes the reading tool returned (226 and 122 "with") look too large for grade 3 or worse alone, so the exact definition may be broader. The conclusion "no visible difference" does not depend on it. — [Rugo 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7794176/)
- **[V-full]** Same paper, early diarrhoea (first 7 days): median PFS 17.5 vs 14.8 months (MONARCH 2) and 28.2 vs 29.1 (MONARCH 3). No consistent direction. — [Rugo 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7794176/)
- **[V-abs]** Italy, 177 patients on a CDK4/6 inhibitor plus letrozole (66) or fulvestrant (111), multistate model: being in the neutropenia state was linked to **more** progression or death, HR 2.31 (p = 0.025). — [Maltoni 2024, Biomedicines](https://pmc.ncbi.nlm.nih.gov/articles/PMC10968497/)
- **[V-full]** Italy, 162 patients: grade 3 to 4 vs grade 1 to 2 events, PFS 29.1 vs 19.7 months (p = 0.18). Any adverse event vs none (only 21 had none), p = 0.95. No landmark. — [Catalano 2025](https://doi.org/10.1007/s00280-025-04836-y)
- **[V-abs]** Ribociclib, 352 patients, **4-month landmark**, trajectory of the neutrophil-to-lymphocyte ratio: PFS HR 1.15 per SD (0.97 to 1.37), OS HR 1.40 (1.18 to 1.67). The trajectory was unrelated to dose-limiting neutropenia (p = 0.58) or dose reduction (p = 0.69). Needs lab values, which we do not have. — [Sharaf 2026, Cancers](https://doi.org/10.3390/cancers18172894)
- **[V-abs]** Ribociclib exposure relates to neutropenia and QT prolongation but not to PFS or OS. — [Ji 2023](https://pubmed.ncbi.nlm.nih.gov/37464901/)
- **[U]** Single-centre ribociclib preprint: early neutropenia linked to *shorter* PFS in the simple analysis; not independent in the multivariable one. — [Research Square](https://www.researchsquare.com/article/rs-10271772)
- **[U]** Dutch palbociclib cohort: treatment delays and reductions for neutropenia did not influence PFS. — [Utrecht repository PDF](https://dspace.library.uu.nl/bitstream/handle/1874/427589/1_s2.0_S2468294223000126_main.pdf?sequence=1)
- **[V-abs]** Contrast from another drug class, where the idea does work: lapatinib plus capecitabine, 488 trial patients, **42-day landmark**. Early rash: OS HR 0.67 (0.46 to 0.98) for grade 1. Early hand-foot syndrome: HR 0.58 (0.43 to 0.80) grade 1, 0.61 (0.43 to 0.86) grade 2 or worse. — [Ang 2020, J Cancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC7097941/)

### Inferences
- If neutropenia tracked benefit, exposure would have to track benefit, and it does not. That is a mechanistic reason to expect no protective signal, and it fits the null results in file 03 and here.
- In our data the graded-AE count in a trial patient is probably dominated by laboratory findings picked up at scheduled blood tests (see question 5). If so, a high count in the trial mostly says "normal drug effect, closely monitored", which is neutral for PFS.
- We cannot isolate neutropenia anyway: there are no lab values and the AE categories are masked and must stay masked. So this question only matters as a warning about what the *total* count means.

### Gaps
- No landmark analysis of early neutropenia and PFS specific to ribociclib in a trial population.
- The two ribociclib cohorts pointing to "worse" are small or unreviewed and do not handle timing well.

---

## 3. Overall adverse-event burden, serious events and specific early events

### Takeaway
I found no study on a CDK4/6 inhibitor that relates the **number** of early adverse events or of serious adverse events to later PFS. The nearest evidence, from other cancers, is that early unplanned hospital admission predicts shorter survival by a modest amount (about HR 1.25), including among trial participants. Serious events are therefore the part of this block with the most dependable direction, but the effect is small and shown for OS, not PFS.

### Cited Findings
- **[U, news report of a journal paper]** Six cooperative-group phase 3 trials linked to insurance claims, 1,429 older patients with metastatic prostate, lung or pancreatic cancer, mostly on chemotherapy. At least one unplanned inpatient day in the first 2 months: OS aHR **1.25** (1.02 to 1.52) in the held-out test set. Total unplanned contact days: aHR 1.2 (0.98 to 1.48). Unplanned outpatient days: 1.05 (0.87 to 1.28). PFS not reported. 44.6% had an unplanned inpatient day within 3 months, far more than we should expect on an oral targeted drug. — [Healio, on Gupta et al., JCO Oncol Pract 2026](https://www.healio.com/news/hematology-oncology/20260420/acute-care-use-early-in-cancer-clinical-trials-a-marker-for-worse-prognosis)
- **[V-abs]** Early symptomatic toxicity can be unfavourable even when on-target skin toxicity is favourable: in the 42-day landmark study above, grade 2 or worse nausea and vomiting gave OS HR **1.52** (1.13 to 2.03). — [Ang 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7097941/)
- **[V-full]** On CDK4/6 inhibitors, having any adverse event vs none was not related to PFS (p = 0.95) or OS (p = 0.51) in 162 patients; there was no analysis by number of events. — [Catalano 2025](https://doi.org/10.1007/s00280-025-04836-y)
- **[V-abs]** Venous thromboembolism on a CDK inhibitor, 424 patients (91.8% palbociclib): PFS HR 1.40 (0.83 to 2.38), OS HR 1.70 (0.95 to 2.98), neither significant. One-year rate 6.3%; **median time to the event 314 days**, so very few occur before day 99. — [Gervaso 2020, J Thromb Haemost](https://pubmed.ncbi.nlm.nih.gov/31479568/)
- **[V-full]** Serious adverse events are common enough to matter as a feature: 21.6% of COMPLEEMENT-1 patients over a median 17.5 months on drug (only 6.3% treatment-related), and 43.3% of RIBANNA patients over the whole first line (ribociclib-related 13.4%). — [COMPLEEMENT-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/); [RIBANNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- **[U]** Liver-enzyme rises on these drugs appear early, after about 1 to 3 cycles, and ribociclib carries the highest risk of the three. — [Review, PMC10289899](https://pmc.ncbi.nlm.nih.gov/articles/PMC10289899/)
- **[U]** In COMPLEEMENT-1 the most common events leading to stopping both drugs were raised ALT (2.7%) and AST (2.4%). — search summary of [COMPLEEMENT-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/)

### Inferences
- **Most serious events on ribociclib are not caused by ribociclib** (6.3% treatment-related out of 21.6% in the trial; 13.4% out of 43.3% in the registry). They are hospital admissions for other reasons, which is what makes them a frailty and disease-burden marker and not a drug-effect marker. That reading is mine, but the numbers are verified.
- **Prevalence by day 99 (my estimates).** Assuming a steady rate, about 4 to 10% of trial patients and about 8 to 12% of registry patients would have a serious event by day 99. At prevalence 10%: HR 1.25 gives C = 0.510 alone, HR 1.5 gives C = 0.518. Added to a model that already has ECOG, weight change and quality-of-life scores, the extra gain is likely a third of that or less.
- Liver toxicity and thromboembolism cannot be picked out of masked categories, and should not be. Thromboembolism is too rare before day 99 to matter. Liver toxicity matters mainly through drug withdrawal, which the dose-action column already captures.

### Gaps
- No published PFS hazard ratio for serious-event count, total event count or hospital admission in the first 3 months on a CDK4/6 inhibitor. File 03 reported the same gap; a second, different search did not close it.
- No evidence found on early infection as a prognostic marker in this setting.
- No evidence that early liver toxicity predicts PFS in either direction.
- The hospital-admission study is OS, older patients and chemotherapy. Transfer to PFS on an oral drug is an assumption.

---

## 4. Concomitant medicines and comorbidity burden

### Takeaway
Counts of medicines and of comorbidities are weak, unadjusted and mostly non-significant predictors of PFS on these drugs. The direction is "more = somewhat worse" but the signal largely overlaps with age and ECOG. Named drug classes cannot be used because the categories are masked.

### Cited Findings
- **[V-full]** Denmark, nationwide, 604 women on first-line palbociclib plus an aromatase inhibitor, by Charlson comorbidity index. Median PFS: index 0 (400 patients) 32.8 months; index 1 (101) 32.0; index 2 (45) 29.7; index 3 or more (58) **21.5**. Log-rank p = 0.061 for PFS, 0.080 for OS. Unadjusted; no hazard ratios given. The authors conclude comorbidity "did not significantly impact outcomes". — [Acta Oncologica 2025](https://medicaljournalssweden.se/actaoncologica/article/download/43226/50502?inline=1)
- **[V-abs]** Italy, 173 patients on abemaciclib: number of concomitant medicines, PFS 22 vs 17 months, p = 0.068; number of comorbidities, p = 0.99. A drug-interaction risk score (high vs none or low) gave PFS 15 vs 23 months (p = 0.005) and stayed independent in the multivariable model (p = 0.02). The score was not linked to toxicity (p = 0.44) or dose reduction (p = 0.27). — [Scagnoli 2024, NPJ Breast Cancer](https://doi.org/10.1038/s41523-024-00657-z)
- **[V-full]** In the Danish landmark cohort, Charlson index did not differ between patients with and without an early dose cut (p = 0.20), whereas age and ECOG did. — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[U]** Regulator's pooled analyses of pain medicine in CDK4/6 inhibitor trials: of 1,774 patients on the drug, 27% took both an opioid and an anti-inflammatory at some point, 44% an anti-inflammatory only, 14% an opioid only. Descriptive; no link to PFS or OS reported in what I saw. — [ASCO 2022 abstract](https://ace.asco.org/content/367762/abstract/211368)
- **[U]** Polypharmacy is common: 50% of non-elderly and 74% of elderly breast cancer patients in one Turkish cohort. — [Oncology Letters 2024](https://www.spandidos-publications.com/10.3892/ol.2024.14278/download)

### Inferences
- A within-study "top quarter for number of medicines" flag with HR 1.2 gives C = 0.517 on its own (my calculation), and much less after age and ECOG are in the model. Expect a gain near zero.
- The one positive result (drug-interaction score) needs drug names, which we do not have and must not reconstruct.
- Trials record every concomitant medicine, including short courses of simple painkillers; registries record what the site chooses to enter. A raw count is therefore a recording feature first and a health feature second. If used at all, use the rank inside each study.
- Because the Charlson index did not track early dose cuts but age and ECOG did, comorbidity counts and dose action are not substitutes for each other.

### Gaps
- No PFS hazard ratios on a CDK4/6 inhibitor for opioids, corticosteroids or bone-protecting drugs (two separate searches, here and in file 03).
- No study uses a simple count of medical-history items as a predictor on these drugs.
- The Charlson result has no adjustment for age, so its independent effect is unknown.

---

## 5. Recording-intensity shift: how different are the numbers, and can normalisation fix it?

### Takeaway
The gap is large, and it is **not uniform**: laboratory and ECG findings are recorded 2 to 4 times more often in a ribociclib trial than in the ribociclib registry, symptoms about equally, and serious events are recorded *more* often in the registry. The registry's own authors put the gap down to under-reporting. Ranking a total count inside each study fixes the scale problem, but it cannot fix the fact that the total is made of different things in the two studies. I found no study that tests within-study normalisation of clinical count features for survival prediction across studies.

### Cited Findings

**Same drug, registry vs trial** (all **[V-full]**; ratios are my calculation)

| Recorded item | RIBANNA registry (1,999 patients, whole first line, median 453 days) | COMPLEEMENT-1 trial (3,246 patients, median 17.5 months on drug) | Trial ÷ registry |
|---|---|---|---|
| Any adverse event | 92.5% | 98.7% | 1.1 |
| Neutropenia | 27.1% | 74.5% (two terms combined) | 2.7 |
| ALT increased | 4.2% | 16.2% | 3.9 |
| AST increased | 4.0% | 14.1% | 3.5 |
| QT prolongation | 3.9% | 6.7% | 1.7 |
| Nausea | 26.4% | 35.9% | 1.4 |
| Fatigue | 26.0% | 23.4% | 0.9 |
| Any serious adverse event | 43.3% | 21.6% | 0.5 |
| Dose reduction for an adverse event | 11.7% | not given overall (18.4% for neutropenia alone) | at least 1.6 |
| Adverse event leading to dose adjustment or interruption | not given | 75.0% | - |
| Stopped ribociclib for an adverse event | 1.2% | 16.3% | 14 |

Sources: [RIBANNA, Int J Cancer 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/); [COMPLEEMENT-1, Breast Cancer Res Treat 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/).

- **[V-full]** The RIBANNA authors compare themselves with MONALEESA-2 (neutropenia 74.3%, nausea 51.5%, dose reduction for adverse events 50.6%, discontinuation 7.5%) and write that the differences "can most likely be explained by underreporting". — [RIBANNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- **[V-full]** In RIBANNA, events came from routine medical records and were graded "per site routine". — [RIBANNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- **[V-full]** In COMPLEEMENT-1 the median time to a first grade 3 or worse neutropenia was 17.1 weeks (95% CI 14.0 to 24.1), so a bit under half of trial patients have one by day 99; and 75.8% had some grade 3 or worse event overall. — [COMPLEEMENT-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/)
- **[V-abs]** Even inside trials, doctors miss symptoms: in 1,090 patients across three randomised trials (first three cycles), doctors failed to record 40.7% to 74.4% of the symptomatic toxicities that patients reported, and 13.0% to 50.0% of those the patient rated "very much". — [Di Maio 2015, J Clin Oncol](https://pubmed.ncbi.nlm.nih.gov/25624439/)
- **[U]** RIBANNA fifth interim analysis: neutropenia documented in 25.8% (511 patients), matching the final 27.1%. — [ESMO 2023, 411P](https://oncologypro.esmo.org/meeting-resources/esmo-congress-2023/therapy-management-and-safety-of-1st-line-ribociclib-rib-aromatase-inhibitor-ai-fulvestrant-ful-in-clinical-routine-real-world-data-from-t)
- **[U]** When neutropenia grades are derived from structured lab values in routine-care records, rates look like trial rates (147 women, UK). This suggests the registry gap is about what gets written down as an event, not about fewer low counts. — [Flatiron / ISPOR Europe 2025](https://resources.flatiron.com/publications/incidence-of-neutropenia-adverse-events-identified-in-electronic-health-care-records-among-initiators-of-cdk4/6-inhibitors-with-advanced-breast-cancer-in-the-uk)

**Does within-study normalisation keep predictive signal across studies?** (all indirect: gene-expression or microbiome classifiers, not clinical counts, not survival)
- **[V-abs]** Adjusting new data toward the training data ("add-on" normalisation and seven batch-effect methods, many microarray datasets): "some" of the techniques reduced cross-study prediction error, not all. No numbers in the abstract. — [Hornung 2017, Bioinformatics](https://pubmed.ncbi.nlm.nih.gov/27797760/)
- **[V-abs]** Batch normalisation (ComBat) improved cross-study prediction when the study populations differed, but accuracy still fell as the true feature-outcome relationship differed between training and test populations. Six colorectal-cancer microbiome and six tuberculosis expression studies. No numbers in the abstract. — [Gao and Sun 2023, PLoS Comput Biol](https://pmc.ncbi.nlm.nih.gov/articles/PMC10602384/)
- **[V-abs]** Simulation on real genomic datasets: differences in known covariates and in correlation structure explained very little of the drop from within-study to cross-study accuracy; making the feature-outcome relationship identical removed most of it. — [Zhang 2020, Biostatistics](https://pubmed.ncbi.nlm.nih.gov/30202918/)
- Project-internal: in the file 07 simulation, ranking every feature inside its study changed trial C-index by 0.000, -0.003 and +0.001 across three scenarios. Harmless, not helpful, when the feature means the same thing in both studies.

### Inferences
- **The total graded-AE count is a different variable in each study.** From the table: in the trial it is driven by blood-test and ECG findings (under-recorded 2 to 4 times in the registry); in the registry it is driven by what a doctor thought worth writing down, which leans to symptoms and clinically relevant problems. Rank normalisation answers "what if the registry simply recorded 40% of everything?" The data say something else: it records nearly all of some things and a quarter of others. Published work on batch correction makes the same point in its own terms: correction fixes shifts in scale, not shifts in what a feature means (Gao and Sun; Zhang).
- **How each proposed encoding fares:**
  - *Rank or quantile inside each study*: fixes scale and the long tail. Safe in the narrow sense that it cannot create a cross-study artefact, because the score is computed inside each study anyway. Does not fix the change in meaning. Reasonable for serious events and for medicine counts; not enough for the total graded count.
  - *Binarising*: "any serious event" keeps variation in both studies and is the most robust form. "Any graded event" is nearly constant in a trial (98.7% over the whole course), so it is harmless and useless there.
  - *"More than peers in the same study"* (for example top quarter): same strengths and limits as ranks, with less noise from the tail. My preferred form if a count is kept.
  - *Rate per visit*: in a trial the visit schedule is fixed, so dividing by visits barely changes the within-trial order. In the registry both the number of visits and the number of recorded events rise with sickness, so dividing removes real signal along with the artefact. I would not use it.
- **Serious events are the exception to the under-recording pattern.** The registry records more of them, not fewer, and the definition is regulatory and the same everywhere. That makes a serious-event flag the one adverse-event feature that plausibly means the same thing in both studies.
- **A label-free check that respects masking (my suggestion, not a published method).** Since test features may be used without labels (host ruling noted in file 07), compute for each anonymous count column its prevalence in trial rows divided by its prevalence in registry rows. Columns with a ratio near 1 are recorded comparably and are candidates to keep; columns with a ratio far above 1 are protocol-detected and should be left out of the trial model. Do **not** compare any column's frequency with published frequencies of named events: that would be a step toward decoding. Whether even the internal ratio sits comfortably inside the host's masking rule is a human decision.
- **A second label-free check.** After normalising, look at whether the feature relates to trusted clinical anchors (ECOG worsening, weight loss, quality-of-life level) with the same sign and similar strength in registry rows and trial rows. If a count tracks worsening ECOG in the registry but not in the trial, it is not the same variable, and should be dropped from the trial model. Also my suggestion.

### Gaps
- No study tests within-study ranking of clinical count features for cross-study survival prediction. The evidence is by analogy from genomics.
- I could not read the quantitative results of Hornung 2017 (PDF not readable here), so I do not know which methods helped and by how much.
- Adverse-event rates limited to the first 3 months are not published for either study; the table compares whole-course figures with somewhat different follow-up.
- RIBECCA's own adverse-event table was not re-read here; file 01 has its summary.

---

## 6. Pitfalls: reverse causation, visit frequency, and what the day-99 landmark changes

### Takeaway
The landmark removes immortal-time bias only if the count and dose-action columns truly stop at day 99. It does not remove reverse causation: in the registry, early events and admissions can be the first signs of progression that has not yet been documented, which is real predictive signal there and weaker in a trial that scans everyone around day 85. Visit frequency inflates counts in routine care, and adjusting for it is not a clean fix.

### Cited Findings
- **[V-full]** The same patients give aHR 0.53 without a landmark and 1.38 with a 12-week landmark for early dose reduction. — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-full]** The landmark effect weakens as the landmark moves later (1.38 at 12 weeks, 1.28 at 6 months, 1.18 at 9 months), consistent with early cuts marking frail patients whose risk shows early. — [Bjerrum 2024](https://doi.org/10.1038/s44276-024-00108-z)
- **[V-abs]** "Informed presence": people with more health-care encounters have more recorded diagnoses. Conditioning on the number of encounters can remove this bias but can also introduce a different one (collider bias), and encounter count can itself be a proxy for general health. — [Goldstein 2016, Am J Epidemiol](https://pubmed.ncbi.nlm.nih.gov/27852603/)
- **[U]** Worked example from that paper: adjusting for encounters cut an odds ratio from 2.15 to 1.36. — [Catalogue of Bias](https://catalogofbias.org/?p=9065)
- **[V-full]** Lower dose intensity in RIBANNA went with *longer* PFS, and the lowest-intensity group was older (mean 68.4 vs 64.8 and 63.4 years). The authors say this "could be due to differences in patient characteristics" and that the study "does not allow conclusions regarding causality". They do not mention immortal-time bias. — [RIBANNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- **[V-abs]** Landmark designs cost power as the landmark moves later, because patients with early events drop out. — [Ang 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7097941/)

### Inferences
- **What the landmark fixes.** Every patient has the same 99 days in which to collect events and dose changes, so "lived longer, therefore had time for more events" cannot operate, provided the columns stop at day 99. File 03 already lists the audit for that (its step 3.4.1). It remains the first thing to confirm.
- **What it does not fix: reverse causation.** Fatigue, pain, an infection or a hospital admission at day 70 may be undetected progression. In the registry there is no fixed scan date, so such patients can pass day 99 "progression-free" and progress soon after. Early adverse events then predict early progression for a reason that is real but specific to loose scan schedules. In a trial with a scan near day 85 (file 01), most hidden progression has been found and those patients are already out. So the registry will tend to overstate how much adverse events predict in the trial.
- **Visit-frequency confounding acts mostly in the registry.** Sicker registry patients are seen more, so more gets recorded. In the trial, visits are scheduled, so counts vary for reasons closer to biology and to protocol tests. This is another reason a coefficient learned in the registry does not carry over, and it argues against using rate-per-visit as a repair.
- **The registry's censoring rule can bias dose-action effects.** Stopping first-line therapy for toxicity ends observation in the registry (file 01), so "withdrawn" patients contribute little event information there. See question 1.
- **Net effect on expectations.** Three separate mechanisms (frailty-driven dose cuts, symptom-led detection of progression, visit-driven recording) all make adverse-event and dose features look better in registry cross-validation than they will be in the trial. Registry cross-validation cannot be used to justify adding them to the trial model, which matches the rule in file 07 to decide such features by reasoning.

### Gaps
- No published quantification of how much an adverse-event feature's predictive value drops between a loosely scanned and a tightly scanned cohort.
- I did not find work on informed presence in prediction models specifically (as opposed to effect estimation).

---

## Summary table

Gains are my judgement from the evidence above, stated as the likely change in within-study C-index when the feature is added to a model that already holds the baseline and early clinical features. For scale: file 07 puts the noise of a paired comparison at about 0.010 on the private trial half and about 0.004 in registry cross-validation, so most trial-half entries below are not measurable.

| Feature or encoding | Evidence strength | Direction | Safe across registry and trial? | Honest expected gain: trial half / registry half |
|---|---|---|---|---|
| Any serious adverse event by day 99 (yes/no, or capped at 0, 1, 2+) | Low to medium. Indirect: early unplanned admission OS aHR 1.25 in trial patients with other cancers; nothing for PFS on this drug class | Worse | **Mostly yes.** Same regulatory definition; not under-recorded in the registry. Use the same coding in both, shrink the weight | 0 to +0.005 / +0.002 to +0.008 |
| Total graded-AE count, raw | Low | Unclear; likely worse in registry, neutral in trial | **No.** Scale differs 2 to 4 times for lab findings and the mix of events differs | Probably zero, risk of about -0.005 / 0 to +0.005 |
| Total graded-AE count, rank or top-quarter flag inside each study | Low; normalisation evidence is by analogy from genomics | Unclear in trial | Partly. Fixes scale, not the difference in what is counted. Keep out of the trial model unless both label-free checks in question 5 pass | Probably zero / 0 to +0.005 |
| Graded-AE counts per masked category, ranked inside each study | Very low; too many columns for about 1,150 patients | Unknown | No for the trial model as learned from the registry | Probably zero, some downside / 0 to +0.005 |
| Any graded AE (yes/no) | Low | None | Harmless, but nearly constant in a trial | Zero / about zero |
| AE count divided by number of visits | Very low | Unclear | No. Changes nothing in the trial and removes real signal in the registry | Zero / zero or slightly negative |
| Dose action = reduced by day 99 | Medium. Routine care 12-week landmark aHR 1.34 to 1.38; trials null (0.90 to 1.04) | Worse in routine care; neutral in trials | **No.** The meaning differs (frailty vs protocol rule). Keep for the registry model, weight zero in the trial model | Zero / +0.002 to +0.008 |
| Dose action = interrupted | Low to medium. One landmark estimate, null (HR 1.13, 0.87 to 1.48) | Neutral | No use in the trial: about 70% of trial patients share it | Zero / 0 to +0.003 |
| Dose action = permanently withdrawn by day 99, direction set by hand | Low for direct evidence; the mechanism (loss of a drug with HR about 0.55 to 0.59) is strong | Worse (prior) | Only with a hand-set sign. The registry may teach the wrong sign because it censors at the end of first-line therapy. Optional bet, about 65 to 75% sure of direction | -0.005 to +0.010 / about zero |
| Dose-action column as a category, learned on registry and applied to trial | Medium that it fails | Mixed | **No.** The team's current exclusion is right for the trial | Zero or negative / positive (already usable) |
| Concomitant-medicine count, rank inside each study | Low. 22 vs 17 months, p = 0.068, unadjusted | Slightly worse | Partly, as a rank only; overlaps with age and ECOG | 0 to +0.002 / 0 to +0.003 |
| Medical-history count, rank inside each study | Low. Charlson 3+ vs 0: 21.5 vs 32.8 months, p = 0.061, unadjusted | Slightly worse | Partly, as a rank only | 0 to +0.002 / 0 to +0.003 |
| Named medicine classes (acid blockers, opioids, steroids, bone drugs) | Low and conflicting; no PFS data for most | - | Not available: categories are masked and must not be decoded | Not applicable |
| Early neutropenia as a sign of benefit | Medium that it is null or slightly unfavourable | None | Cannot be isolated (no labs, masked categories); would not help | Zero / zero |
| Specific events: thromboembolism, liver toxicity, infection | Low. Thromboembolism PFS HR 1.40 (0.83 to 2.38), median onset day 314 | Worse, if anything | Cannot be isolated; too rare before day 99 | Zero / zero |

**Overall.** Adding back the best-supported pieces (serious-event flag, plus the optional withdrawn flag) is worth perhaps 0 to +0.005 on the trial half, with a small chance of a small loss. The rest of the block is correctly left out of the trial model. For the registry half these features can simply be tested in cross-validation, where a gain of up to about +0.01 for the whole block is plausible.

**Confidence.** High that dose-reduction "benefit" is a timing artefact and that recording differs 2 to 4 times for lab findings. Medium-high that the total graded count means different things in the two studies. Medium that a serious-event flag transfers. Low to medium on the withdrawn flag. Every gain figure is judgement, not measurement.
