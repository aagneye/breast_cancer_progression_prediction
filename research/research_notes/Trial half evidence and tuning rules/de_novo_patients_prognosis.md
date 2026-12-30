# De novo metastatic HR+/HER2- breast cancer on first-line CDK4/6 inhibitor: what predicts progression-free survival

Written 30 Dec 2026. This file goes beyond `research/literature/02_prognostic_factors.md` and `03_early_on_treatment_signals.md`. Numbers already in those files are repeated only when needed for a comparison, and are marked "(file 02)" or "(file 03)".

**Tags.** **[P]** = published number. **[C]** = my calculation. **[A]** = my assumption.
**How deeply each source was read.** (ft) = full-text passages or tables read. (sum) = full text read through an automated page summary. (abs) = abstract only. (snip) = search snippet only, not verified.
**Terms.** PFS = time to progression or death. HR = hazard ratio; above 1 means earlier progression. CI = 95% confidence interval unless stated. De novo = metastatic at first diagnosis. TFI = gap between end of adjuvant therapy and relapse. C-index = share of patient pairs ranked correctly. Landmark = follow-up starts at a fixed day among patients still event-free.
**Standing cautions.** Site identities are masked in our data. All site-specific numbers below (liver, bone-only, visceral) are literature facts only and must not be mapped to any column. RIBANNA may be our training registry, so its figures are context, not independent evidence.

---

## 1. Prognostic factors inside de novo disease on first-line CDK4/6 inhibitors, and what changes compared with recurrent disease

### Takeaway
No trial and no large registry has published a multivariable PFS model fitted inside the de novo subgroup. Four small de novo cohorts (106 to 181 patients) point to tumour burden, fitness and age. The factors that rank recurrent patients (TFI, prior endocrine exposure) do not exist in de novo patients, and the remaining published drivers are mostly things we do not have (site identity, Ki-67, receptor levels, blood tests).

### Cited Findings

**De novo against other patients (context).**

| Source | Read | n de novo | Result | Link |
|---|---|---|---|---|
| MONALEESA-2, de novo subgroup | ft | 227 (34%) | Ribociclib + letrozole: median PFS not reached vs 16.4 months on letrozole alone; HR 0.45 (0.27-0.75); 12-month PFS 82% vs 66% **[P]** | [PMC5847028](https://pmc.ncbi.nlm.nih.gov/articles/PMC5847028/) |
| PALOMA-2 subgroups | ft | 248 (37%) | Palbociclib arm median PFS: de novo 27.9 months; late relapse (disease-free interval >12 months) 30.3; early relapse (≤12 months) 16.6; all patients 27.6. Placebo arm: de novo 22.0; late relapse 13.8 **[P]** | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| MONARCH 2/3 pooled | file 02 | - | De novo not an independent factor (p = 0.93) **[P]** | [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/) |
| ESME, France | ft | about 36% of 4,283 **[C]** | De novo vs all recurrent: HR 0.81 (0.75-0.87); 6-month landmark 0.86 (0.79-0.94). De novo defined as metastasis-free interval under 6 months **[P]** | [PMC12933627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/) |
| US single institution, 2011-2017 | abs | 232 de novo, 612 recurrent | HR+/HER2-, first-line PFS 25.5 vs 11.6 months (de novo vs recurrent, n = 390) **[P]** | [doi](https://doi.org/10.1007/s10549-022-06700-6) |
| Nottingham, UK | ft | 43% of 227 | 47.1 vs 20.3 months (de novo vs recurrent) **[P]** | [PMC10647609](https://pmc.ncbi.nlm.nih.gov/articles/PMC10647609/) |

- In trials, de novo patients on a CDK4/6 inhibitor do about as well as late-relapse patients, not better (PALOMA-2 row). — [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/)
- Baseline profile of de novo trial patients (MONALEESA-2, ribociclib arm / placebo arm): ECOG 0 in 66% / 54%; one metastatic site 29% / 32%, two sites 32% / 34%, three or more 38% / 35%; stage III at entry 1% / 1%. **[P]** — [PMC5847028](https://pmc.ncbi.nlm.nih.gov/articles/PMC5847028/)
- In ESME (routine care, all first-line patients) the site-count split was 1 site 56%, 2 sites 24%, three or more 21% (**[C]** from the published group counts). So trial de novo patients carry more recorded sites than a routine-care cohort. — [PMC12933627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/)

**Hazard ratios measured inside de novo cohorts (all PFS, all routine care).**

| Factor | Contrast | Univariable HR (CI) | Adjusted HR (CI) | Cohort |
|---|---|---|---|---|
| ECOG | 1-2 vs 0 | 1.91 (1.15-3.18) | 1.36 (0.77-2.40) | A |
| ECOG | ≥2 vs 0-1 | 1.73 (1.07-2.80) | 1.13 (0.65-1.96) | B |
| Age | per year | 1.02 (1.00-1.03) | 1.01 (0.99-1.03) | A |
| Age | per 5 years | 1.32 (1.09-1.60) | 1.27 (1.03-1.56) | B |
| Age | >55 vs <45 | 1.46 (0.68-3.13) | not in model | C |
| Menopause | post vs pre | 1.11 (0.67-1.84) | not in model | A |
| Number of metastatic sites | per extra site | 1.20 (0.94-1.52) | 1.05 (0.80-1.40) | B |
| Number of bone lesions | ≥2 vs 0-1 | 2.52 (1.41-4.50) | 2.46 (1.36-4.44) | A |
| Primary tumour size | T4 vs T0-T3 | 1.00 (0.43-2.34) | not in model | A |
| Nodal stage | N2-3 vs N0-1 | 1.26 (0.76-2.09) | not in model | A |
| Heart pump function (LVEF) | per +5 points | 0.77 (0.66-0.90) | 0.89 (0.73-1.09) | B |
| Surgery of the primary after response | yes vs no, time-dependent | 0.45 (0.27-0.75) | 0.50 (0.29-0.87) | A |
| Liver metastasis (literature only) | yes vs no | 3.24 (1.71-6.13) | 2.45 (1.25-4.81) | A |

All values **[P]**.
- Cohort A: Turkish Oncology Group, 158 de novo patients who had responded to ribociclib (80%) or palbociclib plus an aromatase inhibitor. Time zero is the first documented response, not treatment start. 61 PFS events. (sum) — [J Clin Med 2026;15:9526](https://www.mdpi.com/2077-0383/15/23/9526)
- Cohort B: Turkish Oncology Group, 181 de novo patients aged 70 or older; 136 had a CDK4/6 inhibitor plus aromatase inhibitor. The Cox model includes all 181, with treatment as a covariate. Median PFS on the combination 43.6 months. Dose reduction in 30.9%. (sum) — [J Clin Med 2026;15:8979](https://www.mdpi.com/2077-0383/15/22/8979)
- Cohort C: Korean single centre, 106 de novo patients on a CDK4/6 inhibitor. Independent predictors were a blood tumour marker (CA15-3), Ki-67 and PET scan uptake, none of which we have. Age and histological type were not significant. (ft) — [PMC12275393](https://pmc.ncbi.nlm.nih.gov/articles/PMC12275393/)
- In a randomised de novo trial (JCOG1017, all subtypes, 569 treated), being postmenopausal raised the odds of having no progression after the first 3 months of systemic therapy (odds ratio 1.67, p = 0.024), as did progesterone-receptor-positive disease (odds ratio 2.39). **[P]** Preprint. (abs) — [Research Square](https://doi.org/10.21203/rs.3.rs-7776614/v1)
- Among 326 de novo patients (all subtypes), 40.8% had their first progression only at sites that were already present (breast or existing metastases). For HR+/HER2- disease the 5-year cumulative incidence of such progression was 45.4%. **[P]** (abs) — [doi](https://doi.org/10.1007/s10549-026-07933-5)
- A two-centre Italian machine-learning model of first-line patients (45.5% de novo) ranked liver metastasis, Ki-67, primary endocrine resistance and progesterone receptor highest. "Synchronous vs metachronous" was an input but was not among the top features. **[P]** (ft) — [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/)

### Inferences
What changes between recurrent and de novo patients (my reading; no paper tests these as interactions):

| Factor | Mixed or recurrent cohorts | Inside de novo | Direction of change | Confidence |
|---|---|---|---|---|
| TFI, prior endocrine exposure, prior lines | Strongest factors (file 02) | Absent by definition | Lost | High |
| Age | Neutral or protective: ESME 0.98; PALMARES-2 over 75, 0.77 (file 02) | Leans harmful: 1.01-1.02 per year; 1.27 per 5 years in the over-70s | **Gains strength and may flip sign** | Low |
| ECOG | 1.4-1.9 (file 02) | 1.9 alone, about 1.1-1.4 after adjustment | About the same, wide CIs | Low |
| Number of sites | ≥3 vs <3: 1.32 (ESME) | 1.05-1.20 per site, not significant; lesion count inside one organ was strong (2.46) | Same direction; burden *within* a site matters and we cannot see it | Low |
| Surgery / radiotherapy history | Mostly a marker of earlier early-stage disease | A marker of low burden and fitness (surgery) or of symptoms (palliative radiotherapy) | **Meaning changes** | Medium |
| Grade, menopause | 1.31; about 1.05 | No de novo-specific PFS HR for grade; menopause 1.11 (0.67-1.84) | Assume unchanged | Low |

- Why age may flip **[A]**: in a mixed cohort, older patients are more often late relapsers with indolent disease, which makes age look protective. Inside de novo that link is gone, and age reflects frailty and lower dose intensity. This suggests fitting an age × de novo term rather than one age effect.
- A search result quotes "de novo, HR 1.25 for poorer PFS" from a 506-patient cohort. I checked it: that is PFS on the *next* treatment after CDK4/6 failure, not first-line PFS. Do not use it. — [JAMA Netw Open 2025](https://doi.org/10.1001/jamanetworkopen.2024.61067)

### Gaps
- No within-de-novo prognostic HRs found for MONALEESA-3, MONALEESA-7 or MONARCH 3. The pooled MONALEESA de novo PFS hazard ratio was not found either; only the pooled overall-survival value in file 02 (0.72, 0.51-1.01).
- The FDA pooled analysis (Gao 2020) has a de novo row in its PFS forest plot. I could not open it.
- No study reports a C-index inside the de novo subgroup.
- No de novo-specific PFS HR for histological grade on a CDK4/6 inhibitor.

---

## 2. Surgery of the primary tumour and radiotherapy in de novo disease, and how to read a "surgery before treatment start" record

### Takeaway
Randomised trials show that removing the primary does not prolong survival or delay distant progression, but it more than halves local progression. Registry studies show a large apparent benefit (HR 0.6-0.65), which is mostly selection of younger patients with fewer sites. For ranking, a surgery record in a de novo patient is therefore a real but modest *marker* of better outcome, and surgery that left residual disease behind looks like no surgery at all.

### Cited Findings

**Randomised evidence (overall survival unless stated).**

| Trial | n randomised | Surgery timing | HR, surgery vs none (CI) | Link |
|---|---|---|---|---|
| Cochrane review, 5 trials | 1,368 | mixed | 0.89 (0.75-1.05); luminal tumours 0.82 (0.69-0.96); **local progression 0.43 (0.32-0.58)**; **distant PFS 1.19 (0.86-1.66)** | [Cochrane 2025](https://doi.org/10.1002/14651858.CD011276.pub3) (abs) |
| EA2108 (USA) | 256 | after initial systemic therapy | 1.11 (90% CI 0.82-1.52); 3-year locoregional progression 16.3% vs 39.8% | [JCO 2022](https://doi.org/10.1200/JCO.21.02006) (abs) |
| JCOG1017 (Japan) | 407 | after 3 months without progression | 0.86 (90% CI 0.69-1.07); local relapse 0.42 (0.33-0.53) | [PMC12405516](https://pmc.ncbi.nlm.nih.gov/articles/PMC12405516/) (abs) |
| Tata Memorial (India) | 350 | after response to chemotherapy | 1.04 (0.81-1.34) | [Lancet Oncol 2015](https://doi.org/10.1016/S1470-2045(15)00135-7) (abs) |
| MF07-01 (Türkiye), 10 years | 278 (265 analysed) | **before systemic therapy** | 0.71 (0.59-0.86); median 46 vs 35 months | [J Am Coll Surg 2021](https://doi.org/10.1016/j.jamcollsurg.2021.08.686) (abs) |
| MF07-01, hormone-receptor-positive subgroup, unplanned | - | before systemic therapy | 0.64 (0.46-0.91) | [PubMed 29777404](https://pubmed.ncbi.nlm.nih.gov/29777404/) (snip) |

All **[P]**. The Cochrane abstract says two of its five trials enrolled untreated patients and operated first; the other three operated only on responders. Surgery first is the design that matches our "surgery before treatment start" field. MF07-01 is one of the two and is the only positive trial. The other is, as far as I know, the small Austrian ABCSG-28 trial, which showed no benefit; I did not retrieve its numbers, so treat that as unverified.

**Observational evidence.**

| Study | n | Result | Link |
|---|---|---|---|
| ESME, France, de novo 2008-2014 | 4,276 | Local treatment (surgery, radiotherapy or both) in 40%. 1-year landmark, adjusted: death HR 0.65 (0.55-0.76). HR+/HER2-: median survival 61.6 vs 45.9 months. Treated patients were younger and more often had one site or bone-only disease **[P]** | [Ann Surg Oncol 2019](https://doi.org/10.1245/s10434-018-6831-9) (abs) |
| Meta-analysis, 20 studies | - | All designs 0.62 (0.52-0.75); randomised only 0.91 (0.67-1.25); hormone-receptor-positive 0.78 (0.58-1.04); **radiotherapy only 1.51 (0.87-2.63)**, few and inconsistent studies **[P]** | [PMC13322112](https://pmc.ncbi.nlm.nih.gov/articles/PMC13322112/) (abs) |
| SEER, USA, 2010-2019 | - | Breast-cancer death vs no surgery: surgery first then systemic therapy 0.74 (0.69-0.79); systemic therapy first then surgery 0.62 (0.56-0.67) **[P]** | [PMC9436631](https://pmc.ncbi.nlm.nih.gov/articles/PMC9436631/) (abs) |
| US National Cancer Data Base, 1990-1993 | 16,023 | Resection with clear margins vs no surgery: 0.61 (0.58-0.65). 3-year survival 35% with clear margins vs 26% with involved margins **[P]** | [Surgery 2002](https://doi.org/10.1067/msy.2002.127544) (abs) |
| Geneva registry | 300 | Clear margins vs no surgery: 0.6 (0.4-1.0). **Involved margins: no different from no surgery** **[P]** | [JCO 2006](https://doi.org/10.1200/JCO.2005.04.2226) (abs) |

**CDK4/6-inhibitor era.**
- Cohort A above: surgery after response, modelled as time-dependent, PFS HR 0.50 (0.29-0.87); 180-day landmark 0.54 (0.31-0.95); after adjusting for time to response 0.61 (0.35-1.06). Operated patients had fewer liver metastases (7.6% vs 20.0%). All unoperated patients came from one centre. The authors call the result hypothesis-generating. **[P]** — [J Clin Med 2026;15:9526](https://www.mdpi.com/2077-0383/15/23/9526)
- Jilin, China, preprint: 123 de novo HR+/HER2- patients, 27.6% operated. Median PFS 29.5 vs 19.7 months (p = 0.059). Patients with one involved organ were more likely to be operated. Among those on a CDK4/6 inhibitor, surgery had no significant effect. **[P]** (abs) — [Research Square](https://doi.org/10.21203/rs.3.rs-3475910/v1)
- 27 de novo patients given locoregional radiotherapy together with a CDK4/6 inhibitor: 1- and 3-year PFS 61.4% and 53.7%. No comparison group. **[P]** (abs) — [PubMed 37381597](https://pubmed.ncbi.nlm.nih.gov/37381597/)
- In cohort A, radiotherapy was given only to relieve symptoms at metastatic sites. — [J Clin Med 2026;15:9526](https://www.mdpi.com/2077-0383/15/23/9526)

### Inferences
- **How to read "surgery before treatment start" in a de novo patient.** Three things are mixed together: (1) selection of younger, fitter patients with one site; (2) patients first thought to have early-stage disease, operated, then found metastatic on staging, which means low burden; (3) a true mechanical effect on PFS, because local progression counts as progression and surgery removes that site (local progression HR 0.43; about 4 in 10 first progressions occur only at pre-existing sites). The effect on *distant* progression is nil (1.19, 0.86-1.66).
- **Central value for our model [A]:** PFS HR about 0.80 for surgery before start vs none, inside de novo, after age, ECOG and site count are in the model. Plausible range 0.65-0.95. The unadjusted value in our data should be nearer 0.6-0.7 if the literature holds.
- **Residual disease [A], based on the two margin studies:** surgery with no residual disease about 0.70; surgery with residual disease about 1.0, the same as no surgery. Build three levels (none / clean / residual), not one flag. The margin studies are old and measure survival, not PFS.
- **Radiotherapy.** Use the documented *setting* field. Curative-intent or adjuvant radiotherapy in a de novo patient is part of local treatment and should behave like surgery. Palliative radiotherapy before treatment start marks symptomatic disease. **[A]** Central HR about 1.15-1.25 for palliative radiotherapy; the only pooled number (1.51, 0.87-2.63) is for survival, not significant, and heterogeneous.
- In recurrent patients the same surgery and radiotherapy columns mean "had early-stage disease" (file 02). So these features need a de novo interaction; one shared coefficient will blur both meanings.
- In a trial, surgery shortly before enrolment is probably rarer than in routine care **[A]**; I found no figure.

### Gaps
- No PFS hazard ratio for upfront surgery of the primary in patients who then start a CDK4/6 inhibitor. The only CDK4/6-era numbers are for surgery *after* response.
- No PFS data for palliative radiotherapy given before a CDK4/6 inhibitor.
- No modern data on residual disease after surgery in de novo disease.
- The E2108 HR+/HER2- subgroup value (0.94) was seen only in a news snippet.

---

## 3. Time from diagnosis to treatment start in de novo disease

### Takeaway
I found no study of this interval in patients starting a CDK4/6 inhibitor. Older general studies suggest that a delay of more than 12 weeks is linked to worse survival when the clock starts at treatment, but the evidence is weak and confounded in both directions.

### Cited Findings
- 553 metastatic patients, one US practice, 1999-2008: delay over 12 weeks vs 4-12 weeks, death HR 1.76 (0.99-3.13) measured from first treatment; 12-24 weeks vs 4-12 weeks, 2.39 (1.19-4.77). Measured from the metastatic diagnosis, the delay was not associated with survival. **[P]** (abs) — [Breast Cancer Res Treat 2011](https://doi.org/10.1007/s10549-011-1662-4)
- Taiwan, 49,426 breast cancer patients: diagnosis-to-treatment intervals of 31-60, 61-90 and over 90 days did not differ from 30 days or less overall. In stage IV patients aged 65 or older, 61-90 days gave HR 7.14 (1.28-39.82) and 91 days or more 34.78 (3.08-393.32). These CIs are so wide that the groups must be tiny. **[P]** (abs) — [PMC9640724](https://pmc.ncbi.nlm.nih.gov/articles/PMC9640724/)
- US electronic records, 27,459 metastatic patients: median time to first treatment 31 days in the most privileged areas and 38 days in the least. **[P]** (abs) — [Breast Cancer Res Treat 2024](https://doi.org/10.1007/s10549-024-07319-5)
- Definitions vary. ESME counts a metastasis-free interval under 6 months as de novo. MONALEESA-2 allowed up to 14 days of letrozole or anastrozole before enrolment. RIBANNA allowed first-line treatment to start up to 28 days before consent. **[P]** — [PMC12933627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/); [PMC5847028](https://pmc.ncbi.nlm.nih.gov/articles/PMC5847028/); [PMC13139987](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- Starting the CDK4/6 inhibitor only in second line gave shorter PFS from its start (14.0 vs 27.0 months, n = 403), with no difference in survival after adjustment (1.17, 0.77-1.77). **[P]** This is the prior-line effect already in file 02, not a delay effect. (abs) — [PMC13604334](https://pmc.ncbi.nlm.nih.gov/articles/PMC13604334/)
- In cohort A, each extra month from treatment start to first response went with *lower* later progression risk (HR 0.89 per month). Slow responders had indolent disease. **[P]** — [J Clin Med 2026;15:9526](https://www.mdpi.com/2077-0383/15/23/9526)

### Inferences
- Typical interval **[A]**: about 3 to 8 weeks. A de novo patient with no recorded systemic therapy and an interval over about 12 weeks is unusual. Likely reasons: local treatment first (surgery or radiotherapy), a slow work-up, a watch-and-wait period in indolent disease, or untreated early-stage disease that was later re-staged. These push in opposite directions.
- Do not force a direction. Let the model learn a non-linear shape, for example bins under 30, 30-90, 91-180 and over 180 days, inside de novo only. Cross it with the surgery flag, since surgery first explains many long intervals.
- Expected size **[A]**: HR between 0.85 and 1.25 for the longest bin. Gain in C-index close to zero unless the data show a clear pattern.

### Gaps
- No CDK4/6-specific evidence. No evidence on endocrine monotherapy before adding a CDK4/6 inhibitor in de novo patients (the brief says our de novo patients have no earlier drug therapy, so this may not apply).

---

## 4. Markers of tumour burden and host fitness that we can compute

### Takeaway
Number of sites and ECOG remain the two computable markers with consistent support. New evidence gives a small protective effect of higher BMI in routine care, and nothing usable for heart rate, blood pressure or QTc. Counts of medical-history entries and co-medications predict dose reduction better than they predict progression.

### Cited Findings

| Marker | Evidence (PFS unless stated) | Setting | Link |
|---|---|---|---|
| Number of sites | ≥3 vs <3: 1.32 (1.20-1.46); 6-month landmark 1.38 (1.22-1.55) **[P]** (file 02) | Routine, n = 4,283 | [PMC12933627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/) |
| Number of sites, de novo aged 70+ | per site 1.20 (0.94-1.52); adjusted 1.05 (0.80-1.40) **[P]** | Routine, n = 181 | [J Clin Med 15:8979](https://www.mdpi.com/2077-0383/15/22/8979) |
| Number of sites | Significant predictor of time to next treatment in first line; no HR in abstract **[P]** (abs) | Routine, Italy | [PMC12836557](https://pmc.ncbi.nlm.nih.gov/articles/PMC12836557/) |
| Single site | Independent for PFS; no effect of ECOG 2 vs 0-1 or menopause; no HR in abstract **[P]** (abs) | Routine, first-line palbociclib | [PMC10473893](https://pmc.ncbi.nlm.nih.gov/articles/PMC10473893/) |
| ECOG | >1 vs 0-1: 2.43 (1.51-3.90), univariable; only about 6% had ECOG >1. The table's reference row is poorly labelled; direction taken from the text **[P]** (ft) | Routine, n = 392, mixed lines | [PMC11674770](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/) |
| BMI | ≥30 vs <30: 0.68 (0.47-0.99); medians 46.5 vs 23.8 months **[P]** (abs) | Routine, first line, n = 332 | [PMC13482817](https://pmc.ncbi.nlm.nih.gov/articles/PMC13482817/) |
| BMI | ≥25 vs <25: 0.86 (0.62-1.20). All patients had tolerated 3 months of palbociclib, so this is close to our landmark **[P]** (abs) | Routine, n = 326 | [PMC13162621](https://pmc.ncbi.nlm.nih.gov/articles/PMC13162621/) |
| BMI | <24 vs ≥24, first line: median PFS 25 vs 33 months, p = 0.49; survival better with higher BMI, p = 0.047 **[P]** (abs) | Routine, n = 212 | [PMC12683747](https://pmc.ncbi.nlm.nih.gov/articles/PMC12683747/) |
| BMI | ≥25 vs <25: 1.03 (0.83-1.27) **[P]** (file 03) | Trials (MONARCH 2/3) | [PMC8023855](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023855/) |
| Low muscle mass on CT (not computable by us) | 3.22 (1.86-5.59), n = 94; 2.37 (1.12-4.99); in a third cohort 21.5 vs 27.1 months. BMI was not prognostic in the same cohorts **[P]** (abs) | Routine | [PMC13751461](https://pmc.ncbi.nlm.nih.gov/articles/PMC13751461/); [PMC13207476](https://pmc.ncbi.nlm.nih.gov/articles/PMC13207476/); [PMC12941785](https://pmc.ncbi.nlm.nih.gov/articles/PMC12941785/) |
| Comorbidity | Any vs none: 1.11 (0.86-1.45) **[P]** (ft) | Routine, n = 392 | [PMC11674770](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/) |
| Comorbidity index ≥1, age ≥65 | Predict dose reduction within 6 months (35% reduced). With full starting dose, median PFS was 29.3 months in older or comorbid patients vs 24.5 in young patients without comorbidity **[P]** (abs) | Routine, German OPAL registry, n = 618 | [PMC13139999](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139999/) |
| Altered geriatric screening score (G8 ≤14) | Independent factor for stopping palbociclib; median PFS 30.4 months in women 70+ **[P]** (abs) | Routine, France, n = 382 | [PMC13487388](https://pmc.ncbi.nlm.nih.gov/articles/PMC13487388/) |
| Heart pump function | Per +5 points: 0.77 (0.66-0.90) alone; 0.89 (0.73-1.09) adjusted **[P]** | Routine, de novo 70+ | [J Clin Med 15:8979](https://www.mdpi.com/2077-0383/15/22/8979) |
| QTc as exposure marker | Pooled ribociclib trials: no apparent relation between drug exposure and PFS or survival; QT prolongation and neutropenia do rise with exposure **[P]** (abs) | Trials | [J Clin Pharmacol 2023](https://doi.org/10.1002/jcph.2310) |
| Ethnicity | Black vs White patients: shorter survival (34.1 vs 42.1 months) and less first-line CDK4/6 use; no PFS HR **[P]** (abs) | Routine, USA | [PMC12996327](https://pmc.ncbi.nlm.nih.gov/articles/PMC12996327/) |
| Menopause | Conditional PFS similar in pre- and postmenopausal women **[P]** (ft; RIBANNA, context only) | Routine | [PMC12146538](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/) |

### Inferences
- **BMI.** File 02 set BMI to about zero. The newer routine-care studies all lean the same way: higher BMI, longer PFS. My central value **[C]** is HR about 0.93 per +5 kg/m² (range 0.85-1.00), a little stronger than the file 02 prior of 0.96. The trial value is null, so use the weaker value for trial rows.
- BMI is a poor stand-in for muscle mass, which has the larger effect. Low baseline weight with further early weight loss is the closest we can get **[A]**.
- **Comorbidity and co-medication counts.** They predict tolerance (dose cuts, stopping) more than progression. Older and comorbid patients did not have shorter PFS in OPAL. Expect an HR near 1.1 at most for the highest quarter.
- **Heart rate and blood pressure.** I searched specifically for PFS evidence on CDK4/6 inhibitors and found none. The LVEF result in elderly de novo patients suggests cardiac fitness matters in that group. Resting heart rate is at best a weak proxy **[A]**.
- **QTc.** It tracks drug exposure, and exposure shows no PFS link. Expect zero.
- **Ethnicity.** A German registry will have very little variation. Expect zero.

### Gaps
- No PFS HR on a CDK4/6 inhibitor for heart rate, blood pressure, or any ECG interval.
- No PFS HR for a simple count of medical-history entries or co-medications.
- No data on underweight (BMI under 18.5 or 20) specifically.

---

## 5. Early on-treatment signals in the first 3 months, first-line patients

### Takeaway
The one new, well-designed result is a 12-week landmark study in routine first-line care: a dose reduction in the first 12 weeks goes with *worse* outcome (HR about 1.3-1.4), while the same data analysed naively make dose reduction look strongly protective (0.53). In trials the 3-month landmark is neutral. For early change in ECOG, weight or questionnaires I again found no first-line landmark hazard ratio.

### Cited Findings

| Study | Design | Result | Link |
|---|---|---|---|
| Capital Region of Denmark | 546 first-line patients, **12-week landmark**; 35% had a dose reduction by week 12. Adjusted for ECOG, visceral disease, de novo status, age, comorbidity index, BMI, LDH, endocrine partner, drug | Death: crude 1.61 (1.22-2.13), adjusted **1.38 (1.01-1.89)**. Stopping treatment: adjusted **1.34 (1.04-1.73)**; treatment duration 18.0 vs 26.9 months. Chemotherapy-free survival 1.31 (0.98-1.74). 6- and 9-month landmarks: 1.28 (0.89-1.84) and 1.18 (0.80-1.76). **Naive analysis of the same data: 0.53 (0.40-0.70)** **[P]** (ft) | [PMC11523986](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523986/) |
| Ankara, Türkiye | 392 patients, mixed lines; reduction in first 3 months 16.8%, later 21.7%, never 61.5% | Median PFS 14.3 (early), 20.6 (never), 33.1 (late) months. Univariable HR vs late reduction: early 2.91 (1.91-4.43), never 1.73 (1.22-2.47) **[P]**. Early vs never is therefore about 1.7 **[C]**. The paper's multivariable column is internally inconsistent; I did not use it. Not a landmark design (ft) | [PMC11674770](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/) |
| MONALEESA-2 | 3-month landmark | Death 0.96 (0.68-1.36) **[P]** (file 03) | [report](https://www.cancernetwork.com/view/ribociclib-dose-reductions-maintain-comparable-outcomes-in-hr-her2-negative-advanced-breast-cancer) |
| Ribociclib trials pooled | Exposure-response | No relation between exposure and PFS; patients kept benefit after dose reduction **[P]** (abs) | [J Clin Pharmacol 2023](https://doi.org/10.1002/jcph.2310) |
| German OPAL registry | 618 first-line; reduced vs full *starting* dose, weighted | Young patients without comorbidity: median PFS 17.6 vs 24.5 months (reduced vs full). Older or comorbid: 30.1 vs 29.3 **[P]** (abs) | [PMC13139999](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139999/) |
| Kiel, Germany | 265 patients, naive | Dose reduction 33 vs 14 months PFS **[P]** (abs). Same bias as the Danish naive analysis | [PMC13690355](https://pmc.ncbi.nlm.nih.gov/articles/PMC13690355/) |
| RIBANNA (context only) | Naive, by dose intensity | Lowest dose intensity 40.9 months, full dose 28.6 months **[P]** (ft). Same bias | [PMC13139987](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/) |
| MD Anderson, congress abstract | Weight at 3, 6, 12 months | Weight and BMI *gain* went with longer time on the CDK4/6 inhibitor; by 12 months 16.4% had gained and 9.8% had lost weight **[P]** (snip; I could not open the abstract) | [ASCO 2025](https://ascopubs.org/doi/10.1200/JCO.2025.43.16_suppl.1058) |
| First-line palbociclib cohort (Breast J 2023) | First-cycle neutropenia | No difference in PFS by first-cycle neutropenia, its grade, or dose reduction **[P]** (abs) | [PMC10473893](https://pmc.ncbi.nlm.nih.gov/articles/PMC10473893/) |
| MONALEESA-2 de novo | Safety | Dose interruptions and reductions as frequent in de novo patients as in all patients; neutropenia the main reason (49%) **[P]** (ft) | [PMC5847028](https://pmc.ncbi.nlm.nih.gov/articles/PMC5847028/) |

### Inferences
- **This revises file 03 on dose reduction.** File 03 said "close to neutral". That holds for trials. In routine care, an early dose reduction marks an older, frailer patient (the Danish reduced group was older with worse ECOG) and carries an adjusted HR of about 1.3 for stopping treatment. Stopping treatment is not the same as progression, so for PFS I would use **1.20-1.25 in registry rows and 1.0 in trial rows [A]**.
- **A built-in audit.** If the dose-action column in our training data looks *protective*, the column almost certainly runs past day 99. A properly truncated column should look neutral to mildly harmful in registry patients. The same logic applies to the adverse-event counts.
- In fit young patients a lower dose may cost efficacy (OPAL), while in older patients it does not. So the dose-action effect may differ by age **[A]**; an age × dose-action term is worth one test.
- Early weight gain as a good sign is consistent with file 03's weight-loss feature, but rests on a snippet.

### Gaps
- No first-line landmark HR for early change in ECOG, early weight change, or early change in questionnaire scores. Three targeted searches found nothing beyond file 03.
- No PFS HR for the count of serious adverse events in the first 3 months.
- The Danish study reports death and treatment duration, not PFS.
- The Italian landmark study named in file 03 (Catalano 2025) was still not reachable.

---

## 6. Published C-index values for clinical-variable models in first-line CDK4/6 patients, and the realistic ceiling

### Takeaway
Models limited to variables like ours score 0.54-0.62. Models that reach 0.71-0.74 do so with site identity, Ki-67, receptor levels and endocrine resistance or treatment line. Adding up the published effects of everything we can compute for a de novo patient gives about 0.58-0.60, which is where our de novo score already sits.

### Cited Findings

| Model | Population | Inputs | C-index | Link |
|---|---|---|---|---|
| ECOG alone / best questionnaire scale alone | 1,284 trial patients, abemaciclib | One variable | 0.54 / 0.55 for PFS **[P]** (file 03) | [Oncologist 2021](https://doi.org/10.1002/onco.13806) |
| Random survival forest | Seven phase III CDK4/6 trials | Baseline clinical variables; grade ranked first, menopausal status second | **0.62** for PFS **[P]**, quoted second-hand in the paper below; I could not find the original | [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/) |
| Cox, documented clinical factors | 219, Costa Rica | Clinical only | 0.62, not validated **[P]** (file 02) | [PMC13773643](https://pmc.ncbi.nlm.nih.gov/articles/PMC13773643/) |
| Elastic-net Cox and gradient boosting | 459 first-line, Italy, 45.5% de novo | Age, menopause, endocrine resistance type, histology, ER, PR, HER2-low, Ki-67, **site identities**, de novo status. **No blood tests** | **0.74 (0.67-0.80)** in the 30% hold-out; 0.73-0.74 in cross-validation **[P]** (ft) | [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/) |
| Nomogram | 344, China, many lines | Liver and brain metastases, ECOG, ER, PR, Ki-67, line | 0.714 (0.640-0.787) **[P]** (snip; paper in file 02) | [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| Clinical plus inflammation score | 140 first-line, postmenopausal | Progesterone receptor, other clinical items and a blood-count inflammation index (full list cut off in the abstract) | 0.573; 0.570 after optimism correction (survival). Adding it to a simple clinical model did not improve fit (p = 0.143) **[P]** (abs) | [PMC13515390](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515390/) |
| Blood-test ratios | Two single-centre CDK4/6 cohorts | Neutrophil, LDH, albumin ratio; nutrition index | Area under curve 0.81 for 12-month PFS; 0.72 for 24-month PFS. Cut-offs chosen on the same data **[P]** (abs) | [PMC13911251](https://pmc.ncbi.nlm.nih.gov/articles/PMC13911251/); [PMC13840730](https://pmc.ncbi.nlm.nih.gov/articles/PMC13840730/) |
| Survival nomograms, de novo, all subtypes | SEER, USA | Age, grade, T and N stage, subtype, site identities, surgery, chemotherapy, radiotherapy | 0.688 (0.682-0.694) for overall survival; 0.707 (0.666-0.748) for cancer-specific survival in a small surgical subset **[P]** (abs) | [PMC10846327](https://pmc.ncbi.nlm.nih.gov/articles/PMC10846327/); [PMC10814717](https://pmc.ncbi.nlm.nih.gov/articles/PMC10814717/) |

- In the Italian model the top features were liver metastasis (coefficient 0.43), Ki-67 (0.24), primary endocrine resistance (0.22), bone, peritoneal and brain metastasis; bone-only disease was protective (-0.14). **[P]** — [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/)

### Inferences
- **No paper compares the same model with and without blood tests**, so the gap from laboratory values cannot be read off directly. The jump from about 0.62 to about 0.74 is explained by site identity, Ki-67, receptor levels and resistance class, not by blood tests.
- **The 0.74 does not apply to de novo patients.** More than half of that cohort was recurrent, and resistance class separates them. Inside de novo, that axis is flat.
- **Ceiling for de novo with our columns [C].** For a Cox score with standard deviation s on the log-hazard scale, C is roughly 0.5 + 0.28 × s (small-effect approximation, no censoring). Each yes/no factor adds p(1-p)(ln HR)² to s². Assumed prevalences **[A]** and central HRs from section 7:

| Factor | Prevalence [A] | HR | Adds to s² [C] |
|---|---|---|---|
| ECOG ≥1 | 0.40 | 1.35 | 0.022 |
| Three or more sites | 0.30 | 1.32 | 0.016 |
| Grade 3 | 0.26 | 1.28 | 0.012 |
| Early dose action (registry) | 0.30 | 1.25 | 0.010 |
| Surgery of primary before start | 0.12 | 0.80 | 0.005 |
| Age, per 10 years (SD 11.6 years) | - | 1.12 | 0.017 |
| Best questionnaire score (published C alone 0.55) | - | - | 0.031 |
| BMI ≥30 | 0.30 | 0.85 | 0.006 |
| **Total if independent** | | | **0.120, s = 0.35, C about 0.60** |

- These factors overlap (ECOG, questionnaires, age, dose action) and most published HRs are only partly adjusted, so the true figure is lower: **about 0.58-0.60 [C]**. The day-99 landmark shrinks baseline effects a little further.
- Reaching 0.65 needs s of about 0.53, more than double the variance above **[C]**. Liver metastasis alone (HR about 2.3 at 20% prevalence) would add 0.11. That is the scale of what the masked and missing variables hold.
- **Honest reading:** our de novo C of 0.58-0.61 is already at the level the literature supports for these columns. A realistic target is 0.60-0.62.

### Gaps
- The original report of the seven-trial random survival forest (C = 0.62) was not found.
- The Memorial Sloan Kettering clinical-only models report hazard ratios between good- and poor-risk groups of 1.95 (1.5-2.5) and 2.55 (2.0-3.2), quoted second-hand in [PMC12890713](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/). I found no C-index for them.
- No C-index published for any de novo-only model on a CDK4/6 inhibitor.

---

## 7. Ranked candidate predictors for de novo patients: direction, central hazard ratio, and where each has been seen

### Takeaway
Nothing here is a breakthrough. The three items most likely to add ranking inside de novo are an age effect that is allowed to differ from recurrent patients, a three-level surgery feature, and a dose-action effect that differs between registry and trial rows. Together I would expect about +0.005 to +0.02 in de novo C-index.

### Cited Findings
Each row draws on the sources cited in sections 1-5; the key link is repeated. "C alone" is **[C]** from 0.5 + 2p(1-p)(HR/(1+HR) - 0.5), with the assumed prevalence **[A]** shown. Central HRs are my judgement **[A]** unless a single published value is quoted.

| Rank | Predictor (documented column) | Direction | Central HR | Basis | Trials | Routine care | C alone | Likely already in our model? |
|---|---|---|---|---|---|---|---|---|
| 1 | ECOG, baseline and last value by day 99 | Higher = worse | 1.35 for ≥1 vs 0 (registry 1.2, trial 1.5) | File 02; de novo cohorts 1.36 and 1.13 adjusted ([link](https://www.mdpi.com/2077-0383/15/23/9526)) | Yes, stronger | Yes, weaker | 0.536 (p 0.40) | Yes |
| 2 | Questionnaire scores, last value | Better function = better | Published C alone 0.55 | [Oncologist 2021](https://doi.org/10.1002/onco.13806) | Yes | Not shown for PFS | 0.55 | Yes |
| 3 | Number of metastatic sites | More = worse | 1.32 for ≥3 vs <3; about 1.10 per site in de novo | [ESME](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/); [de novo 70+](https://www.mdpi.com/2077-0383/15/22/8979) | Weaker (survival 1.14) | Yes | 0.529 (p 0.30) | Yes |
| 4 | **Age, with a separate slope for de novo** | Older = worse inside de novo | 1.12 per 10 years (range 1.0-1.25) | 1.01-1.02 per year; 1.27 per 5 years over 70 ([link](https://www.mdpi.com/2077-0383/15/22/8979)) | No de novo data | Small cohorts only | 0.537 | Age yes; the interaction probably not |
| 5 | Histological grade 3 | Worse | 1.28 | [ESME](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/); grade ranked first in the seven-trial model | Yes | Yes | 0.524 (p 0.26) | Yes |
| 6 | **Dose action by day 99, by study type** | Registry: worse. Trial: neutral | Registry 1.20-1.25; trial 1.00 | [Danish landmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523986/) 1.34-1.38; MONALEESA-2 0.96 | Neutral | Harmful | 0.523 (p 0.30) | Feature yes; study-specific sign probably not |
| 7 | **Surgery of primary before start, three levels** | Clean surgery = better; residual disease = no better than none | 0.80 any surgery; 0.70 clean; 1.00 residual | [Cochrane](https://doi.org/10.1002/14651858.CD011276.pub3); [ESME](https://doi.org/10.1245/s10434-018-6831-9); [margins](https://doi.org/10.1200/JCO.2005.04.2226) | Survival neutral, local control 0.43 | 0.6-0.65 unadjusted for survival | 0.512 (p 0.12) | Flag maybe; de novo-specific levels probably not |
| 8 | Radiotherapy before start, by setting | Palliative = worse; curative-intent = like surgery | 1.20 palliative | Radiotherapy-only 1.51 (0.87-2.63), survival ([link](https://pmc.ncbi.nlm.nih.gov/articles/PMC13322112/)) | No data | Weak | 0.512 (p 0.15) | Flag maybe; setting split unknown |
| 9 | BMI at baseline | Higher = slightly better | 0.93 per +5 kg/m²; trial 1.00 | 0.68 for ≥30 ([link](https://pmc.ncbi.nlm.nih.gov/articles/PMC13482817/)); 0.86 for ≥25 ([link](https://pmc.ncbi.nlm.nih.gov/articles/PMC13162621/)); trial 1.03 | Null | Small protective | 0.517 (p 0.30, HR 0.85) | Yes |
| 10 | Weight change to day 99 | Loss = worse, gain = better | 1.25 for ≥5% loss | Snippet only ([ASCO 2025](https://ascopubs.org/doi/10.1200/JCO.2025.43.16_suppl.1058)); file 03 | Null at 6 months | One abstract | 0.508 (p 0.08) | Yes |
| 11 | Days from diagnosis to start, inside de novo | Unknown; allow a curve | 0.85-1.25 for the longest bin | >12 weeks, death 1.76 (0.99-3.13) ([link](https://doi.org/10.1007/s10549-011-1662-4)) | No data | Old, weak | about 0.51 | Raw value yes; de novo bins probably not |
| 12 | Counts of medical-history entries and co-medications | More = slightly worse | 1.10 top quarter vs rest | Any comorbidity 1.11 (0.86-1.45) ([link](https://pmc.ncbi.nlm.nih.gov/articles/PMC11674770/)) | No data | Weak | 0.509 (p 0.25) | Yes |
| 13 | Menopausal status | Post = marginally worse | 1.05-1.10 | 1.11 (0.67-1.84) in de novo ([link](https://www.mdpi.com/2077-0383/15/23/9526)) | Mixed | Null | about 0.505 | Yes |
| 14 | Resting heart rate | Higher = worse | 1.05 per 10 beats per minute | No PFS data; file 03 | No | No | about 0.51-0.52 | Unknown |
| 15 | Blood pressure, QTcF and other ECG intervals | None expected | 1.00 | No link between drug exposure and PFS ([link](https://doi.org/10.1002/jcph.2310)) | Null | No data | 0.50 | - |
| 16 | Ethnicity | None expected | 1.00 | File 02 | Null | No PFS data | 0.50 | - |

### Inferences
- **Rows worth building now:** 4, 6 and 7. They are the only ones where the literature says the effect inside de novo, or inside one study type, differs from what a pooled model would learn.
- **Suggested encoding.** Keep one model, and add de novo interaction terms rather than a separate de novo model; about 380 de novo patients is too few to refit everything. Candidates: age × de novo; site count × de novo; surgery level (none / clean / residual) inside de novo; radiotherapy setting inside de novo; binned days-since-diagnosis inside de novo; dose action × study type.
- **Shrink hard.** Every de novo-specific HR above comes from cohorts of 106-181 patients with wide CIs. Treat them as sign hints and weak priors with large standard deviations (0.15-0.25 on the log scale), not as fixed weights.
- **For the trial rows:** use the trial column of the table. ECOG stronger, dose action neutral, BMI null. Trial de novo patients have ECOG 0-1 only and more recorded sites than routine-care patients.
- **Expected total gain [A]:** +0.005 to +0.02 in de novo C-index, so about +0.002 to +0.007 overall given that de novo is a third of patients. Section 6 explains why more is unlikely.
- **What would help but is not available:** site identity, Ki-67, receptor levels, tumour markers, LDH and blood counts, muscle mass. All published models above 0.70 rely on these.

### Gaps
- Prevalences in the table are assumptions. Replace them with our own counts before using the "C alone" column.
- No source gives adjusted, de novo-specific PFS hazard ratios for rows 5 and 7-12.
- I did not check article licences beyond those returned by the search index: the two Turkish Oncology Group papers, the Nottingham and MONALEESA-2 de novo papers are CC BY; the Danish landmark, Italian model and ESME papers are CC BY-NC-ND. Only published numbers are used here.
