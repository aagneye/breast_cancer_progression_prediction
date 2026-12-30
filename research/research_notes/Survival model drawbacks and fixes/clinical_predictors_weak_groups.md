# Clinical predictors of PFS in the groups our model ranks worst (de novo, young, ECOG 1+, late progression)

Written 28 Dec 2026. Scope: only what is new or more specific than `research/literature/01`, `02` and `03` (subgroup-specific effects, early-versus-late differences, routine measurements). Numbers from those three files are repeated only where needed for comparison.

**Terms, once.** *PFS*: time until the cancer worsens or the patient dies. *HR*: hazard ratio, above 1 means earlier progression; *aHR* = adjusted for other factors. *CI*: 95% confidence interval. *De novo*: metastatic at first diagnosis. *TFI*: gap between end of adjuvant therapy and relapse. *Landmark analysis*: only patients still progression-free at a set time are followed from there (our task is one at day 99). *LTR*: long-term responder. *C*: C-index, share of patient pairs ranked correctly.

**How each source was read (tags used below).**
- **[FT]** full text obtained as XML from Europe PMC and read through an automated page reader. Forest plots, Kaplan-Meier figures and supplements were *not* visible, so many subgroup numbers that exist only in figures are missing.
- **[FT-direct]** text I extracted and read myself.
- **[ABS]** abstract only. **[NEWS]** news report or press release of a conference abstract. **[SNIP]** search-result snippet only (lowest trust).
- pmc.ncbi.nlm.nih.gov, PubMed, Springer, Thieme and two university repositories refused automated access. The ESME paper (PMC12933627) and the Annals of Oncology PALMARES-2 paper could not be reopened.

**Headline.** There is almost no published analysis of prognostic factors *inside* de novo patients, *inside* ECOG 1+ patients or *inside* young patients on a CDK4/6 inhibitor. What exists is (a) one 198-patient premenopausal cohort with a multivariable model, (b) within-arm numbers from MONALEESA-7 and MONALEESA-2, and (c) three analyses of who is still progression-free years later. The clearest new facts: grade looks much stronger in young patients; number of metastatic sites is the one routine factor that separates long-term responders; grade and age effects fade after about 2 years while short TFI persists; ribociclib blood level (and so QTc change) has no link to PFS in a 12-week landmark analysis; early progression is driven by tumour biology that we mostly cannot see, not by age, ECOG or de novo status.

---

## 1. De novo metastatic disease: which baseline factors separate good from poor PFS inside this group?

### Takeaway
No study was found that fits a prognostic model inside de novo patients on a CDK4/6 inhibitor. Indirect evidence says de novo patients behave like late-relapsing patients, and that the only routine factors left to rank them are grade, number of metastatic sites, ECOG and age; primary-tumour surgery has no proven causal benefit but may mark a low-burden patient.

### Cited Findings
**De novo versus recurrent (shows what de novo "is like")**
- MONALEESA-7, ribociclib arm, deaths (overall survival, not PFS): de novo 41/136 (30%), recurrent 100/199 (50%). By earlier adjuvant endocrine therapy: none 74/208 (36%); relapse within 12 months of its end 59/100 (59%); relapse more than 12 months after 8/25 (32%). So de novo ≈ late relapse, and both are far from early relapse. Rows were rebuilt from a text-extracted forest plot whose labels were shifted; I matched rows by checking that counts add to the arm total of 141/335 — [Lu 2022, Clin Cancer Res, FT-direct](https://escholarship.org/uc/item/6hf2w93b)
- Japan, 745 patients, first line: median real-world PFS 36.8 months de novo, 31.4 months TFI ≥12 months, 17.8 months TFI <12 months — [Breast Cancer 2025, ABS](https://pmc.ncbi.nlm.nih.gov/articles/PMC12174191/)
- Korea (KCSG BR21-15), 1,017 patients on palbociclib + letrozole: de novo 32.6 vs recurrent 25.2 months, HR 0.78, p = 0.005 (the "32.6" is read from a line with a spacing error) — [PMC12100939, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12100939/)
- Turkey, 198 premenopausal patients: 2-year PFS 60.9% de novo vs 49.9% recurrent, p = 0.020; de novo did not enter the multivariable model — [Doğan 2025, Medicina, FT](https://www.mdpi.com/1648-9144/61/1/154)
- Samsung, 305 patients on palbociclib + letrozole: de novo vs recurrent not associated with PFS, p = 0.161 — [PMC8566811, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC8566811/)
- MONARCH 3: de novo status not prognostic, p = 0.9266 — [Di Leo 2018, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/)
- Opposite direction: a Chinese cohort reports de novo aHR 1.50 for shorter PFS, and a Brazilian first-line cohort reports de novo linked to poorer PFS — [TBCR article, SNIP](https://tbcr.amegroups.org/article/view/111624/html); [Brazilian abstract, SNIP](https://www.thieme-connect.de/products/ejournals/html/10.1055/s-0045-1807779)
- Long-term responders (PFS >4 years) in MONALEESA-2/3/7: de novo 43% of responders vs 40% of non-responders, so de novo status does not mark long-term response — [Novartis release, SNIP](https://www.novartis.com/news/media-releases/1-4-metastatic-breast-cancer-patients-treated-novartis-kisqali-remain-progression-free-beyond-4-years.md)

**What de novo trial patients look like**
- MONALEESA-2 de novo subgroup, 227 patients (114 ribociclib): ECOG 0 66%, ECOG 1 34%; metastatic sites 1: 29%, 2: 32%, ≥3: 38%; bone-only 25%; visceral 46%. PFS at 12 months 82% (ribociclib) vs 66% (placebo); HR 0.45 (0.27-0.75). No within-de-novo breakdown by age, ECOG or sites is reported — [O'Shaughnessy 2018, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC5847028/)
- US routine care (Flatiron), palbociclib + aromatase inhibitor, 878 patients: de novo subgroup n = 359, median real-world PFS 22.2 months — [ESMO 2019 abstract 3536, SNIP](https://oncologypro.esmo.org/meeting-resources/esmo-congress-2019/palbociclib-plus-an-aromatase-inhibitor-as-first-line-therapy-for-metastatic-breast-cancer-in-us-clinical-practices-real-world-progression-free-su?page=4)

**Factors that should still work inside de novo (measured in whole cohorts, not inside de novo)**
- Number of sites: ≥3 vs <3 aHR 1.32 (1.20-1.46) at baseline and 1.38 (1.22-1.55) at a 6-month landmark, ESME, 4,283 patients — [PMC12933627, from file 02](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/)
- Number of sites: ≥3 metastases aHR 2.10 (1.35-3.28), 177 patients, letrozole or fulvestrant partner — [Maltoni 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10968497/)
- Single metastatic site: odds ratio 4.45 (1.38-12.91) for staying on treatment ≥10 months; multiple sites PFS HR 2.56 (1.14-5.76); 86 patients — [Freiburg 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11083990/)
- Time from metastatic diagnosis to CDK4/6 start <5 months: odds ratio 3.49 (1.15-10.56) for staying on treatment ≥4 months; same 86 patients, any line — [Freiburg 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11083990/)

**Primary-tumour surgery or radiotherapy in de novo disease**
- Randomised ECOG-ACRIN E2108 (not CDK4/6-specific): early local therapy did not improve survival, 3-year overall survival 68.4% vs 67.9%, HR 1.11 (90% CI 0.82-1.52) — [SNIP; best-matching link](https://pmc.ncbi.nlm.nih.gov/articles/PMC8937009)
- Meta-analysis: overall survival HR 0.90 (p = 0.40); locoregional PFS HR 0.23 — [Ann Surg Oncol 2021, SNIP](https://link.springer.com/article/10.1245/s10434-021-09650-3)
- Meta-analysis, hormone-receptor-positive subgroup (mostly retrospective): overall survival HR 0.77 (0.55-0.93) with surgery — [SNIP; best-matching link among the results](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11842408/)
- With a CDK4/6 inhibitor: only a 23-patient radiotherapy series out of 371 first-line patients, 2-year PFS 65.7% (40.5-82.3); source link not verified — SNIP from a search, candidates [BCRT 2024](https://link.springer.com/article/10.1007/s10549-024-07469-6) or [Pharmaceuticals 2024](https://www.mdpi.com/1424-8247/17/7/927/htm)
- A trial of locoregional treatment plus palbociclib in de novo stage IV disease is registered; no results seen — [NCT03870919](https://clinicaltrials.gov/study/NCT03870919)

### Inferences
- De novo is close to "late relapse" in risk, not a separate biology. The conflicting HRs (0.78 in Korea, 1.50 in China) are best explained by what the comparison group contains and by how advanced de novo disease is at detection in each country. Do not expect a de novo main effect to help; the problem is ranking *inside* the group.
- Inside de novo the documented signal left is: grade, count of metastasis-location flags, ECOG, age group, body size, baseline questionnaire scores. Published C for a model of this kind is about 0.62 (file 02), which is where our de novo score already sits (0.614). **This may be close to the ceiling for documented columns.**
- Scale check (formula from file 03, my arithmetic): "≥3 sites" at the MONALEESA-2 de novo prevalence of 38% with HR 1.35 gives C ≈ 0.535 used alone.
- Surgery before treatment start in a de novo patient is a *selection* marker (fit patient, limited disease), not a treatment effect. As a predictor I would expect HR about 0.8, taken from the observational 0.77 for survival; the randomised result (1.11) says the causal effect is nil, which does not matter for ranking.
- Radiotherapy before treatment start in a de novo patient is most likely palliative, which would point the other way (symptomatic disease). No HR found.
- The Freiburg "short time from metastatic diagnosis to start" result suggests the diagnosis-to-treatment gap carries a different meaning in de novo patients (delay, or something done first) than in recurrent patients (disease-free interval). It should get its own coding inside de novo.

### Gaps
- No within-de-novo multivariable analysis on any CDK4/6 inhibitor was found (searched MONALEESA, PALOMA, MONARCH, RIBANNA, Flatiron, ESME, PALMARES-2, Japanese and Korean registries).
- RIBANNA reports the de novo share (35.5%, 658 of 1,852) but no PFS for de novo patients in the main text — [Fasching 2026, FT, supplement not read](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- PALOMA-2 and MONARCH 3 subgroup medians exist only in forest-plot images I could not read — [Rugo 2019, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC6438948/); [Johnston 2021, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC8219718/)
- The FDA pooled analysis states benefit in all subgroups but its abstract gives no de novo numbers — [Gao 2020, ABS](https://doi.org/10.1016/S1470-2045(19)30804-6)
- PALMARES-2 reports that the choice of drug mattered in de novo patients; the numbers are in a paper I could not open — [SNIP](https://cris.unibo.it/retrieve/handle/11585/1023428/b95e6606-9b5f-40dc-ad2b-674a18a3a6c4/Annals.pdf)
- No PFS hazard ratio for primary surgery or radiotherapy in de novo patients treated with a CDK4/6 inhibitor.

---

## 2. Younger and premenopausal patients: what predicts PFS inside this group, and is the age effect non-linear?

### Takeaway
In routine care the youngest patients (≤35) do clearly worse, while in the MONALEESA-7 trial women under 40 on ribociclib did no worse than those 40 and over. Inside young patients the usual factors point the same way, but **grade looks far stronger** (grade 3 vs 1 aHR 4.78) and number of sites looks weaker.

### Cited Findings
**The one within-group model found: 198 premenopausal patients, four Turkish centres, ribociclib (108) or palbociclib (90), any line** — [Doğan 2025, Medicina, FT](https://www.mdpi.com/1648-9144/61/1/154)
- Age ≤35 (n = 31): median PFS 14.8 months (1.6-28.1), 2-year PFS 34.7%. Age >35 (n = 167): median not reached, 59.3%; p = 0.004.
- Age ≤40 (n = 68): 21.1 months, 2-year PFS 45.7%. Age >40 (n = 130): not reached, 60.5%; p = 0.036.
- Multivariable: age >35 vs ≤35 aHR 0.39 (0.22-0.68), i.e. ≤35 vs >35 about 2.56 (my inversion); grade 3 vs 1 aHR 4.78 (2.07-11.04); grade 2 vs 1 aHR 1.76 (0.82-3.75); letrozole vs fulvestrant partner 0.36 (0.22-0.57). Two further terms concern receptor status and liver involvement (masked for us).
- 2-year PFS by grade: 69.9% (grade 1), 58.5% (grade 2), 26.1% (grade 3, median 10.6 months).
- Not significant alone: number of metastatic sites (1 / 2 / ≥3: 59.5% / 50.2% / 49.1%, p = 0.249), dose reduction (p = 0.747), neutropenia (58.1% with vs 47.0% without, p = 0.123), grade 3 toxicity (p = 0.735), palbociclib vs ribociclib (p = 0.143).
- Significant alone, not kept: endocrine resistance (primary: median 5.7 months; secondary 21.1; sensitive not reached; p = 0.016); line of therapy (2-year PFS 63.7% first, 46.1% second, 33.3% third or later).
- ECOG and body-mass index were not analysed. The paper's text states several HRs in the wrong direction; I used its tables.

**MONALEESA-7 (premenopausal trial, 672 patients)** — [Lu 2022, FT-direct](https://escholarship.org/uc/item/6hf2w93b)
- Median PFS on ribociclib: 29.7 months under 40 vs 26.4 months at 40 or over. On placebo: 10.8 vs 15.6 months. Treatment HR 0.47 (0.33-0.68) under 40 and 0.66 (0.53-0.82) at 40 or over.
- Deaths in the ribociclib arm: under 40 44/98 (45%), median survival 51.3 months; 40 or over 97/237 (41%), 58.8 months.
- Tumour subtype under 40 vs 40 or over: luminal A 34.6% vs 52.4%; luminal B 33.3% vs 28.1%; HER2-enriched 24.4% vs 15.1%; basal-like 7.7% vs 4.3%.
- Ribociclib arm, deaths by ECOG: 98/245 (40%) for ECOG 0 vs 42/87 (48%) for ECOG 1. By sites: <3 84/219 (38%) vs ≥3 57/116 (49%). (Same forest-plot caveat as in section 1.)
- Earlier report of the primary analysis: PFS treatment HR 0.443 under 40 vs 0.590 at 40 or over — [OncLive, NEWS](https://www.onclive.com/view/ribociclib-active-across-premenopausal-breast-cancer-subgroups)

**Menopausal status adds nothing beyond age**
- RIBANNA conditional PFS: pre/perimenopausal vs postmenopausal "comparable" at baseline and at 12-, 24- and 36-month landmarks — [Decker 2025, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/)
- MONALEESA pooled: PFS >4 years in 34/150 (22.7%) premenopausal vs 119/516 (23.1%) postmenopausal — [SABCS 2025 abstract, NEWS](https://www.cancernetwork.com/view/118-pooled-analysis-of-patients-treated-with-1st-line-1l-ribociclib-rib-endocrine-therapy-et-in-the-monaleesa-ml-studies-long-term-progression-free-survival-pfs-)
- Korea: natural (657) vs surgically induced (349) menopause, no PFS difference — [PMC12100939, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12100939/)

**Age across the whole range**
- RIBANNA: ≤65 years 28.0 months (24.9-30.8) vs >65 years 43.6 months (39.7-49.8) — [Fasching 2026, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)
- RIBANNA landmarks: the advantage of age ≥75 over <75 shrinks with time and is gone at 36 months — [Decker 2025, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/)
- PALMARES-2, 1,982 patients: >75 vs ≤75 aHR 0.77 (0.67-0.90); inside palbociclib-treated patients 0.69 (0.57-0.84). Authors' untested explanations: tumours more dependent on the oestrogen receptor, fewer TP53 mutations, lower oestrogen, slower drug clearance — [PMC13138180, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC13138180/)
- Flatiron abstract: ≥75 years 28.6 months vs 18-64 years 21.8 months — [ESMO 2019 abstract 3536, SNIP](https://oncologypro.esmo.org/meeting-resources/esmo-congress-2019/palbociclib-plus-an-aromatase-inhibitor-as-first-line-therapy-for-metastatic-breast-cancer-in-us-clinical-practices-real-world-progression-free-su?page=4)
- No age effect: Samsung, <50 vs >50, p = 0.925 ([FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC8566811/)); MONARCH 2/3, p = 0.93 ([Di Leo 2018, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/)); Spain, 274 patients, <70 vs ≥70: 22.0 vs 20.8 months, p = 0.67 ([SNIP](https://link.springer.com/article/10.1007/s12094-024-03399-3)); Roswell Park, 222 patients, age and menopausal status "not associated" ([FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC9355808/))
- Turkey, 267 pre/perimenopausal patients, mean age 43: median PFS 24.1 months (palbociclib) vs 24.4 months (ribociclib), HR 1.06, p = 0.94; no prognostic factors in the abstract — [Pharmacotherapy 2026, ABS](https://pubmed.ncbi.nlm.nih.gov/41851603/)
- FDA pooled analysis of fulvestrant trials, overall survival, treatment effect only: age ≤40 HR 1.50 (0.75-3.02), n = 89 — [ASCO Post, NEWS/SNIP](https://ascopost.com/articles/2021/11-november/cdk46-inhibitors-combined-with-fulvestrant-for-hr-positive-her2-negative-advanced-breast-cancer-fda-analysis-of-overall-survival/)

### Inferences
- The age effect in routine care looks monotone with a steeper drop at the very young end (≤35), not U-shaped. With five ordered age groups we can only test whether the youngest group is worse than a straight line predicts.
- The reason young patients are hard to rank is biology we cannot see: fewer luminal A tumours (35% vs 52%). **Grade is the only documented stand-in for that biology**, which fits its much larger HR in the premenopausal cohort (4.78 vs about 1.3 in all-age cohorts). The 4.78 comes from 198 patients and is surely inflated; I would expect something like 1.6 to 2.5 in our data.
- Scale check (my arithmetic): grade 3 at 20% prevalence gives C ≈ 0.52 alone at HR 1.3, ≈ 0.54 at HR 1.6 and ≈ 0.57 at HR 2.5. That difference is the possible gain from letting grade weigh more in the young.
- In the trial the age penalty may be absent (29.7 vs 26.4 months on ribociclib in MONALEESA-7). A youngest-group penalty learned in the registry could hurt trial ranking.
- TFI/endocrine resistance works the same way in the young (59% vs 32-36% deaths in MONALEESA-7; median 5.7 months for primary resistance in Turkey). Number of sites looks weaker in the young (p = 0.249), though the MONALEESA-7 death counts (49% vs 38%) still point the usual way.

### Gaps
- RIGHT Choice and Young-PEARL: no within-arm prognostic analysis found. RIGHT Choice overall result only: median PFS 21.8 vs 12.8 months, HR 0.61 (0.43-0.87) — [ASCO Post, SNIP](https://www.ascopost.com/articles/2024/06-june/ribociclib-plus-endocrine-therapy-vs-combination-chemotherapy-in-premenopausal-women-with-hr-positive-her2-negative-advanced-breast-cancer/)
- No adjusted HR for ECOG or body-mass index inside premenopausal patients.
- No spline or continuous-age analysis found in any CDK4/6 cohort. PALMARES-2 reports only >75 vs ≤75.
- KCSG lists 51 patients under 40 but gives no PFS by age.
- RIBANNA has 193 pre/perimenopausal patients but no PFS for them in the main text.

---

## 3. ECOG 1 or more: which factors still separate patients inside this group?

### Takeaway
No analysis inside ECOG 1+ patients was found. The only direct lead is that patient-reported physical function predicts PFS independently of ECOG, so it should still separate patients who share an ECOG value; and in the registry ECOG barely matters (38.8 / 33.0 / 35.8 months), which suggests the registry ECOG 1+ group mixes two kinds of patient.

### Cited Findings
- Abemaciclib trials pooled (MONARCH 1-3; 900 on abemaciclib, 384 on comparator): physical function was the strongest questionnaire scale for PFS (C = 0.55) against ECOG (C = 0.54), and both stayed independent in one model (p < 0.02). Pain, role function, fatigue and appetite loss were also linked to PFS after adjustment (p < 0.05). Benefit of abemaciclib was smaller with low physical function: HR 0.75 (0.57-1.0) vs 0.48 (0.40-0.59), interaction p = 0.01 — [Badaoui 2021, ABS](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347/)
- RIBANNA: ECOG 0 (n = 823) 38.8 months (32.7-43.5); ECOG 1 (n = 643) 33.0 (29.0-39.3); ECOG >1 (n = 134) 35.8 (27.6-54.9); ECOG was not included in the landmark analyses — [Fasching 2026, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/); [Decker 2025, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/)
- MONALEESA-7 ribociclib arm, deaths: ECOG 1 42/87 (48%, median survival 47.0 months) vs ECOG 0 98/245 (40%, median not reached) — [Lu 2022, FT-direct](https://escholarship.org/uc/item/6hf2w93b)
- MONARCH 2/3: ECOG prognostic for PFS (multivariable p = 0.0020); no interaction with treatment — [Di Leo 2018, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/)
- Samsung, 305 patients: ECOG not associated with PFS (p = 0.677) — [FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC8566811/)
- Who has ECOG 1+ in routine care: in Denmark, patients whose dose was reduced by week 12 were older (median 73 vs 67) and had ECOG 0 in 46% vs 67%, ECOG 2 in 10% vs 2.9% — [Bjerrum 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523986/)
- PALMARES-2: patients over 75 were less likely to have ECOG 0, yet had *better* PFS (aHR 0.77) — [PMC13138180, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC13138180/)
- Korea: ECOG 2-3 in 309 of 894 assessed patients (35%), no PFS by ECOG reported — [PMC12100939, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12100939/)
- Women ≥70 on palbociclib (PalomAGE, 382 treated): an abnormal geriatric screening score at baseline independently predicted stopping treatment (no HR in abstract) — [Breast 2026, ABS](https://doi.org/10.1016/j.breast.2026.104879)
- Low muscle mass on CT, 52 patients: aHR 3.99 (1.38-11.54) for PFS. Needs imaging, shown only as a sign that frailty carries signal — [Cancer Chemother Pharmacol 2024, ABS](https://pubmed.ncbi.nlm.nih.gov/38436714/)
- Underweight vs normal weight in a Dutch advanced-breast-cancer registry (1,456 patients, not CDK4/6-specific): overall survival HR 1.45 (0.97-2.15); PFS HR 1.05 (0.73-1.51); only 35 underweight patients — [SONABRE 2024, ABS](https://link.springer.com/10.1007/s10549-023-07108-6)

### Inferences
- ECOG 1+ in a registry is probably a mix of (a) older patients limited by other illness, whose tumours are often slow, and (b) patients limited by the cancer itself. Group (a) pulls the registry ECOG effect towards zero. This explains why ECOG is flat in RIBANNA but clear in trials, which exclude most of group (a).
- If so, the useful move inside ECOG 1+ is to tell (a) from (b) with documented columns: age group, number of metastasis-location flags, weight loss or low body-mass index, and the questionnaire functional and symptom scores. That means interaction terms with ECOG 1+, not new plain columns.
- The Badaoui result is the only published support for "a questionnaire score still ranks patients at a fixed ECOG". Its size is small (C 0.55 alone).
- An ECOG value that improves from 1+ to 0 by day 99 could mark tumour-driven limitation that responded to treatment. No published number; pure reasoning.

### Gaps
- No PFS model restricted to ECOG 1 or ECOG 2 patients on a CDK4/6 inhibitor was found (searched Flatiron/P-REALITY X, COMPLEEMENT-1, RIBANNA, PALMARES-2).
- The Badaoui full text (HR per scale, results by ECOG stratum) could not be opened.
- No landmark HR for change in ECOG between baseline and 3 months (also a gap in file 03).

---

## 4. Early against late progression: which routine factors differ, and which effects fade or appear late?

### Takeaway
Early progression (first 6-12 months) is explained mostly by tumour biology and endocrine resistance; age, ECOG and de novo status do not predict it. Long-term response (4+ years) is marked by fewer metastatic sites and little else among routine factors. Grade and old-age effects fade after about 2 years; short TFI persists; number of sites persists or grows.

### Cited Findings
**How effects change over time (RIBANNA, 1,852 patients, landmarks at 12, 24 and 36 months; described in words, no HRs, figures not read)** — [Decker 2025, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12146538/)
- Grade 3: worse at baseline; no longer different from grade 1-2 at 24 and 36 months.
- Liver metastases and internal-organ metastases: worse at baseline; liver aligned with the rest at 24 and 36 months; organ effect "diminished".
- Age ≥75 vs <75: better at baseline; difference shrinks and is not seen at 36 months.
- Menopausal status: no difference at any landmark.
- TFI ≤12 vs >12 months: stays worse even at 36 months.
- Not analysed over time: ECOG, de novo status, number of sites, body-mass index, comorbidity, dose.
- The overall hazard barely falls: chance of 2 more progression-free years is 61.8% from baseline, 63.0% from month 12, 65.7% from month 24, 72.7% from month 36. Median conditional PFS: 35.0 (baseline), 40.5 (35.0-45.5) from month 12, 53.6 (42.7-not reached) from month 24.

**Effects that survive an early landmark (ESME, 4,283 patients, 6-month landmark; from file 02)** — [PMC12933627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/)
- Grade 3: 1.31 at baseline, 1.26 (1.13-1.40) at the landmark. ≥3 sites: 1.32, then 1.38 (1.22-1.55). De novo: 0.81, then 0.86 (0.79-0.94).

**Long-term responders**
- MONALEESA-2/3/7 pooled, 666 first-line ribociclib patients, median follow-up 6.1 years: 153 (23.0%) had PFS >4 years; 164 (24.6%) were censored before 4 years. Responders vs non-responders: ≥3 metastatic sites 30.1% vs 43.0%; liver metastases 16.3% vs 25.5%; bone-only 24.2% vs 19.5%; age, body-mass index and menopausal status "balanced". Patients relapsing within 12 months of adjuvant therapy were excluded by design, according to the news report. Responders also had less tumour DNA in blood and more luminal A tumours — [SABCS 2025 abstract, NEWS](https://www.cancernetwork.com/view/118-pooled-analysis-of-patients-treated-with-1st-line-1l-ribociclib-rib-endocrine-therapy-et-in-the-monaleesa-ml-studies-long-term-progression-free-survival-pfs-); [Pharmacy Times, NEWS](https://www.pharmacytimes.com/view/monaleesa-data-reveal-robust-long-term-disease-control-with-ribociclib)
- Same analysis, press-release table: median age 59.3 vs 58.0 years; de novo 43% vs 40%; postmenopausal 78% vs 78%; non-responders n = 349 — [Novartis, SNIP](https://www.novartis.com/news/media-releases/1-4-metastatic-breast-cancer-patients-treated-novartis-kisqali-remain-progression-free-beyond-4-years.md)
- PALOMA-3 (pretreated, fulvestrant partner), benefit ≥18 months in 100/347 (29%) on palbociclib: one disease site 40% vs 29% of other patients; bone-only 32% vs 22%; ≤2 earlier therapies 69% vs 56%. The authors found no single clinical factor that was prognostic of long-term benefit — [Cristofanilli 2018, ABS](https://doi.org/10.1016/j.ejca.2018.08.011)
- Freiburg, 86 patients: staying on treatment ≥4 months was predicted by receptor expression, no early side effect (odds ratio 4.69, 1.40-15.77) and short time from metastatic diagnosis to start (3.49); staying ≥10 months was predicted by lower grade (0.155 per grade step, 0.045-0.534), a single metastatic site (4.45) and no side effect (any side effect 0.28, 0.10-0.79). Age, ECOG, body-mass index, line and dose reduction were not predictors. Treatment changes were counted over the whole course, so those terms carry timing bias — [PMC11083990, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11083990/)

**Early progressors**
- Samsung, 305 first-line palbociclib + letrozole patients: 38 (12.5%) progressed within 6 months. Predictors of PFS: relapse within 2 years of adjuvant endocrine therapy aHR 1.91 (1.13-3.24), plus liver involvement, a blood tumour marker, weak receptor expression, proliferation index and BRCA2 (none available to us in documented form). **Not** associated: ECOG (p = 0.677), age <50 vs >50 (p = 0.925), de novo vs recurrent (p = 0.161). Number of sites was significant alone (p = 0.015) and dropped from the model — [PMC8566811, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC8566811/)
- Italian model, first-line: progression within 6 months predicted with AUC 0.77 (0.61-0.89); top features liver metastases, proliferation index, early endocrine resistance; age had importance 0.05 against 0.33 for the top feature; ECOG, grade and body-mass index were not available to that model — [Pannunzio 2026, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC12890713/)
- PARSIFAL extended follow-up, 419 patients: 85 (20.3%) progressed within 12 months; their survival after progression was 18.7 vs 27.4 months (HR 0.65, p = 0.004). No baseline comparison of early vs late progressors in the abstract — [ESMO Open 2025, ABS](https://doi.org/10.1016/j.esmoop.2025.105309)
- Another model: 40 of 267 (14.9%) progressed early; features not seen — [ESMO Breast 2024, SNIP](https://oncologypro.esmo.org/meeting-resources/esmo-breast-cancer-2024/development-of-machine-learning-models-for-the-prediction-of-early-progression-ep-to-first-line-1l-cyclin-dependent-kinase-4-6-inhibitors-cdk4)
- Host team benchmark (from file 01): C 0.728 at 6 months falling to 0.664 at 36 months on RIBANNA + RIBECCA — [Merzhevich 2025](https://www.novartis.com/sites/novartis_de/files/Merzhevich-ML-Prediction-of-OS-PFS-in-aBC-2025.pdf)

### Inferences
- Our time pattern (C 0.685 in year 1, 0.611 in year 2, 0.589 later) matches both the host team's own decay (0.73 to 0.66) and the RIBANNA finding that grade and organ involvement stop mattering after 2 years. **Part of the late weakness is a property of the disease, not a fault of the model.**
- Factors by time profile, from the evidence above:
  - *Early only or fading:* grade (holds at 6 months, gone by 24), organ involvement, old-age advantage.
  - *Persistent:* short TFI (not available for de novo patients), number of metastatic sites (1.32 to 1.38 at the landmark; 30% vs 43% in 4-year responders; single site linked to ≥10-month benefit).
  - *Never informative for timing:* menopausal status, de novo status, body-mass index.
- Crude odds ratio for being a 4-year responder with ≥3 sites, from 30.1% vs 43.0%: 0.57 (my arithmetic, unadjusted, censored patients ignored).
- Since the hazard hardly falls over 3 years, late events are not rare; they are just hard to predict from baseline.
- A single risk score cannot be right for both periods if grade's effect fades. Two options: (a) let grade and the masked site and side-effect codes have a time-decaying effect and take the average risk over the scoring horizon; (b) fit a second model on patients still event-free about 12 months after day 99 and blend ranks. Pairs involving first-year events greatly outnumber late pairs in Harrell's C (an early event is comparable with almost everyone), so the overall gain from fixing late ranking is bounded. This is reasoning, not a measured result.
- Early side effects predicting short treatment (Freiburg) is partly circular, because side effects cause stopping.

### Gaps
- No published HR table of time-varying effects on a CDK4/6 inhibitor; RIBANNA gives words and figures only.
- The MONALEESA long-term-responder table (ECOG, grade, disease-free interval rows) is an image I could not read; there is no multivariable model in the abstract.
- No analysis of early toxicity, early weight change or 3-month questionnaire change as a predictor of late (beyond 1 year) progression.
- No comparison of baseline quality of life between early progressors and long-term responders.

---

## 5. Routine measurements as prognostic markers: heart rate, blood pressure, QTc, weight, body-mass index, questionnaires

### Takeaway
QTc change is a marker of ribociclib blood level, and blood level has no link to PFS in a 12-week landmark analysis (HR 0.979 per 100 ng/mL), so QTc features should be dropped for good. Body-mass index has at most a weak, possibly U-shaped effect. No CDK4/6-specific evidence exists for heart rate or blood pressure. Nothing new was found for 3-month questionnaire change.

### Cited Findings
**Ribociclib blood level, QTc and efficacy (pooled MONALEESA-2/3/7, 272 patients with drug-level data in quartiles of 58, 78, 69 and 67)** — [Clin Pharmacokinet 2024 review, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10847209/)
- PFS per 100 ng/mL higher trough level: **landmark at 12 weeks HR 0.979 (0.939-1.022), p = 0.339** (a proper landmark, almost our day 99); time-varying 0.98 (0.93-1.03); time-fixed 1.04 (1.00-1.08). Authors: no clear effect of blood level on PFS.
- Overall survival, 12-week landmark: 1.014 (0.967-1.063).
- QTc rises with concentration: mean rise at peak level on 600 mg is 22.0 ms with letrozole or anastrozole, 23.7 ms with fulvestrant, 34.7 ms with tamoxifen.
- Blood level varies between patients by 62-66% (coefficient of variation); body weight, age, ECOG, sex and race do not change it.
- Higher trough level raises the chance of severe neutropenia; cutting to 400 or 200 mg "does not affect efficacy".
- Trial documents agree: no clear pattern of PFS across trough quartiles in MONALEESA-3, -7 or pooled; observed QTc rise in MONALEESA-2 19.6 ms (90% CI 18.0-21.2) — [AMALEE protocol, SNIP](https://cdn.clinicaltrials.gov/large-docs/68/NCT03822468/Prot_000.pdf)
- No study linking QTc prolongation itself to PFS was found; a review of trials covers safety only — [PMC11460542, SNIP](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11460542/)

**Early dose reduction as a marker (the dose-action column is masked for us; shown to explain registry-trial differences)**
- Denmark, routine care, 546 patients still on treatment at 12 weeks, 192 (35%) reduced by then: death aHR 1.38 (1.01-1.89); shorter time on treatment aHR 1.34 (1.04-1.73). Proper landmark, adjusted for ECOG, age, comorbidity score, body-mass index, de novo status. Landmarks at 6 and 9 months: 1.28 (0.89-1.84) and 1.18 (0.80-1.76). The same data analysed without a landmark gave 0.53 (0.40-0.70), a full reversal caused by timing bias — [Bjerrum 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523986/)
- Trial counterpart (from file 03): MONALEESA-2, 3-month landmark, survival HR 0.96 (0.68-1.36).

**Body-mass index and weight**
- MONARCH 2/3, 1,138 patients: no PFS difference across body-mass categories in either arm (interaction p = 0.07); response rate on abemaciclib 49.4% normal/underweight vs 41.6% overweight/obese (odds ratio 0.73, 0.54-0.99); neutropenia 51.0% vs 40.4% — [Franzoi 2021, ABS](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023855/)
- Dutch registry, 1,456 patients (not CDK4/6-specific), PFS vs normal weight: overweight 0.90 (0.79-1.03), obese 0.88 (0.76-1.02), underweight 1.05 (0.73-1.51) — [SONABRE 2024, ABS](https://link.springer.com/10.1007/s10549-023-07108-6)
- Romania, 326 patients on palbociclib: ≥25 vs <25 kg/m², PFS HR 0.86 (0.62-1.20); 26.8 vs 23.7 months — [Cancers 2026, ABS](https://www.mdpi.com/2072-6694/18/9/1379)
- Turkey, 456 patients: no difference after matching (p = 0.55); a spline showed a U shape with higher risk at both ends, no numbers given — [J Clin Med 2026, ABS](https://www.mdpi.com/2077-0383/15/4/1671)
- No association: Roswell Park, 222 patients ([FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC9355808/)); Italy, 177 patients, ≤25 vs >25 ([FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10968497/)); MONALEESA long-term responders "balanced" ([NEWS](https://www.cancernetwork.com/view/118-pooled-analysis-of-patients-treated-with-1st-line-1l-ribociclib-rib-endocrine-therapy-et-in-the-monaleesa-ml-studies-long-term-progression-free-survival-pfs-))
- A Chinese matched study of 588 patients reports longer PFS with ≥25 kg/m²; HR not seen — [ASCO 2025 abstract 1058, SNIP](https://ascopubs.org/doi/10.1200/JCO.2025.43.16_suppl.1058)
- Body surface area strongly predicts neutropenia, not progression: HR 0.026 (0.005-0.123) per m² for the step from treatment to neutropenia — [Maltoni 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10968497/)

**Side effects by day 99 (documented counts)**
- Premenopausal cohort: grade 3 toxicity yes vs no, 2-year PFS 51.5% vs 58.1%, p = 0.735; neutropenia yes vs no 58.1% vs 47.0%, p = 0.123 — [Doğan 2025, FT](https://www.mdpi.com/1648-9144/61/1/154)
- Opposite direction in a multistate model: after neutropenia, progression or death HR 2.31 (1.11-4.82), 177 patients — [Maltoni 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10968497/)

**Questionnaires**
- Baseline physical function, pain, role function, fatigue and appetite predict PFS on abemaciclib; physical function C 0.55 — [Badaoui 2021, ABS](https://pmc.ncbi.nlm.nih.gov/articles/PMC8265347/)
- PALOMA-2: deterioration of the breast-cancer quality-of-life score came later in patients without progression; this shows the two move together, not that one predicts the other — [SNIP; best-matching link among the results](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808450)

### Inferences
- QTc: our negative test result is what the pharmacology predicts. Between-patient blood level varies a lot (62-66%), QTc tracks it, and it has no effect on PFS at a 12-week landmark. There is one extra trap: the QTc rise depends on the endocrine partner (35 ms with tamoxifen vs 22 ms), and partner columns are masked, so a QTc feature could act as a back door to a masked variable. Drop it.
- Early dose reduction means "frail, older, worse ECOG" in routine care (aHR 1.38) and nothing in a trial (0.96). Any masked code that behaves like it will transfer poorly from registry to trial.
- Body-mass index: mean effect about 0.9 for overweight or obese, with underweight possibly worse. A two-sided coding (flag for low, flag for high) is the only form worth testing, and the effect is small. Scale check (my arithmetic): HR 0.88 at 30% prevalence gives C ≈ 0.513 alone.
- Heart rate and blood pressure: no reason from this literature to expect a PFS signal; file 03 found heart rate linked to death rather than progression.

### Gaps
- **No study of resting heart rate, blood pressure or new hypertension against PFS on a CDK4/6 inhibitor** (two searches). Hypertension is not a known ribociclib effect, so there is no exposure-marker logic as for QTc.
- No landmark HR for weight change at 3 months; the MONARCH paper (6-, 12-, 18-month landmarks, reported as no association in file 03) could not be reopened for numbers.
- No landmark analysis of 3-month change in QLQ-C30 scores against later PFS on any CDK4/6 inhibitor.
- No baseline quality-of-life prognostic analysis from MONALEESA, RIBANNA, RIBECCA or PRAEGNANT was found.
- The Italian study with 3- and 6-month dose-reduction landmarks (Catalano 2025) was again not accessible.

---

## 6. Number of concomitant medicines and comorbidity counts as predictors of PFS

### Takeaway
Evidence is thin and points to a small adverse effect at most (22 vs 17 months, p = 0.068, in the only direct count analysis). Polypharmacy predicts toxicity and stopping treatment better than it predicts progression.

### Cited Findings
- Abemaciclib, Italy, 173 patients: PFS by concomitant-medicine burden 22 vs 17 months, p = 0.068; by comorbidities, p = 0.99 (the abstract lists the two p-values together; this pairing is my reading). A drug-interaction risk score above 12 gave 15 vs 23 months, p = 0.0017, multivariable p = 0.02 (the score needs drug names, which are masked for us) — [AB-ITALY 2024, ABS](https://doi.org/10.1038/s41523-024-00657-z)
- Women ≥70 on palbociclib, 144 patients: ≥5 medicines predicted severe toxicity, odds ratio 2.50 (1.12-5.58); comorbidities did not; dose reduction in 50%; first-line median PFS only 12 months — [BCRT 2024, ABS](https://pubmed.ncbi.nlm.nih.gov/38627318/)
- A second palbociclib cohort of older patients reports performance status, age-adjusted comorbidity index and number of metastatic sites as independent PFS predictors; numbers not seen — [BCRT 2024, SNIP](https://link.springer.com/10.1007/s10549-024-07312-y)
- Freiburg, 86 patients: diabetes predicted shorter time on treatment, HR 2.88 (1.35-6.17), but not PFS — [PMC11083990, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11083990/)
- Denmark, 546 patients: comorbidity score 0 in 76% of both dose groups; used as an adjuster, own HR in an unread supplement — [Bjerrum 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523986/)
- PALMARES-2: patients over 75 had more comorbidities and medicines and more dose reductions (63% vs 48%) yet better PFS (aHR 0.77) — [PMC13138180, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC13138180/)
- Already in file 02: ≥5 medicines HR 1.66 (0.73-3.78), n = 92; comorbidity score HR 1.34 (0.98-1.85), n = 359; medians 20.3 / 24.2 / 16.8 months for scores 0 / 1-2 / 3+ in 1,250 US patients.

### Inferences
- Comorbidity and medicine counts are tied to age, and older age goes with *better* PFS in registries. Unadjusted, the two cancel; adjusted, a small adverse effect (HR about 1.1 to 1.3) may remain.
- In the registry, patients who stop for toxicity are censored at the end of first-line therapy (file 01). A feature that mainly predicts toxicity and stopping will predict *censoring*, which adds nothing to C and can mislead a model. This is a likely reason the plain counts did not help.
- If used at all: rank within study and within age group, and only as an interaction with ECOG 1+ (to separate "limited by other illness" from "limited by cancer", section 3).

### Gaps
- No large (over 500 patients) analysis of medicine count against PFS on a CDK4/6 inhibitor.
- No trial-based analysis; trials exclude many comorbid patients, so the range is narrower there.
- PalomAGE gives no HR for its geriatric score against PFS.

---

## 7. Would each candidate mean the same in a registry and in a trial?

### Takeaway
Grade, number of sites and TFI mean the same in both. Age, ECOG, dose changes, comorbidity and medicine counts do not: the registry versions are diluted or even reversed by frailty, censoring rules and recording habits.

### Cited Findings
- Age: older is better in registries (RIBANNA 43.6 vs 28.0 months; PALMARES-2 aHR 0.77) and neutral in trials (MONARCH p = 0.93). Very young is worse in routine care (≤35 aHR about 2.6) and not worse on ribociclib in MONALEESA-7 (29.7 vs 26.4 months) — sources in section 2.
- ECOG: flat in RIBANNA (38.8 / 33.0 / 35.8 months), prognostic in trials (MONARCH p = 0.0020; MONALEESA-7 deaths 48% vs 40%) — sources in section 3.
- Early dose reduction: adverse in routine care (aHR 1.38 at a 12-week landmark), neutral in MONALEESA-2 (0.96) — [Bjerrum 2024, FT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523986/)
- Grade: adverse in ESME, RIBANNA, RIBECCA, MONARCH and the premenopausal cohort — files 01 and 02; [Doğan 2025, FT](https://www.mdpi.com/1648-9144/61/1/154)
- Number of sites: adverse in ESME (1.32-1.38) and marks long-term response in the MONALEESA trials (30.1% vs 43.0%) — section 4.
- Ribociclib blood level and QTc: trial data only; RIBANNA had a baseline ECG in about 64% of patients against about 99% in RIBECCA (file 01).

### Inferences

| Candidate | Same meaning in both? | Why |
|---|---|---|
| Grade, and grade × young | Yes | Tumour property; same direction everywhere |
| Count of metastasis-location flags | Mostly | Trials stage every patient by protocol; registries may under-count sites, so the same count can mean more disease in the registry |
| TFI / early relapse | Yes | Persistent in RIBANNA, clear in MONALEESA-7 |
| Youngest-age penalty | **No** | Seen in routine care only; trial selection removes it |
| Old-age advantage | **No** | Registry-specific and fades after 3 years |
| ECOG 1+ and its interactions | Partly | Registry ECOG 1+ includes frail older patients; trial ECOG 1 is mostly disease-related, and ECOG 2 is rare |
| Questionnaire physical function | Mostly | Same instrument; filled in every cycle in the trial, patchy in the registry, so availability differs, not meaning |
| Surgery or radiotherapy before start in de novo | Unknown | Depends on local practice; a trial may exclude recently operated patients |
| Diagnosis-to-treatment gap in de novo | Partly | Trial screening adds a fixed delay; registry gaps reflect referral and local therapy |
| Body-mass index, two-sided | Yes | Weak everywhere |
| Comorbidity and medicine counts | **No** | Recording depth differs (file 01); trials exclude comorbid patients |
| Side-effect counts | **No** | Recorded far more fully in trials (file 01) |
| QTc change | Not applicable | No effect in either |

### Gaps
- RIBECCA's own multivariable table remains unread (paywalled), so "trial" here means MONALEESA, MONARCH and PALOMA, not the assumed test trial.
- No paper compares the same prognostic model in a registry and a trial for PFS on a CDK4/6 inhibitor, other than the host team's own work in file 01.

---

## 8. Ranked list of features to build and test

### Takeaway
Seven candidates are worth a test, all aimed at one weak group and all small; three things should be dropped. Realistic gain is a few thousandths of C overall, mostly inside the young and de novo groups. The evidence base is thin: the top item rests on one cohort of 198 patients.

### Cited Findings
- All numbers in the "Expected direction and size" column are quoted from sections 1 to 6, where each has its source and read level.
- Reference scale, from file 03: a yes/no feature alone gives roughly C = 0.5 + 2·p·(1−p)·(HR/(1+HR) − 0.5), with p the prevalence — formula as used in `research/literature/03_early_on_treatment_signals.md`.

### Inferences
Everything in this table is my proposal. "Our definition" uses only documented columns and data up to day 99.

| Rank | Feature | Our definition | Expected direction and size (source) | Group where it should matter | Registry vs trial | Confidence |
|---|---|---|---|---|---|---|
| 1 | **Grade weighted more in the young** | Interaction: grade 3 × (youngest two age groups); also grade 2 vs 1 inside that group. Or a separate grade coefficient for those groups | Worse. Published 4.78 (2.07-11.04) for grade 3 vs 1 in 198 premenopausal patients; about 1.3 in all-age cohorts. Expect 1.6-2.5 in the young. C alone could move from ≈0.52 to ≈0.54-0.57 inside the group | Youngest two age groups | Same meaning | Medium on direction, low on size (one small cohort) |
| 2 | **Site count, explicit** | Number of metastasis-location flags set, coded 1 / 2 / ≥3, plus a "single site" flag; give it a de novo-specific coefficient | Worse with more sites. 1.32 at baseline and 1.38 at a 6-month landmark (ESME); 30.1% vs 43.0% with ≥3 sites among 4-year responders; single site odds ratio 4.45 for ≥10-month benefit. Weaker in the young (p = 0.249) | De novo; late progression (years 2+) | Mostly the same | Medium-high on direction; low on gain if the model already uses the six flags freely |
| 3 | **Persistent-risk emphasis for late events** | Either a second model fitted on patients event-free about 12 months after day 99 and rank-blended, or time-decaying effects for grade and the masked codes. Keep TFI and site count undecayed | Grade and organ effects vanish by 24 months; TFI persists; old-age advantage gone by 36 months (RIBANNA, qualitative). Host benchmark decays 0.73 to 0.66 | Pairs whose earlier event is after year 1 | Same pattern expected | Medium that the pattern is real; low that it lifts overall C, because early pairs dominate |
| 4 | **Youngest-group step** | Indicator for the youngest age group on top of the ordered age term (tests "steeper than linear") | Worse. ≤35 vs >35 about 2.56 (1.47-4.55 after inversion), n = 31 vs 167; ≤40: 21.1 months vs not reached | Youngest two age groups | **Differs**: no penalty on ribociclib in MONALEESA-7 (29.7 vs 26.4 months). Fit in registry only; shrink to zero for the trial | Low-medium |
| 5 | **ECOG 1+ split by likely cause** | Interactions inside ECOG ≥1 (last value by day 99): × older age groups (expected protective), × site count ≥3 (expected worse), × lowest functional questionnaire score tertile (expected worse), × ECOG improved to 0 by day 99 | Physical function independent of ECOG, C 0.55 alone, p < 0.02; registry ECOG flat at 38.8 / 33.0 / 35.8 months; older patients have worse ECOG yet aHR 0.77. No direct within-ECOG HR exists | ECOG 1+ | Partly: trial ECOG 1 is mostly disease-related, so the age interaction should be registry-only | Low-medium |
| 6 | **Local treatment before start in de novo** | Inside de novo only: (a) surgery record dated before day 0, with the residual-disease field; (b) any radiotherapy record before day 0 | (a) Better, about 0.8 as a selection marker (observational survival HR 0.77; randomised 1.11, i.e. no causal effect). (b) Probably worse; no HR found | De novo, and "no treatment-history record" patients who have surgery or radiotherapy rows | Unknown | Low |
| 7 | **Diagnosis-to-start gap, de novo coding** | Inside de novo only: days from first diagnosis to treatment start in bands (for example ≤60, 61-180, >180), direction left free | Short gap linked to ≥4-month benefit, odds ratio 3.49 (1.15-10.56), 86 patients, any line | De novo | Partly: screening adds delay in a trial | Low |
| 8 | **Two-sided body-mass index** | Baseline weight / height²; flags for under 20 and for 25 or more; no linear term. Optionally only inside ECOG 1+ or older groups | Overweight/obese about 0.88-0.90; underweight 1.05 for PFS, 1.45 (0.97-2.15) for survival; U shape reported once without numbers; several nulls | ECOG 1+, older | Same | Low |

Order of testing I would use: 1, 2 and 4 together (cheap, one fit), then 5, then 3 (more work), then 6-8.

**Radiotherapy body region.** It is a documented column, but using it to stand in for a masked metastasis location (for example "radiotherapy to bone") would be reconstructing masked meaning by another route. I kept item 6 to "any radiotherapy before start" for that reason; the coordinator should decide whether region may be used at all.

**Do not build (evidence now firmer than in file 03).**
- QTc level or change: blood level has no PFS effect at a 12-week landmark, HR 0.979 (0.939-1.022); QTc also depends on the masked endocrine partner.
- Menopausal status as a separate term: no effect at any landmark in RIBANNA; 22.7% vs 23.1% long-term responders.
- Plain comorbidity or medicine counts: 22 vs 17 months, p = 0.068, in the only direct study; they predict stopping for toxicity, which the registry records as censoring.
- Heart rate and blood pressure: no CDK4/6 evidence found.
- A de novo main-effect tweak: de novo does not separate early from late progressors (43% vs 40%; p = 0.161; p = 0.93).

**Why earlier tests failed, in the light of this review.** Vitals, ECG and questionnaire columns were added for all patients; the literature gives them no main effect (QTc, heart rate) or a small one that overlaps with ECOG (questionnaires). De novo interaction terms had little to interact with: inside de novo the published signal is limited to grade, site count, ECOG and age, which the model already has.

### Gaps
- None of the eight items has been checked on our data; prevalences in our groups are unknown to me (I did not open `data/`).
- Items 5 to 7 rest on reasoning plus one small study each. If cross-validation shows nothing, that is the expected outcome, not a surprise.
- The single most useful unread sources: the MONALEESA long-term-responder poster table (SABCS 2025), the RIBANNA supplement (subgroup curves), the Badaoui full text, and the ESME and PALMARES-2 forest plots. Each needs manual access.
