# 02. Baseline prognostic factors: literature priors for the Cox model

Written 27 Dec 2026. Machine-readable priors: `02_priors.json` (24 rows).

**Terms, once.** *PFS*: time until the cancer worsens or the patient dies. *Hazard ratio (HR)*: how fast events happen in one group relative to another; above 1 means earlier progression. *log-HR*: the natural log of the HR, which is the number a Cox model adds up per patient. *CI*: 95% confidence interval. *Adjusted*: other factors were in the same model. *Prior*: a starting guess for a coefficient; its *SD* says how far data may pull it away. *ECOG*: 0 = fully active, 1 = limited, 2+ = worse. *De novo*: already metastatic at first diagnosis. *TFI*: gap between the end of adjuvant (post-surgery) therapy and relapse. *DFI*: gap between first surgery/diagnosis and relapse. *Landmark analysis*: only patients still progression-free at a set day are followed from there, as in our day-99 task. *C-index*: share of patient pairs ranked correctly; 0.5 is chance.

## 1. Bottom line (ranked by expected effect on our score)

1. **Prior therapy for advanced disease is the largest documented factor: adjusted HR about 1.9 in five small cohorts.** If train has almost no such patients, the data cannot correct this coefficient, so the prior *is* the weight. Prior log-HR 0.55.
2. **ECOG conflicts between trials and registries.** Trials: ECOG 1 vs 0 clearly worse (MONALEESA pooled HR 1.52 for overall survival; significant in MONARCH 2/3; reported as unfavourable in RIBECCA). RIBANNA: almost no difference (38.8, 33.0 and 35.8 months for ECOG 0, 1, >1). Use a larger ECOG weight for STUDYTYPE=1 than the registry fit gives.
3. **Short TFI (≤12 months) is the strongest factor among recurrent patients**, HR about 1.6 pooled. RIBANNA reports that it stays unfavourable even after 3 progression-free years.
4. **Grade 3 (HR 1.31) and ≥3 metastatic sites (HR 1.32) are the best-measured effects**, from 4,283 French patients on first-line CDK4/6 therapy.
5. **These effects survive a landmark.** In the same French cohort, restarting the clock at 6 months gave 1.26 for grade 3, 1.38 for ≥3 sites and 0.86 for de novo. This is the closest published match to our day-99 design.
6. **Age is a trap.** RIBANNA: over-65s did far better (43.6 vs 28.0 months). French cohort: HR 0.98 (0.91-1.05). MONARCH 2/3: p=0.93. Shrink age towards zero, above all for the trial.
7. **De novo status looks protective mostly because "recurrent" includes early relapsers.** Once short TFI is its own term, little is left.
8. **BMI, menopausal status, ethnicity, comorbidity and prior surgery: near zero.** Do not spend degrees of freedom on them.
9. **Realistic ceiling.** A Costa Rican Cox model using only documented clinical factors reached C = 0.62, on the patients it was fitted to. A 459-patient model reached 0.74, but its main predictors were liver metastases, Ki-67 (a growth marker) and primary endocrine resistance. Priors stabilise the model; they will not produce a leap.

## 2. Evidence tables

"Adj" = adjusted. RW = real-world cohort. All rows are PFS on a CDK4/6 inhibitor plus endocrine therapy unless stated.

### 2a. Large or trial-based sources

| Factor | Contrast | HR | 95% CI | n | Setting | Adj? | Link |
|---|---|---|---|---|---|---|---|
| Grade | 3 vs 1-2 | 1.31 | 1.19-1.43 | 4,283 | ESME, France, RW, first line | Yes | [PMC12933627](https://pmc.ncbi.nlm.nih.gov/articles/PMC12933627/) |
| Grade, 6-month landmark | 3 vs 1-2 | 1.26 | 1.13-1.40 | subset, n not found | same | Yes | same |
| Metastatic sites | ≥3 vs <3 | 1.32 | 1.20-1.46 | 4,283 | same | Yes | same |
| Metastatic sites, landmark | ≥3 vs <3 | 1.38 | 1.22-1.55 | subset | same | Yes | same |
| De novo | yes vs no | 0.81 | 0.75-0.87 | 4,283 | same | Yes | same |
| De novo, landmark | yes vs no | 0.86 | 0.79-0.94 | subset | same | Yes | same |
| Age | ≥65 vs <65 | 0.98 | 0.91-1.05 | 4,283 | same | Yes | same |
| Age | >75 vs ≤75 | 0.77 | 0.67-0.90 | 1,982 | PALMARES-2, Italy, RW, first line | Yes | [PMC13138180](https://pmc.ncbi.nlm.nih.gov/articles/PMC13138180/) |
| ECOG | 1 vs 0 | 1.52 (**overall survival**) | 1.26-1.83 | 990 | MONALEESA-2/3/7 pooled | Yes | [PMC10870119](https://pmc.ncbi.nlm.nih.gov/articles/PMC10870119/) |
| ECOG, ribociclib arm | 1 vs 0 | 1.73 (**OS**) | 1.33-2.24 | 580 | same | Yes | same |
| Grade | poorly/undifferentiated vs reference | 1.28 (**OS**) | 1.04-1.59 | 990 | same | Yes | same |
| De novo | yes vs no | 0.72 (**OS**) | 0.51-1.01 | 990 | same | Yes | same |
| Metastatic sites | ≥3 vs fewer | 1.14 (**OS**) | 0.93-1.39 | 990 | same | Yes | same |
| Prior chemotherapy | yes vs no | 1.32 (**OS**) | 1.04-1.67 | 990 | same | Yes | same |
| Ethnicity | White vs Asian | 0.97 (**OS**) | 0.74-1.26 | 990 | same | Yes | same |
| ECOG | ≥1 vs 0 | 1.44 (**OS**) | 1.15-1.81 | PALOMA-3 | trial, fulvestrant ± palbociclib | Yes | [PMC8342589](https://pmc.ncbi.nlm.nih.gov/articles/PMC8342589/) |
| Sensitive to prior hormonal therapy | yes vs no | 0.59 (**OS**) | 0.46-0.77 | PALOMA-3 | same | Yes | same |
| Prior chemo for advanced disease | yes vs no | 1.33 (**OS**) | 1.05-1.68 | PALOMA-3 | same | Yes | same |
| BMI | ≥25 vs <25 | 1.00 | 0.81-1.25 | 757 | MONARCH 2/3, abemaciclib arms | Yes | [PMC8023855](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023855/) |
| Endocrine partner | fulvestrant vs letrozole | 1.13 | 0.89-1.45 | PARSIFAL | **randomised**, endocrine-sensitive, first line | Randomised | [PMC8498933](https://pmc.ncbi.nlm.nih.gov/articles/PMC8498933/) |

**MONARCH 2/3 pooled (Di Leo 2018, over 1,000 patients).** The paper gives p-values, not HRs. Independent factors included ECOG (p=0.0020) and grade (p=0.0017). In MONARCH 3 only: TFI (p=0.0225, cut at 36 months) and time from diagnosis to recurrence (p=0.0224, cut at 10 years). Number of organs (p=0.0003) and race (p=0.0046) were significant alone but dropped out after adjustment. Not significant: age (0.93), prior (neo)adjuvant chemotherapy (0.32), de novo (0.93), number of endocrine lines (0.29). [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/)

**RIBECCA (n=487).** Higher ECOG and higher grade were unfavourable for PFS in the multivariable model. HRs are not in the abstract, and the full text returned 403. A BMI meta-analysis quotes its adjusted BMI result as 0.99 (0.96-1.01). [Abstract](https://doi.org/10.1016/j.ejca.2023.113480)

### 2b. Smaller real-world cohorts

| Factor | Contrast | HR | 95% CI | n | Setting | Adj? | Link |
|---|---|---|---|---|---|---|---|
| ECOG | 1 vs 0 | 1.69 | 1.20-2.37 | 219 | Costa Rica | Yes | [PMC13773643](https://pmc.ncbi.nlm.nih.gov/articles/PMC13773643/) |
| ECOG | ≥1 vs 0 | 1.42 | 1.00-2.00 | 344 | Hunan, China, many lines | Yes | [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| ECOG | 1 vs 0 (inverted) | 1.47 | 0.98-2.22 | 156 | Sarcopenia cohort | Yes | [PMC12941785](https://pmc.ncbi.nlm.nih.gov/articles/PMC12941785/) |
| ECOG | ≥1 vs 0 | 1.85 | p=0.010 | 121 | Turkey, BRCA carriers only | Yes | [abstract](https://doi.org/10.3390/curroncol33060365) |
| ECOG | 0-1 vs 2-3 (reported as better) | 3.68 | 1.70-7.96 | 145 (letrozole arm) | Korea | No | [PMC8053880](https://pmc.ncbi.nlm.nih.gov/articles/PMC8053880/) |
| Line | ≥2 vs 1 | 1.82 | 1.32-2.52 | 219 | Costa Rica | Yes | PMC13773643 |
| Line | 2 vs 1 | 1.81 | 1.35-2.42 | 590 | Dongting, China | Yes | [PMC12885767](https://pmc.ncbi.nlm.nih.gov/articles/PMC12885767/) |
| Line | ≥2 vs 1 | 2.47 | 1.44-4.22 | 257 | Jordan, ribociclib | Yes | [PMC10392820](https://pmc.ncbi.nlm.nih.gov/articles/PMC10392820/) |
| Line | 2 vs 1 | 2.04 | 0.95-4.39 | 92 | Ribociclib-dominant, one centre | Yes | [PMC12654086](https://pmc.ncbi.nlm.nih.gov/articles/PMC12654086/) |
| Line | 1 vs ≥2 | 0.50 | 0.25-0.98 | 101 | India | Yes | [PMC8297817](https://pmc.ncbi.nlm.nih.gov/articles/PMC8297817/) |
| Endocrine resistance | yes vs no | 1.55 | 1.05-2.30 | 340 | Taipei | Yes | [PMC11319386](https://pmc.ncbi.nlm.nih.gov/articles/PMC11319386/) |
| Endocrine resistance | yes vs no | 2.50 | 1.34-4.65 | 92 | One centre | Yes | PMC12654086 |
| Primary resistance | vs endocrine-naive | 2.35 | 1.33-4.18 | 209 | YOUNGBC-28, China, first line | Yes | [PMC11653472](https://pmc.ncbi.nlm.nih.gov/articles/PMC11653472/) |
| Secondary resistance | vs endocrine-naive | 1.10 | 0.70-1.73 | 209 | same | Yes | same |
| Endocrine resistance | yes vs no | 1.07 / 1.03 | 0.60-1.90 / 0.57-1.87 | 92 / 132 | Vietnam / single-centre first-line ribociclib | No | [PMC12948174](https://pmc.ncbi.nlm.nih.gov/articles/PMC12948174/) / [PMC12838554](https://pmc.ncbi.nlm.nih.gov/articles/PMC12838554/) |
| DFI | ≥5 vs <5 years | 0.68 | 0.49-0.94 | 590 | Dongting | Yes | PMC12885767 |
| DFI | <5 vs ≥5 years | 1.25 | 0.85-1.85 | 219 | Costa Rica | Yes | PMC13773643 |
| De novo | vs recurrence, DFI ≥5 years | 1.14 | 0.77-1.68 | 219 | Costa Rica | Yes | PMC13773643 |
| De novo | yes vs no | 0.69 | 0.48-0.99 | 359 | Taipei (overlaps the 340 above) | Yes | [PMC12505142](https://pmc.ncbi.nlm.nih.gov/articles/PMC12505142/) |
| De novo | yes vs no | 0.58 | 0.36-0.92 | 156 | Sarcopenia cohort | Yes | PMC12941785 |
| De novo | yes vs no | **1.50** | 1.05-2.14 | 590 | Dongting | See 2d | PMC12885767 |
| Sites | ≥3 vs <3 | 0.96 | 0.62-1.48 | 219 | Costa Rica | Yes | PMC13773643 |
| Sites | ≥3 vs <3 | 3.06 | 1.39-6.76 | 92 | One centre | Yes | PMC12654086 |
| Sites | ≥2 vs 1 | 0.85 | 0.55-1.31 | 92 | Vietnam | No | PMC12948174 |
| Prior chemotherapy | yes vs no | 2.02 | 1.11-3.66 | 340 | Taipei | Yes | PMC11319386 |
| Prior chemotherapy | yes vs no | 0.74 | 0.42-1.29 | 257 | Jordan | Yes | PMC10392820 |
| Adjuvant chemotherapy | yes vs no | 1.43 / 1.06 | 0.98-2.10 / 0.78-1.43 | 590 / 344 | Dongting / Hunan | Yes / No | above |
| Adjuvant radiotherapy | yes vs no | 1.43 / 1.29 | 1.02-1.99 / 0.94-1.78 | 590 / 344 | Dongting / Hunan | Yes / Yes | above |
| Partner | fulvestrant vs other | 1.29 | 0.86-1.93 | 219 | Costa Rica | Yes | PMC13773643 |
| Partner | letrozole vs other | 0.67 | 0.43-1.03 | 340 | Taipei | Yes | PMC11319386 |
| Menopause | post vs pre | 1.03 | 0.65-1.61 | 219 | Costa Rica | Yes | PMC13773643 |
| Stage at diagnosis | T2-3 vs T1 (tumour size only) | 1.52 | 0.95-2.42 | 209 | YOUNGBC-28 | No | PMC11653472 |
| Charlson score | higher vs lower | 1.34 | 0.98-1.85 | 359 | Taipei | Yes | PMC12505142 |
| BMI | per unit (my reading) | 0.97 | 0.93-1.02 | 340 | Taipei | Yes | PMC11319386 |
| Polypharmacy | ≥5 vs <5 drugs | 1.66 | 0.73-3.78 | 92 | One centre | Yes | PMC12654086 |

**Comorbidity, medians only.** Denmark, n=604: Charlson score p=0.061, not significant ([PMC12175173](https://pmc.ncbi.nlm.nih.gov/articles/PMC12175173/)). POLARIS, n=1,250, first line: 20.3, 24.2 and 16.8 months for Charlson 0, 1-2 and 3+ ([PMC13101646](https://pmc.ncbi.nlm.nih.gov/articles/PMC13101646/)).

**Medians by subgroup.** Japan, palbociclib, first line: TFI <12 months 14.5, ≥12 months 27.3, de novo/other 33.6; ECOG 0, 1, ≥2: 24.7, 30.4, 16.2 ([PMC11194199](https://pmc.ncbi.nlm.nih.gov/articles/PMC11194199/)). RIBANNA, n=1,852: TFI ≤12 vs >12 months 17.9 vs 40.1; grade 3 vs 1-2 26.3 vs 38.0; age ≤65 vs >65 28.0 vs 43.6 ([PMC13139987](https://pmc.ncbi.nlm.nih.gov/articles/PMC13139987/)).

### 2c. Site and receptor effects (literature facts only)

**Do not map these to any masked column. The host forbids it, and none is in the JSON.** Liver metastases: adjusted HR 2.17 (1.57-3.01, n=590), 2.68 (1.76-4.07, n=340). Non-visceral vs visceral: 0.82 (0.75-0.89, n=4,283). Progesterone receptor ≥20% vs <20%: 0.77 (0.71-0.84, PALMARES-2, [PMC13659900](https://pmc.ncbi.nlm.nih.gov/articles/PMC13659900/)).

### 2d. Conflicts and weak spots

| Topic | Conflict | How I handled it |
|---|---|---|
| ECOG | Trials and small cohorts 1.4-1.9; RIBANNA about 1.2 crude; Japan reversed for ECOG 1 | Mean 0.32, below the pooled 0.46; wide SD; different weight per study |
| Age | RIBANNA and PALMARES-2 favour older; ESME and MONARCH show nothing | Near zero, plus a small ≥75 term |
| De novo | 0.58-0.81 in most; 1.50 in Dongting; 1.14 against late recurrence in Costa Rica | Split the reference group by TFI |
| Dongting paper | Text and abstract call de novo HR 1.50 multivariable; its Table 3 shows it only as univariable. Second-line HR is 2.24 in the text, 1.81 in the table | Used table values; low trust |
| BMI meta-analysis (pooled 0.944, 0.909-0.980, [PMC12800960](https://pmc.ncbi.nlm.nih.gov/articles/PMC12800960/)) | It enters the Taipei cohort as "BMI ≥25 vs <25". That paper's table lists plain "BMI" with a very narrow CI, which looks like *per unit*. The authors say dropping it moves p to 0.667 | Ignored the pooled value |
| Radiotherapy, surgery | Mostly markers of having had early-stage disease (recurrent, not de novo) | Shrunk hard |
| Fulvestrant | 0.9-1.7 in cohorts (pooled 1.28), 1.13 when randomised | Trusted the randomised value; the excess is patient selection |
| Small cohorts | Tend to publish significant results, so HRs run high | Pulled means below the pooled value |

**Trial vs real world, summary.** Differs: ECOG (stronger in trials), age (stronger in some registries). Similar: grade, and number of sites in direction (weaker in MONALEESA, for OS). No usable trial data: comorbidity, polypharmacy.

## 3. Recommended priors

These are my judgement, informed by a random-effects pool of the rows above, not published numbers. All columns are 0/1 unless stated. Use them together: they assume mutual adjustment.

| Variable (JSON name) | Encoding | Mean log-HR | SD | Implied HR | Confidence | Reasoning |
|---|---|---|---|---|---|---|
| prior_line_advanced | any prior therapy for advanced disease | 0.55 | 0.13 | 1.73 | High | Pooled 0.65 (SE 0.10); shrunk for small-study bias |
| tfi_le12 | relapse on, or ≤12 months after, adjuvant therapy | 0.45 | 0.18 | 1.57 | Medium | Pooled 0.46; cohorts disagree, definitions vary |
| ecog_ge1 | ECOG ≥1 vs 0 | 0.32 | 0.14 | 1.38 | Medium | Pooled 0.46, cut for the registry conflict |
| ecog_ge2_extra | adds to ecog_ge1 | 0.20 | 0.20 | 1.22 | Low | Two very small studies |
| n_met_sites_ge3 | ≥3 vs 1-2 | 0.27 | 0.10 | 1.31 | High | ESME 0.28; MONALEESA weaker |
| grade3 | 3 vs 1-2 | 0.25 | 0.07 | 1.28 | High | Between ESME baseline (0.27) and landmark (0.23) |
| prior_chemo_advanced | with prior_line in model | 0.20 | 0.17 | 1.22 | Low | Conflicting; overlaps with line |
| prior_therapy_best_response_pd | progression vs response/stable | 0.20 | 0.20 | 1.22 | Low | Indirect: PALOMA-3 sensitivity (OS), and a fulvestrant-only cohort |
| prior_therapy_stopped_progression | vs completed | 0.20 | 0.20 | 1.22 | Low | Same indirect evidence; partly double-counts tfi_le12 |
| time_since_dx_ge5y | recurrent only, ≥5 vs <5 years | -0.15 | 0.13 | 0.86 | Medium | Pooled -0.32, halved because TFI is also in the model |
| fulvestrant_vs_ai | fulvestrant vs AI | 0.12 | 0.11 | 1.13 | Medium | PARSIFAL |
| locally_advanced_only | no distant metastasis | -0.15 | 0.25 | 0.86 | Low | **No HR found.** Clinical judgement |
| comorbidity_high | Charlson ≥3 or top fifth of count | 0.10 | 0.12 | 1.11 | Low | Weak trends only |
| stage3_at_dx | recurrent only, III vs I-II | 0.10 | 0.15 | 1.11 | Low | One indirect study |
| age_ge75_extra | adds to age_ge65 | -0.10 | 0.13 | 0.90 | Low | PALMARES-2 -0.26; Denmark shows no gain over 75 |
| prior_chemo_adjuvant | yes vs no | 0.08 | 0.10 | 1.08 | Medium | Pooled 0.17; MONARCH null |
| prior_radiotherapy | yes vs no | 0.08 | 0.12 | 1.08 | Low | Pooled 0.25, mostly a proxy |
| polypharmacy_ge5 | ≥5 drugs | 0.08 | 0.14 | 1.08 | Low | One study, n=92 |
| de_novo_vs_late_recurrence | reference: TFI >12 months | -0.05 | 0.12 | 0.95 | Medium | See below |
| postmenopausal | vs pre/peri | 0.05 | 0.10 | 1.05 | Medium | Pooled 0.09 (SE 0.07) |
| age_ge65 | vs <65 | -0.04 | 0.08 | 0.96 | Medium | ESME |
| bmi_per5 | per +5 kg/m² | -0.04 | 0.06 | 0.96 | Medium | MONARCH, RIBECCA |
| ethnicity_nonwhite | vs white | 0.00 | 0.14 | 1.00 | Low | MONALEESA OS; no PFS HR found |
| prior_surgery | yes vs no | 0.00 | 0.15 | 1.00 | Low | **No PFS HR found** |

**Why de novo is only -0.05.** ESME compares de novo with *all* recurrent patients (log-HR -0.15 to -0.21). If about 43% of recurrent patients with known TFI are short-TFI (RIBANNA's proportion) and short TFI costs 0.45, that alone explains about 0.19. If you leave `tfi_le12` out, use -0.18 (SD 0.10) for de novo instead.

**No prior is given for body weight alone** (use BMI). MONARCH 2/3 found no link between ≥5% weight loss at 6, 12 or 18 months and PFS.

## 4. What to build

1. **Cox model centred on the priors.** Minimise `-log-likelihood + sum((beta - mu)^2 / (2*sd^2))`. With a standard ridge tool: pass `X @ mu` as an offset, multiply each column by its SD, and fit ridge with penalty 1 on the *summed* log-likelihood. If the package averages the log-likelihood, use 1/n. *Confidence: high (standard algebra); check your package's scaling.*
2. **Tune one number, the overall prior strength.** Multiply every SD by k in {0.5, 1, 2, 4} and choose by repeated cross-validation. Do not tune SDs one by one. *High.*
3. **Study-specific ECOG.** Suggested means: 0.40 (SD 0.15) for STUDYTYPE=1, 0.20 (SD 0.12) for STUDYTYPE=2. *Medium.*
4. **For the trial, do not carry registry age effects over unchanged.** Use the prior mean, or average it with the registry fit. *Medium.*
5. **Handle factors that are constant in train by prior alone**, `prior_line_advanced` first. Check its frequency by STUDYTYPE at rerun. *High on direction, medium on size.*
6. **Missing values:** use the reference-weighted mean plus a missing flag fitted in the registry only. Missingness differs by study. *Medium.*
7. **Blend by rank** with the data-driven model inside each study, and keep the prior model as the fallback for the trial half. *Medium: we have no trial labels to test it.*

## 5. What not to do

- **Do not treat RIBANNA figures as independent evidence.** Forum users assume the training registry is RIBANNA (unconfirmed). If so, its published medians describe the same patients, and using them as priors counts the data twice. They are shown for comparison only and are excluded from the JSON.
- **Do not turn the site or receptor HRs in 2c into weights for masked columns.**
- **Do not enter dose reduction from these papers.** Several report fewer progressions after dose cuts. Patients must stay on treatment long enough to be reduced, so this is largely a survivorship artefact.
- **Do not use the proton-pump-inhibitor HRs** (1.33, 1.16-1.51 in a day-90 landmark of 6,435 Koreans, [PMC13822750](https://pmc.ncbi.nlm.nih.gov/articles/PMC13822750/)). They concern one drug class, and our medication classes are masked. The paper itself warns that sicker patients may be prescribed these drugs.
- **Do not read OS rows as PFS.** They support direction, not size.
- **Do not add univariable HRs together.** TFI, de novo, line, chemotherapy and fulvestrant overlap heavily.

## 6. Gaps

- RIBECCA's multivariable PFS table (paywalled/403): the most valuable missing item.
- PALMARES-2 covariate HRs for ECOG and endocrine resistance exist as forest-plot images that I could not open.
- The MONARCH BMI paper lists covariate HRs in Supplementary Table 2, not read.
- No PFS meta-analysis of ECOG, grade or site count on CDK4/6 therapy turned up; I pooled by hand.
- Flatiron and OPAL papers I opened adjust for these factors but do not report their HRs.

## 7. Sources

**Full text or full tables read:** PMC12933627 (CC BY-NC-ND), PMC10870119 (CC BY-NC-ND), PMC13773643 (CC BY), PMC11504203 (CC BY-NC), PMC12885767 (CC BY-NC-ND), PMC11319386 (CC BY), PMC12505142 (CC BY), PMC12654086 (CC BY), PMC10392820 (CC BY-NC), PMC11653472 (CC BY-NC), PMC12941785 (CC BY), PMC12948174 (CC BY-NC), PMC8297817 (CC BY), PMC12838554 (CC BY), PMC11194199 (CC BY), PMC8053880 (CC BY-NC), PMC12175173 (CC BY), PMC13101646 (CC BY), PMC8342589 (CC BY-NC-ND), PMC13138180 (CC BY-NC; forest plot not seen), PMC13659900 (CC BY), PMC12800960 (CC BY-NC), PMC13822750 (CC BY-NC), PMC13139987 (RIBANNA, CC BY), PMC12146538 (RIBANNA landmark analysis, CC BY-NC-ND), PMC12890713 (459-patient model, CC BY-NC-ND). For most I read tables and the relevant passages, not every page.

**Read through an automated page summary:** PMC6299082 (Di Leo, CC BY), PMC8023855 (MONARCH BMI, all rights reserved, OUP).

**Abstract only:** RIBECCA final results; PARSIFAL (PMC8498933); Turkish BRCA cohort.

**Snippet only:** Ful500 fulvestrant cohort ([PMC5589600](https://pmc.ncbi.nlm.nih.gov/articles/PMC5589600/)): endocrine sensitivity no vs yes, PFS HR 1.66 (1.14-2.43), no CDK4/6 inhibitor.

**Via the companion report 01:** COMPLEEMENT-1 prior-chemotherapy subgroup (PMC9073296), time to progression 18.4 vs 27.1 months overall.

**Licence note.** Only numerical facts are used here. Several papers carry non-commercial licences, which the host advises against for third-party *data or models*. If the team wants to be strict, ESME and MONALEESA (both CC BY-NC-ND) are the two that matter; ask the host whether citing published HRs is acceptable.
