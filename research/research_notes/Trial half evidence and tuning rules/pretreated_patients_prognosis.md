# Prognostic factors for PFS in pretreated HR+/HER2- advanced breast cancer on a CDK4/6 inhibitor plus endocrine therapy (second line or later), with effect sizes

Written 2026-12-30. This file goes beyond `research/literature/02_prognostic_factors.md` (review 02) and `research/literature/01_novartis_ribociclib_studies.md` (review 01). Numbers from those two reviews appear here only as the base of a new calculation, and are marked as such.

How to read the labels:

- **[P]** = a published number, with its source link.
- **[C]** = my calculation from published numbers. The inputs are named.
- **[A]** = my assumption or judgement. Treat it as a starting value to test, not as a fact.

Conventions. HR above 1 means earlier progression. "log-HR" is the natural log of the HR. "Pretreated" means at least one drug therapy for advanced disease before the CDK4/6 inhibitor. "1L, 2L, 3L" mean the CDK4/6 inhibitor was the first, second, third line for advanced disease. All recommended features use documented columns only (setting, start day, end day, best response, reason for stopping, counts). Nothing here asks you to decode a masked column.

## 1. How much higher is the PFS hazard for second-line-or-later use than for first-line use, and does the gap change after the first 3 months?

### Takeaway

After the day-99 landmark, a patient with any prior therapy for advanced disease progresses about 1.65 times as fast as a first-line patient (log-HR 0.50, plausible range 0.35 to 0.70). The gap does not shrink after month 3: in RIBECCA the curves only separate from about month 3 onward.

### Cited Findings

**Table 1.1. Trials. Median PFS in months on the CDK4/6 inhibitor arm. All [P].**

| Source | First line (n) | Pretreated (n) | Note | Link |
|---|---|---|---|---|
| RIBECCA, ribociclib + letrozole | Cohort A: 21.8 (13.9 to 25.3), n=307, 47.6% had an event | Cohort B2: 8.8, n=154, 68.8% had an event. Cohort B as a whole: 11.0 (8.2 to 16.4) | Same drug and partner as the test trial. The report has no Cox hazard ratio by cohort. Already in review 01. | [EJC 2024 abstract](https://doi.org/10.1016/j.ejca.2023.113480); [CSR synopsis](https://portal.dimdi.de/data/ctr/O-4041622-2-0-764FFD-20210219102952.pdf) |
| MONALEESA-3, ribociclib + fulvestrant | 33.6 (27.1 to 41.3), n=237 | 14.6, n=237 | The "second-line" group also holds patients who relapsed within 12 months of adjuvant endocrine therapy and never had therapy for advanced disease. Placebo arm: 19.2 and 9.1. | [NEJM 2020](https://pubmed.ncbi.nlm.nih.gov/31826360/); [ASCO Post](https://ascopost.com/articles/2020/01-january/os-with-the-addition-of-ribociclib-to-fulvestrant-in-hr-positive-her2-negative-advanced-breast-cancer/); [PMC10469877](https://pmc.ncbi.nlm.nih.gov/articles/PMC10469877/) |
| PALOMA-2 against PALOMA-3, palbociclib | 27.6 (22.4 to 30.3), trial n=666 | 11.2 (9.5 to 12.9), trial n=521 | Two different trials. Partner differs (letrozole, fulvestrant). | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| MONARCH 3 against MONARCH 2, abemaciclib | 28.2 | 16.4 | Two different trials. | [PMC8219718](https://pmc.ncbi.nlm.nih.gov/articles/PMC8219718/); [PMC6777264](https://pmc.ncbi.nlm.nih.gov/articles/PMC6777264/) |
| FDA pooled analysis, 7 trials, n=4,200 | CDK4/6 inhibitor + aromatase inhibitor: 28.0 (25.3 to 29.1) | Second line or later with fulvestrant: gain over placebo 6.9 months, HR 0.56 | The abstract gives the treatment effect, not the arm median, for the pretreated group. | [Lancet Oncol 2020](https://pubmed.ncbi.nlm.nih.gov/31859246/) |
| SONIA, randomised first-line against second-line use, n=1,050 | Median time on the CDK4/6 inhibitor 24.6 months | 8.1 months | This is time on drug, not PFS. Overall survival was the same (47.9 against 48.1 months). | [Nature 2024](https://pubmed.ncbi.nlm.nih.gov/39604725/); [PMC12921567](https://pmc.ncbi.nlm.nih.gov/articles/PMC12921567/) |
| Meta-analysis of real-world palbociclib studies | Median of medians 22.5 (19.5 to 31.8), with aromatase inhibitor | 11.5 (6.3 to 15.3), second line with fulvestrant. Beyond second line: 6.4 and 6.0 in two studies | Pooled medians, no hazard ratio. | [PMC12413244](https://pmc.ncbi.nlm.nih.gov/articles/PMC12413244/) |
| TREnd, after 1 or 2 prior endocrine lines, n=115 | none | Palbociclib + endocrine therapy: 10.8 (5.6 to 12.7) | Phase 2. | [PMC6454527](https://pmc.ncbi.nlm.nih.gov/articles/PMC6454527/) |

**Table 1.2. Real-world cohorts not used in review 02. Median PFS in months by line. All [P].**

| Cohort | n | 1L | 2L | 3L or later | Published hazard ratio or note | Link |
|---|---|---|---|---|---|---|
| PRAEGNANT, Germany | 1,136 in registry | 24.7 (11.9 to not reached) | 7.8 (5.8 to 15.4) | 4.2 (3.0 to 14.5) | Lines are counted whatever the drug type. | [PMC7509062](https://pmc.ncbi.nlm.nih.gov/articles/PMC7509062/) |
| Germany, multicentre (Müller) | 448 | 23 | 13 | 11 | Multivariable: each prior line raises the hazard 1.57-fold (HR 1.567, p=0.02). | [PMC9982335](https://pmc.ncbi.nlm.nih.gov/articles/PMC9982335/) |
| Denmark, national | 2,069 (1,554 and 515) | 35.1 (32.6 to 38.6). Palbociclib 32.0, ribociclib 42.4 | Palbociclib 13.6 (11.3 to 16.6), ribociclib 18.5 (12.9 to 24.6), abemaciclib 15.6 | none | The clocks differ: 1L starts at metastatic diagnosis, 2L at first progression. | [PMC11523969](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523969/) |
| POLARIS, USA and Canada, palbociclib | 1,250 (901 and 349) | 20.9 (18.7 to 24.7). With aromatase inhibitor 25.8 (20.7 to 29.5), n=573. With fulvestrant 17.1 (12.9 to 19.4), n=308 | 13.5 (10.6 to 17.1) for 2L or later | | Three steps: 25.8, then 17.1, then 13.5. The later-line group had more de novo disease (35.5% against 24.1%) and more visceral disease (50.5% against 38.3%). | [PMC12311288](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311288/); [PMC12307473](https://pmc.ncbi.nlm.nih.gov/articles/PMC12307473/) |
| Italy, 2 centres | 452 (325, 85, 42) | 29.7 | | | Multivariable, later lines against first: HR 1.35 (1.08 to 1.68). Adjusted for de novo disease and visceral disease. | [PMC12923151](https://pmc.ncbi.nlm.nih.gov/articles/PMC12923151/) |
| HeCOG, Greece | 365 (149, 96, 119) | 18.7 (13.5 to not reached) | 12 (9.6 to not reached) | 7.4 (5.4 to 12.2) | | [PMC7437702](https://pmc.ncbi.nlm.nih.gov/articles/PMC7437702/) |
| Singapore-led Asian cohort | 456 (122 in 1L, 119 in 2L) | 28.17 | 18.37 | 7.73 in 3L, 9.40 in 4L or later | Later line significant in the multivariable model. The HR is only in a figure. | [PMC9772978](https://pmc.ncbi.nlm.nih.gov/articles/PMC9772978/) |
| UK, South-West | 666 (544 and 122) | Palbociclib 31, ribociclib 44 | Palbociclib 12, ribociclib 15.5 (2L or later) | | | [PMC12836663](https://pmc.ncbi.nlm.nih.gov/articles/PMC12836663/) |
| Poland, one centre | 661, 80% first line | 29.0 (22.5 to 38.9) | 13.8 (10.4 to 19.0) | | p below 0.0001 | [PMC12744932](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744932/) |
| Central China, multicentre | 1,008 | 38.0 | 18.8 | | Second line is an independent factor in the Cox model. | [PubMed 42536225](https://pubmed.ncbi.nlm.nih.gov/42536225/) |
| Hunan, China | 344 | 20.8 | 16.3 | 10.1 for 3L to 4L, 5.6 for 5L or later | Multivariable against 5L or later: 1L 0.178 (0.101 to 0.315), 2L 0.310 (0.188 to 0.514), 3L to 4L 0.493 (0.318 to 0.764). | [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| Han population, China, palbociclib | 186 (48 in 1L) | 14.0 | 10.0 for 2L to 3L | 6.2 for 4L to 5L, 3.4 beyond | Multivariable against no prior line: 1 to 2 prior lines 2.03 (0.97 to 4.23), 3 to 4 prior lines 2.77 (1.33 to 5.72), more than 5 prior lines 5.10 (2.48 to 10.50). | [PMC9509029](https://pmc.ncbi.nlm.nih.gov/articles/PMC9509029/) |
| China, multicentre, palbociclib | 190 (83, 41, 66) | 21.0 | 14.0 | 7.0 | | [PMC9678098](https://pmc.ncbi.nlm.nih.gov/articles/PMC9678098/) |
| North-West China, palbociclib | 211 (85, 78, 48) | 14.5 | 10.6 | 8.7 | | [PMC9885675](https://pmc.ncbi.nlm.nih.gov/articles/PMC9885675/) |
| KBCOG-14, Japan, palbociclib | 177 | 13.3 | 8.0 | 5.6 | Time to stopping the drug, not PFS. Multivariable, first line: HR 0.36 (0.16 to 0.72). | [PMC7780165](https://pmc.ncbi.nlm.nih.gov/articles/PMC7780165/) |
| India, 2026 | 143 | 22.2 (16.3 to 27.3) | 13.4 (10.7 to 17.5) | 6.5 (4.7 to 8.5) | Only patients with at least 3 months on the drug were included. This is close to our day-99 landmark. | [PMC13178910](https://pmc.ncbi.nlm.nih.gov/articles/PMC13178910/) |
| Cyprus, one centre | 269 | 31.5 | 26.3 | 21.27 | Univariable 2L against 1L: 1.84 (1.37 to 2.47). The 3L hazard ratios are inconsistent inside the paper. Low trust. | [PMC13171272](https://pmc.ncbi.nlm.nih.gov/articles/PMC13171272/) |
| Croatia, one centre | 160 (33 in 2L or later) | | | | 1L against 2L or later: HR 0.50 (0.3 to 0.9). | [PMC11433485](https://pmc.ncbi.nlm.nih.gov/articles/PMC11433485/) |
| IRIS, 13 countries, palbociclib | 2,954 | 88% progression-free at 12 months (with aromatase inhibitor) | 79% (with fulvestrant) | | US part: 84.1% against 79.8%. Europe part: 88.1% against 79.8%. | [PubMed 36456385](https://pubmed.ncbi.nlm.nih.gov/36456385/); [30391832](https://pubmed.ncbi.nlm.nih.gov/30391832/); [34842454](https://pubmed.ncbi.nlm.nih.gov/34842454/) |
| KBCSG-TR-1316, Japan, score-negative patients only | 272 (179 and 93) | 85.4% at 6 months, 71.3% at 12 months | 84.8% at 6 months, 63.9% at 12 months | | The score itself uses variables we do not have. Only the survival rates by line are used here. | [PMC10587336](https://pmc.ncbi.nlm.nih.gov/articles/PMC10587336/) |
| Italy, 35 centres, palbociclib | 423 (158 and 265) | 12 overall | | | Better PFS with earlier lines. No HR in the abstract. | [PubMed 30536609](https://pubmed.ncbi.nlm.nih.gov/30536609/) |
| Turkey, ribociclib, one centre | 110 | 31.0 overall | | | First line against later line: p=0.148, not significant. | [PubMed 42733172](https://pubmed.ncbi.nlm.nih.gov/42733172/) |

**What happens after month 3. All [P].**

- RIBECCA clinical study report synopsis: "The Kaplan-Meier curves for Cohort A and Cohort B diverged from approximately month 3." [CSR synopsis](https://portal.dimdi.de/data/ctr/O-4041622-2-0-764FFD-20210219102952.pdf)
- RIBECCA progression-free rates at weeks 24, 48 and 72 were 73.1%, 61.9%, 54.5% in cohort A and 63.8%, 47.5%, 39.3% in cohort B2. These are in review 01 and come from the same [CSR synopsis](https://portal.dimdi.de/data/ctr/O-4041622-2-0-764FFD-20210219102952.pdf).
- In the Japanese KBCSG cohort the 6-month rates are almost equal by line (85.4% against 84.8%) and the gap opens only by 12 months (71.3% against 63.9%). [PMC10587336](https://pmc.ncbi.nlm.nih.gov/articles/PMC10587336/)
- The Indian cohort admitted only patients with at least 3 months on the drug and still shows 22.2, 13.4 and 6.5 months by line. [PMC13178910](https://pmc.ncbi.nlm.nih.gov/articles/PMC13178910/)
- Heavily pretreated series give a floor. PALBOCOMP (median 3 prior endocrine and 3 prior chemotherapy lines, n=219): 6.0 months (5.7 to 7.0) [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/). French series with a median of 4 prior lines, n=77: 7.6 months [PubMed 31612291](https://pubmed.ncbi.nlm.nih.gov/31612291/). Compassionate use after 4 or more lines, n=34: 3.1 months [PubMed 29474991](https://pubmed.ncbi.nlm.nih.gov/29474991/).

### Inferences

**Table 1.3. Hazard ratios I derived. All [C].** Method for the interval rows: HR over an interval = ln(S_b(t2)/S_b(t1)) divided by ln(S_a(t2)/S_a(t1)), where S is the published progression-free rate.

| Comparison | Inputs | HR | log-HR |
|---|---|---|---|
| RIBECCA B2 against A, weeks 0 to 24 | 63.8% against 73.1% | 1.43 | 0.36 |
| RIBECCA B2 against A, weeks 24 to 48 | 63.8 to 47.5% against 73.1 to 61.9% | 1.77 | 0.57 |
| RIBECCA B2 against A, weeks 48 to 72 | 47.5 to 39.3% against 61.9 to 54.5% | 1.49 | 0.40 |
| RIBECCA B2 against A, weeks 24 to 72 | combined | **1.65** | **0.50** |
| RIBECCA B2 against A, whole period to week 72 | 39.3% against 54.5% | 1.54 | 0.43 |
| RIBECCA ratio of medians | 21.8 / 8.8 | 2.48 | 0.91 |
| KBCSG 2L against 1L, months 0 to 6 | 84.8% against 85.4% | 1.04 | 0.04 |
| KBCSG 2L against 1L, months 6 to 12 | see Table 1.2 | 1.57 | 0.45 |
| IRIS pooled, 12-month cumulative hazard | 79% against 88% | 1.84 | 0.61 |
| IRIS USA, IRIS Europe | 79.8% against 84.1%; 79.8% against 88.1% | 1.30; 1.78 | 0.26; 0.58 |
| India (3-month survivors), 2L against 1L, ratio of medians | 22.2 / 13.4 | 1.66 | 0.50 |
| POLARIS ratio of medians, 1L with aromatase inhibitor against 1L with fulvestrant against 2L or later | 25.8, 17.1, 13.5 | 1.51 and 1.91 | 0.41 and 0.65 |
| Ratio of medians 1L / 2L, geometric mean over 21 comparisons in Tables 1.1 and 1.2 | range 1.20 to 3.17 | 1.92 | 0.65 |
| Random-effects pool of adjusted "later line against first line" hazard ratios, 9 cohorts | Italy 1.35, Costa Rica 1.82, Dongting 1.81, Jordan 2.47, one-centre 2.04, India 2021 2.00, Croatia 2.00, Han 2.03, Cyprus 1.84 (univariable). Five of these come from review 02. Q=7.65 on 8 degrees of freedom, no excess spread. | 1.71 (1.51 to 1.93) | 0.54 |

- **The ratio of medians overstates the hazard ratio.** In RIBECCA the ratio of medians is 2.48, but the hazard ratio built from the survival rates is 1.5 to 1.8. A median is driven by where the curve crosses 50%, and the pretreated curve crosses early. Use the interval values. [C]
- **The gap does not shrink after month 3.** RIBECCA: 1.43 before week 24 and 1.65 after. KBCSG: 1.04 before month 6 and 1.57 after. The CSR says the curves part from about month 3. So the landmark at day 99 does not remove the effect. It removes the period in which the effect is weakest. [C]
- **The pooled adjusted value (1.71) is an upper guide, not the target.** Most of those cohorts compare "second line or later" with first line, so they include third and later lines, which RIBECCA allowed only in a limited way (review 01: at most one chemotherapy line and two endocrine lines for advanced disease). They also start the clock at day 0. The best-adjusted single estimate is the Italian one, 1.35. [C]
- **Central value.** RIBECCA after week 24 gives 1.65, unadjusted. The Indian 3-month-survivor cohort gives 1.66, unadjusted. Adjusted cohorts give 1.35 to 2.0. I recommend log-HR 0.50 (HR 1.65) for "any prior line for advanced disease", range 0.35 to 0.70. This agrees with the starting value in review 01 (HR 1.6) and now rests on more sources. [A]
- **What the flag is worth in the trial C-index.** About 29% of RIBECCA patients still at risk at week 24 are in cohort B2 (154 x 0.638 out of 307 x 0.731 + 26 x 0.670 + 154 x 0.638). With a share p of pretreated patients, the share of patient pairs that cross the two groups is 2p(1-p), about 41%. With HR 1.65 the pretreated patient progresses first in 1.65 / 2.65 = 62% of such pairs. A model that knows only this flag would score about C = 0.5 + 2p(1-p)(HR/(1+HR) - 0.5) = 0.55. This formula assumes proportional hazards and ignores censoring, so read it as a rough size only. [C]
- **How precise would a fitted coefficient be?** With 27 pretreated training patients the standard error of a fitted log-HR is roughly 1 / sqrt(events in that group). With 15 to 20 events that is 0.22 to 0.26. The published value has a range of about plus or minus 0.15. So the published value should dominate; the training data can only nudge it. The event count is my assumption. [A]

### Gaps

- RIBECCA: no published Cox hazard ratio for cohort B2 against cohort A, crude or adjusted. The full paper is behind a paywall ([doi](https://doi.org/10.1016/j.ejca.2023.113480)); only the abstract and the CSR synopsis were read. No progression-free rate at week 12 by cohort was found, so the hazard ratio between day 99 and week 24 is not known.
- MONARCH 2: arm medians for the "first-line" and "second-line" subgroups were not found ([PubMed 34376533](https://pubmed.ncbi.nlm.nih.gov/34376533/) gives only the treatment effects).
- CompLEEment-1: no PFS split by line beyond the prior-chemotherapy split already in review 01.
- Flatiron (line-specific palbociclib + fulvestrant), OPAL by line, SONABRE by line, PALOMAGE pretreated cohort: no line-specific PFS found. P-REALITY is first line only.
- RIBANNA is left out on purpose. Review 02 warns it may be the source of the training data.

## 2. Dose-response by number of prior lines for advanced disease (1, 2, 3 or more)

### Takeaway

Risk rises with every prior line. The first prior line adds about 0.5 on the log scale and each further line adds about 0.3 (range 0.15 to 0.45). RIBECCA allowed at most three prior lines, so the top of the scale is about HR 3.

### Cited Findings

**Table 2.1. Published hazard ratios by number of lines. All [P].**

| Source | n | Contrast | HR (95% CI) | Adjusted? | Link |
|---|---|---|---|---|---|
| Han population, palbociclib | 186 | 1 to 2 prior lines against none | 2.03 (0.97 to 4.23) | Yes | [PMC9509029](https://pmc.ncbi.nlm.nih.gov/articles/PMC9509029/) |
| | | 3 to 4 prior lines against none | 2.77 (1.33 to 5.72) | Yes | |
| | | more than 5 prior lines against none | 5.10 (2.48 to 10.50) | Yes | |
| Hunan nomogram | 344 | 1L, 2L, 3L to 4L against 5L or later | 0.178, 0.310, 0.493 | Yes | [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| Germany, multicentre (Müller) | 448 | per prior line | 1.567 (p=0.02) | Yes | [PMC9982335](https://pmc.ncbi.nlm.nih.gov/articles/PMC9982335/) |
| Turkey, palbociclib or ribociclib | 120 | per additional line | 1.28 (1.16 to 1.41) univariable; 1.52 (1.28 to 1.81) multivariable | Both | [PMC11941151](https://pmc.ncbi.nlm.nih.gov/articles/PMC11941151/) |
| Sweden, one centre | 88 | number of prior chemotherapy lines | 3.28 (1.50 to 7.16) | Yes | [PubMed 32783667](https://pubmed.ncbi.nlm.nih.gov/32783667/) |
| India, 2026 | 143 | number of prior chemotherapy lines | 1.744 (1.067 to 2.948) | Yes | [PMC13178910](https://pmc.ncbi.nlm.nih.gov/articles/PMC13178910/) |
| MONARCH 2, exploratory | 669 | number of prior endocrine lines, 1 against 2 | not prognostic, univariate p=0.2944 | No | [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/) |

- Medians by line fall step by step in every cohort of Table 1.2: PRAEGNANT 24.7, 7.8, 4.2; HeCOG 18.7, 12, 7.4; Singapore-led cohort 28.17, 18.37, 7.73; China multicentre 21.0, 14.0, 7.0; India 22.2, 13.4, 6.5; Hunan 20.8, 16.3, 10.1, 5.6; Han 14.0, 10.0, 6.2, 3.4. Links are in Table 1.2. [P]
- PALOMA-3: patients who stayed on palbociclib + fulvestrant for 18 months or more were less heavily pretreated. 69% of them had 2 or fewer prior therapies, against 56% of the others. [PubMed 30308388](https://pubmed.ncbi.nlm.nih.gov/30308388/) [P]
- Abemaciclib after chemotherapy, Japan, n=181: patients with 1 or 2 prior chemotherapy regimens had significantly longer PFS than those with 3 or more. [PubMed 42406276](https://pubmed.ncbi.nlm.nih.gov/42406276/) [P]
- French heavily pretreated series: PFS fell with the number of prior lines for metastatic disease. [PubMed 31612291](https://pubmed.ncbi.nlm.nih.gov/31612291/) [P]
- Conflict between sources: MONARCH 2 found no effect of one against two prior endocrine lines. The real-world cohorts all find a clear step. By design MONARCH 2 took patients with at most one endocrine line and no chemotherapy for advanced disease ([PMC6777264](https://pmc.ncbi.nlm.nih.gov/articles/PMC6777264/)), so its range of lines was narrow. That may explain the difference. [A]
- The Turkish paper is internally inconsistent. It reports later-line use as HR 1.2 in univariable and 0.74 in multivariable analysis, next to the per-line values above. Low trust. [PMC11941151](https://pmc.ncbi.nlm.nih.gov/articles/PMC11941151/)

### Inferences

**Table 2.2. Derived steps. All [C].**

| Quantity | Inputs | HR | log-HR |
|---|---|---|---|
| Hunan, re-based to first line: 2L | 0.310 / 0.178 | 1.74 | 0.55 |
| Hunan, re-based: 3L to 4L | 0.493 / 0.178 | 2.77 | 1.02 |
| Hunan, re-based: 5L or later | 1 / 0.178 | 5.62 | 1.73 |
| Han, step from "1 to 2" to "3 to 4" prior lines (about two lines) | 2.77 / 2.03 | 1.36 | 0.31 |
| Hunan, step from 2L to "3L to 4L" (about 1.5 lines) | 2.77 / 1.74 | 1.59 | 0.47 |
| Per-line HR, inverse-variance pool of Müller and Turkey | 1.567 and 1.52 | 1.53 | 0.42 |
| Ratio of medians 2L / 3L or later, geometric mean over 9 cohorts | range 1.18 to 2.38 | 1.57 | 0.45 |
| India 3-month survivors, 3L against 2L | 13.4 / 6.5 | 2.06 | 0.72 |

- **Shape.** The first prior line costs the most (about 0.5). Later steps are smaller per line in the adjusted models: 0.31 for two lines in Han, 0.47 for about 1.5 lines in Hunan. Crude median ratios give 0.45 per step, but "3L or later" groups hold many patients with four or more lines, so that value is too high for a single step. [C]
- **Recommended.** 0.30 per additional prior line after the first (range 0.15 to 0.45). Totals: one prior line 0.50, two 0.80, three or more 1.10. Cap the line term at 1.10 (HR 3.0). Han (2.77 for 3 to 4 prior lines) and Hunan (2.77 for 3L to 4L) support that cap. [A]
- **Count lines from documented columns only.** A line is one therapy episode with setting "advanced" (use start and end days to merge drugs given together). The count does not need the drug class. PRAEGNANT counted lines whatever the drug type and still found 24.7, 7.8 and 4.2 months. [P for PRAEGNANT, A for the rule]

### Gaps

- PALOMA-3 and MONARCH 2: no published PFS medians or hazard ratios by exact number of prior lines for advanced disease.
- RIBECCA: no outcome split by number of prior lines inside cohort B2.
- No source gives a hazard ratio for exactly "2 prior lines against 1" in a cohort limited to three lines, which is the RIBECCA situation.

## 3. Factors that can be computed from a prior-therapy table

### Takeaway

The one well-supported factor is whether the last line for advanced disease worked: no clinical benefit or a duration under 6 months carries HR about 1.5 (log-HR 0.40, range 0.15 to 0.70). For the gap before the CDK4/6 inhibitor, for the reason for stopping, and for time since metastatic diagnosis there is no direct published effect size.

### Cited Findings

**Table 3.1. Evidence by factor. All [P].**

| Factor | Finding | Link |
|---|---|---|
| Benefit from prior endocrine therapy (PALOMA-3 stratification factor) | Definition: complete response, partial response or stable disease for at least 24 weeks on at least one prior endocrine regimen for advanced disease, or at least 24 months of adjuvant endocrine therapy before recurrence. | [PMC8342589](https://pmc.ncbi.nlm.nih.gov/articles/PMC8342589/) |
| Same | Palbociclib arm median PFS: 12.0 (11.1 to 13.9) if sensitive (412 of 521 patients, 79%) against 7.4 (5.5 to 11.1) if resistant (109 patients, 21%). | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| Duration of the prior line | PALBOCOMP, heavily pretreated: prior fulvestrant for more than 6 months (n=100) against 6 months or less (n=61): PFS HR 1.93 (1.37 to 2.73), OS HR 1.70 (1.14 to 2.55), in favour of the longer duration. | [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/) |
| Same | PALBOCOMP: duration of prior tamoxifen or aromatase inhibitor for metastatic disease, 6 months or less against more: HR 1.25 (p=0.39) and 1.18 (p=0.56). Not significant. | [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/) |
| Same | TREnd: adding endocrine therapy to palbociclib helped only when the prior endocrine line had lasted more than 6 months (HR 0.53, 0.3 to 0.9). This is a treatment effect, not a prognostic effect. | [PMC6454527](https://pmc.ncbi.nlm.nih.gov/articles/PMC6454527/) |
| Primary against acquired resistance, mixed adjuvant and metastatic definition | Zhejiang nomogram, n=214: acquired against primary resistance HR 0.458 (0.284 to 0.738), multivariable. Acquired = adjuvant endocrine therapy for more than 2 years or first-line endocrine therapy for more than 6 months. | [PMC10762987](https://pmc.ncbi.nlm.nih.gov/articles/PMC10762987/) |
| Same | China multicentre, n=190: endocrine-naive 23.0 months, acquired resistance 12.0 (n=76), primary resistance 6.0 (n=45). Primary = relapse within 2 years of adjuvant therapy or progression within 6 months of the last palliative endocrine therapy. | [PMC9678098](https://pmc.ncbi.nlm.nih.gov/articles/PMC9678098/) |
| Same | MONARCH 2 (25% primary resistance): primary against secondary resistance not prognostic for PFS, univariate p=0.1142. Whether the last endocrine line was adjuvant or metastatic: p=0.6673. | [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/) |
| Resistance in first-line cohorts | Korea KCSG BR21-15, n=1,017: secondary against primary resistance 26.8 against 14.5 months (p=0.004). Treatment-free interval of 12 months or more against less: a trend, not significant. | [PMC12100939](https://pmc.ncbi.nlm.nih.gov/articles/PMC12100939/) |
| Same | Italy, first-line subset: primary resistance HR 2.21 and secondary resistance HR 2.26 (1.56 to 3.27), both against no prior endocrine therapy. | [PMC12923151](https://pmc.ncbi.nlm.nih.gov/articles/PMC12923151/) |
| Same | Denmark, first line: endocrine-sensitive 40.2 (37.1 to 45.2) against resistant 21.6 (19.1 to 26.0). | [PMC11523969](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523969/) |
| Interval from end of adjuvant therapy to relapse | PALOMA-2, palbociclib arm: disease-free interval of 12 months or less 16.6 (13.9 to 24.2); more than 12 months 30.3; more than 24 months 38.5; de novo 27.9 (22.1 to 33.4). | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| Same, counted from the last (neo)adjuvant therapy of any type | POLARIS first line, interval of 12 months or less against more. Prior endocrine therapy only: 21.0 (n=56) against 31.3 (n=74). Prior endocrine therapy and chemotherapy: 14.6 (n=133) against 29.0 (n=122). Prior chemotherapy only: 22.1 (n=26) against 14.5 (n=118), the reverse. | [PMC12307473](https://pmc.ncbi.nlm.nih.gov/articles/PMC12307473/) |
| Same | MONARCH 3: treatment-free interval under 36 months was a poor-prognosis factor (p=0.0225). | [PMC8219718](https://pmc.ncbi.nlm.nih.gov/articles/PMC8219718/) |
| Early relapse without therapy for advanced disease | PALOMA-3, palbociclib arm: patients with no prior therapy of any kind for advanced disease (n=115, 22%) had 11.0 months (7.3 to 13.2). The whole arm had 11.2. | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| Prior line ended without progression | Abemaciclib after chemotherapy, Japan, n=181: 13.8 months when given as maintenance after chemotherapy with no progression, against 10.3 for the whole cohort. | [PubMed 42406276](https://pubmed.ncbi.nlm.nih.gov/42406276/) |

### Inferences

**Table 3.2. Derived effect sizes. All [C].**

| Factor | Inputs | HR | log-HR |
|---|---|---|---|
| No benefit from prior endocrine therapy, PALOMA-3, ratio of medians | 12.0 / 7.4 | 1.62 | 0.48 |
| Short prior fulvestrant (6 months or less), PALBOCOMP | published | 1.93 | 0.66 |
| Short prior tamoxifen or aromatase inhibitor, PALBOCOMP | published | 1.25; 1.18 | 0.22; 0.17 |
| Primary against acquired resistance, Zhejiang | 1 / 0.458 | 2.18 | 0.78 |
| Primary against acquired resistance, China multicentre, ratio of medians | 12.0 / 6.0 | 2.00 | 0.69 |
| Primary against secondary resistance, Korea first line, ratio of medians | 26.8 / 14.5 | 1.85 | 0.61 |
| Resistant against sensitive, Denmark first line, ratio of medians | 40.2 / 21.6 | 1.86 | 0.62 |
| Short against long disease-free interval, PALOMA-2, ratio of medians | 30.3 / 16.6 | 1.83 | 0.60 |
| Short against long treatment-free interval, POLARIS, endocrine only; endocrine + chemotherapy | 31.3 / 21.0; 29.0 / 14.6 | 1.49; 1.99 | 0.40; 0.69 |
| Maintenance (no progression on prior line) against whole cohort, Japan | 13.8 / 10.3 | 0.75 | -0.29 |

How each feature can be built from documented columns, and the value I suggest:

| Feature (documented columns used) | Suggested log-HR | Range | Basis |
|---|---|---|---|
| **No clinical benefit on the last advanced line.** True if best response is progressive disease, or if the line lasted under 6 months (end day minus start day) and was stopped for progression. | +0.40 | 0.15 to 0.70 | The six log values in the first five rows of Table 3.2 run from 0.17 to 0.78 and average 0.50. MONARCH 2 found no significant effect. I shrink the average because most are crude ratios of medians. [A] |
| **Best response on the last advanced line, as its own factor.** | none on its own | | No CDK4/6 inhibitor study reports it apart from duration. The PALOMA-3 definition merges both. Use the merged feature above. Do not add both. [A] |
| **Last advanced line stopped for a reason other than progression** (for example toxicity or planned end). | -0.20 | -0.40 to 0 | Indirect only: the Japanese maintenance group (-0.29 against a cohort that contains it). No direct hazard ratio. [A] |
| **Days from end of the last advanced line to start of the CDK4/6 inhibitor.** | 0 | -0.15 to +0.15 | No evidence found. [A] |
| **Days from first therapy for advanced disease to start of the CDK4/6 inhibitor** (a stand-in for time since metastatic diagnosis). | 0 as a main effect | -0.15 to +0.15 | No direct evidence. It mixes two opposite things: a long time with one line means a line that worked; a long time with three lines means three failures. Use the line count and the last-line benefit instead. [A] |
| **Relapse within 12 months of the end of adjuvant drug therapy, or during it** (from adjuvant start and end days and the days since initial diagnosis). Class-agnostic version as in POLARIS. | In first-line patients: keep the review 02 value (0.45). In pretreated patients: about 0.15 | 0 to 0.30 in pretreated | In first line the effect is 0.4 to 0.7. In pretreated patients MONARCH 2 found no significant effect, and the signal moves to the response to the last advanced line. [A] |

- **Early relapsers behave like pretreated patients.** In PALOMA-3, patients with no therapy for advanced disease (they entered through relapse on or soon after adjuvant endocrine therapy) had 11.0 months, the same as the whole pretreated trial (11.2). In POLARIS, first-line patients who got fulvestrant (mostly after adjuvant endocrine therapy) had 17.1 months, between first-line aromatase inhibitor (25.8) and later line (13.5). So "short interval after adjuvant therapy" and "pretreated" measure overlapping risk. Do not stack both at full size for the same patient. [C]
- **The POLARIS reversal is a warning.** With prior chemotherapy only, the short-interval group did better (22.1 against 14.5 months, n=26 against 118). The interval rule is not safe for every history. This supports shrinking it, and argues against any attempt to tune it by drug class. [C]

### Gaps

- No CDK4/6 inhibitor study was found that reports a hazard ratio for: (a) the time between the end of the last line and the start of the CDK4/6 inhibitor; (b) best response to the prior line as a separate factor; (c) stopping the prior line for progression against toxicity; (d) time from first metastatic diagnosis to the start of a second-line CDK4/6 inhibitor.
- MONARCH 2: the size of the primary-resistance effect on PFS within an arm is not published, only the p-value.
- The Danish paper reports the endocrine-sensitivity effect for first line only. Its second-line result by sensitivity was not found in the main text.
- All "resistance" definitions in the sources are about endocrine therapy. Our version uses any drug therapy, because the class is masked. No study validates that exact version, except POLARIS for the adjuvant interval.

## 4. Do the usual baseline factors have the same effect size in pretreated patients as in first-line patients?

### Takeaway

ECOG, grade and number of sites keep about the same relative effect in pretreated patients, so the first-line values from review 02 can be reused. Age and menopausal status carry almost no signal in pretreated patients. No formal interaction test between line and a baseline factor was found.

### Cited Findings

**Table 4.1. Factor by factor. All [P] unless marked.**

| Factor | First-line evidence | Pretreated evidence | Link |
|---|---|---|---|
| ECOG, grade | MONARCH 2 + MONARCH 3 pooled, over 1,000 patients, stratified by study: ECOG (p=0.0020) and grade (p=0.0017) are independent factors and are common to both trial populations. No interaction with treatment. | same analysis | [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/) |
| ECOG | MONALEESA pooled OS HR 1.52 (review 02) | PALOMA-3 OS HR 1.44 (review 02). Hunan cohort, about three quarters pretreated: PFS HR 1.416 (1.003 to 2.000). | [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| Number of sites, 1 against 2 or more, POLARIS medians | 29.0 against 20.7 (aromatase inhibitor); 18.2 against 13.1 (fulvestrant) | 17.3 against 11.6 (aromatase inhibitor); 14.8 against 11.6 (fulvestrant) | [PMC12311288](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311288/) |
| Number of sites | | PALOMA-3: 40% of long-term responders had one disease site, against 29% of the others. | [PubMed 30308388](https://pubmed.ncbi.nlm.nih.gov/30308388/) |
| Visceral against non-visceral (shown only to compare sizes; site identity is masked for us and is not used) | PALOMA-2: 19.3 against 35.9 months | PALOMA-3: 9.2 against 16.6 months | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| Age, under 65 against 65 or older, POLARIS medians | 21.7 against 29.5 (aromatase inhibitor); 15.9 against 18.3 (fulvestrant) | 13.1 against 13.2; 13.5 against 13.7 | [PMC12311288](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311288/) |
| Age | MONARCH 2 + 3 pooled: not prognostic, p=0.93 | PALBOCOMP: no difference at 70 years. Zhejiang, mostly pretreated: age 60 or older HR 0.483. | [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/); [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/); [PMC10762987](https://pmc.ncbi.nlm.nih.gov/articles/PMC10762987/) |
| Menopausal status | Hunan: 1.046, univariable | PALOMA-3: pre- and perimenopausal patients (n=108) 11.3 months, against 11.2 for the whole arm. | [PMC8342589](https://pmc.ncbi.nlm.nih.gov/articles/PMC8342589/); [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| De novo disease | MONARCH 2 + 3 pooled: not prognostic, univariate p=0.93. Italy, all lines, multivariable: 0.62 (0.41 to 0.92). Hunan, univariable: 0.955. | HeCOG: de novo patients in third line or later (n=23) had 13.7 months (3.4 to 14.7), against 7.4 for all third-line-or-later patients. | [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/); [PMC12923151](https://pmc.ncbi.nlm.nih.gov/articles/PMC12923151/); [PMC7437702](https://pmc.ncbi.nlm.nih.gov/articles/PMC7437702/) |
| All conventional factors in very late lines | | PALBOCOMP (median 3 prior endocrine and 3 prior chemotherapy lines): no PFS difference by age, visceral disease, endocrine partner, prior fulvestrant, prior everolimus or prior chemotherapy. | [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/) |
| Which factor is strongest | FDA model on pooled trials: for endocrine therapy alone the strongest predictors were menopausal status and line; for endocrine therapy plus CDK4/6 inhibitor the strongest was grade. | | [PMC8807021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8807021/) |
| RIBECCA, all cohorts together | Abstract: higher ECOG, higher grade and negative progesterone receptor were unfavourable. | same model | [EJC 2024 abstract](https://doi.org/10.1016/j.ejca.2023.113480) |

### Inferences

**Table 4.2. Relative effect by line. All [C], ratios of the medians in Table 4.1.**

| Factor | First line | Pretreated | Reading |
|---|---|---|---|
| 2 or more sites against 1, POLARIS | 1.40 and 1.39 | 1.49 and 1.28 | Same size. |
| Visceral against non-visceral, PALOMA | 1.86 | 1.80 | Same size. |
| Under 65 against 65 or older, POLARIS | 1.36 and 1.15 | 1.01 and 1.01 | Present in first line, gone in later lines. |

- **Reuse the first-line values for ECOG, grade and number of sites.** The relative effects match across lines in the only places where both can be compared. [C]
- **Set age and menopausal status to zero inside the pretreated group.** POLARIS and PALOMA-3 show no effect there. Zhejiang disagrees on age (younger is worse), so a small range around zero is fair: plus or minus 0.10. [A]
- **De novo disease in pretreated patients: do not enlarge the first-line value.** HeCOG suggests de novo patients do well even in late lines, but that rests on 23 patients, and the pooled MONARCH analysis found no effect. A pretreated de novo patient has, by definition, no adjuvant history, so none of the adjuvant-interval features apply to them. [A]
- **Expect flatter effects in the most pretreated patients.** PALBOCOMP shows the usual factors stop separating patients after many lines. RIBECCA's limit of three lines makes this a small concern. [C]
- **For a de novo pretreated patient, "days since initial diagnosis" equals time since metastatic diagnosis.** It is then a documented measure of how long the earlier lines lasted in total. Longer should be better, in line with the duration finding in section 3. No study tests this directly. [A]

### Gaps

- No published interaction test (line of therapy by ECOG, grade, sites, age, de novo or menopausal status) was found in any CDK4/6 inhibitor cohort.
- RIBECCA multivariable hazard ratios, and whether they were fitted by cohort, are in the paywalled full text only.
- MONARCH 2 and PALOMA-3 PFS hazard ratios for grade and ECOG within the CDK4/6 inhibitor arm alone were not found; only pooled or OS values.

## 5. Published prognostic scores and nomograms for PFS on CDK4/6 inhibitors

### Takeaway

No clinical nomogram for PFS on a CDK4/6 inhibitor has been validated on an outside cohort. The published ones reach C about 0.70 to 0.72 with variables we mostly lack; of the variables we do have, line of therapy carries the most weight, then ECOG.

### Cited Findings

**Table 5.1. Models beyond those in review 02. All [P].**

| Model | n | Variables kept, HR (95% CI) | Performance | Validation | Link |
|---|---|---|---|---|---|
| Hunan nomogram, any line (about 27% first line) | 344 | Line of therapy (Table 2.1). Visceral disease 1.469 (1.079 to 1.999). ECOG 1 or more 1.416 (1.003 to 2.000). ER above 80% 0.691. PR above 10% 0.725. Ki-67 above 30% 1.888. | C 0.714 (0.640 to 0.787) in training, 0.713 in validation | Internal bootstrap only | [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) |
| Zhejiang palbociclib nomogram | 214 (161 training, 53 validation) | Age 60 or older 0.483. PR 0.595. Ki-67 1.895. Luminal B 1.563. Prior chemotherapy for metastatic disease 2.104 (1.438 to 3.078). Acquired against primary endocrine resistance 0.458 (0.284 to 0.738). Number of visceral sites 1.559. Liver 2.172. Line of palbociclib was dropped (p=0.076). | AUC at 6, 12, 18 months: 0.771, 0.783, 0.790 in training; 0.720, 0.766, 0.754 in validation | Internal split only | [PMC10762987](https://pmc.ncbi.nlm.nih.gov/articles/PMC10762987/) |
| Nanjing nomogram | 66 | Liver metastases, primary endocrine resistance, chemotherapy lines after metastasis, endocrine lines, number of metastatic sites, time since last receptor test. | C 0.697 at 6 months, 0.721 at 12 months | Internal only | [PubMed 37078217](https://pubmed.ncbi.nlm.nih.gov/37078217/) |
| Central China, Cox and machine learning, first and second line | 1,008 | Luminal B, liver metastases, second line, HER2 1+, disease-free interval. | Cox AUC 0.731, 0.719, 0.704. Boosting and random survival forest were only moderate in validation. | Internal 7:3 split | [PubMed 42536225](https://pubmed.ncbi.nlm.nih.gov/42536225/) |
| FDA model on pooled trial data | 7 trials | Grade was the strongest predictor with endocrine therapy plus CDK4/6 inhibitor. | PFS prediction accuracy 62% | None reported in the abstract | [PMC8807021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8807021/) |
| KBCSG score, Japan | 272 | Built on receptor-based variables. HR 2.74 (1.49 to 5.03) in first line, 4.21 (1.99 to 8.93) in second line. | not given as C-index | None | [PMC10587336](https://pmc.ncbi.nlm.nih.gov/articles/PMC10587336/) |

- Hunan, tested but not kept: age, de novo against recurrent (0.955, univariable), menopausal status (1.046), adjuvant chemotherapy (1.057), adjuvant endocrine therapy (1.122), adjuvant radiotherapy (1.294, 0.941 to 1.781). [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) [P]
- Review 02 already lists three more models (a 459-patient model with C 0.74, the Costa Rican model with C 0.62, and one with 0.728). They are not repeated here.

### Inferences

**Table 5.2. Coefficients (log-HR) from the two models that publish hazard ratios. All [C], natural log of the values in Table 5.1 and Table 2.2.**

| Variable | Hunan | Zhejiang | Can we build it from documented columns? |
|---|---|---|---|
| Line: 2L, 3L to 4L, 5L or later against 1L | 0.55, 1.02, 1.73 | dropped | Yes (count of advanced lines) |
| Prior chemotherapy for metastatic disease | | 0.74 | No (class is masked) |
| Primary against acquired endocrine resistance | | 0.78 | Partly (duration and response of the last line, any class) |
| Liver metastases | | 0.78 | No (site identity is masked) |
| Visceral disease or number of visceral sites | 0.38 | 0.44 | No. Only the total number of sites is documented. |
| ECOG 1 or more | 0.35 | | Yes |
| Ki-67 high | 0.64 | 0.64 | No |
| ER high, PR high | -0.37, -0.32 | PR -0.52 | No |
| Luminal B | | 0.45 | No |
| Age 60 or older | | -0.73 | Yes (age group) |

- **Heaviest weights overall:** line of therapy (0.55 to 1.73), liver metastases (0.78), primary endocrine resistance (0.78), prior chemotherapy for metastatic disease (0.74), Ki-67 (0.64). [C]
- **Heaviest weights among what we can build:** line of therapy first, then the "did the last line work" proxy, then ECOG. [C]
- **The published C of 0.70 to 0.72 is not reachable with our columns.** Those models lean on receptor levels, Ki-67 and liver disease. Review 02 reached the same view from other models. [A]
- **Treat every coefficient as soft.** No model has outside validation. Zhejiang's age effect (-0.73) is far from the zero seen in POLARIS and MONARCH. I would not import it. [A]

### Gaps

- No externally validated nomogram for PFS on a CDK4/6 inhibitor was found, in any line.
- No nomogram built only on pretreated patients was found.
- The RIBECCA paper's title names "prognosis prediction", but its model details are in the paywalled full text ([doi](https://doi.org/10.1016/j.ejca.2023.113480)).
- The Singapore-led and Central China papers give hazard ratios only in figures or in the full text, which were not extracted.

## 6. Masked drug classes: how much is lost by knowing only that there was a prior line, not whether it was endocrine therapy or chemotherapy?

### Takeaway

Little is lost at the first level: one prior line of either kind costs about the same (log-HR roughly 0.4 to 0.5). Inside the pretreated group, a history that includes chemotherapy is worse than an endocrine-only history by about 0.3, and missing that costs only about 0.003 to 0.007 of the trial C-index.

### Cited Findings

**Table 6.1. Studies that show a combined and a split effect. All [P].**

| Source | Combined (class not used) | Split by class | Link |
|---|---|---|---|
| PALOMA-3, palbociclib arm | Whole arm 11.2 months | No prior chemotherapy for advanced disease: 12.9 (11.0 to 15.0), 344 of 521 patients. Prior chemotherapy for advanced disease: 9.5 (7.3 to 11.3), 177 patients. | [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) |
| POLARIS, second line or later | All 349 patients: 13.5 (10.6 to 17.1) | Prior endocrine therapy only: 19.8 (13.2 to 31.2), 21.5%. Chemotherapy only: 15.5 (9.4 to not estimable), 16.6%. Both: 11.6, 41.3%. Other: 9.4. The classes count adjuvant and metastatic treatment together. | [PMC12307473](https://pmc.ncbi.nlm.nih.gov/articles/PMC12307473/) |
| Zhejiang nomogram | Line of palbociclib: significant alone (p below 0.01), dropped once the split variables enter (p=0.076) | Prior chemotherapy for metastatic disease 2.104 (1.438 to 3.078); endocrine sensitivity 0.458 | [PMC10762987](https://pmc.ncbi.nlm.nih.gov/articles/PMC10762987/) |
| India, 2026 | Medians by line 22.2, 13.4, 6.5 | Number of prior chemotherapy lines: 1.744 (1.067 to 2.948) | [PMC13178910](https://pmc.ncbi.nlm.nih.gov/articles/PMC13178910/) |
| Jordan, ribociclib (from review 02) | Second line or later against first: 2.47 (1.44 to 4.22) | Prior chemotherapy yes against no: 0.74 (0.42 to 1.29), not adverse. Review 02 does not say in which setting the chemotherapy was given. | [PMC10392820](https://pmc.ncbi.nlm.nih.gov/articles/PMC10392820/) |
| PRAEGNANT | Lines counted whatever the type: 24.7, 7.8, 4.2 | not split | [PMC7509062](https://pmc.ncbi.nlm.nih.gov/articles/PMC7509062/) |
| Germany, multicentre | Per prior line of any therapy: 1.567 | not split | [PMC9982335](https://pmc.ncbi.nlm.nih.gov/articles/PMC9982335/) |
| PALBOCOMP, heavily pretreated | | No PFS difference by prior chemotherapy | [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/) |
| Sweden | | Number of prior chemotherapy lines 3.28 (1.50 to 7.16), n=88 | [PubMed 32783667](https://pubmed.ncbi.nlm.nih.gov/32783667/) |

- CompLEEment-1 (already in review 01): patients with prior chemotherapy for advanced disease had 18.4 months against 27.1 for the whole first-line endocrine population. That is a one-line, chemotherapy-only penalty.

### Inferences

**Table 6.2. Size of the split. All [C].**

| Contrast | Inputs | HR | log-HR |
|---|---|---|---|
| PALOMA-3, prior chemotherapy for advanced disease against none | 12.9 / 9.5 | 1.36 | 0.31 |
| POLARIS, chemotherapy only against endocrine only | 19.8 / 15.5 | 1.28 | 0.24 |
| POLARIS, both against endocrine only | 19.8 / 11.6 | 1.71 | 0.53 |
| Zhejiang, prior chemotherapy for metastatic disease | published | 2.10 | 0.74 |
| CompLEEment-1, one prior chemotherapy line against first line | 27.1 / 18.4 | 1.47 | 0.39 |

- **One prior line costs about the same whatever its class.** A chemotherapy-only prior line costs about 0.39 (CompLEEment-1). The mixed RIBECCA pretreated cohort costs about 0.50 (Table 1.3). So the flag "any prior line for advanced disease" captures the first-order effect without the class. [C]
- **The split is a second-order effect of about 0.3.** PALOMA-3 gives 0.31, POLARIS 0.24 to 0.53. Zhejiang's 0.74 is the high outlier and Jordan and PALBOCOMP find nothing. If about one third of pretreated patients had chemotherapy (34% in PALOMA-3), the split would move them by about +0.20 and the others by about -0.10 around the group mean. [C]
- **Cost in C-index.** Pairs with both patients pretreated are about p squared, or 8 to 9% of all trial pairs when p is 0.29. A binary split with 34% prevalence and HR 1.36 to 2.1 would raise concordance inside those pairs by 0.034 to 0.080. Times 8.4% of pairs, that is 0.003 to 0.007 of the trial C-index. Same approximation as in section 1. [C]
- **Part of that is recovered without the class.** Patients with both endocrine therapy and chemotherapy have two or more lines, so the line count already moves them up. The "last line did not work" feature also carries some of it. Zhejiang shows the mirror image: once the split variables are in, the line count adds little. [C]
- **Recommendation.** Do not try to recover the class. Use the count of advanced lines, the duration and best response of the last line, and the reason for stopping. The expected loss is small and the host forbids decoding. [A]

### Gaps

- No study fits a class-blind model and a class-aware model on the same cohort and reports both C-indices. The loss estimate above is my arithmetic, not a published result.
- RIBECCA cohort B2 outcomes by prior chemotherapy against prior endocrine therapy are not published.
- The first PALOMA-3 report compared patients with and without prior therapy for metastatic disease, but I could only see this in a news summary and could not check it in a primary source, so it is not used.

## 7. Recommended log hazard ratios, with ranges and certainty

### Takeaway

Add 0.50 (range 0.35 to 0.70) to the log-hazard of every pretreated patient, then reorder inside the pretreated group with three documented features: number of advanced lines (+0.30 per extra line), no benefit from the last line (+0.40), and last line stopped without progression (-0.20). Only the first number is well supported; the others are low to medium certainty.

### Cited Findings

The recommendations rest on these published anchors. Full detail and all links are in sections 1 to 6.

- RIBECCA progression-free rates by cohort at weeks 24, 48 and 72, and the statement that the curves part from about month 3. [CSR synopsis](https://portal.dimdi.de/data/ctr/O-4041622-2-0-764FFD-20210219102952.pdf) [P]
- Adjusted later-line against first-line HR 1.35 (1.08 to 1.68) in Italy. [PMC12923151](https://pmc.ncbi.nlm.nih.gov/articles/PMC12923151/) [P]
- Per-line HR 1.567 in Germany; stepwise HRs 2.03, 2.77, 5.10 in the Han cohort; 0.178, 0.310, 0.493 in Hunan. [PMC9982335](https://pmc.ncbi.nlm.nih.gov/articles/PMC9982335/); [PMC9509029](https://pmc.ncbi.nlm.nih.gov/articles/PMC9509029/); [PMC11504203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11504203/) [P]
- PALOMA-3 median PFS 12.0 against 7.4 months by benefit from prior endocrine therapy. [PMC9720565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9720565/) [P]
- PALBOCOMP HR 1.93 (1.37 to 2.73) for short against long prior fulvestrant. [PMC7695980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695980/) [P]
- MONARCH 2: resistance type and number of endocrine lines not prognostic. [PMC6299082](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/) [P]
- POLARIS medians by number of sites and by age in first line and in later lines. [PMC12311288](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311288/) [P]

### Inferences

**Table 7.1. Recommended values. The HR and log-HR columns are [A], built on the [C] and [P] numbers named in the last column.**

| # | Factor (documented columns only) | Central HR | log-HR | Plausible range (log) | Certainty | Main basis |
|---|---|---|---|---|---|---|
| 1 | Any prior line for advanced disease, against first line, among patients progression-free at day 99. This is the mean offset of the pretreated group. | 1.65 | **0.50** | 0.35 to 0.70 | Direction: high. Size: medium. | RIBECCA weeks 24 to 72: 1.65. India 3-month survivors: 1.66. Italy adjusted: 1.35. Pool of 9 adjusted cohorts: 1.71. |
| 2 | Each additional prior advanced line after the first | 1.35 | **0.30** | 0.15 to 0.45 | Medium | Han step 0.31 per two lines; Hunan 0.47 per 1.5 lines; Germany 0.45 per line; crude medians 0.45. |
| 3 | Cap on the line term (three or more prior lines) | 3.0 | 1.10 | 0.90 to 1.30 | Medium to low | Han 2.77 and Hunan 2.77 for about three prior lines. |
| 4 | No clinical benefit on the last advanced line (best response progressive disease, or under 6 months and stopped for progression) | 1.5 | **0.40** | 0.15 to 0.70 | Low to medium | PALOMA-3 0.48; PALBOCOMP 0.66, 0.22, 0.17; Zhejiang 0.78; China 0.69; MONARCH 2 not significant. |
| 5 | Last advanced line stopped for a reason other than progression | 0.82 | **-0.20** | -0.40 to 0 | Low, indirect | Japan maintenance group -0.29. No direct HR. |
| 6 | Days from end of last line to start of the CDK4/6 inhibitor | 1.0 | 0 | -0.15 to +0.15 | No evidence | Gap. |
| 7 | Days from first advanced therapy to start of the CDK4/6 inhibitor | 1.0 | 0 | -0.15 to +0.15 | No evidence | Gap. Covered by rows 2 and 4. |
| 8 | Relapse during or within 12 months after adjuvant drug therapy, in a pretreated patient | 1.16 | 0.15 | 0 to 0.30 | Low | First-line values are 0.4 to 0.7, but MONARCH 2 found no effect in pretreated patients. About one third of the review 02 value (0.45). |
| 9 | ECOG, grade, number of sites, in a pretreated patient | same as first line | values of review 02 | unchanged | Medium | MONARCH pooled analysis; POLARIS and PALOMA ratios equal across lines. |
| 10 | Age group, menopausal status, in a pretreated patient | 1.0 | 0 | -0.10 to +0.10 | Medium | POLARIS 1.01; PALOMA-3 11.3 against 11.2 months. |
| 11 | De novo disease, in a pretreated patient | same as first line, not enlarged | value of review 02 | | Low | HeCOG n=23 only; MONARCH pooled p=0.93. |
| 12 | For sizing only, not a feature: history with chemotherapy against endocrine only | 1.35 | 0.30 | 0.25 to 0.75 | Medium | PALOMA-3, POLARIS, Zhejiang. Class is masked, so this cannot and should not be used. |

**How to combine them. [A]**

1. For each pretreated patient compute a within-group score:
   m = 0.30 x (min(number of advanced lines, 3) - 1) + 0.40 x (no benefit on last line) - 0.20 x (last line stopped without progression) + 0.15 x (short adjuvant interval).
2. Centre it inside the pretreated group and add the group offset:
   offset = 0.50 + (m - mean of m over all pretreated patients).
3. Clip the offset to the range 0.20 to 1.30.
4. First-line patients get offset 0 and keep the full review 02 terms.
5. Add the offset to the model's risk score on the log-hazard scale.

Why each step:

- **Centring.** The 0.50 is the average effect for the RIBECCA mix of pretreated patients, who had one to three lines and a mix of good and bad earlier responses. Without centring, the extra terms would push the group mean above 0.50 and misplace the whole group against first-line patients. [A]
- **Lower clip at 0.20.** Even the best pretreated subgroups do worse than first-line patients. POLARIS: endocrine-only later-line patients had 19.8 months against 25.8 for first-line aromatase inhibitor patients, a log ratio of 0.26. [C from [PMC12307473](https://pmc.ncbi.nlm.nih.gov/articles/PMC12307473/) and [PMC12311288](https://pmc.ncbi.nlm.nih.gov/articles/PMC12311288/)]
- **Upper clip at 1.30.** HR 3.7. Adjusted values for three to four prior lines are 2.77. Crude PRAEGNANT third-line data reach a median ratio of 5.9 (24.7 / 4.2), but crude ratios overstate. [C]
- **No double counting with the adjuvant-interval term.** Early relapse and pretreatment overlap (PALOMA-3: 11.0 against 11.2 months). A pretreated patient gets the pretreated offset plus only the small row 8 term, not the full first-line interval term. [A]
- **Scale.** These values are log hazard ratios. If the model's score is not on the log-hazard scale (for example a tree-ensemble output), first rescale it: fit a one-variable Cox model of the outcome on the score in the training data and multiply the score by that coefficient. Then add the offset. [A]

**Where the points are. [C]**

| Pair type in the trial half | Share of pairs (p = 0.29) | What decides them |
|---|---|---|
| One pretreated, one first-line | 2p(1-p) = 41% | Row 1, against the spread of the first-line model |
| Both first-line | (1-p) squared = 50% | The first-line model |
| Both pretreated | p squared = 8% | Rows 2 to 5 and 8 to 11 |

- So row 1 touches about five times as many pairs as all within-group rules together. Spend the tuning effort there. [C]
- A wrong size for row 1 costs little as long as the sign is right and the size is within the range. The offset only flips pairs where a first-line patient with a poor profile sits near a pretreated patient with a good profile. [A]
- Suggested sensitivity runs: row 1 at 0.35, 0.50 and 0.70; row 2 at 0.15 and 0.45; rows 4 and 5 on and off. Rankings that change a lot between these runs mark the patients for whom the evidence is weakest. [A]

**How sure is the evidence, in one line each.**

- Pretreated against first line: many sources, all in the same direction, including the test trial's own curves. The size after day 99 is known to about plus or minus 0.15.
- Per-line step: consistent direction; size from four small or medium cohorts, none limited to three lines.
- Last line did not work: supported by one large trial (PALOMA-3) and several small cohorts, contradicted by MONARCH 2. All published versions are about endocrine therapy; ours is class-blind.
- Reason for stopping, gap before the CDK4/6 inhibitor, time since metastatic diagnosis: no direct evidence. The values are placeholders.

### Gaps

- None of the recommended values could be checked on patients like the test set. The training registry has only about 27 pretreated patients, and no public patient-level dataset of pretreated CDK4/6 inhibitor patients was found.
- The RIBECCA full paper may hold cohort-level Cox results that would replace row 1. It should be read if access is available ([doi](https://doi.org/10.1016/j.ejca.2023.113480)).
- All hazard ratios here are from day 0 or from fixed week marks, not from a day-99 landmark. Only RIBECCA (week 24 onward), the Japanese KBCSG rates and the Indian 3-month-survivor cohort speak to the landmark, and all three are unadjusted.
- Most real-world evidence is for palbociclib. Ribociclib-specific data by line come mainly from RIBECCA, MONALEESA-3, Denmark, the UK and a few small single-centre cohorts.
