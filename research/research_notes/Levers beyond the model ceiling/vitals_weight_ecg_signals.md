# Vital signs, body weight and ECG as predictors of PFS on CDK4/6 inhibitors

Written 1 Jan 2027. Scope: do weight, height, heart rate, blood pressure and ECG intervals recorded up to day 99 predict later progression, and how should they be encoded. This note does not repeat `research/literature/02_prognostic_factors.md` or `03_early_on_treatment_signals.md`; where it builds on them it says so.

**How to read the labels.** **[V]** = verified: I read the paper's full text or its abstract through a fetch. **[V-abs]** = verified, abstract only. **[V-2nd]** = verified in a secondary source (a review that I read quotes the number; I did not open the original). **[U]** = unverified: seen only in a search-result summary. *HR* = hazard ratio (above 1 = earlier event). *PFS* = progression-free survival. *OS* = overall survival. *C-index* = share of patient pairs ranked correctly. *QTcF* = the heart's recharge time on the ECG, corrected for heart rate.

**One-paragraph answer.** Nothing in this block has published evidence of a PFS effect large enough to move a ranking score. Baseline BMI is null in every large CDK4/6 cohort. Ribociclib blood level, which QTcF change stands in for, has a flat relationship with PFS in the pooled MONALEESA analysis, including a 12-week landmark that matches our design. Resting heart rate and weight loss predict *death* across cancers, but their link to *progression* on endocrine-based therapy is weak or untested. The most useful output of this review is therefore (a) a short list of three features worth one ablation each, and (b) encodings that do not change meaning when a patient has 6 readings instead of 2.

**C-index arithmetic used below (my calculation, for scale only).** For a yes/no feature with prevalence p: `C = 0.5 + 2p(1-p)(HR/(1+HR) - 0.5)` (same formula as note 03). For a continuous, roughly normal feature with log-HR `b` per standard deviation: `C ≈ 0.5 + 0.28·b` for small `b`. Both give the feature *alone*; the gain on top of an existing model is a fraction of that.

---

## 1. Baseline BMI, obesity, low BMI and sarcopenia

### Takeaway
BMI at baseline does not predict PFS on a CDK4/6 inhibitor: large trial-pooled and registry analyses give hazard ratios between 0.85 and 1.03 with intervals spanning 1. There is a hint of harm only at the low extreme (underweight, about 2% of patients), and low muscle mass on CT scans does predict shorter PFS, but muscle cannot be derived from weight and height.

### Cited Findings
- SONABRE registry, Netherlands, n = 1,456 HR+/HER2- advanced breast cancer, first-line endocrine therapy with or without CDK4/6 inhibitor. Adjusted PFS HR vs normal weight: underweight 1.05 (0.73-1.51), overweight 0.90 (0.79-1.03), obese 0.88 (0.76-1.02). OS: underweight 1.45 (0.97-2.15, p = 0.07), overweight 0.99 (0.85-1.16), obese 1.04 (0.88-1.24). Only 35 patients (2%) were underweight. **[V]** — [Lammers et al., SONABRE](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787675/)
- Same paper, CDK4/6-treated subgroup, n = 256 (179 PFS events): underweight 0.83 (0.30-2.30), overweight 1.00 (0.69-1.43), obese 0.85 (0.58-1.23). The paper compares categories only; it does not fit BMI as a curve. **[V]** — [SONABRE](https://pmc.ncbi.nlm.nih.gov/articles/PMC10787675/)
- MONARCH 2/3 pooled, n = 1,138 (757 on abemaciclib): no PFS difference between BMI categories in either arm; interaction p = 0.07 (normal weight numerically more benefit). Response rate was lower in overweight/obese (41.6% vs 49.4%, odds ratio 0.73, 0.54-0.99) and neutropenia less frequent (40.4% vs 51.0%, p = 0.004). **[V-abs]** — [Franzoi et al., JNCI 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023855/)
- RIBECCA, n = 487, ribociclib + letrozole: BMI per unit, PFS HR 0.987 (0.964-1.011), p = 0.29. **[V-2nd]** — [systematic review, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12784732/)
- Systematic review of 14 studies (2025): most show no association; authors conclude BMI alone is "an insufficient predictor" on CDK4/6 inhibitors and that the "obesity paradox" was not seen. Individual rows: Roncato 2023 (palbociclib, prospective, small): BMI < 25 vs ≥ 25 HR 2.32 (1.09-4.95); Chen 2024 (Asian cohort): per unit 0.943 (0.907-0.980); Shen 2022, n = 190: 0.98 (0.66-1.47); Wu 2023, n = 397: p = 0.955; Zhang 2024 (conference abstract, BMI measured at 3 months): overweight 0.9, obese 0.76, p = 0.8 and 0.5. **[V-2nd]** — [Systematic review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12784732/)
- Pooled meta-analysis of 7 studies, 1,812 patients: BMI ≥ 25 vs < 25, PFS HR 0.944 (0.909-0.980). **[U]** (search summary; note 02 already explains why this pooled value is not trusted) — [meta-analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12800960/)
- Single centre, Türkiye, n = 456 on palbociclib or ribociclib: after matching (n = 220), PFS log-rank p = 0.55 and OS p = 0.31 for BMI < 25 vs ≥ 25; no HR for BMI is printed. A spline analysis "suggested" a U-shape with risk at both extremes, which the authors treat as a caveat, not a finding. Underweight patients were too few to analyse. **[V]** — [J Clin Med 2026](https://www.mdpi.com/2077-0383/15/4/1671)
- Sarcopenia (low muscle on CT), n = 52: median PFS 9.0 vs 19.6 months (p = 0.005); multivariable HR 3.99 (1.38-11.54). BMI in the same study: HR 1.22 (0.57-2.59). **[V-2nd]** — [systematic review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12784732/); original: [Yücel et al.](https://pubmed.ncbi.nlm.nih.gov/38436714/)
- Franzoi 2020 (CT body composition, small): sarcopenia PFS 9.6 vs 20.8 months (p = 0.037); high visceral fat protective, 20.8 vs 10.4 months (HR 0.44); BMI HR 1.23 (0.50-2.87). **[V-2nd]** — [systematic review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12784732/)
- Sarcopenia cohort, n = 156 on ribociclib or palbociclib (48% sarcopenic): median PFS 21.5 vs 27.1 months (p = 0.016); adiposity measures and BMI not prognostic. **[U]** (search summary; appears to be the same cohort as PMC12941785 in note 02) — [Karahan et al.](https://avesis.hacettepe.edu.tr/yayin/5834524c-7c1d-44dd-8c90-3f00d721e9a7/prognostic-value-of-baseline-sarcopenia-and-adipose-tissue-indices-in-hr-her2-metastatic-breast-cancer-treated-with-cdk4-6-inhibitors-a-retrospective-cohort-study)

### Inferences
- **Shape: absent across the normal-to-obese range; possibly worse at the very low end.** No large study shows a linear effect. The only U-shape claim is a spline in one single-centre study.
- The pooled 0.944 (0.909-0.980) is almost identical to the single Chen 2024 per-unit estimate of 0.943 (0.907-0.980). The pooled value is probably that one study under a different label, which supports note 02's decision to ignore it.
- An underweight flag (BMI < 18.5) cannot help ranking: at 2% prevalence, even the OS estimate of 1.45 gives C ≈ 0.504 alone, and the PFS estimate (1.05) gives 0.5005.
- Sarcopenia is real but needs a CT scan. "Low BMI plus older age" as a stand-in is my guess only; no source validates it, and half of the sarcopenic patients in these cohorts have normal or high BMI (48% sarcopenic in a population where most are overweight).
- BMI's only defensible role is as a *modifier of weight loss* (section 2), not as a feature of its own.

### Gaps
- MONARCH 2/3 per-category HRs sit in a supplementary table I could not open (PMC blocked automated access; note 03 records 1.03, 0.83-1.27 for ≥ 25 vs < 25).
- No CDK4/6 study reports PFS for BMI < 20 with a usable sample.
- A search summary reported a Yonsei cohort (n = 247) where low muscle *density*, not area, gave adjusted PFS HR 1.84 (1.22-2.76). I could not pin down which link it came from, so it is unverified and uncited.

---

## 2. Weight loss in the first 2 to 3 months, and cachexia criteria

### Takeaway
Early weight loss is a strong marker of *death* in advanced cancers generally (HR 1.5 to 2.2 at 3 months), and in one breast cancer trial of a different drug early loss marked faster *progression*. On a CDK4/6 inhibitor the only direct test (abemaciclib, landmarks at 6 months and later) found no PFS link, and nobody has published early weight change against PFS for ribociclib or palbociclib. Worth one ablation, with low expectations.

### Cited Findings
- Kaiser Permanente Northern California, n = 8,338 advanced lung, pancreatic or colorectal cancer. Weight trajectory classified at **3 months** after diagnosis: moderate loss HR for death 1.55 (1.45-1.67), severe loss 2.20 (2.01-2.41) vs stable. The 3-month classification agreed "highly" with the full 8-month trajectory (no number given). Not breast cancer; endpoint is death. **[V-abs]** — [JNCI 2025](https://pubmed.ncbi.nlm.nih.gov/39961338/)
- BALLET (everolimus + exemestane, HR+ advanced breast cancer), 687 patients who progressed, 635 with weight data. Landmark at 4 weeks (n = 440): patients losing more than 3.17% had median PFS 39 to 54 days vs 78 days (p = 0.001). Landmark at 8 weeks (n = 318): 97 vs 115 days (p < 0.001). Early weight *gain* went with longer PFS (p = 0.02). The opposite held at end of treatment: loss > 2 kg went with *longer* PFS (about 70 vs 57 days, p = 0.009). No hazard ratios with intervals are printed in the text. Baseline BMI: no link to PFS (p = 0.38). Longer drug exposure correlated with more weight loss (rho = 0.27). **[V]** — [Oncotarget 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7289535)
- Caveats stated by the BALLET authors: retrospective, progressors only, the abstract's cut-offs (2 kg, 3%) do not exactly match the quartile cut-offs used in the results (3.17%, 6.90%), and few patients lost > 6.9% early. **[V]** — [same](https://pmc.ncbi.nlm.nih.gov/articles/PMC7289535)
- MONARCH 2/3: weight loss ≥ 5% from baseline was far more common on abemaciclib than placebo (odds ratio 3.23, 2.09-5.01). **[V-abs]** — [Franzoi et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8023855/). Note 03 records from the full text that this weight loss showed no PFS association at the 6, 12 and 18-month landmarks and that 27.1% had lost ≥ 5% by month 6; I could not re-open the full text to re-check.
- Cachexia consensus definition (Fearon 2011): weight loss > 5% over the past 6 months, or > 2% in someone already depleted (BMI < 20 or low muscle). **[U]** (search summary; widely used definition) — [Lancet Oncol 2011](https://pubmed.ncbi.nlm.nih.gov/21296615/)
- BMI-adjusted weight-loss grade (Martin 2015), > 8,000 patients, validation n = 2,963: a 5 × 5 grid of % weight loss by BMI gives grades 0 to 4 with median survival 20.9, 14.6, 10.8, 7.6 and 4.3 months. Grade 0 = weight-stable with BMI ≥ 25; low BMI raises the grade at any given loss. **[U]** (search summary; I did not check the cell boundaries) — [J Clin Oncol 2015](https://pubmed.ncbi.nlm.nih.gov/25422490/)
- The systematic review of BMI on CDK4/6 inhibitors found no included study that reported weight change during treatment as a predictor. **[V]** — [systematic review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12784732/)

### Inferences
- **Is early weight change on CDK4/6 inhibitors reported?** Only for abemaciclib, only from month 6 onward, and it was null for PFS. Abemaciclib causes diarrhoea, so its weight loss is partly a drug effect. Ribociclib does not share that toxicity, so weight loss on ribociclib is more likely to reflect disease or frailty. That is reasoning, not data.
- BALLET shows why the window matters: the same loss is "bad" early and "good" late, because patients who stay on treatment longer have more time to lose weight. Our window closes at day 99 and every patient survived it, so the "late loss looks good" artefact cannot arise, provided weights after day 99 are excluded.
- Honest size: if 8% of patients lose ≥ 5% by day 99 (my assumption; no ribociclib figure found) and the PFS HR is 1.5, the flag alone gives C ≈ 0.515; with HR 2.0, 0.525; with the MONARCH result (no effect), 0.500. On top of ECOG and existing weight summaries the gain would be a few thousandths at best.
- Scale noise matters. Two single weighings on different scales can differ by 1 to 2%. A 2% threshold is inside that noise; 5% is not. Use the continuous percentage and the 5% cut, and treat the "2% with BMI < 20" arm as secondary.
- Trial patients are fitter at entry, so fewer will be losing weight. The feature should keep its *meaning* in the trial but will separate fewer pairs there.

### Gaps
- No PFS hazard ratio for weight loss in the first 3 months on ribociclib or palbociclib. Not found after targeted searches; may not exist.
- Exact cell boundaries of the Martin grid are unverified. Check the paper before coding the grade; the Fearon rule below needs no grid.
- I do not know how often the registry records a second weight. If most registry patients have only a baseline weight, this feature cannot be trained at all. Check the share of patients with two weights at least 42 days apart, by study type, before anything else.

**Feature definition (proposed).**
- `wt_bl` = weight closest to day 1 within days -28 to +7. `wt_end` = weight closest to day 85 within days 50 to 99 (ties: the later one). Require at least 42 days between them.
- `wt_pct` = 100 × (`wt_end` - `wt_bl`) / `wt_bl`, clipped to [-15, +10]. Missing stays missing (never 0). Constrain: lower = worse.
- `cachexia_fearon` = 1 if `wt_pct` ≤ -5, or (`wt_pct` ≤ -2 and BMI at `wt_end` < 20). Height: the median of all recorded heights for that patient (height does not change; the median removes typing errors).
- Uses exactly two weighings per patient, so it is identical whether the patient had 2 or 12 visits.

---

## 3. Resting heart rate (level and change)

### Takeaway
A higher resting heart rate predicts death in cancer patients (about +10% hazard per 5 beats per minute) and a persistent rate of 100 or more predicts it strongly in one small study. For breast cancer *recurrence* the link was not significant, and no study tests heart rate against PFS in metastatic breast cancer. No study I found tests *change* in heart rate.

### Cited Findings
- Vienna, n = 548 treatment-naive patients with mixed cancers, 32.7% metastatic, median heart rate 72: all-cause death HR per 5 bpm 1.09 (1.04-1.15) crude and 1.10 (1.04-1.16) adjusted for age, sex, tumour type, stage, cardiac status and haemoglobin. No difference by metastatic status (interaction p = 0.433). **[V-abs]** — [Eur J Heart Fail 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7540544)
- 145 patients with colorectal, pancreatic or lung cancer: heart rate ≥ 75 bpm, death HR 1.84 (1.16-2.94) univariable and 1.67 (1.01-2.78) multivariable. **[V-abs]** — [Eur J Heart Fail 2016](https://pubmed.ncbi.nlm.nih.gov/27910284/)
- Korea, n = 4,786 stage I-III breast cancer: highest (≥ 85 bpm) vs lowest (≤ 67 bpm) fifth, all-cause death HR 1.57 (1.05-2.35), breast cancer death 1.69 (1.07-2.68), **recurrence 1.49 (0.99-2.25), not significant**; per 10 bpm, recurrence +6%. **[V-abs]** — [Lee et al., 2016](https://doi.org/10.1007/s10549-016-3938-1)
- Sinus tachycardia (≥ 100 bpm on ECG at 3 or more clinic visits within a year of diagnosis), 51 cases vs 571 controls, mixed cancers: adjusted death HR 2.9 (1.8-5.0). Single centre, small case group. **[V-abs]** — [J Thorac Dis 2021](https://jtd.amegroups.org/article/view/55005/html)
- Meta-analysis, 12 studies, 752,899 people, mostly healthy at baseline: cancer death HR 1.13 (1.08-1.18) per 10 to 12 bpm; women 1.09 (1.01-1.17); > 80 vs < 60 bpm relative risk 1.66 (1.23-2.26). One breast-specific study: 1.15 (1.02-1.30) per 10 bpm. These are general-population cohorts, not patients on treatment. **[V]** — [Cancers 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8037294/)
- A case-control study across the breast cancer survivorship continuum reported that elevated resting heart rate was not associated with mortality. **[U]** (search summary) — [PMC6346251](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6346251/)

### Inferences
- Threshold: the literature uses 75, 80, 85 and 100 bpm. There is no agreed cut. Use the continuous value with a "higher = worse" constraint, plus one flag for persistent ≥ 100.
- Heart rate mostly tracks general frailty, anaemia, pain and deconditioning, which ECOG already captures. It predicts death better than progression, so expect less for PFS: at +6% per 10 bpm for recurrence and a spread of about 12 bpm between patients (my assumption), the log-HR per standard deviation is about 0.07, giving C ≈ 0.52 alone.
- The team's existing "mean heart rate" summary already holds most of this. The only new idea is pooling both tables (vitals pulse and ECG heart rate) at fixed anchor days, which reduces noise and removes the visit-count dependence.
- Trial heart rates are usually taken after a rest period; clinic pulses often are not. A constant offset between studies does not change the order of patients within a study in a monotone model, but a tree split learned at, say, 85 bpm in the registry will cut the trial patients at a different point of their distribution.

### Gaps
- No study of heart rate and PFS in metastatic HR+ breast cancer or on any CDK4/6 inhibitor.
- No evidence on early *change* in heart rate as a prognostic marker.
- Beta-blocker use lowers heart rate and is hidden in masked medication classes; it cannot be adjusted for.

**Feature definition (proposed).**
- For each anchor day (1, 29, 57, 85) take the reading closest to it within ± 10 days from each source (vitals pulse; ECG heart rate, or 60,000 / RR in ms). This caps every patient at 4 readings per source.
- `rhr_med` = median of those anchor readings, averaged across the two sources when both exist. Constrain: higher = worse.
- `tachy_persist` = 1 if at least 2 anchor readings are ≥ 100 bpm.

---

## 4. Blood pressure, hypertension and pulse pressure

### Takeaway
I found no evidence that blood pressure level, a hypertension diagnosis or pulse pressure predicts progression in metastatic breast cancer on endocrine-based therapy. Hypertension modestly predicts death across cancers and not relapse.

### Cited Findings
- Meta-analysis of 66 observational studies, 1,603,437 participants, all cancers: pre-existing hypertension, overall death HR 1.20 (1.13-1.27), cancer-specific death 1.12 (1.04-1.21), **relapse 1.08 (0.98-1.19, p = 0.14)**. No breast-specific figure in the abstract. **[V-abs]** — [Eur J Clin Invest 2021](https://pubmed.ncbi.nlm.nih.gov/33470426/)
- Kaiser Permanente, 1,332 women with de novo metastatic breast cancer and hypertension: combination blood-pressure treatment vs single drug, all-cause death HR 0.62 (0.47-0.82). About treatment intensity among hypertensive patients, not about blood pressure as a predictor; PFS not reported. **[U]** (news summary) — [Epocrates report](https://epocrates.com/online/article/better-blood-pressure-regimens-linked-to-improved-survival-in-metastatic)
- Treatment-induced hypertension as a marker of benefit is documented for bevacizumab, a different drug class with a different mechanism. **[U]** (search summary) — [trial record](https://clinicaltrials.gov/study/NCT01733628)

### Inferences
- Ribociclib does not raise blood pressure as a known class effect, so there is no exposure-marker argument as there is for bevacizumab.
- Low systolic pressure as a frailty sign is clinically plausible but I found no cancer-cohort evidence for it.
- Expected effect on ranking: zero. Keep the existing summaries out unless an ablation says otherwise.

### Gaps
- No PFS hazard ratio for systolic or diastolic pressure, pulse pressure, or hypertension on a CDK4/6 inhibitor. Searched; not found.

---

## 5. ECG: QTcF as an exposure marker, exposure versus PFS, and other intervals

### Takeaway
QTcF lengthens with ribociclib blood level (about +20 ms at the 600 mg dose, +12 ms at 400 mg), so a QTcF rise is a real but noisy sign of exposure. Exposure itself does not predict PFS: the pooled MONALEESA analysis gives a hazard ratio of 0.98 per 100 ng/mL at a 12-week landmark, and the randomised 400 vs 600 mg trial shows near-identical PFS. I found no study linking QTcF prolongation, or the dose interruptions it triggers, to outcome. Expected gain: zero, with a real risk of harm on the trial half because trials time their ECGs to the dose and clinics do not.

### Cited Findings
- **Exposure vs PFS, pooled MONALEESA-2, -3, -7** (Novartis clinical pharmacology review). Kaplan-Meier curves by quarter of trough blood level showed no clear relationship (quarters of 58, 78, 69 and 67 patients). Cox models per +100 ng/mL of trough level: time-fixed HR 1.04 (1.00-1.08); **12-week landmark HR 0.979 (0.939-1.022), p = 0.339**; time-varying HR 0.98 (0.93-1.03), p = 0.465. **[V]** — [Ji et al., Clin Pharmacokinet 2024](https://link.springer.com/article/10.1007/s40262-023-01338-z)
- Same review, OS: time-fixed HR 1.07 (1.02-1.12); 12-week landmark 1.014 (0.967-1.063); authors conclude no apparent relationship. Time to response: time-varying HR 1.06 (1.01-1.11), a slightly earlier response with higher exposure. Authors' caveat: all three trials started at 600 mg, so the exposure range is narrow and comes mainly from dose reductions and between-patient differences. **[V]** — [same](https://link.springer.com/article/10.1007/s40262-023-01338-z)
- Same review: between-patient variability of steady-state exposure at 600 mg is moderate to high (coefficient of variation 62.4% for peak level, 66.0% for daily exposure). Age and body weight do not affect ribociclib blood levels. Half-life 32 hours; peak at about 2.4 hours after a dose. **[V]** — [same](https://link.springer.com/article/10.1007/s40262-023-01338-z)
- Same review, QTcF: concentration-dependent in every combination. Estimated mean rise at the steady-state peak on 600 mg: 22.0 ms with letrozole or anastrozole, 23.7 ms with fulvestrant, 34.7 ms with tamoxifen. Higher exposure also raised the probability of severe neutropenia. **[V]** — [same](https://link.springer.com/article/10.1007/s40262-023-01338-z)
- **AMALEE**, randomised 400 mg vs 600 mg, 188 per arm. Mean QTcF rise at cycle 1 day 15, 2 hours after the dose: 12.5 ms (90% CI 10.9-14.1) vs 19.7 ms (17.4-22.0). Peak blood level 28.0% lower and daily exposure 42.7% lower on 400 mg. Median PFS 26.9 months (20.3-30.4) vs 25.1 months (19.4-33.6). Response rate 48.9% vs 56.1% (non-inferiority not shown). Dose reductions 21.8% vs 48.1%; severe neutropenia 41.0% vs 58.5%. **[V]** — [AMALEE 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12464849)
- AMALEE protocol background: no clear relationship between trough-level quarter and PFS in MONALEESA-3 or -7; observed QTcF rise in MONALEESA-2 19.6 ms (90% CI 18.0-21.2). **[U]** (search summary of the protocol PDF, which was too large to open; consistent with the verified review) — [protocol](https://cdn.clinicaltrials.gov/large-docs/68/NCT03822468/Prot_000.pdf)
- How often QTcF prolongation happens: pooled MONALEESA (n = 1,065) QTcF > 480 ms 5.2%, > 500 ms 1.4%, rise ≥ 60 ms 5.8%; median time to first grade ≥ 2 prolongation 15 days, median duration 15 days. **[V]** (news report of a 2023 nursing congress poster) — [Oncology Nursing News](https://oncnursingnews.com/view/cardiac-event-management-is-a-key-aspect-of-safely-treating-patients-with-ribociclib-in-advanced-breast-cancer)
- CompLEEment-1, n = 3,246 (a trial with broader entry rules): any QTcF prolongation 6.7%, rise > 60 ms 5.9%, new QTcF > 500 ms 1.3%, stopped for it 0.2%. No analysis against efficacy. **[V]** — [CompLEEment-1](https://link.springer.com/article/10.1007/s10549-021-06334-0)
- Recommended ECG schedule in routine care: before starting, at cycle 1 day 14, at cycle 2 day 1, then as clinically indicated. Above 480 ms the drug is paused and may be restarted at a lower dose. **[V]** (same news report, citing the prescribing information and European cardiology guidance) — [Oncology Nursing News](https://oncnursingnews.com/view/cardiac-event-management-is-a-key-aspect-of-safely-treating-patients-with-ribociclib-in-advanced-breast-cancer)
- Baseline QTc as a general prognostic marker: Taiwan, about 60,000 cancer patients, QTc and cardiovascular death HR 1.007 per ms at 90 days, no longer significant after adjusting for other illnesses. **[U]** (search summary) — [Cardio-Oncology 2024](https://doaj.org/article/fba47b61476a4fcbaa5c5b79306200a4)
- Hospitalised cancer patients with QTc ≥ 500 ms (1.5% of inpatients): mortality 63.3% vs 33.4% in matched controls. An inpatient, very sick population. **[U]** (search summary) — [Cardio-Oncology 2020](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7048064/)

### Inferences
- **Is QTcF change a usable exposure marker?** Only weakly. The average effect (20 ms) is similar in size to ordinary reading-to-reading variation in QTcF (roughly 10 to 15 ms; general knowledge, not checked here), and it depends on *when in the cycle and how long after the dose* the ECG was taken. With a 32-hour half-life, an ECG at cycle 2 day 1 follows 7 drug-free days and should read near baseline; only a reading during days 8 to 21 of a cycle reflects steady state.
- **Does exposure relate to PFS?** No. The 12-week landmark estimate is the closest published analogue of our day-99 design. Even perfect knowledge of blood level would give, at the point estimate and with a between-patient spread of 300 to 450 ng/mL (my assumption from the 62 to 66% variability), HR 0.91 to 0.94 per standard deviation, i.e. C ≈ 0.52 to 0.53 alone, with a confidence interval that includes no effect. A noisy proxy of it is worth less.
- The time-fixed HRs above 1 (higher level, slightly *worse* PFS and OS) are most likely immortal-time artefacts: patients who do well stay on long enough to be dose-reduced, which lowers their average level. This matches note 03's warning about dose reduction.
- **Registry-to-trial shift is severe for this feature.** Trials take paired ECGs before and 2 hours after the dose on set days; AMALEE's headline number is the 2-hour post-dose reading. Clinics record whenever the patient attends. A "maximum QTcF" or "maximum rise" will be systematically higher in trial patients for reasons unrelated to biology (see section 8 for the arithmetic).
- QTcF prolongation triggers a pause or dose cut, which the dose-action column already records. The QT category column adds nothing beyond it and is defined by the same thresholds.
- **QRS and PR:** I found no cancer-specific evidence that QRS width or PR interval predicts progression or death. They mark heart disease, which matters for death from other causes, and very few PFS events are such deaths.

### Gaps
- No study, trial or real-world, relates QTcF prolongation or QT-driven dose interruption to PFS. A 162-patient Italian study with 3- and 6-month dose-reduction landmarks (Catalano 2025) refused automated access again.
- The FDA clinical pharmacology review and the US label could not be read (the PDF came back as unreadable binary). The label's exposure-response statements are covered by the Novartis review above, which the same data underlie, but I did not cross-check the regulator's own wording.
- The slope of QTcF per unit of concentration and the 200 mg estimate were not in the text I could read.
- The exact ECG schedule of the MONALEESA trials sits in supplementary files I could not open.

**If the team insists on one ECG feature:** `dqtcf_d15` = QTcF closest to day 15 within days 8 to 21, minus the last QTcF on or before day 1. No maximum, no direction constraint. I recommend not building it.

---

## 6. Height

### Takeaway
Height is linked to the risk of *getting* breast cancer, not to how metastatic disease behaves on treatment. Use it only to compute BMI.

### Cited Findings
- Danish cohort, 23,864 postmenopausal women: breast cancer *incidence* rate ratio 1.11 (1.06-1.16) per 5 cm of height. About who develops cancer, not prognosis. **[V-abs]** — [Br J Cancer 2012](https://doi.org/10.1038/bjc.2012.244)

### Inferences
- Height falls with age and differs between birth cohorts and countries. In a model that already has age and region-like variables, height adds nothing identifiable, and if the trial recruits from different countries than the registry, height would act as a study label, which is the opposite of what we want.
- Height recorded more than once can differ by a few centimetres from measurement error alone. "Height change" is noise, not a signal.

### Gaps
- A search summary described an Austrian trial cohort of about 4,900 early breast cancer patients in which the tallest women (≥ 170 cm) had disease-free survival HR 0.91 (0.73-1.13) vs the shortest (< 160 cm). I could not confirm which paper this was, so it is unverified and uncited. Direction and size both point to no effect.
- No study of height and PFS in metastatic breast cancer found.

---

## 7. Variability of repeated measurements

### Takeaway
Visit-to-visit variability of blood pressure and of body weight predicts death in general-population cohorts followed for years. I found nothing in cancer patients on treatment, and in a 99-day window with a handful of readings the statistic mostly measures how many readings there were.

### Cited Findings
- SPRINT post hoc analysis: visit-to-visit blood pressure variability independently predicted all-cause death in hypertensive adults; other cohorts are mixed. **[U]** (search summary) — [SPRINT analysis](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8678842/)
- Korean national cohort (general population): highest vs lowest fifth of body-weight variability, all-cause death HR 1.33 (1.26-1.41); held after excluding people with pre-existing cancer, so it says nothing about cancer patients. **[U]** (search summary; the link is my best match among the hits) — [Sci Rep 2019](https://link.springer.com/10.1038/s41598-019-46037-7)

### Inferences
- A standard deviation computed from 2 readings and one from 8 readings are not the same quantity: the first is far noisier and biased low. Since trial patients have more readings, a variability feature would be a visit-count proxy, which note 03 already rules out for the trial half.
- On ribociclib, neutrophils and QTcF rise and fall with the 3-weeks-on, 1-week-off cycle. Variability in those would reflect where in the cycle the readings happened to fall.
- Recommendation: do not build variability features.

### Gaps
- No study of short-term (under 4 months) variability of weight, blood pressure or heart rate as a prognostic marker in any treated cancer population. Two searches; not found.

---

## 8. Measurement frequency in routine care versus trials, and robust encodings

### Takeaway
Trials measure on a fixed calendar and routine care measures when there is a reason to, so any summary whose value depends on *how many* readings exist (worst, maximum, slope, variability, count) means something different in the two settings. Encodings built from a fixed number of readings at fixed days keep their meaning.

### Cited Findings
- Methodology review (Sisk 2020): in routine health data, both whether a value exists ("informative presence") and how often and when it is measured ("informative observation") carry information about the patient's health. **[U]** (search summary) — [JAMIA review](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7810439/)
- Commentary (Groenwold 2020): a prediction model's performance in a new setting depends on whether the missing-data mechanism carries over; a change in how predictors are measured is one cause of failure to transport. **[U]** (search summary) — [Diagn Progn Res 2020](https://doi.org/10.1186/S41512-020-00077-0)
- Routine-care ECG schedule for ribociclib: baseline, cycle 1 day 14, cycle 2 day 1, then only if clinically indicated. So a typical registry patient has about 3 ECGs by day 99, and later ones are taken *because* something looked wrong. **[V]** (news report citing label and guideline) — [Oncology Nursing News](https://oncnursingnews.com/view/cardiac-event-management-is-a-key-aspect-of-safely-treating-patients-with-ribociclib-in-advanced-breast-cancer)
- Trial ECGs are timed to the dose: AMALEE's primary QTcF comparison is the reading 2 hours after the dose on cycle 1 day 15. **[V]** — [AMALEE](https://pmc.ncbi.nlm.nih.gov/articles/PMC12464849)
- CompLEEment-1 states that ECGs, vital signs and physical examinations were done at scheduled timepoints throughout (exact days are in a supplement I could not open). **[V]** — [CompLEEment-1](https://link.springer.com/article/10.1007/s10549-021-06334-0)
- Note 03 already cites Agniel 2018 (in routine care, *that* a test was ordered predicts survival better than its result for most tests); not repeated here.

### Inferences
- **Why "worst" breaks (my arithmetic, standard statistics).** If readings scatter around a patient's true value with standard deviation s, the expected maximum of n readings exceeds the true value by about 0, 0.56 s, 0.85 s, 1.03 s, 1.16 s and 1.27 s for n = 1 to 6. With s = 12 ms for QTcF, a patient with 6 ECGs has a "worst QTcF" about 15 ms higher than an identical patient with 1 ECG. That difference is as large as the drug effect itself.
- **Why slope breaks.** A slope from 2 points 30 days apart is far noisier than one from 5 points over 90 days. A model trained on noisy registry slopes learns that slope is unreliable and down-weights it, or learns "extreme slope = few readings". Neither carries over.
- **Why "last value" is partly broken for ECG.** In the registry the last routine ECG is often cycle 2 day 1, right after the drug-free week. In a trial the last ECG may be a post-dose reading on day 15 of a later cycle. Same label, different physiology.
- **Why baseline and mean were already fine, and still did not help.** These are the robust ones. That they added nothing in cross-validation agrees with the literature above: the underlying signals are weak for PFS.

**Recommended encodings (design choices, to be checked, not published rules).**
1. **Two-point change at anchors.** Baseline = closest to day 1 (window -28 to +7; for QTcF strictly on or before day 1). End = closest to day 85 (window 50 to 99). One number per patient regardless of visit count. Use for weight.
2. **Capped-count median.** One reading per anchor day (1, 29, 57, 85; ± 10 days), median of those. At most 4 readings for everyone. Use for heart rate and blood pressure.
3. **Cycle-phase-matched reading.** For anything the 3-on, 1-off schedule moves (QTcF), compare like with like: day 8 to 21 of cycle 1 against pre-treatment. Never a maximum.
4. **No counts, no "has a reading" flags, no variability, no per-patient maximum or minimum** in any model that scores trial patients (same rule as note 03).
5. **Thinning test, cheap and decisive.** In cross-validation, rebuild each feature after randomly thinning validation patients to 2 readings per table, and separately keep only patients with 4 or more. A feature whose contribution flips between the two is measuring visit count. This simulates the registry-to-trial shift without trial labels.
6. **Swap, do not add.** Replace the existing worst and slope groups with the anchor versions rather than adding more columns; with about 1,150 patients, extra weak columns cost more than they give.

### Gaps
- I found no published comparison of measurement counts between a ribociclib registry and a ribociclib trial. The team can measure this directly: rows per patient per table by study type, and the day distribution of readings.
- No paper tests anchor-day encodings against worst or slope summaries for registry-to-trial transfer in oncology; the recommendations are reasoning from the statistics above.

---

## Summary table

"Gain" is my honest guess at the change in cross-validated C-index when the feature is added to a model that already has ECOG, history and the existing baseline/last/mean summaries. The existing summaries did not raise the score, so the default expectation for everything here is zero.

| Feature definition | Evidence strength | Expected direction | Survives registry-to-trial shift? | Honest expected gain in C-index |
|---|---|---|---|---|
| `wt_pct`: % change from weight nearest day 1 to weight nearest day 85 (≥ 42 days apart), clipped -15 to +10 | Medium for death in other cancers (HR 1.55 to 2.20 at 3 months, n = 8,338); weak for PFS (one everolimus trial positive, abemaciclib trials null at 6+ months); none for ribociclib | Loss = worse | Yes if two weighings exist; fewer losers in the fitter trial group | 0 to +0.005 |
| `cachexia_fearon`: `wt_pct` ≤ -5, or ≤ -2 with BMI < 20 | Same sources; definition is the international consensus (unverified here) | 1 = worse | Yes | 0 to +0.003; rare, so small even if real |
| `rhr_med`: median of heart rate at anchor days 1, 29, 57, 85, pooled across vitals and ECG | Medium for death (aHR 1.10 per 5 bpm, n = 548); recurrence in early breast cancer not significant (1.49, 0.99-2.25); none for PFS in metastatic disease | Higher = worse | Mostly; resting conditions differ, so avoid hard thresholds | 0 to +0.003; largely duplicates the existing mean |
| `tachy_persist`: ≥ 2 anchor readings ≥ 100 bpm | Low (51 cases, death HR 2.9, 1.8-5.0) | 1 = worse | Yes | Probably zero; very rare |
| Baseline BMI (continuous) | Strong evidence of **no** effect (SONABRE n = 1,456, MONARCH n = 1,138, RIBECCA n = 487) | None | Yes | Zero |
| Underweight flag (BMI < 18.5) | Low; OS HR 1.45 (0.97-2.15), PFS HR 1.05 (0.73-1.51); 2% prevalence | Worse, if anything | Yes | Zero |
| `dqtcf_d15`: QTcF on days 8 to 21 minus pre-treatment QTcF | Strong evidence of **no** PFS link to exposure (12-week landmark HR 0.979, 0.939-1.022 per 100 ng/mL; 400 vs 600 mg PFS 26.9 vs 25.1 months) | None | **No**: trials time ECGs to the dose, clinics do not | Zero; may hurt the trial half |
| Worst / maximum QTcF, QT category | No outcome evidence; value rises with number of ECGs | None | **No** | Zero or negative; remove |
| Baseline QTcF, QRS, PR | No cancer-specific PFS evidence; QTc-mortality link vanished after adjustment in 60,000 patients (unverified) | None | Yes | Zero |
| Systolic, diastolic, pulse pressure (capped-count median) | Hypertension: death HR 1.20 (1.13-1.27), relapse 1.08 (0.98-1.19) across cancers; nothing for PFS on this therapy | None | Yes | Zero |
| Height | Incidence only; no prognosis evidence | None | Risky: can act as a country or study label | Zero; use only inside BMI |
| Variability (SD or range of weight, BP, heart rate) | General population only; none in treated cancer | Unknown | **No**: depends on number of readings | Zero or negative; do not build |
| Re-encode existing groups: replace worst and slope with anchor-day values | Statistical reasoning, not a published test | n/a | This is the point of it | Zero in registry cross-validation; lowers risk on the trial half |

**Top three, in order.** (1) Two-point percent weight change with the cachexia flag. (2) Anchor-day pooled resting heart rate. (3) Swapping worst and slope summaries for anchor-day encodings, checked with the thinning test. My confidence that any of them raises the cross-validated score by more than 0.005 is low (about 1 in 5 for weight, about 1 in 10 for heart rate). My confidence that the QTcF, blood pressure, height and variability ideas are worth nothing is high.
