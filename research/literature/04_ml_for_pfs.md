# 04. Published ML and nomogram work predicting PFS in metastatic breast cancer

Scope: what C-index is realistic from clinical tabular data, inside one dataset and when moved to another, and whether a leaderboard score of 0.82 is believable.

**Terms used once here**
- **PFS (progression-free survival):** time from treatment start until the cancer grows or the patient dies.
- **C-index (concordance):** take two patients where we know who progressed first. The C-index is how often the model gave that patient the higher risk. 0.5 is a coin flip, 1.0 is perfect.
- **HR (hazard ratio):** how many times faster events happen in one group than in another.
- **Censored:** the patient had not progressed when last seen, so we only know "longer than X".
- **Internal validation:** tested on held-out patients from the same source. **External validation:** tested on a different hospital, registry or trial.
- **Landmark:** predictions start at a fixed day (here day 99) and only patients still at risk that day count.
- **CDK4/6 inhibitor:** the drug class that includes ribociclib, palbociclib and abemaciclib.

## 1. Bottom line (ranked by expected effect on our score)

1. **The trial half decides the score.** If registry test C matches the registry CV in our brief (0.62 to 0.64), a public score of 0.73 already needs a trial C of 0.82 to 0.84. (Arithmetic from the metric, conditional on that assumption.) Published clinical-only models rarely exceed 0.74 even internally. So the trial half looks unusually easy to rank, and we need to learn why by legitimate means.
2. **Realistic range from the literature.** Clinical-only PFS models score about 0.58 to 0.74 internally. The one externally validated metastatic PFS model I found scored 0.63 to 0.65 externally, down from 0.68.
3. **0.82 is not biologically plausible as a real, generalising result from day-99 clinical data.** It would beat models that add gene expression and circulating tumour DNA (0.727). With registry C at 0.64, it needs a trial C of 1.00. Section 3 has the full reasoning.
4. **The closest published analogue is Novartis's own.** Merzhevich 2025 pooled RIBANNA (registry) and RIBECCA (trial) and got a PFS C-index of 0.728. That is a best case: pooled cross-validation, best of six model types, scored at month 6 from baseline. By month 36 it was 0.664. The authors state it had no external validation.
5. **Penalised Cox is the safest base model for registry-to-trial transfer.** In a cross-study test on the same two studies (different endpoint, QT prolongation), elastic-net Cox was the most consistent. Tree models swung widely.
6. **Simple models match complex ones.** Elastic-net Cox and gradient boosting tied at 0.74 in the best comparable CDK4/6 paper. The boosting model chosen there used depth-1 trees and only 16 of them.
7. **The same few signals recur:** liver or visceral disease, tumour grade, progesterone receptor status, earlier endocrine resistance or short time to relapse, line of therapy, number of metastatic sites, performance status, quality of life.
8. **Baseline ECOG and quality of life are weak alone** (C 0.54 and 0.55 in 900 abemaciclib patients). Expect small gains from them.
9. **Public leaderboard gaps under about 0.025 to 0.045 between two of our models are noise** (my simulation, section 3).

## 2. Evidence tables

### 2a. PFS or progression models in metastatic breast cancer

| Paper | n (events) | Features | Model | Validation | C-index (95% CI) | Code / data / licence |
|---|---|---|---|---|---|---|
| [Merzhevich 2025, AIME](https://www.novartis.com/sites/novartis_de/files/Merzhevich-ML-Prediction-of-OS-PFS-in-aBC-2025.pdf) (RIBECCA + RIBANNA, ribociclib) | 465 + 1,938. PFS censoring 44% and 46%, so roughly 260 + 1,050 events (my calculation) | 40 baseline: demographics, history, tumour, questionnaires, treatment | Best of CoxPH, Coxnet, RSF, extra trees, GBSA, survival SVM | Internal: 5-fold CV on the two studies pooled | PFS **0.728** at month 6, 0.699 at 12, 0.682 at 24, 0.664 at 36 (IPCW version). No CI | No code or data link. Springer exclusive licence |
| [Fasching 2022/2023, AI4ANNA abstract P4-01-05](https://aminer.org/pub/648cd640d68f896efa81d9b6/abstract-p-machine-learning-to-predict-treatment-response-and-tolerability-in-hr) | RIBECCA 487, RIBANNA 1,904 | Baseline | LASSO, XGBoost | Internal | AUC, not C: PFS **0.626** (RIBANNA), **0.604** (RIBECCA) | Not seen |
| [Pannunzio 2026, The Breast](https://doi.org/10.1016/j.breast.2026.104715) (first-line CDK4/6) | 459 (253); 321 train, 138 validation | Baseline clinical and pathology | Elastic-net Cox; gradient boosting | Internal 70/30 split, stratified by institution | CV 0.73 / 0.74. Validation **0.74 (0.67 to 0.80)** for both | Web app linked; a GitHub repo is mentioned but I found no URL. CC BY-NC-ND 4.0 |
| [MONALEESA-2/-3/-7 multimodal, medRxiv 2026](https://doi.org/10.64898/2026.10.09.26364892) | 1,355 train, 382 test (events not in abstract) | Clinical + gene expression + ctDNA | Late and early fusion | Held-out test set; how it was split is not in the abstract | Late **0.727 (0.641 to 0.799)**, early 0.718 (0.631 to 0.791). Single-modality lower, **clinical-only value not in abstract** | CC BY-NC-ND |
| [Zhao 2026, medRxiv, "Reconstructing real-world metastatic lines..."](https://doi.org/10.64898/2026.02.24.26346242) | 2,881 patients, 8,791 treatment lines | Multi-modality health records | Not stated in abstract | Nested CV, then **EXTERNAL** (GENIE BPC: DFCI and VICC) | Internal 0.681 ± 0.006. **External 0.649 ± 0.002 and 0.634 ± 0.006** (Antolini's C) | CC BY-NC-ND |
| [Polley 2021, BCRT](https://doi.org/10.1007/s10549-021-06319-z) (first-line endocrine therapy, control arms of 5 trials) | 891 (672) | Sites, age, BMI, ECOG, PR, prior therapy, disease-free interval | Cox | Internal 10-fold CV | **0.58** (AUC at 24 months 0.61) | [Web calculator](https://rtools.mayo.edu/mbcProg/). Licence not stated |
| [Liu 2024, Cancer Innovation](https://doi.org/10.1002/cai2.143) (CDK4/6, all lines) | 344 (189) | Visceral disease, ECOG, ER, PR, Ki-67, line number | Cox nomogram | Internal bootstrap; its "validation cohort" is not explained | 0.714 (0.640 to 0.787); validation 0.713 (0.673 to 0.730) | CC BY-NC 4.0 |
| [Palbociclib nomogram, BMC Cancer 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10762987/) | 214 | Baseline clinical | Cox nomogram | Internal random split (53 validation) | AUC 0.720, 0.766, 0.754 at 6, 12, 18 months | Snippet only |
| [PADA-1 ctDNA analysis](https://oncodaily.com/oncolibrary/breast-oncology/ctdna-dynamics) (first-line AI + palbociclib) | 369 with paired samples | Clinical, then + early ctDNA change | Cox-type risk model | Internal train/test split | Clinical **0.593**, with ctDNA 0.647 | Secondary source: UNVERIFIED against the paper |
| [CT radiomics, MONALEESA-3/-7, arXiv 2026](https://arxiv.org/abs/2603.26888) | Not in abstract | Chest CT features | Joint models | Not in abstract | 0.58 baseline, **0.64** with weeks 8, 16 and 24 added | CC BY 4.0 |
| [Badaoui 2021, The Oncologist](https://doi.org/10.1002/onco.13806) (MONARCH 1/2/3) | 900 on abemaciclib | One baseline score at a time | Cox | None (association) | Physical function **0.55**, ECOG **0.54** | Licence not stated |
| [Mason 2021, JCO CCI](https://doi.org/10.1200/cci.21.00025) (7 trials pooled by FDA) | Not in abstract | Baseline | Not in abstract | Not in abstract | "Accuracy" 62% on CDK4/6 + endocrine, 66% on endocrine alone. Not a C-index | Not open access |
| [MSK OncoCast-MPM, SABCS 2024 GS3-09](https://www.aacr.org/about-the-aacr/newsroom/news-releases/multimodal-machine-learning-model-effective-at-predicting-response-to-cdk4-6-inhibitors-in-hr-positive-her2-negative-breast-cancer-patients/) | 761 train; holdout reported as 326 or 165 | Clinical, genomic, both | Ensemble risk groups | Internal holdout | No C-index. High vs low HR about 3 to 4 for clinical-only, 6.5 combined | Snippet only |
| [Flatiron, ASCO 2026](https://resources.flatiron.com/publications/using-ml-to-predict-rapid-progression-for-patients-pts-with-hr/her2-metastatic-breast-cancer-mbc-treated-with-frontline-1l-cdk-4/6-inhibitors-cdk-4/6i) | > 10,800 | Demographics, clinical, labs | Three unnamed ML models | Not described | **None reported** | Proprietary |

### 2b. What happens when a model moves between real-world and trial data

| Paper | Move | Before | After | Caveat |
|---|---|---|---|---|
| [NATALEE / Flatiron, PMC12809111](https://pmc.ncbi.nlm.nih.gov/articles/PMC12809111/) (elastic-net Cox, distant recurrence) | Real-world (7,842) to trial | 0.85 | **0.66** | Early breast cancer, not metastatic. The trial population is narrower, which lowers C by itself. A model trained inside the trial reached only 0.70 |
| [Zhao 2026](https://doi.org/10.64898/2026.02.24.26346242) | One hospital to two others | 0.681 | **0.649 / 0.634** | Some features were missing at the external sites, as with ours |
| [Vodenčarević 2023, SciTePress](https://doi.org/10.5220/0012130900003541), elastic-net Cox | RIBANNA to RIBECCA | 0.67 | **0.71** | Endpoint is QT prolongation (a heart-rhythm side effect), not PFS. Only 37 events in RIBECCA |
| Same paper, plain Cox | RIBANNA to RIBECCA | 0.66 | 0.64 | Same |
| Same paper, random survival forest | RIBANNA to RIBECCA | 0.52 | 0.88 | A jump from chance to 0.88 on 37 events is instability, not skill |
| Same paper, elastic-net Cox | RIBECCA to RIBANNA | 0.68 | 0.63 | Trial-trained models did worse on the wider registry data |

I found **no** published clinical-only PFS model for CDK4/6 inhibitors that was trained on a registry and externally tested on a trial. Our problem is a real gap in the literature.

### 2c. Predictors that recur across independent cohorts

These replicated across cohorts. That is weaker than being proven in external validation, which is almost absent here.

| Signal | Where it appeared | Strength |
|---|---|---|
| Liver or visceral metastases | Merzhevich, Pannunzio (top feature in both models), MONALEESA, [MONARCH 2/3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082) (p < 0.0001), Liu (visceral HR 1.47, 1.08 to 2.00) | Strongest and most repeated |
| Progesterone receptor negative or low | MONARCH 2/3 (p = 0.007), [RIBECCA](https://doi.org/10.1016/j.ejca.2023.113480), Polley (positive HR 0.73, 0.61 to 0.88), Liu, Pannunzio | Consistent |
| High tumour grade | MONARCH 2/3 (p = 0.0017), RIBECCA, MONALEESA, Mason | Consistent |
| Endocrine resistance, early relapse, prior therapy | Pannunzio, MONALEESA, Merzhevich, Polley (prior endocrine HR 1.37, 1.11 to 1.69), MONARCH treatment-free interval (36-month cut) | Consistent |
| Later line of CDK4/6 treatment | Liu (first line vs fifth or later HR 0.18) | Large, one cohort |
| Three or more metastatic sites | Polley (HR 1.65, 1.22 to 2.25); univariate only in MONARCH 2/3 | Moderate |
| Bone-only disease (protective) | MONARCH 2/3 (p = 0.0007), Pannunzio. Flatiron lists it among its predictors without a direction | Moderate |
| ECOG performance status | MONARCH 2/3 (p = 0.002), RIBECCA, Liu (HR 1.42). **Not** Polley (HR 1.02, 0.85 to 1.21) | Mixed |
| Quality of life | Merzhevich top ten; Badaoui (C 0.55) | Weak but repeated |
| Short time from diagnosis to treatment | Merzhevich (worse outcome) | One analysis |
| Ki-67 | Pannunzio, Liu | Not listed among our columns |

Several of our matching columns are masked. This table is background only. It must not be used to work out which METALOC or RECSTATUS index is which.

## 3. Is 0.82 plausible?

**Verdict: no, not as a true, generalising ranking built from day-99 clinical data.** Confidence: high that biology alone does not explain it, low on what does.

**1. It is above every published result.** The best clinical-only validation score is 0.74, with an interval reaching 0.80 on 138 patients. Adding gene expression and ctDNA in the MONALEESA trials gave 0.727.

**2. The arithmetic is extreme.** The score is the mean of two strata:

| If registry C is | Trial C needed for 0.73 | Trial C needed for 0.82 |
|---|---|---|
| 0.62 | 0.84 | impossible (1.02) |
| 0.64 | 0.82 | 1.00 |
| 0.66 | 0.80 | 0.98 |
| 0.68 | 0.78 | 0.96 |

**3. The implied risk separation is not seen in patients.** I simulated proportional-hazards data with a day-99 landmark and about 40 to 47% events. A C of 0.82 needs the top third of patients to progress about 40 times faster than the bottom third. A C of 0.72 needs about 8 times. Splitting patients into two halves, 0.82 implies an HR near 15. Published two-group HRs are 2.6 (Pannunzio validation), 3.6 (MONALEESA, inverted from 0.28) and 4.1 (Pannunzio training).

**4. The landmark removes some easy cases.** Merzhevich's 0.728 was scored from baseline to month 6, so it includes patients who progressed before day 99. Ours are gone. The same models fell to 0.664 by month 36. Against that, we have on-treatment data to day 99, which that paper did not use. The nearest published gains from on-treatment data are about +0.05 to +0.06 (ctDNA, CT scans), and those are richer signals than ours.

**5. Sampling luck does not cover the gap.** I assumed 121 trial and 201 registry patients on the public board. A model with a true score of 0.73 then has a public standard deviation of about 0.023. In 1,500 simulated test sets it reached 0.80 in 0.2% and never reached 0.82. All teams also share one test set, so a lucky draw would lift the crowd too.

**What could produce 0.80 to 0.82, then?** I cannot tell these apart from here:
- **Structure in how the data were recorded.** Visit timing, missingness, study cohort mix and follow-up length can predict the recorded progression day without being biology. Using such patterns from the supplied features is modelling, but they may not hold on the private set.
- **A mixed trial population.** In RIBECCA, median PFS was 21.8 months in first-line postmenopausal patients and 11.0 months in premenopausal and pretreated patients. A trial with that mix is easier to rank. By my calculation, that split alone gives a C of only about 0.57 to 0.58, so it helps but does not explain 0.82.
- **Tuning to the public board** over many submissions.
- **Leakage or unmasking**, which the rules forbid. I did not look for any.

**The literature also under-predicts the crowd.** From the papers alone I would have forecast about 0.64 to 0.70 for this task, yet the public crowd sits at 0.71 to 0.74. That is evidence of extra structure in the trial half.

**Working targets (my judgement, not a published figure):**

| Stratum | Expected from literature | Optimistic |
|---|---|---|
| Registry | 0.62 to 0.67 | 0.70 |
| Trial, no labels | 0.64 to 0.72 | about 0.80, given what the public scores imply |
| Blend | 0.64 to 0.70 | 0.73 to 0.76 |

**Simulation limits:** the event rate and follow-up are assumptions, since the real test values are hidden. Proportional hazards and a normal risk score are also assumed.

## 4. What to build

| # | Build | Evidence | Confidence |
|---|---|---|---|
| 1 | **Elastic-net Cox as the anchor model.** Keep it at a large share of any blend | Most consistent across studies (Vodenčarević); chosen for NATALEE; ties boosting in Pannunzio | High |
| 2 | **Shallow gradient boosting as the second model:** depth 1 to 2, few trees, strong shrinkage. Average ranks within each STUDYTYPE | Pannunzio's grid search picked depth 1 and 16 trees; GBSA was Merzhevich's best at 6 and 12 months | Medium |
| 3 | **Transferable features first:** disease extent, prior-therapy history and timing, line of therapy, stage at diagnosis, time since diagnosis, grade, endocrine partner, ECOG, quality of life | Table 2c | High for the group, medium for each feature |
| 4 | **Count of metastatic site flags** (sum of METALOC columns). It needs no unmasking. Let the model learn each masked flag's weight from training labels | Polley, 3+ sites HR 1.65 | Medium |
| 5 | **Prior-therapy summaries:** any prior endocrine therapy, number of prior lines, duration of last therapy, gap from last therapy to baseline, stopped for progression | Pannunzio, Polley, MONARCH 2/3, Merzhevich | High |
| 6 | **On-treatment change to day 99:** last value and change from baseline for ECOG and quality of life, plus dose action | Baseline scores are weak (0.54 to 0.55). Benefit of change is inferred from ctDNA and CT studies | Low to medium |
| 7 | **Harmonise before modelling:** drop features over 50% missing in either study, clip registry values to a sensible shared range, treat impossible ECG or blood pressure values as missing, drop one of each pair with correlation above 0.8 | Both RIBANNA/RIBECCA papers did this. Their authors blamed wider registry ranges for some of the transfer loss | High |
| 8 | **Shift-aware validation:** besides random CV, hold out registry subgroups that look most like the trial, and report the worst fold. A model that wins random CV but loses here should not ship | Zhao and NATALEE both lost C on transfer | Medium |
| 9 | **Decision rule for the public board.** Against a similar model (score correlation about 0.9), ignore gaps under 0.025. Against a different model (about 0.7), ignore gaps under 0.045 | My simulation: SD of the difference 0.013 and 0.022. Private: 0.009 and 0.016 | Medium |
| 10 | **Features that are all zero in training** (about 60, active in the trial) get no learned weight. Any effect must come from a cited published HR, entered as a small, documented prior and tested by ablation | Reasoning, plus the host allowing cited literature values | Medium |

## 5. What not to do

- **Do not chase 0.82.** Nothing published supports it. Copying a method because it scores there risks a private-board drop.
- **Do not quote 0.728 as our target.** It is pooled, internal, the best of several models, and scored from baseline.
- **Do not trust a tree model on one good external number.** The random survival forest went from 0.52 to 0.88 on 37 events.
- **Do not lean on a deep or large model.** I found no evidence here that extra complexity beats elastic-net Cox on clinical tables. The other research files cover foundation models.
- **Do not map published predictors to masked columns.** That is unmasking, which the host has ruled out.
- **Do not reuse the Pannunzio or NATALEE code or the published figures as components.** Those papers are under non-commercial licences, and the licence of the NATALEE code ([osf.io/rnsua](https://osf.io/rnsua/)) is UNVERIFIED. Citing a published number is a separate matter, which the host allows.
- **Do not mix metrics.** Several papers report AUC, "accuracy", IPCW C or Antolini's C. None is identical to the Harrell's C used here.

## 6. Gaps and leads not followed

- **Clinical-only C-index from the MONALEESA preprint.** This is the most useful missing number. medRxiv refused automated access, so a person should open the [preprint](https://doi.org/10.64898/2026.10.09.26364892) and read the single-modality results.
- **AI4ANNA abstract** full text, for later time points.
- **Not read, may be relevant:** CDKPredict preprint (10.21203/rs.3.rs-10176871/v1), an everolimus model (10.1177/17588359241292256), an everolimus nomogram (10.2147/dddt.s314723), a palbociclib/ribociclib inflammatory score (10.3390/medicina62081470).
- I found no pooled PALOMA prognostic model with a C-index. The MONARCH 2/3 analysis gives p-values, not a C-index.

## 7. Sources

| Source | How much I read |
|---|---|
| Merzhevich 2025, AIME, 10.1007/978-3-031-95841-0_50 | Full text |
| Vodenčarević 2023, SciTePress, 10.5220/0012130900003541 | Full text, through a page-reading tool |
| Pannunzio 2026, The Breast, PMC12890713 | Most of the full text, through a page-reading tool; supplement not seen |
| Liu 2024, Cancer Innovation, PMC11504203 | First part of the full text, through a page-reading tool |
| Polley 2021, BCRT, PMC8691756 | Full text, through a page-reading tool |
| NATALEE / Flatiron, PMC12809111 | Most of the full text, through a page-reading tool |
| MONARCH 2/3 prognostic factors 2018, npj Breast Cancer, 10.1038/s41523-018-0094-2, CC BY 4.0 | Full text page, through a page-reading tool |
| MONALEESA multimodal 2026, 10.64898/2026.10.09.26364892 | Abstract only |
| Zhao 2026, 10.64898/2026.02.24.26346242 | Abstract only |
| RIBECCA final results 2024, 10.1016/j.ejca.2023.113480 | Abstract only |
| Badaoui 2021, 10.1002/onco.13806 | Abstract only |
| Mason 2021, 10.1200/cci.21.00025 | Abstract only |
| CT radiomics 2026, arXiv 2603.26888 | Abstract only |
| Flatiron ASCO 2026 | Summary page only |
| AI4ANNA abstract P4-01-05 | Snippet only |
| MSK OncoCast-MPM, SABCS 2024 | Snippet only |
| Palbociclib nomogram, PMC10762987 | Snippet only |
| PADA-1 ctDNA analysis, Annals of Oncology S0923-7534(25)00830-0 | Snippet and news page only |

"Through a page-reading tool" means a small model extracted the numbers from the page. Check any figure against the paper before it goes into a write-up.
