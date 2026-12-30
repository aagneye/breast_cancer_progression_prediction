# External patient-level data for the trial half: what exists, what the terms say, what is worth the work

Researched 30 Dec 2026. Plain reading of licences, not legal advice.

How the facts were collected:
- Licence and terms text was read from the source pages, the public data guides (PDF) and the public Synapse and cBioPortal web APIs.
- Patient counts for MSK-CHORD are **aggregate counts** from the public cBioPortal summary API. No patient rows were downloaded from any dataset.
- Kaggle forum and rule quotes were read on the live Kaggle pages by a helper agent using a browser. Sections 5 and 6 rest on two helper-agent reports; items they could not verify are marked.
- Quotes are kept short on purpose. Open the URL for the full text.

---

## 1. MSK-CHORD (Memorial Sloan Kettering, Nature 2024, cBioPortal)

### Takeaway
MSK-CHORD is the largest open cohort that fits our question (about 3,500 HR+/HER2- breast patients, at least 1,395 with a CDK4/6 inhibitor), and it downloads with no registration. Its licence is CC BY-NC-ND 4.0 with commercial use by separate request, and the competition host has advised against exactly this dataset, so it should not feed the solution.

### Cited Findings

**Size and content**

| Item | Value | Source |
|---|---|---|
| Patients, all cancers | 24,950 (25,040 tumours) | [cBioPortal study record](https://www.cbioportal.org/api/studies/msk_chord_2024) |
| Breast cancer patients | 5,368 | [Jee et al., Nature 2024](https://www.nature.com/articles/s41586-024-08167-5); same count in the [cBioPortal summary](https://www.cbioportal.org/study/summary?id=msk_chord_2024) |
| HR = Yes (all are breast) | 4,144 | cBioPortal summary counts, read 30 Dec 2026 ([study page](https://www.cbioportal.org/study/summary?id=msk_chord_2024)) |
| HER2 = No | 4,502 | same |
| HR = Yes and HER2 = No | 3,535 patients, of whom 3,515 breast | same |
| ... of these, highest recorded registry stage | Stage 4: 616. Stage 1-3: 2,898. Unknown: 1 | same |
| ... of these, prior drug treatment before coming to MSK (from notes, by language model) | Yes: 749. No: 1,807. Unknown: 959 | same |
| ... of these, with any treatment record | 3,453 | same |
| ... of these, deceased | 1,278 (living 2,237) | same |

Drug exposure counts inside the HR+/HER2- filter (patients with at least one record of the drug, any setting, any line; counts overlap):

| Drug | Patients |
|---|---|
| Palbociclib | 1,395 |
| Abemaciclib | 552 |
| Ribociclib | 124 |
| Letrozole | 1,776 |
| Fulvestrant | 1,354 |
| Anastrozole | 1,199 |
| Exemestane | 1,026 |
| Tamoxifen | 1,159 |
| Capecitabine | 1,291 |
| Everolimus | 581 |
| Alpelisib | 200 |

Source for the table: cBioPortal summary treatment counts for study `msk_chord_2024`, read 30 Dec 2026 ([study page](https://www.cbioportal.org/study/summary?id=msk_chord_2024)).

**Which of our variables are present**

| Our variable | In MSK-CHORD public release? | Source |
|---|---|---|
| Age | Current age only (`CURRENT_AGE_DEID`); dates are relative | [clinical attribute list](https://www.cbioportal.org/api/studies/msk_chord_2024/clinical-attributes) |
| Stage at first diagnosis, de novo metastatic | `STAGE_HIGHEST_RECORDED`, only two levels: Stage 1-3 or Stage 4 | same |
| Metastatic sites | Yes, as flags from radiology reports: bone, liver, lung, CNS/brain, lymph nodes, pleura, adrenal, intra-abdominal, reproductive organs, other | same |
| HR and HER2 status | Yes (`HR`, `HER2`), derived from clinician notes by language model | same; [Nature paper](https://www.nature.com/articles/s41586-024-08167-5) |
| Prior treatment | One flag: prior medication before MSK (yes / no / unknown). Drug records inside MSK as a timeline | same |
| Overall survival | Yes, in months from first sequenced sample | same |
| ECOG | Not in the 50 listed attributes | same |
| Weight or BMI | Not in the 50 listed attributes | same |
| Grade | Not listed (Gleason only, for prostate) | same |
| Menopausal status | Not listed | same |
| Best response to earlier therapy | Not listed | same |

- The portal lists seven timeline event types: Diagnosis, Lab_Test, Pathology, Sample acquisition, Sequencing, Surgery, Treatment (aggregate event-type counts for `msk_chord_2024`, read 30 Dec 2026, [study page](https://www.cbioportal.org/study/summary?id=msk_chord_2024)).
- The paper says language models label three things from the impression section of each radiology report: cancer progression, tumour sites and presence of any cancer. They also label prior outside treatment and HR/HER2 status from clinician notes. [Nature paper](https://www.nature.com/articles/s41586-024-08167-5)
- Reported accuracy of those language models against human curation: AUC above 0.9 for all, precision and recall above 0.78. [Nature paper](https://www.nature.com/articles/s41586-024-08167-5)
- Lab timelines hold tumour markers (CA 15-3, CA 19-9, CEA, PSA). Treatment timelines hold systemic therapy, surgery and radiation. [chordR README](https://github.com/caravagnalab/chordR)
- All timelines are anchored at the date of the first sequenced sample (day zero), not at diagnosis or treatment start. Earlier events have negative days. [cBioPortal forum](https://groups.google.com/g/cbioportal/c/s3tLHTUrT2E), [second thread](https://groups.google.com/g/cbioportal/c/yEow4jNwPvE)

**Licence and access**

- The cBioPortal study record says: "This data is available under the Creative Commons BY-NC-ND 4.0 license. For commercial use, please contact datarequests@mskcc.org". [cBioPortal study record](https://www.cbioportal.org/api/studies/msk_chord_2024)
- The paper's data-availability statement names the same licence and the same cBioPortal page. The article itself is also CC BY-NC-ND. [Nature paper](https://www.nature.com/articles/s41586-024-08167-5)
- The licence deed has two limits that matter here. NonCommercial: no use "for commercial purposes". NoDerivatives: if you "remix, transform, or build upon the material" you may not distribute the result. [CC BY-NC-ND 4.0 deed](https://creativecommons.org/licenses/by-nc-nd/4.0/deed.en)
- No registration is needed. The study is marked public and the API answered without login. [cBioPortal study record](https://www.cbioportal.org/api/studies/msk_chord_2024)
- The study folder is not in the public GitHub datahub (path `public/msk_chord_2024` returned 404 on 30 Dec 2026). The download is the button on the [study page](https://www.cbioportal.org/study/summary?id=msk_chord_2024).
- A cBioPortal lead wrote in April 2026 that most portal data need only attribution, but that some studies restrict commercial use and say so in the study information. He added that the portal only redistributes the data, so each dataset's licence must be checked. [cBioPortal forum](https://groups.google.com/g/cbioportal/c/wf3x52voarY)
- MSK routes commercial licensing of MSK-CHORD through its Digital Health business development and licensing team. [MSK page](https://www.mskcc.org/research-advantage/support/digital-health-projects/msk-chord-clinico-genomic-data-msk-cancer)
- The competition host was asked about MSK-CHORD by name and answered that they would "advise against using data under a non-commercial license" because it likely does not permit the required use. [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844)

**Known problems named by the authors**

- Patients enter the cohort when their tumour is sequenced. The authors say this entry is not random and over-represents advanced disease and recent progression. They handled it with left truncation. [Nature paper](https://www.nature.com/articles/s41586-024-08167-5)
- It is a single centre (MSK, New York). [Nature paper](https://www.nature.com/articles/s41586-024-08167-5)

### Inferences
- The number of distinct HR+/HER2- patients with any CDK4/6 inhibitor is between 1,395 (palbociclib alone) and 2,071 (sum of the three drugs). The true number needs patient rows, which I did not read.
- Only 124 patients have ribociclib. The cohort is a palbociclib cohort. It could teach "how do pretreated patients rank", not "how does ribociclib behave".
- Some abemaciclib exposure may be adjuvant (early disease), so not every exposed patient is a metastatic case. Unverified.
- Line of therapy is not a column. It would have to be rebuilt from drug start and stop dates. For the 749 patients with treatment before MSK (and 959 unknown) the line number would be wrong or unknown.
- Progression would have to be built from per-report language-model labels. That gives a "radiology report says worse" date, with label noise, not investigator-assessed PFS.
- Passing the access test is not enough. This dataset passes "free and open to all" and fails the second test, the sponsor's internal business use. The ND clause adds doubt about sharing anything built on it.
- Asking MSK for a commercial licence would not fix it. A negotiated or paid licence is not "equally accessible to all participants".

### Gaps
- I could not confirm from documentation that per-report progression labels are released as timeline rows in the public version. The portal's event-type list does not show a separate "Progression" type. It may sit under "Diagnosis". Checking needs the downloaded files, which I did not open.
- The MSK data catalogue page for MSK-CHORD (datacatalog.mskcc.org/dataset/11458) returned HTTP 403, so I could not read its wording directly.
- No count of HR+/HER2- patients with a CDK4/6 inhibitor **in the metastatic setting, by line** is published that I could find.
- The paper's full text on PMC and Europe PMC was blocked for automated reading. I read the Nature page in a browser, selected passages only.

---

## 2. AACR Project GENIE Biopharma Collaborative (BPC) breast cohort

### Takeaway
The BPC breast cohort (v1.0-public, 1,130 patients) is the only source found that has regimen-level progression outcomes with line information and no non-commercial clause. But access is by registration plus an approved access request, redistribution is forbidden, the cohort is limited to patients aged 18 to 56, it lacks ECOG, weight and menopausal status, and the Synapse download route closes on 31 Dec 2026.

### Cited Findings

**Release and cohort**

| Item | Value | Source |
|---|---|---|
| Release name | BPC BRCA v1.0-public | [AACR GENIE page](https://aacrprojectgenie.org/data/bpc-brca-v1-0-public/) |
| Patients | 1,130 | same |
| Centres | MSK, Dana-Farber (DFCI), Vanderbilt (VICC) | same |
| Eligibility | Stage I-IV at diagnosis; sequencing report 2013 to 2018; "Aged 18-56 at the time of genomic sequencing"; at least two years of possible follow-up; random selection among eligible cases | [BrCa v1.0-public Analytic Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf) |
| Subtypes | All breast cancer subtypes, includes male patients | [AACR GENIE page](https://aacrprojectgenie.org/data/bpc-brca-v1-0-public/) |
| Public release timing | Synapse folder created 3 Dec 2025, last changed 27 Jan 2026 | [Synapse folder syn71825332](https://www.synapse.org/Synapse:syn71825332) (metadata read through the Synapse web API) |
| Files | 9 CSV tables: patient, index cancer, other cancers, regimens, pathology, imaging, medical oncologist notes, tumour markers, gene panel tests | [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf) |

**Regimen-level outcomes (all in the regimen table, all counted from regimen start)**

| Outcome | Variable names | Event | Censoring |
|---|---|---|---|
| PFS-I (imaging) | `pfs_i_g_status`, `tt_pfs_i_g_days` | Radiologist's report rates the cancer as "progressing/worsening/enlarging", or death | Start of next regimen, or end of follow-up |
| PFS-M (oncologist) | `pfs_m_g_status`, `tt_pfs_m_g_days` | Medical oncologist's note rates the cancer as progressing (the time variable text says mixed or progressing), or death | same |
| PFS-I-or-M | `pfs_i_or_m_g_status`, `tt_pfs_i_or_m_g_days` | First of the two | same |
| PFS-I-and-M | `pfs_i_and_m_g_status`, `tt_pfs_i_and_m_g_days` | Later of the two | same |
| Time to next treatment | `ttnt_ca_seq_status`, `ttnt_ca_seq_days` (this cancer); `ttnt_any_ca_*` (any cancer) | Start of a later regimen, or death | Last known alive |
| Overall survival | `os_g_status`, `tt_os_g_days` | Death | Last known alive |

Source: [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf), regimen dataset section.

- PFS is filled only for regimens given for metastatic disease: stage IV at diagnosis, or stage I-III with later distant metastasis and regimen start after that metastasis. [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- LHRH drugs (goserelin, leuprolide and others) are recorded as separate regimens. The guide warns that the next regimen may then start before the LHRH regimen ends. Time to next treatment is not defined for them. [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- Names and durations of investigational drugs are redacted. Dates are given as day intervals, not calendar dates. [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- The guide itself warns that selection by sequencing "may lead to several forms of bias" and tells users to work with a statistician. It cites Brown et al. 2022 (JAMA Oncol) and Kehl et al. 2023 on delayed entry. [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)

**Access route and terms**

- Full data sit on Synapse. Only a subset is on the GENIE cBioPortal, which needs its own account. [AACR GENIE page](https://aacrprojectgenie.org/data/bpc-brca-v1-0-public/)
- The AACR site carries this notice: "As of 12/31/2026 GENIE Data Will No Longer Be Available on Synapse.org". It tells readers to check back on 1 Jan 2027. [AACR GENIE data page](https://aacrprojectgenie.org/data/)
- Synapse puts a managed access requirement on the folder. The user must click "Request Access", give the project lead's full name and institution, fill a linked service-desk form, and wait for approval. The requirement text says users must "re-register for access in compliance with new U.S. regulations" as of 11 April 2025. [Synapse access requirement for syn71825332](https://repo-prod.prod.sagebase.org/repo/v1/entity/syn71825332/accessRequirement); download steps on the [BPC wiki](https://www.synapse.org/Synapse:syn27056172/wiki/616631)
- The access requirement's flags show no ethics-board approval, no validated profile and no signed data use certificate. [same Synapse record](https://repo-prod.prod.sagebase.org/repo/v1/entity/syn71825332/accessRequirement)
- GENIE terms of access have two user duties: no attempt to identify or contact patients, and "Users will not redistribute the data without express written permission" from the coordinating centre. Publications must cite the 2017 Cancer Discovery paper, state the data version and carry a set acknowledgement. [GENIE public data guide, Terms Of Access](https://www.aacr.org/wp-content/uploads/2024/07/data_guide.pdf)
- That terms text has no clause on commercial use, for or against. [same guide](https://www.aacr.org/wp-content/uploads/2024/07/data_guide.pdf)
- In May 2026 a consultancy asked on the cBioPortal forum whether it needed extra permission to use GENIE data. A cBioPortal lead pointed to the terms of access and said that users who have acknowledged them can use the data. He did not address commercial use as such. [cBioPortal forum](https://groups.google.com/g/cbioportal/c/udBoa2XSwwg)
- The FAQ answer on hosting public GENIE data elsewhere is that it depends on the case and to contact AACR. [GENIE FAQ](https://aacrprojectgenie.org/faq/)
- The data guide says PRISSMM curation tools are free for academic centres and carry a fee for for-profit entities. This is about the tools, not the released data. [Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- Novartis is one of the ten companies that fund the BPC. [BPC wiki on Synapse](https://www.synapse.org/Synapse:syn27056172/wiki/616601)

**What the host has said**

- Asked about free data that needs an account and a click-through agreement (the question named GENIE BPC and Project Data Sphere), the host said it is "generally acceptable if it is open to all participants" and told teams to comply with the access terms. [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844)
- In the same thread the host confirmed that "controlled-access data generally does not meet the requirements" (the question named dbGaP, Vivli and ClinicalStudyDataRequest). [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844)
- The helper agent that read the thread reports that follow-up questions on GENIE BPC and Project Data Sphere had no host answer yet. It also reports one participant's claim that AACR told them GENIE files must not be uploaded to Kaggle, even privately. That claim is a participant's report, not verified. [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844)

### Inferences
- GENIE access is more than a click-through and less than classic controlled access. It needs a request with name and institution and an approval step. It needs no research proposal, no ethics approval and no signed institutional agreement. Which side of the host's line it falls on is not settled.
- The no-redistribution term has practical effects. The files cannot be attached to a Kaggle notebook or dataset. A winner could not hand the files to the sponsor. The sponsor would fetch them itself, which it can, as a BPC funder.
- The terms do not ban commercial use, so the "internal business use" test is likely met. This is a reading of silence, not an explicit permission.
- The number of useful patients is small. The cohort is 1,130 patients of all subtypes and stages, sequenced 2013 to 2018, with palbociclib first approved in 2015. My rough guess is 200 to 350 HR+/HER2- metastatic patients with a CDK4/6 inhibitor regimen, and fewer with ribociclib. This is a guess, not a count.
- The age cap (18 to 56 at sequencing) makes this a young, mostly pre- or perimenopausal cohort. The trial's pretreated group is not limited to that age range, so the match is poor on age.
- The Synapse cut-off is one day away. If access is not requested and approved before it, the route after 1 Jan 2027 is unknown.

### Gaps
- No published count of HR+/HER2- metastatic patients on CDK4/6 inhibitors, by line, for this release. The AACR preview-graphics PDF that might show it returned 404.
- I searched the data guide text for ECOG, Karnofsky, performance status, menopausal, weight, BMI and height and found no such variables. The guide is 7,280 lines; I did not read every page, so treat "absent" as very likely, not certain.
- The guide mentions a radiation therapy dataset in passing, but the public release lists only 9 tables and none is radiation or surgery. Whether prior radiotherapy or surgery can be derived is not verified.
- The current GENIE terms may differ from the 16.0-public guide I read. A cBioPortal lead referred to a 19.0 guide, which I did not open.
- Where and under what terms GENIE data will be hosted from 1 Jan 2027 is not announced on the pages I read.
- No host ruling specific to GENIE's approval-based access.

---

## 3. Other candidate datasets

### Takeaway
Nothing else is both open and relevant. Trial data (PALOMA, MONALEESA, SONIA) sits behind proposal-and-agreement platforms that the host has already ruled out, and the open cBioPortal breast studies have no per-treatment progression outcome.

### Cited Findings

**Open without an application, but not useful**

| Dataset | Size | What it has | What it lacks | Source |
|---|---|---|---|---|
| Razavi et al. 2018, `breast_msk_2018` (MSK, Cancer Cell) | 1,918 tumours from 1,756 patients | Stage at diagnosis, menopausal status at diagnosis, grade, HR and HER2, time to metastatic recurrence, overall survival | No treatment timeline in the portal (zero timeline events). No duration-on-therapy column among its 56 attributes. No licence statement in the study record | [attribute list](https://www.cbioportal.org/api/studies/breast_msk_2018/clinical-attributes); [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6327853) |
| Li et al. 2022, `breast_ink4_msk_2021` (MSK, CDK4/6 resistance) | 1,365 metastatic tumours | Genomics, sample site | Only 20 attributes, none on treatment or progression | [attribute list](https://www.cbioportal.org/api/studies/breast_ink4_msk_2021/clinical-attributes) |
| `breast_msk_2025` and `breast_msk_2026` (MSK) | 3,879 and 6,318 samples | Genomics, overall survival; the 2026 set adds tumour-site flags | No treatment timeline | [study list](https://www.cbioportal.org/api/studies?keyword=breast) |
| Wander et al. 2020, `brca_dfci_2020` (Dana-Farber) | 59 tumours, all CDK4/6 inhibitor exposed | A treatment duration column and a response column | Far too small | [attribute list](https://www.cbioportal.org/api/studies/brca_dfci_2020/clinical-attributes) |
| Metastatic Breast Cancer Project, `brca_mbcproject_2022` | 301 patients | Therapies received, menopausal status and stage at diagnosis, metastatic sites, treatment timeline for 240 patients | No progression dates. Record says the data are "for research purposes only" | [study list](https://www.cbioportal.org/api/studies?keyword=breast); [attribute list](https://www.cbioportal.org/api/studies/brca_mbcproject_2022/clinical-attributes) |
| METABRIC, `brca_metabric` | 2,509 primary tumours | Overall and relapse-free survival, grade, menopausal state, chemo / hormone / radio flags | Early disease, pre-CDK4/6 era | [attribute list](https://www.cbioportal.org/api/studies/brca_metabric/clinical-attributes) |
| TCGA breast (several cBioPortal studies) | about 800 to 1,100 primary tumours | Genomics of primary tumours | Early disease | [study list](https://www.cbioportal.org/api/studies?keyword=breast) |

**Relevant, but behind a request, proposal or agreement**

| Source | Access condition | Host position | Source |
|---|---|---|---|
| SONIA trial (1,050 patients, first- versus second-line CDK4/6 inhibitor) | Data only "on reasonable request for academic use". Needs a detailed proposal, review by the investigators within 90 days, and a signed data-access agreement | Controlled access: not fine | [SONIA, Nature 2024, Data availability](https://www.nature.com/articles/s41586-024-08035-2) |
| Novartis trials (MONALEESA-2, -3, -7, CompLEEment-1) | Requests through ClinicalStudyDataRequest.com, reviewed by an independent panel; anonymised data | Host named this platform as not meeting the requirements | [Novartis sponsor page](https://clinicalstudydatarequest.com/Study-Sponsors/Study-Sponsors-Novartis.aspx); [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844) |
| Vivli (hosts many company trials) | Request form, sponsor review, analysis inside a secure research environment | Host named Vivli as not meeting the requirements | [Vivli process](https://vivli.org/about/data-request-review-process/); [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844) |
| YODA (Yale) | Research proposal, review, data use agreement; requester certifies no commercial use | Same class as above | [YODA request page](https://yoda.yale.edu/request/) |
| NCTN / NCORP Data Archive (US cooperative-group trials) | NCI now tells researchers to seek these data in dbGaP | Host named dbGaP as not meeting the requirements | [NCI page](https://dctd.cancer.gov/research/networks/nctn/data-archive) |
| Project Data Sphere | Free registration and a platform agreement; no fee and no research proposal (search summary of the platform's researcher page, which now redirects) | Named in the host's "account and click-through" answer, but a follow-up was unanswered | [platform](https://data.projectdatasphere.org); [agreement template](https://data.projectdatasphere.org/documents/resources_data_sharing_agreement.pdf) |
| Flatiron Health | Proprietary, licensed to companies | Not free | [example study page](https://resources.flatiron.com/publications/using-ml-to-predict-rapid-progression-for-patients-pts-with-hr/her2-metastatic-breast-cancer-mbc-treated-with-frontline-1l-cdk-4/6-inhibitors-cdk-4/6i) |

**Repositories**

- One search of Zenodo, Dryad and figshare for patient-level CDK4/6 inhibitor real-world data returned only journal articles, no data deposit. [Example hit: Danish real-world study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523969)
- One search of Hugging Face and Kaggle datasets for the same returned no open dataset. Real-world CDK4/6 studies found there all draw on closed health-record databases such as Flatiron. [Example hit](https://academic.oup.com/oncolo/article/29/12/1032/7825463)

### Inferences
- Project Data Sphere is the only "maybe" on access. But it mostly holds comparator arms of older trials, so it is unlikely to hold CDK4/6 inhibitor arms at all. That last point is my expectation, not a checked fact.
- The Razavi 2018 paper analysed duration on endocrine therapy and CDK4/6 inhibitors, but the open portal copy does not carry those columns. The paper's supplementary tables might; I did not check them.
- SONIA would be the ideal trial for our gap (second-line CDK4/6 use, 1,050 patients). Its "academic use" limit and signed agreement rule it out on both tests.

### Gaps
- Project Data Sphere's catalogue is behind a login. I could not list its breast datasets or read its platform agreement for commercial-use terms.
- SEER and I-SPY were not re-checked in this session. From general knowledge, SEER has survival but no progression or drug detail and needs an account with a data use agreement, and I-SPY is early (neoadjuvant) disease. Treat both as unverified here and of low relevance.
- PALOMA trial data (Pfizer) availability on Vivli was not confirmed study by study. It would be controlled access in any case.
- Repository searches were one query each. A deposit under an unusual title could have been missed.
- The MSK data catalogue entry for Razavi 2018 (dataset 10680) could not be read (HTTP 403), so its licence is unknown.

---

## 4. The best candidates in detail: variable mapping, outcome definitions, known problems

### Takeaway
Only MSK-CHORD and GENIE BPC come close, and each covers about half of our variables. Both measure "progression" from routine reports and both enrol patients at tumour sequencing, so their outcome is not the trial's investigator-assessed PFS and their time zero needs care.

### Cited Findings

**Variable mapping** (sources: [MSK-CHORD attribute list](https://www.cbioportal.org/api/studies/msk_chord_2024/clinical-attributes); [GENIE BPC BrCa Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf))

| Our variable | MSK-CHORD | GENIE BPC breast v1.0-public |
|---|---|---|
| Age group | Current age only; age at treatment must be derived from relative dates | `age_dx`, plus intervals from birth |
| Menopausal status | Not present | Not found in the guide |
| Stage at first diagnosis | Two levels only (1-3 or 4) | `stage_dx` (0, I, II, III, I-III NOS, IV) and TNM detail |
| De novo metastatic | Stage 4 flag | `stage_dx_iv`, `ca_dmets_yn` |
| Time since diagnosis | Diagnosis events on the timeline | Direct: every regimen has `dx_reg_start_int` (days from diagnosis) |
| Time from diagnosis to metastasis | Not a column | `dx_to_dmets_days`, plus per-site intervals |
| Grade | Not present | `ca_grade` |
| Number and type of metastatic sites | Site flags from radiology reports (10 sites) | `dist_mets_*` flags with dates for 17 sites |
| ECOG | Not present | Not found in the guide |
| Weight | Not present | Not found in the guide |
| Prior therapy lines with dates | Drug start and stop on the timeline, MSK-administered only; outside treatment is one yes/no flag | `regimen_number`, `regimen_drugs`, start and end intervals, discontinuation flag |
| Adjuvant versus metastatic setting | Must be derived | Flag for regimen received before distant metastasis (`reg_rcvd_before_distant_mets`); PFS filled only for metastatic regimens |
| Best response to earlier therapy | Not present | Not present as a variable; per-scan and per-note cancer status exist |
| Prior radiotherapy and surgery | Surgery and radiation on the timeline | Not in the 9 public tables as far as I could see |
| HR / HER2 | `HR`, `HER2` from notes | ER, PR, HER2 values and `bca_subtype` |
| Outcome | Must be built from per-report labels; overall survival is given | Ready-made PFS-I, PFS-M, time to next treatment and overall survival per regimen |

**How the outcomes differ from investigator-assessed PFS in a trial**

| Aspect | Trial PFS | GENIE BPC PFS-I / PFS-M | MSK-CHORD |
|---|---|---|---|
| Who decides | Investigator, by RECIST measurements | A curator reads the radiologist's report (PFS-I) or the oncologist's note (PFS-M) | A language model reads the radiology report impression |
| Scan schedule | Fixed by protocol | Routine care, irregular | Routine care, irregular |
| Censoring | Per protocol | At the start of the next regimen, or end of follow-up | Not defined; the user must choose |
| Deaths | Counted as events | Counted as events | Death dates available |

Sources: [GENIE BPC BrCa Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf); [MSK-CHORD paper](https://www.nature.com/articles/s41586-024-08167-5).

**Known problems**

- Entry at sequencing. Both cohorts include a patient only if a tumour was sequenced. The MSK-CHORD authors say this over-represents advanced disease and recent progression. The GENIE guide warns of bias from the same cause. [MSK-CHORD paper](https://www.nature.com/articles/s41586-024-08167-5); [GENIE Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- Time zero. MSK-CHORD timelines are centred on the sequencing date, not on treatment start. [cBioPortal forum](https://groups.google.com/g/cbioportal/c/s3tLHTUrT2E)
- Missing outside treatment. MSK-CHORD records drugs given at MSK; 749 of the HR+/HER2- patients had prior drug treatment elsewhere and 959 are unknown. [cBioPortal summary](https://www.cbioportal.org/study/summary?id=msk_chord_2024)
- Regimen splitting. In GENIE, LHRH drugs are separate regimens and can overlap the next regimen. [GENIE Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- Redaction. GENIE hides names and durations of investigational drugs. [GENIE Data Guide](https://www.aacr.org/wp-content/uploads/2025/12/GENIE-BPC-BrCa_v1.0-public-Analytic-Data-Guide.pdf)
- Centre mix. MSK-CHORD is one US centre. GENIE BPC breast is three US centres, and MSK is one of them, so the two cohorts overlap. [MSK-CHORD paper](https://www.nature.com/articles/s41586-024-08167-5); [AACR GENIE page](https://aacrprojectgenie.org/data/bpc-brca-v1-0-public/)
- Transfer is weak even inside this data family. A 2026 preprint that rebuilt metastatic treatment lines reports a C-index of 0.68 internally and 0.63 to 0.65 on the GENIE BPC sites it used for external testing (as summarised in our earlier review `04_ml_for_pfs.md`). [Zhao 2026, medRxiv](https://doi.org/10.64898/2026.02.24.26346242)

### Inferences
- Immortal time is the main trap. A patient sequenced after starting a CDK4/6 inhibitor is in the cohort only because they were still alive and under care at sequencing. Regimens that began before sequencing need left truncation (delayed entry), or they will look too good.
- "Censored at next regimen" hides some progressions. A patient who switches drug without a scan that says "worse" is censored, not counted as an event. Time to next treatment is the safer endpoint for ranking in such data, and it is closer to what routine-care data can measure.
- For a ranking model, a noisy but unbiased outcome is tolerable. A biased time zero is not. So any use of either cohort should be limited to regimens that start after cohort entry, which shrinks the sample further.
- Both are US academic centres with mostly palbociclib. The trial is German with ribociclib plus letrozole. Drug and country differ, so only the relative ordering of patient types could carry over.
- Neither cohort has ECOG or weight. A model trained on them could not use two of our matched variables, so they could only inform a small side model on line of therapy, sites, stage and timing.

### Gaps
- No published head-to-head of PFS-I or PFS-M against RECIST PFS in breast cancer was found in this session. The agreement between them for CDK4/6 regimens is unknown to me.
- I did not find the share of regimens that start before sequencing in either cohort.

---

## 5. Aggregate-data alternative: published Kaplan-Meier curves and tools that rebuild patient-level data from them

### Takeaway
This route is allowed by the host and cheap. Open sources already give first-line versus pretreated outcomes for ribociclib and palbociclib, and free tools rebuild approximate patient-level times from a curve with hazard-ratio error of about 3% when a number-at-risk table is printed and about 7% without one.

### Cited Findings

**Host position**

- The host said that using published literature, including digitised curves, is "generally acceptable" and asked teams to cite sources. [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844)

**Sources that split outcomes by line of therapy or prior treatment** (collected by a helper agent; it could not view the figure images, so "at-risk table" is unverified unless stated)

| Source | Licence | What it gives | Groups and size | Medians (months) |
|---|---|---|---|---|
| RIBECCA results on [ClinicalTrials.gov NCT03096847](https://clinicaltrials.gov/study/NCT03096847) | Registry record, no article licence | Median PFS and Kaplan-Meier estimates at weeks 24, 48 and 72, per cohort | A first-line postmenopausal 307; B1 first-line premenopausal 26; B2 pretreated 154 | 21.8; 16.5; 8.8. Estimates at 24 / 48 / 72 weeks: A 73.1 / 61.9 / 54.5%; B1 67.0 / 58.7 / 49.6%; B2 63.8 / 47.5 / 39.3% |
| RIBECCA paper, [Fasching et al., Eur J Cancer 2024](https://doi.org/10.1016/j.ejca.2023.113480) | CC BY-NC-ND (from Europe PMC metadata) | Curves by cohort; factors linked to shorter PFS (ECOG, grade, PR-negative) | 487 evaluable | A 21.8; B 11.0 |
| [Cottu et al. 2022, The Breast](https://pmc.ncbi.nlm.nih.gov/articles/PMC9073296/), CompLEEment-1 subgroups (ribociclib + letrozole) | CC BY | Fig. 2 A-E, time to progression | Prior chemotherapy for advanced disease 194; ECOG 2 112; CNS metastases 51; visceral + prior chemo 146; visceral + ECOG 2 77 | 18.4; 19.5; not reached; 13.7; 18.8 |
| [De Laurentiis et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8505291/), CompLEEment-1 core | CC BY | Fig. 1, time to progression, all patients | 3,246 | 27.1 |
| [Gehrchen et al. 2024, BJC Reports](https://pmc.ncbi.nlm.nih.gov/articles/PMC11523969/), Denmark, real world | CC BY | Fig. 2, PFS by line and by drug | First line 1,554 (ribociclib 359); second line 515 (ribociclib 81) | Ribociclib first line 42.4, second line 18.5; palbociclib 32.0 and 13.6 |
| [Yoshinami et al. 2024, Breast Cancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC11194199/), Japan, palbociclib | CC BY | Fig. 2a, real-world PFS by line; Table 3 medians by ECOG, liver, visceral, bone-only, menopausal status, per line | First line 420; second line 257 | 24.5; 14.5 |
| [Fountzilas et al. 2020, ESMO Open](https://pmc.ncbi.nlm.nih.gov/articles/PMC7437702/), Greece, mostly palbociclib | CC BY | Fig. 2B, PFS by line | First 149; second 96; third or later 119 | 18.7; 12; 7.4 |
| [Fasching et al. 2026, Int J Cancer](https://doi.org/10.1002/ijc.70397), RIBANNA (first line only) | CC BY | PFS overall and by ECOG, site pattern, treatment-free interval, grade | 1,852 on ribociclib | 35.0 overall; treatment-free interval up to 12 months 17.9 versus 40.1 beyond |
| [Di Leo et al. 2018, npj Breast Cancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299082/), MONARCH 2 and 3 (abemaciclib) | CC BY | PFS by liver metastases, bone-only, PgR, grade, ECOG, treatment-free interval | Numbers are inside the images | Not extracted |
| MONALEESA-3, ribociclib + fulvestrant ([Slamon 2018, JCO](https://pubmed.ncbi.nlm.nih.gov/29860922/); [ASCO Post summary of the 2020 update](https://ascopost.com/articles/2020/01-january/os-with-the-addition-of-ribociclib-to-fulvestrant-in-hr-positive-her2-negative-advanced-breast-cancer/)) | No open licence found | PFS by line | 484 on ribociclib | First line 33.6; second line or early relapse 14.6 |
| PALOMA-3, palbociclib + fulvestrant, pretreated ([Rugo 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8342589/)) | CC BY-NC-ND | PFS by prior chemotherapy for advanced disease | No prior chemo 234; prior chemo 113 (palbociclib arm) | 12.9; 9.5 |
| SONIA ([Nature 2024](https://doi.org/10.1038/s41586-024-08035-2)) | Not open access | First-line PFS and PFS after two lines, by strategy; 91% palbociclib | 1,050 | First-line PFS 24.7 versus 16.1 |

- First line versus pretreated, same source: RIBECCA 21.8 versus 8.8; MONALEESA-3 33.6 versus 14.6; Denmark ribociclib 42.4 versus 18.5; Japan 24.5 versus 14.5; Greece 18.7 versus 12 and 7.4. Sources as in the table above.
- One number-at-risk table was confirmed by reading the PDF text: CompLEEment-1 overall curve in [Campone et al. 2022](https://doi.org/10.1007/s10549-022-06543-1) (every 3 months, starting 3,246, 2,594, 2,265, 2,044). That article is under an exclusive publisher licence, not CC BY.

**Tools**

| Tool | Input | Software licence | Reported accuracy | Source |
|---|---|---|---|---|
| Guyot et al. 2012 algorithm | Digitised curve points; number at risk and total events if printed | R code in the paper's additional file; no separate code licence stated; article CC BY 2.0 | With all information, mean absolute error 0.017 on the log hazard ratio; 0.198 with neither at-risk numbers nor event totals | [Guyot 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3313891/) |
| IPDfromKM (Liu, Zhou, Lee 2021), R package and web app | Points (own click tool), at-risk times and numbers, optional totals | GPL-2 | Medians within 5% in most simulated cases; authors say accuracy cannot be good without at-risk numbers | [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8168323/); [CRAN](https://cran.r-project.org/web/packages/IPDfromKM/index.html) |
| Independent check of IPDfromKM | 46 published curves, 58 hazard ratios | n/a | Mean hazard-ratio difference 2.85% (range 0 to 23.25%); 6.62% without at-risk numbers; Guyot code 2.93% | [Kim et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12409465/) |
| SurvdigitizeR | Image; digitises only | Not clearly stated on GitHub | Error 0.012 versus 0.014 for manual on 60 simulated plots | [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11245803/) |
| reconstructKM | Clicked points plus at-risk table | GPL-3 | No validation paper found | [CRAN manual](https://cran.r-project.org/web/packages/reconstructKM/refman/reconstructKM.html) |
| WebPlotDigitizer | Image; point extraction only | AGPL-3.0 | No survival-specific validation found | [GitHub](https://github.com/automeris-io/WebPlotDigitizer) |

- Known limits of every such tool: no covariates per patient, only the marginal curve of each printed subgroup; censoring is assumed even within each interval; accuracy drops with small groups, overlapping curves and missing at-risk tables. [Guyot 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3313891/); [Kim et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12409465/)
- Others have used rebuilt data as a design database of 153 oncology trials and as input to Bayesian priors for a target trial. [KMDATA](https://doi.org/10.1093/database/baab037); [LEAD-ONC preprint](https://arxiv.org/abs/2602.08172)

### Inferences
- Across five sources the first-line median is about 1.6 to 2.5 times the pretreated median. This ratio is arithmetic on the published medians, not a published figure.
- For a ranking metric we do not need rebuilt patient rows at all for the main effect. We need the size of the shift between first-line and pretreated patients, and that can be read from medians and landmark percentages. The RIBECCA registry record gives exactly that for the trial itself, with no article licence in the way.
- Curve rebuilding adds value only for the **shape** (for example, whether pretreated patients fail early or steadily), which matters if the model outputs time-dependent risk.
- The tools give one group per curve and no covariates. They cannot teach how to rank patients **inside** the pretreated group. Subgroup tables per line (Yoshinami Table 3, Cottu Fig. 2) are the only open evidence on that.
- The GPL and AGPL licences on the tools cover the tool code. If the tools are used offline to make a small table of numbers and are not shipped in the solution, the solution's licence is not affected. This is my reading.
- Prefer CC BY sources and the registry record. The RIBECCA paper and PALOMA-3 subgroup paper are non-commercial, the class the host advises against. Citing a number from them is a separate, lower-risk matter than copying a figure.

### Gaps
- Number-at-risk tables are unverified for every figure except Campone 2022. A person needs to look at each figure before digitising.
- The reuse terms of ClinicalTrials.gov records were not retrieved. Check the site's terms page before relying on "no licence issue".
- The exact definition of "pretreated" in RIBECCA cohort B2 was not verified against the paper.
- Cottu's prior-chemotherapy subgroup has 194 patients while the core paper's baseline table lists 324; the helper agent could not resolve this.
- No pooled MONALEESA paper by line or by endocrine resistance was found, only a conference abstract on visceral disease.
- Licence labels came from article metadata relayed by a fetch tool. Re-check on the article page before citing in a submission.

---

## 6. Kaggle rules and past host statements: does data behind registration or a click-through still count as "freely and publicly available"?

### Takeaway
Yes for a free account plus click-through terms; hosts, including this competition's, say so in writing. No for anything needing institutional sign-off, a proposal or a negotiated agreement. Non-commercial licences are decided host by host, and here two tests apply: open access for all participants, and a licence that permits the sponsor's internal business use.

### Cited Findings

**This competition's rules** (read on the live page by a helper agent)

- External data must be "publicly available and equally accessible" to all participants at no cost, or meet a reasonableness standard set by the host with Kaggle. [Competition rules](https://www.kaggle.com/competitions/novartis-breastcancer/rules)
- The winner grants the sponsor a broad non-exclusive licence to the winning submission, for commercial use included. Third-party materials are carved out of that grant where their terms do not allow it, but they must at least permit the sponsor's "internal research, development, evaluation, and other internal business use". Winners must list all third-party materials and their licence terms. [Competition rules](https://www.kaggle.com/competitions/novartis-breastcancer/rules)
- The host added that competition data must not be de-anonymised or linked with other information, and that the sponsor makes the final assessment. [Kaggle thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844)

**Past rulings on access conditions**

| Competition | External data and its access condition | Ruling | Source |
|---|---|---|---|
| Novartis Breast Cancer Progression (this one) | Account plus click-through | Generally acceptable if open to all | [thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844) |
| Same | Controlled access (dbGaP, Vivli, ClinicalStudyDataRequest) | Does not meet the requirements | same |
| RSNA Screening Mammography 2023 | VinDr-Mammo on PhysioNet, needs a signed data use agreement | Allowed, as long as restrictions are not substantially greater than those on the competition data. Prize-range teams report using it. A public re-upload to Kaggle was taken down | [thread 373211](https://www.kaggle.com/competitions/rsna-breast-cancer-detection/discussion/373211) |
| Same | Models trained on a non-public hospital dataset | Not eligible to win | [thread 379133](https://www.kaggle.com/competitions/rsna-breast-cancer-detection/discussion/379133) |
| RSNA Knee Abnormality Detection 2026 | Dataset needing a formal agreement with the hospital | Not allowed | [thread 734109](https://www.kaggle.com/competitions/rsna-knee-abnormality-detection/discussion/734109) |
| Same | General line | Sets needing only "registration and acknowledgement of licensing terms" clearly qualify; sets needing an institutional research agreement or an institutional affiliation clearly do not | [thread 743416](https://www.kaggle.com/competitions/rsna-knee-abnormality-detection/discussion/743416) |
| Same | Sets needing ethics approval, negotiated agreements or lengthy credentialing | May be a meaningful accessibility barrier | [thread 733965](https://www.kaggle.com/competitions/rsna-knee-abnormality-detection/discussion/733965) |

**Past rulings on non-commercial licences**

| Competition | Licence at issue | Ruling | Source |
|---|---|---|---|
| Novartis (this one) | CC BY-NC-ND (MSK-CHORD named) | Advised against; likely does not permit the required use | [thread 769844](https://www.kaggle.com/competitions/novartis-breastcancer/discussion/769844) |
| NBME Score Clinical Patient Notes 2022 | CC BY-NC-SA | Not permitted | [thread 317929](https://www.kaggle.com/competitions/nbme-score-clinical-patient-notes/discussion/317929) |
| Deepfake Detection Challenge 2020 | Non-commercial or research-only datasets | Prohibited; they would break the winner licence. The first-place solution was later voided over external data permissions (per the team's own write-up) | [thread 133316](https://www.kaggle.com/competitions/deepfake-detection-challenge/discussion/133316); [thread 157983](https://www.kaggle.com/competitions/deepfake-detection-challenge/discussion/157983) |
| RSNA Knee 2026 | Non-commercial research licences | Not excluded for that reason alone; compliance is the team's duty | [thread 733965](https://www.kaggle.com/competitions/rsna-knee-abnormality-detection/discussion/733965) |
| Enveda CASMI 2026 | CC BY-NC and similar | Allowed after an initial restriction was lifted; a paid, non-redistributable library was not allowed | [thread 750330](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/750330) |
| SIIM-ISIC 2020, OSIC 2020 | Research-use data | Allowed if freely available for research or academic use | [SIIM-ISIC thread](https://www.kaggle.com/competitions/siim-isic-melanoma-classification/discussion/154296); [OSIC thread](https://www.kaggle.com/competitions/osic-pulmonary-fibrosis-progression/discussion/164883) |

**General Kaggle staff statements**

- External data must be public, free and equally accessible; it cannot be proprietary, paid for or generally inaccessible. There is no requirement to post external data use on the forum. [OpenVaccine thread, Kaggle staff, 2020](https://www.kaggle.com/competitions/stanford-covid-vaccine/discussion/185202)
- Kaggle used to require a disclosure thread a week before the deadline and has dropped that practice. Staff will not give legal readings of licences, and called non-commercial licences an unclear area. [March Mania 2024 thread, Kaggle staff](https://www.kaggle.com/competitions/march-machine-learning-mania-2024/discussion/494656)

**Other platforms, for contrast**

- DrivenData rules in one 2020s challenge require external data under a permissive open licence that does not prohibit commercial use, such as CC0 or CC BY. [DrivenData rules](https://www.drivendata.org/competitions/298/literacy-screening/page/934/)
- A DrivenData forum reply in 2026 said models trained on a registration-plus-agreement Parkinson's dataset would not be prize-eligible, because that agreement limits how trained models may be shared. The replier's role is not shown. [DrivenData forum](https://community.drivendata.org/t/is-ppmi-dua-gated-acceptable-as-external-data-for-prize-eligibility/11472)
- Zindi allows only data freely available to everyone and asks teams to have it confirmed by the platform. [Zindi rules](https://zindi.world/rules)

### Inferences
- The pattern across hosts is consistent: the test is the size of the barrier, not the mere existence of a login. Self-service registration passes. A human approval step that could refuse someone, or that needs an institution, fails or is at risk.
- GENIE's process sits in between: self-service, free, no proposal, but with a request form that asks for an institution and an approval by an access team. Under the RSNA wording this is closer to the allowed side if approval is routine, but only this host's answer counts.
- Terms that forbid redistribution are compatible with use (the VinDr-Mammo case) but not with uploading the data to Kaggle.
- When the sponsor is a company that wants business use of the solution (Deepfake, NBME, this competition), non-commercial data is refused or advised against. Research-society hosts are more lenient. Our host is in the first group.
- There is no disclosure deadline, but a provenance log of every external source and its licence is needed for the winner's declaration.

### Gaps
- No Kaggle staff statement was found that addresses registration or click-through directly. All direct statements are from hosts.
- No ruling was found for MIMIC or other credentialed PhysioNet sets, Data Science Bowl 2017, Mayo STRIP AI, CAFA 5 or Leash BELKA.
- The DrivenData, Zindi and AIcrowd wording came through a tool that returns excerpts; treat it as fragments.
- Forum posts were read in part. Later replies in thread 769844 may have appeared since.

