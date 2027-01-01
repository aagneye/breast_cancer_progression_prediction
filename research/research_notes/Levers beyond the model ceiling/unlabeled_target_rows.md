# Using the unlabeled test rows: harmonisation, self-training and test-time adaptation

Written 1 Jan 2027. Scope: methods that use the feature rows of the test patients (no outcomes) inside the notebook to improve a small survival ranking model. This note does not repeat what [07_domain_shift.md](../../literature/07_domain_shift.md) and [REPORT.md](../../REPORT.md) already cover (CORAL and similar methods in five benchmarks, importance weighting, the covariate-shift classifier check, GuanRank targets, pretrained table models). It looks for what is different.

**How each claim is marked**

- **[V]** verified: I read the full text, or the section that holds the claim.
- **[A]** verified from the abstract only.
- **[U]** unverified: the claim comes from a search-result summary or from memory. Check before relying on it.

All web pages were read through a page-reading tool that summarises the page. Numbers marked [V] were transcribed by that tool, so spot-check any number before quoting it outside the team.

**Terms**

- **Harmonisation**: changing the values of a column in one study so that they are on the same scale as in another study. *Location* is the average level of the column, *scale* is its spread.
- **Quantile matching**: give each trial patient the registry value that sits at the same percentile. Also called feature-specific quantile normalisation.
- **ComBat**: a harmonisation method from genomics. It removes a per-study shift and a per-study spread from each column. "Protecting covariates" means it first explains the column by patient characteristics, and only harmonises what is left.
- **Pseudo-label**: a model's own prediction for an unlabeled patient, used as if it were a true outcome. **Self-training** retrains the model on these.
- **Co-training**: two models that see different groups of columns (two *views*) label data for each other.
- **Transductive**: a method that is allowed to look at the test rows' features while it makes its predictions.
- **Count-like column**: a number of recorded things per patient (side effects, medicines, dose changes).

**Bottom line**

1. **The metric already does most of what harmonisation is for.** In published work, harmonising a test batch helps mainly by removing a per-study shift in level. A shift in level cannot change the order of patients inside one study for a linear model. So for the Cox ranker, per-study centring is exactly a no-op. Only the relative *spread* of a column matters, and rescaling the spread is the one harmonisation step that the closest published study could not recommend.
2. **Blanket harmonisation of all columns is the known failure case.** When the studies truly differ in patient mix, harmonisation without protection removes real signal (published falls from AUC 0.97 to 0.70 and 0.81 to 0.64).
3. **A model retrained on its own pseudo-labels mostly reproduces itself.** The published exceptions need one of three things we do not have: clusters in the target data, a chain of intermediate domains, or very few labels.
4. **Teacher-to-student distillation on the trial rows cannot add information about the outcome.** It can only re-express the teacher.
5. **Test-time adaptation papers for tables are mainly about correcting the share of each class.** That is a shift in level, so it cannot change a within-study ranking.
6. **Honest expectation: the unlabeled trial rows are worth about zero to +0.003 C-index on the trial half.** Their best use is insurance: checks that run on the hidden data and switch off a column that behaves differently there. My confidence that nothing in this note gives more than +0.005 on the trial half is about 75%.

---

## 1. Harmonisation across studies: per-study standardising, quantile matching, ComBat, within-study ranks

### Takeaway

Harmonising a test study with its own unlabeled rows is well supported for classifiers that use a fixed threshold, and the gain comes from removing a per-study shift in level. Our metric makes that shift irrelevant for linear rankers. What remains is rescaling the spread of single columns, which helps only if a column is recorded on a different scale in the trial and hurts if the trial simply has a different patient mix. Within-study ranking of count-like columns is therefore **not** automatically safe. In our own synthetic check no harmonisation method moved the trial C-index by more than 0.001 once counts were log-transformed.

### Cited Findings

**Harmonising the test batch with its own unlabeled rows**

- [V] The closest controlled study adjusts each test batch towards the training data using only the test batch's own rows and leaves the trained model unchanged ("addon" adjustment). ComBat, mean-centring and two ratio methods "perform comparably well" and are recommended. It used 34 gene-expression data sets, predicted the patient's sex (a very strong signal), and scored a fixed-threshold classifier (Matthews correlation). — [Hornung et al. 2017, technical-report version](https://epub.ub.uni-muenchen.de/28298/1/TR.pdf) ([journal record](https://dblp.uni-trier.de/rec/journals/bioinformatics/HornungCBB17.html))
- [V] In the same study, standardising (which also rescales the spread) "was very bad" for three of the classifiers, so the authors say it "cannot be recommended". Two more elaborate methods (frozen SVA and FAbatch) "did not improve performance in any of the settings" and "were often harmful". — [Hornung et al. 2017](https://epub.ub.uni-muenchen.de/28298/1/TR.pdf)
- [V] Boosting and random forests did not benefit. Random forests got clearly worse when the class mix differed between training and test data: after ComBat the forest put almost all test observations in the class that was more common in training. The authors' explanation is that matching the means moves the best split point away from where the trees learned it. — [Hornung et al. 2017](https://epub.ub.uni-muenchen.de/28298/1/TR.pdf)
- [V] With very small test batches (five observations) the adjustment often made results slightly worse. — [Hornung et al. 2017](https://epub.ub.uni-muenchen.de/28298/1/TR.pdf)
- [A] Quantile matching of each gene to the training distribution let a classifier trained on one measuring platform assign subtypes on another with up to 98% (breast) and 97% (colorectal) accuracy. Accuracy peaked when the test set had at least 25 samples. — [Franks et al. 2018, via Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1093/bioinformatics/bty026%22&resultType=core&format=json)
- [U] A 2024 follow-up reports that matching only mean and variance does as well as full quantile matching, and warns that results depend on how the training and test distributions differ. — [BMC Bioinformatics 2024](https://link.springer.com/doi/10.1186/s12859-024-05759-w)
- [V] ComBat-Predict harmonises a new site without refitting on the old sites. It worked with 3 to 20 subjects per new site, needs the new site's covariates, and lowered the prediction error on held-out sites in brain-imaging data. Designs where site and diagnosis are strongly linked were not tested. — [ComBat-Predict, via Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12407725/fullTextXML)

**When harmonisation destroys signal**

- [V] When the outcome is unevenly spread over sites, ComBat without protection removes outcome signal. Reported falls: sex classification AUC 0.97 to 0.70, dementia 0.81 to 0.64, discharge after sepsis 0.77 to 0.57, and age prediction error 6.2 to 15.9 years. Protecting the outcome restores performance but needs the test labels, which is leakage. When the outcome was evenly spread over sites, **no** harmonisation scheme beat the unharmonised data. — [arXiv 2410.19643 (PrettYharmonize)](https://arxiv.org/html/2410.19643v1)
- [A] Batch adjustment that keeps group differences can create false group differences, and plain adjustment can shrink real ones, "when study groups are not evenly distributed across batches". — [Nygaard et al. 2016, via Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1093/biostatistics/kxv027%22&resultType=core&format=json)
- [U] ComBat attributes real biological differences to the batch when a biological factor is unevenly spread and left out of the model; the fix is to include it as a covariate. — [arXiv 2511.04458](https://arxiv.org/pdf/2511.04458), [reComBat](https://www.biorxiv.org/content/10.1101/2021.11.22.469488.full.pdf)
- [U] The psychometric version of quantile matching (equipercentile equating with random groups) assumes both groups have the same ability distribution, and its bias grows as the groups differ. — [Powers and Kolen, summary](https://www.bohrium.com/paper-details/evaluating-equating-accuracy-and-assumptions-for-groups-that-differ-in-performance/813151049870213120-7571)

**What a measurement difference does to discrimination**

- [V] A constant shift in how a predictor is measured at validation has "no apparent effect on the c-statistic" (0.590 against 0.589). It only breaks calibration. — [Luijken et al. 2019](https://ar5iv.labs.arxiv.org/html/1806.10495)
- [V] A change in the *strength* of the link between the measured and the true value does change discrimination: 0.71 to 0.63 when it halves, 0.71 to 0.77 when it doubles. — [Luijken et al. 2019](https://ar5iv.labs.arxiv.org/html/1806.10495)
- [V] When the predictor is measured *more precisely* at validation than at development, the c-statistic rises (0.655 to between 0.681 and 0.781) and the calibration slope is far above 1 (2.16 to 3.16). A slope above 1 means the model gives that predictor too little weight in the new setting. — [Luijken et al. 2019](https://ar5iv.labs.arxiv.org/html/1806.10495)

**Related evidence**

- [A] Replacing a neural network's normalisation statistics with those of the unlabeled test batch helps under synthetic corruption, and "does not seem to perform as well under more natural types of dataset shift". — [Nado et al. 2020](https://arxiv.org/abs/2006.10963)
- [U] Radiomics survival models still lost discrimination at external centres after ComBat (cross-validated C-index 0.69, external 0.62 and 0.64). — [arXiv 2603.19368](https://arxiv.org/pdf/2603.19368)
- [V] In a skin-lesion study on the ISIC 2024 competition data, columns that express each lesion relative to the same patient's other lesions made up about 65% of the tree model's total gain. No comparison without them is given. — [Raja et al. 2026, project page](https://junaidaliop.github.io/isic2024-tbp/)
- Our earlier synthetic test of ranking **every** column within its study gave 0.000, −0.003 and +0.001 in three shift settings. — [07_domain_shift.md, section 3.1](../../literature/07_domain_shift.md)

### Inferences

**Why the metric changes the picture (derived, not sourced).**

- *Linear ranker.* The score is a weighted sum of columns. Adding a constant to one column for every patient of a study adds the same constant to every score in that study, so the order inside the study is unchanged. Per-study centring therefore has exactly zero effect on the Cox ranker. Hornung's helpful methods are mostly mean-matching methods scored with a fixed threshold. Our metric gives that benefit for free.
- *What is left for a linear ranker* is one number per column: by how much to multiply its weight in the trial. Per-study standardising multiplies the weight by (registry spread ÷ trial spread).
- *The right direction of that multiplier is not known in advance.* If the trial records a count three times as often, the raw-scale weight should go down. If the trial measures a column more reliably, Luijken's result says the weight should go up. The two arguments point in opposite directions for the same column.
- *A log transform removes most of the problem.* "Recorded k times as often" multiplies a count. On the log scale that is close to a shift in level, which is a no-op.
- *Trees.* A tree is unchanged by any order-preserving transform of a training column. So ranking a column inside the registry does nothing by itself. The whole effect comes from how trial values are mapped onto the registry scale, that is, from where the trial values fall relative to the learned split points. Hornung's finding that forests suffer when the class mix differs applies here.

**Is within-study ranking of count-like columns theoretically safe? No, with a precise condition.**

- It is correct when the two studies have the *same* spread of underlying patient severity and only the recording differs. Then the patient at the 80th percentile of the trial really is like the registry patient at the 80th percentile.
- It is wrong when the recording is the same and the patient mix differs. A trial of uniformly fit patients gets stretched to cover the full registry range, and the column receives too much weight against the others.
- It never reorders patients on that one column. The damage can only come through the column's weight relative to other columns, so it is bounded by how much the column matters.
- Counts have many ties. If half of the registry patients have zero recorded side effects and few trial patients do, quantile matching maps the lower half of the trial onto zero and throws away the trial's finer detail.
- The protected variant (explain the column by stable clinical columns first, then match only the leftover spread) keeps the part of a real difference that the clinical columns can explain. It is ComBat with covariates, reduced to one column and two studies.

**Own synthetic check (no competition data).** 200 repetitions. Registry 1,150 and trial 346 patients, about half with events. Eight clinical columns (six with a real effect) and one count column that is a noisy reading of a hidden frailty that also raises risk. Effect sizes were scaled so that the C-index without any shift is about 0.65. The trial differs in up to three ways: counts recorded three times as often; a healthier and narrower patient mix; extra variation in the counts that is unrelated to risk. All adjustments use only the trial's unlabeled rows, and the score is computed on those same 346 rows, as in the competition. Standard errors of the changes are 0.0000 to 0.0009. I chose the effect sizes, so read direction and rough size only.

Ridge Cox, count entered as log(1 + count). Change in trial C-index against no adjustment:

| The trial differs by | C, no adjustment | Standardise per study | Quantile match | Protected (covariates first) | Column dropped |
|---|---|---|---|---|---|
| Nothing | 0.653 | 0.0000 | 0.0000 | 0.0000 | −0.0026 |
| Counts recorded 3 times as often | 0.648 | −0.0001 | −0.0001 | −0.0001 | −0.0035 |
| Patient mix only | 0.617 | −0.0003 | −0.0007 | −0.0003 | −0.0005 |
| Recording and patient mix | 0.615 | −0.0001 | −0.0003 | −0.0001 | −0.0005 |
| Recording and unrelated variation | 0.648 | +0.0008 | +0.0006 | +0.0009 | −0.0005 |
| All three | 0.615 | +0.0010 | +0.0012 | +0.0012 | +0.0012 |

Ridge Cox, count entered raw:

| The trial differs by | C, no adjustment | Standardise per study | Quantile match | Protected | Column dropped |
|---|---|---|---|---|---|
| Nothing | 0.653 | 0.0000 | −0.0001 | −0.0001 | −0.0030 |
| Counts recorded 3 times as often | 0.648 | +0.0003 | +0.0002 | +0.0005 | −0.0033 |
| Patient mix only | 0.618 | −0.0004 | −0.0004 | −0.0005 | −0.0011 |
| Recording and patient mix | 0.615 | +0.0006 | +0.0004 | +0.0008 | −0.0001 |
| Recording and unrelated variation | 0.642 | +0.0072 | +0.0073 | +0.0074 | +0.0060 |
| All three | 0.612 | +0.0040 | +0.0040 | +0.0043 | +0.0039 |

Shallow boosted Cox trees (depth 2, 150 trees), count as log(1 + count):

| The trial differs by | C, no adjustment | Standardise per study | Quantile match | Protected | Column dropped |
|---|---|---|---|---|---|
| Nothing | 0.642 | −0.0002 | −0.0001 | −0.0002 | −0.0031 |
| Counts recorded 3 times as often | 0.637 | +0.0002 | +0.0006 | +0.0003 | −0.0023 |
| Patient mix only | 0.605 | +0.0003 | +0.0004 | 0.0000 | −0.0016 |
| Recording and patient mix | 0.604 | −0.0003 | −0.0001 | −0.0006 | −0.0019 |
| Recording and unrelated variation | 0.640 | +0.0005 | +0.0008 | +0.0008 | −0.0008 |
| All three | 0.604 | +0.0012 | +0.0012 | +0.0012 | +0.0005 |

A second run with new random draws (200 repetitions) tested two simpler repairs: clipping the trial values to the registry's 1% to 99% range, and a half-way rescaling (the square root of the spread ratio). Change in trial C-index against no adjustment:

| The trial differs by | Ridge, log count: clip | Ridge, log count: half-way | Ridge, raw count: clip | Ridge, raw count: half-way | Trees: clip |
|---|---|---|---|---|---|
| Nothing | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| Counts recorded 3 times as often | −0.0008 | 0.0000 | +0.0002 | +0.0007 | 0.0000 |
| Patient mix only | 0.0000 | −0.0002 | 0.0000 | −0.0002 | 0.0000 |
| Recording and patient mix | +0.0001 | 0.0000 | +0.0004 | +0.0004 | 0.0000 |
| Recording and unrelated variation | +0.0001 | +0.0006 | +0.0051 | +0.0052 | 0.0000 |
| All three | +0.0003 | +0.0007 | +0.0025 | +0.0029 | 0.0000 |

The two runs differ by up to 0.001 on the same cell (for example "column dropped" under "all three": +0.0012 and +0.0023). Read any difference below 0.001 as noise.

What the check says:

- With counts on the log scale, a threefold difference in recording costs nothing and no harmonisation method moves the result by more than about 0.001 in either direction.
- Harmonisation pays (+0.004 to +0.007) only when counts enter raw **and** the trial's counts carry variation unrelated to risk. In that case dropping the column does almost as well, and clipping alone recovers +0.003 to +0.005.
- Clipping does nothing for trees, which are already flat outside the range they were trained on. For a log count it cost 0.0008 in the one setting where high trial counts were real signal.
- Dropping a count column that truly carries signal costs about 0.003 when the trial resembles the registry.
- Quantile matching was the weakest choice under a pure patient-mix difference, as the theory predicts, but the loss was only 0.0007.
- So "log transform, harmonise, keep" was at most 0.001 worse than "drop" (when all three differences were present) and up to 0.0035 better (when the column carried real signal). This assumes the column means the same thing in both studies. REPORT.md gives reasons to doubt that for side-effect counts.

### Gaps

- No published study tests per-study harmonisation for a **within-study ranking** metric. Every paper found scores a pooled or fixed-threshold metric, where the shift in level matters.
- No study was found on harmonising routine-care records against trial records for survival prediction. The closest evidence is from gene expression, imaging and risk-model measurement error.
- I could not open the full text of Franks 2018 or the 2024 follow-up, so the size of the gain from quantile matching over no adjustment is not confirmed.
- The recording intensity of the hidden trial is unknown. The check assumes a factor of three.

---

## 2. Self-training and pseudo-labels under a shift in the population

### Takeaway

Retraining a linear or tree model on its own predictions gives back nearly the same ranking. The published exceptions need cluster structure in the target, a gradual chain of domains, or very few labeled patients. None applies to ranking 346 trial patients with a model trained on 1,150. Expected gain: zero, with a small risk of loss.

### Cited Findings

- [A] For a linear classifier, minimising the entropy of predictions on unlabeled target data "will avoid using the spurious feature if initialized with a decently accurate source classifier". The setting: the spurious columns are Gaussian and unrelated to the label in the target, and the real signal columns come from a mixture of distributions. The objective has bad solutions, so the starting point matters. — [Chen, Wei, Kumar and Ma 2020](https://arxiv.org/abs/2006.10032)
- [A] Self-training works when the data "shifts gradually in distribution towards a target domain". Regularisation and sharpening of labels are "essential even when we have infinite data", and "directly adapting to the target domain can result in unbounded error". — [Kumar, Ma and Liang 2020](https://arxiv.org/abs/2002.11361)
- [V] Self-training for survival forests on 15 data sets (78 to 9,549 patients). Labels were removed at random from 5% to 75% of the training patients, so the unlabeled patients come from the same population. Average score: forest 61.0, plain self-training 62.3, self-training that also uses censoring times 64.9. The best variant won on 13 data sets, lost on 1 and tied on 1. Plain self-training was not among the methods reported as significantly better than the forest. — [Haredasht and Vens 2022](https://ar5iv.labs.arxiv.org/html/2210.13891)
- [V] The same authors note that a biased unlabeled set "could add noise" through the repeated relabelling, and did not test it. The paper labels its metric as C-index in the method section and as AUC in the results table. — [Haredasht and Vens 2022](https://ar5iv.labs.arxiv.org/html/2210.13891)
- [V] Practitioners' recipe: train, label the test rows, retrain on both. Use soft labels, a strong teacher (an ensemble), and a separate set of pseudo-labels for each validation fold so that validation patients are never labeled by a model that saw them. The article names an audio competition as its example and gives no measured gain. — [NVIDIA, Kaggle Grandmasters Playbook](https://developer.nvidia.com/blog/the-kaggle-grandmasters-playbook-7-battle-tested-modeling-techniques-for-tabular-data)
- [U] The Kaggle Book says one "cannot know beforehand" whether pseudo-labelling will work. — [The Kaggle Book](https://packtpub.com/en-eg/product/the-kaggle-book-9781801817479/chapter/modeling-for-tabular-competitions-9/section/pseudo-labeling-ch09lvl1sec52)
- [U] A 2026 theory paper finds self-training of linear classifiers works when pseudo-labels are fairly reliable and each update is large. It studies class imbalance, not spurious columns. — [JMLR 2026](https://www.jmlr.org/papers/volume27/22-0527/22-0527.pdf)
- Our earlier synthetic test of self-training lost 0.001 to 0.008 on the trial. — [07_domain_shift.md, section 3.1](../../literature/07_domain_shift.md)

### Inferences

- **Why it reproduces itself (derived).** Fit a linear model by least squares to its own predictions on the trial rows. The best fit is the old coefficients, exactly, whenever the trial columns are not redundant. With a ridge penalty the result is the old coefficients shrunk along directions in which the trial patients hardly vary. Those directions barely affect the trial ranking. No outcome information enters at any point.
- **Chen's exception needs clusters.** Entropy minimisation prefers directions along which the target scores fall into two separated groups. A risk score for progression is a smooth gradient with no gap in the middle, so the mechanism has nothing to hold on to. It would also need a made-up yes/no target, such as progression within a year.
- **The gradual-shift exception needs intermediate populations.** We have two studies and nothing in between.
- **The few-labels exception does not match our size.** Haredasht's gains come mostly from data sets with few labeled patients and from using censoring times, which is outcome information. We have 1,150 labeled patients and a ranker close to what the columns allow.
- **One case differs in kind: the 574 registry test rows.** They come from the training population. Self-training on them is still self-reproduction for the Cox model. For the tree rankers it acts as mild smoothing. REPORT.md already shows that averaging seeds and sub-samples adds nothing, so expect zero here too.

### Gaps

- I read only the abstracts of Chen 2020 and Kumar 2020, so the exact conditions of their theorems are not confirmed.
- No study was found that tests self-training for a survival ranker when the unlabeled patients come from a different study.
- No top Kaggle write-up was found that reports a measured gain from pseudo-labels on a small table with a population shift.

---

## 3. Co-training, teacher-to-student distillation, privileged information

### Takeaway

"Teacher on stable columns, student on all columns, fitted on the unlabeled trial rows" cannot discover how trial-only columns relate to the outcome. If the student sees the teacher's columns it simply copies the teacher. A student denied those columns learns to predict the teacher, not the outcome, and helps only under the strong co-training assumption that the two groups of columns are unrelated once the outcome is known. No evidence was found for this setting on small tables.

### Cited Findings

- [V] Domain adaptation with privileged information (DALUPI) is the nearest formal setting. The source has inputs, side information and labels. The target has inputs and side information without labels. Stage 1 learns input to side information on the target. Stage 2 learns side information to label on the source. Predictions chain the two. It needs the side information to be *sufficient* (the label depends on the input only through it) and the shift to be benign in the side information. All experiments are on images; the authors list other data types as future work. — [Breitholtz et al., DALUPI](https://ar5iv.labs.arxiv.org/html/2303.09350)
- [A] Co-training is defined for "two sufficient and redundant views". Variants that use two different learners on one view have also worked. — [Wang and Zhou 2017](https://arxiv.org/abs/1708.04403)
- [U] The original co-training analysis assumes the two views are independent given the label. Co-training does poorly when the views disagree strongly. — [Wang and Zhou 2017, full text](https://arxiv.org/pdf/1708.04403), ["Multi-View Learning in the Presence of View Disagreement"](https://arxiv.org/pdf/1206.3242)
- [U] Generalised distillation trains a teacher on privileged columns and a student to imitate it. A very accurate teacher can give high-variance targets and a weaker student. — [Lopez-Paz et al. 2015](https://arxiv.org/pdf/1511.03643), [arXiv 2209.08754](https://arxiv.org/pdf/2209.08754v1.pdf)
- [U] A 2026 multi-task method for tables predicts the privileged columns from the regular ones and reports gains on tabular data. The privileged columns are available in training and missing at test time, which is the reverse of our case. — [ÉTS repository record, 2026](https://espace2.etsmtl.ca/33552/1/Pedersoli-M-2026-33552.pdf)

### Inferences

- **The student copies the teacher (derived).** The teacher's score is a fixed function of the stable columns. A student that sees those columns among its inputs can reproduce the score exactly, and that is its best fit. The extra columns get zero weight on average and random weight in a sample of 346. The result is the teacher plus noise.
- **A student without the teacher's columns** learns "what would the stable-column model say, judged from the other columns". Blending it back gives more weight to the part of the teacher's signal that the second group of columns confirms. This adds accuracy only if the two groups make unrelated errors once the outcome is fixed. In clinical data both groups usually share causes that are not the outcome, such as age or how carefully a site records. The student then learns those shared causes.
- **DALUPI does not fit.** Its side information exists in both domains during training and is absent at test time. Our extra columns are present at test time and poorly recorded in training. No reading of our data satisfies its sufficiency assumption.
- **The honest statement about trial-only reliable columns:** their link to the outcome is not identified from unlabeled rows. It can come only from labels or from outside knowledge. This matches the earlier conclusion in 07_domain_shift.md about columns that are all zero in training.
- **One narrow use survives.** Trial rows are more complete, so they show how columns relate to *each other*. An imputation model fitted on training plus test rows can fill registry gaps better. That is Recipe 4 below.

### Gaps

- No paper was found on adapting to a target where some columns are *better* recorded than in the source. Work on missing modalities and privileged information studies the opposite direction.
- No co-training study for survival models was found. The search returned only the self-training paper in section 2.

---

## 4. Unsupervised alignment: CORAL, optimal transport, subspace alignment, adversarial training

### Takeaway

A sixth benchmark agrees with the five in 07_domain_shift.md. On real tables the simple linear alignments roughly match plain training, several transport methods fall below it, and there is no reliable way to choose among them without target labels. Nothing here changes the earlier advice to skip these methods.

### Cited Findings

- [V] SKADA-Bench compares 20 shallow adaptation methods on 12 data sets. The authors' safest defaults are the linear alignments (linear optimal transport, CORAL, subspace alignment). Reweighting methods often stay close to plain source training on real data. — [SKADA-Bench](https://arxiv.org/html/2407.11676v4)
- [V] On its two tabular sets: Phishing, source-only 0.91, CORAL 0.92, linear transport 0.91, entropic transport 0.86, joint transport 0.79. Mushrooms, source-only 0.72, CORAL 0.72, linear transport 0.76, subspace alignment 0.78, and four methods between 0.45 and 0.65. — [SKADA-Bench](https://arxiv.org/html/2407.11676v4)
- [V] Choosing settings without target labels is unreliable. The best label-free scorer correlates 0.71 with true target accuracy, the next 0.56, and three others 0.06 or less. Some methods lose up to 10 points under realistic selection. The authors call this an open problem. — [SKADA-Bench](https://arxiv.org/html/2407.11676v4)
- [U] The only positive survival-specific result found is the one already in 07_domain_shift.md: adaptation across cancer types on gene data with 19,171 columns. — [Shaker and Lawrence 2023](https://arxiv.org/abs/2212.00424)
- Our earlier synthetic test of CORAL gave −0.001, −0.003 and 0.000. — [07_domain_shift.md, section 3.1](../../literature/07_domain_shift.md)

### Inferences

- For a linear ranker and a within-study metric, CORAL is the many-column version of per-study standardising. Its shift in level is a no-op and only its rescaling acts. Section 1 shows that this rescaling is the part with no support.
- These methods assume the same relation between columns and outcome in both studies and differ only in how they match the column distributions. They cannot tell a difference in patient mix from a difference in recording, which is the distinction that matters here.

### Gaps

- I read the first 100,000 characters of SKADA-Bench. The appendix was not read.
- No benchmark was found with a survival outcome and about 1,000 source rows on clinical tables, other than those already in 07_domain_shift.md.

---

## 5. Transductive smoothing: spreading risk scores over neighbouring test rows

### Takeaway

No evidence was found for or against smoothing risk scores over nearest neighbours among test rows on clinical tables. The known successes are on data that come with a real graph. In our synthetic check smoothing did nothing for the Cox ranker and added about 0.005 to a lone tree ranker, in a world where the true risk is smooth. It is cheap to test on registry folds.

### Cited Findings

- [A] "Correct and Smooth" post-processes a simple model by spreading training errors and then smoothing predictions along the edges of a graph. It "exceeds or nearly matches" graph neural networks on node-classification benchmarks. The abstract says nothing about tables without a given graph. — [Correct and Smooth, arXiv 2010.13993](https://arxiv.org/abs/2010.13993)
- [V] In SKADA-Bench the transport method that propagates labels fell below source-only training on both tabular sets (0.64 against 0.72 and 0.86 against 0.91). — [SKADA-Bench](https://arxiv.org/html/2407.11676v4)

### Inferences

**Own synthetic check** (same setup as section 1; new score = half the old score plus half the mean score of the 10 nearest trial rows):

| The trial differs by | Ridge Cox | Boosted trees |
|---|---|---|
| Nothing | −0.0002 | +0.0053 |
| Counts recorded 3 times as often | −0.0001 | +0.0054 |
| Patient mix only | −0.0003 | +0.0055 |
| Recording and patient mix | 0.0000 | +0.0049 |
| Recording and unrelated variation | −0.0005 | +0.0042 |
| All three | −0.0012 | +0.0042 |

Standard errors 0.0002 to 0.0004.

- Smoothing a linear score over neighbours is the same as applying the model to locally averaged columns. It adds nothing to a model that is already smooth.
- A tree score is a step function. Smoothing it makes it more like a smooth model. The simulated truth is linear, so this helps. The gain is a statement about trees, not about the test rows.
- In the real blend the trees vote together with the Cox ranker, and the voters agree at rank correlation 0.87 to 0.95. REPORT.md found that averaging seeds and sub-samples adds nothing. Most of the simulated gain will therefore not carry over to the blend.
- Smoothing dilutes rare strong flags. The 27 patients with earlier therapy for advanced disease (hazard ratio 1.9 in REPORT.md) would be pulled towards neighbours who lack the flag.

### Gaps

- No published test of neighbour smoothing for survival ranking on tables was found.
- The check used one neighbourhood size and one weight, fixed in advance. It did not tune them.

---

## 6. Semi-supervised survival models

### Takeaway

Reported gains from unlabeled patients come from settings with few labeled patients, weak baselines or thousands of gene columns. Theory for linear models says unlabeled rows improve the fit only when the model form is wrong, and then only slightly. One line of work points to a cautious use: pull predictions towards the average for test patients who lie far from the training data.

### Cited Findings

- [V] Self-training for survival forests: average 61.0 to 62.3, and to 64.9 when censoring times guide the relabelling. Same-population unlabeled data. See section 2. — [Haredasht and Vens 2022](https://ar5iv.labs.arxiv.org/html/2210.13891)
- [V] Cox-MT, a neural Cox model with a consistency loss on unlabeled samples, reports C-index gains of 0.09 to 0.18 over a neural Cox baseline on four cancer gene-expression sets, each with 113 to 199 observed events, using 1,000 to 3,409 unlabeled tumours from another cohort. It is a 2026 preprint with no small-sample experiment. Baseline values for the four sets are not stated, only the differences. — [Cox-MT](https://arxiv.org/html/2601.20729v1)
- [U] An older method feeds pseudo-labels from an accelerated-failure-time model into a Cox model and needs extra safeguards against noisy pseudo-labels. — ["A new semi-supervised learning model combined with Cox and SP-AFT models in cancer survival analysis"](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5638936/)
- [V] For linear regression, estimators that use unlabeled rows beat least squares only "under certain non-linearity condition" of the true relation. If the true relation is linear there is no gain. In the paper's real-data examples the prediction gains were small, and in small samples least squares could still win. — [Azriel et al.](https://ar5iv.labs.arxiv.org/html/1612.02391)
- [U] A 2023 paper disputes this for very many columns, arguing that unlabeled data reduce bias even when the model is linear. — [Chen and Zhang 2023](https://arxiv.org/abs/2311.17685v2)
- [A] A semi-supervised elastic net for covariate shift keeps predictions on labeled data and works by "shrinking unlabeled predictions to zero". It beats supervised alternatives when the unlabeled rows lie "on a low dimensional manifold away from the labeled data", because the variance removed is larger than the bias added. — [Ryan and Culp 2015](https://jmlr.org/papers/v16/ryan15a.html)

### Inferences

- In Cox's partial likelihood an unlabeled patient contributes nothing. Unlabeled rows can enter only through steps that depend on the distribution of the columns: scaling, imputation, learned components, or the choice of penalty.
- With about 60 columns, a linear ranker and 1,150 labeled patients, we are in the regime where Azriel's result predicts no gain.
- Ryan and Culp's idea translates into a guard: where trial patients lie outside the range the registry covered, do not extrapolate the linear effect. Clip the column to the registry's range. This is part of Recipe 1.

### Gaps

- No semi-supervised survival study was found with a clinical table of about 1,000 labeled patients and a strong penalised Cox baseline.
- Only the abstract of Ryan and Culp was read.

---

## 7. Test-time adaptation for tabular models (2022 to 2026)

### Takeaway

On tables the standard test-time adaptation methods do worse than no adaptation. The newer table-specific methods gain mainly by correcting the share of each class in the test data. That correction shifts every score in a study by the same amount, so it cannot change a within-study ranking. All evidence is for neural networks on large tables; none is for trees or for about 1,000 rows.

### Cited Findings

- [V] Averaged over six tabular data sets with a neural network, every standard method scored below no adaptation (62.45): TENT 58.43, EATA 61.43, LAME 59.48, CoTTA 61.59, ODS 59.18, SAR 61.16. — [Fully Test-time Adaptation for Tabular Data (FTAT), AAAI 2025](https://arxiv.org/html/2412.10871v1)
- [V] FTAT itself gains about 4 points of accuracy, while balanced accuracy barely moves (+0.35 and +0.05 for two of the three networks). Removing its label-distribution step takes the F1 score on one data set from 59.3 back to 51.3, the no-adaptation level. Data sets have 10,459 to 5.9 million rows. No tree models were tested. — [FTAT](https://arxiv.org/html/2412.10871v1)
- [A] AdapTable adapts by "adjusting these predictions to match the target label distribution" after recalibration. It says earlier methods "overlook the nature of tabular distribution shifts, often involving label distribution shifts". — [AdapTable](https://arxiv.org/abs/2407.10784)
- [A] OT3A (ICML 2026) estimates and corrects the target label distribution from confident pseudo-labels, then applies self-training and entropy minimisation. The abstract gives no numbers. — [OT3A](https://icml.cc/virtual/2026/71457)
- [U] One line of work targets a change in the relation between columns and label, using language-model encodings of the rows and a few labeled target rows. — [arXiv 2410.07395](https://arxiv.org/html/2410.07395v1)
- [U] An analysis of Kaggle competitions calls test-time adaptation an overlooked part of some competitions that look static. — ["A Data-Centric Perspective on Evaluating Machine Learning Models for Tabular Data", 2024](https://arxiv.org/html/2407.02112v1)

### Inferences

- Balanced accuracy is the measure in FTAT that is closest to ranking quality, and it hardly moves. The headline gains are a correction of level, which our metric ignores.
- The methods need many test rows to estimate their statistics. 346 trial rows are at the small end of anything tested.
- The finding already in 07_domain_shift.md (existing test-time methods fail on tables) is now confirmed from the full text, with numbers.

### Gaps

- No test-time adaptation method for boosted trees or penalised Cox models was found.
- I did not open the full text of AdapTable or OT3A.

---

## 8. What winners of Kaggle and DREAM competitions did with unlabeled test rows

### Takeaway

No write-up was found in which a top team on a small clinical table gained measurably by adapting to unlabeled test rows. The closest survival competition, with a held-out trial, was won by an ensemble of penalised Cox models. Where test rows clearly helped, the data had many groups in training, so the model could learn from labels what a within-group relative value is worth. We have one group in training.

### Cited Findings

- [A] Prostate Cancer DREAM Challenge: 50 methods, trained on three trials and scored on a fourth whose outcomes were hidden. The winner was "an ensemble of penalised Cox regression models", with integrated AUC 0.791 against 0.743 for the reference model. The abstract does not mention any use of the test trial's covariates. — [Guinney et al. 2017, via Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:%2210.1016/S1470-2045(16)30560-5%22&resultType=core&format=json)
- [U] The winner of that challenge's side-effect sub-task handled "cohort and batch effects" with imputation and normalisation. — [Deng, Li and Guan 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6976944)
- [U] When studies differ a lot, training one model per study and combining them is more robust than pooling and batch-adjusting; pooling wins when they differ little. This needs several labeled studies. — [Zhang et al. 2020](https://www.biorxiv.org/content/10.1101/703587.full.pdf)
- [V] Grandmasters' advice on pseudo-labels, with an audio competition as the example and no measured gain. They also report that the winning solution of a 2023 recommendation contest found a train-test shift; no details of the fix are given. — [NVIDIA, Kaggle Grandmasters Playbook](https://developer.nvidia.com/blog/the-kaggle-grandmasters-playbook-7-battle-tested-modeling-techniques-for-tabular-data)
- [A] The best of 1,094 entries in an astronomy challenge, where the labeled training set was "heavily biased towards bright, low-redshift objects", generated new training examples covering the range of test conditions. It changed the training set. It did not adapt the model at test time. — [Avocado, arXiv 1907.04690](https://arxiv.org/abs/1907.04690)
- [V] ISIC 2024: within-patient relative columns carried about 65% of the tree model's gain in one published pipeline. — [Raja et al. 2026](https://junaidaliop.github.io/isic2024-tbp/)
- [U] The second-place ISIC 2024 solution used standardisation within each patient. This comes from a search summary; the likely source page, which I did not open, is [this write-up review](https://zenn.dev/yuto_mo/articles/9585f0bf4d458b).
- Forum reports from this competition are in [07_domain_shift.md, section 2.7](../../literature/07_domain_shift.md). One competitor calls pseudo-labels "magic" without evidence for the trial half.

### Inferences

- The ISIC pattern is "give the model the raw value and the within-group relative value, and let labels decide". It works because the training data hold thousands of groups. Our training data hold one study. Inside one study a within-study rank is just a reshaped copy of the raw column, so labels cannot teach the model what the relative value is worth across studies.
- The registry has natural sub-groups that differ in recording (REPORT.md: 466 patients with at least one empty visit table, 680 with none). These can act as stand-in "studies" to test a harmonisation rule before it meets the trial.
- The astronomy winner and the DREAM winner both point the same way as 07_domain_shift.md: shape the training data and keep the model simple, and do not adapt at test time.

### Gaps

- The DREAM overview paper could not be opened in full (the site blocked automated reading), so how the winner treated differences between trials is not confirmed.
- Kaggle discussion pages were not read directly. Solution write-ups for tabular competitions with a documented population shift and a measured gain from test rows were not found.

---

## Ranked shortlist of recipes

Each recipe fits in a day. "Trial half" gains are in C-index on the trial patients only. The effect on the competition score is half of that. All thresholds below are my judgement and must be fixed before looking at any result.

### 1. Run-time audit with switches fixed in advance, plus log and clip

**Why first.** It is insurance. It cannot add much, and it removes the one scenario in the synthetic check that costs real points (a raw count with unrelated variation, about −0.007). It also answers open question 2 of 07_domain_shift.md (do process-like columns behave differently in the hidden trial?) by acting on the answer inside the notebook.

**Implement.**

1. Enter every count-like column as log(1 + count) in all rankers.
2. At prediction time, for each column of the trial model compute on the unlabeled trial rows: the spread relative to the registry (on the model's scale), and the share of trial rows outside the registry's 1% to 99% range.
3. Clip every numeric column of the trial rows to that registry range. This acts on the linear rankers only; trees are already flat outside the range.
4. Switch, fixed in advance: if a group-B column's spread in the trial is below 0.5 times or above 2 times its registry spread, replace the column by the registry median for all trial rows (this removes it from the trial ranking).
5. Skip all of this when there are fewer than 50 trial rows, as in the six-row local test file.

Steps 1 and 3 were in the synthetic check. The switch in step 4 was not simulated, and its thresholds are my judgement.

**Test with registry data only.** A fire drill on the 20 folds. Corrupt the held-out fold in four ways: multiply the counts by 3; add count variation unrelated to outcome; make a column constant; multiply one numeric column by 10. Check that the switches fire and that the C-index with switches is at least that of the unprotected model. On the untouched folds and on the seven held-out patient groups, check that the switches stay silent and the C-index is unchanged to within 0.001.

**Expected gain on the trial half.** Probably zero. It is worth +0.003 to +0.007 only if a raw count with unrelated variation is currently in the trial model.

**How it could backfire.** A switch fires on a column that is informative in the trial and spreads more there because it is recorded better (section 1, Luijken). Clipping ties the most extreme trial patients together, which cost 0.0008 in the check when high counts were real signal. Both losses are bounded by the column's importance, about 0.003 in the check.

### 2. Bring count-like columns back into the trial half, log-transformed and harmonised with protection

**Implement.** For each group-B count column f = log(1 + count), fit one linear regression on training registry rows plus unlabeled trial rows: f on a study intercept and the stable clinical columns (age group, ECOG, grade, stage, number of sites, earlier-therapy flags). Let r be the residuals. Replace the trial values by: registry intercept + fitted clinical part + (registry residual spread ÷ trial residual spread) × r. Limit the ratio to between 0.5 and 2. Train on the registry as usual and predict the trial rows with the replaced values. For the Cox ranker only the ratio acts. For the tree rankers the level acts as well.

**Test with registry data only.**

- *Thinning.* In each training fold delete each side-effect and medicine record at random with probability 2/3 before building the columns. Leave the held-out fold untouched. The held-out fold is then "recorded three times as often". Compare no adjustment, this recipe, and dropping the columns. Run the mirror (thin the held-out fold) as a control.
- *Recording strata.* Train on the 466 patients with at least one empty visit table and treat the 680 others as the unlabeled target, then the reverse.
- *Patient-mix guard.* Repeat on the seven held-out patient groups. The recipe must not lose more than 0.002 there.

**Expected gain on the trial half.** Probably zero; plausible range −0.001 to +0.003 against the current choice of leaving these columns out. In the check, keeping a harmonised log count beat dropping it by about 0.003 when the column carried real signal, and was within 0.001 of dropping it when the trial's counts were mostly unrelated variation.

**How it could backfire.** The check assumes a count means the same in both studies. In a trial, side effects are reported by protocol and may reflect time on treatment, which would reverse the direction. REPORT.md found that detailed side-effect counts lowered the registry result by 0.012 and that their value may lie in record-keeping. If that is right the column has nothing to give the trial, and this recipe adds noise of up to about 0.001.

### 3. Smooth the tree rankers' scores over neighbouring test rows of the same study

**Implement.** For the tree-based voters only. Inside each study's test rows, standardise the model's columns, find each patient's 10 nearest neighbours, and set the new score to half the old score plus half the neighbours' mean. Then blend as before. Exclude yes/no flags held by fewer than 5% of patients from the smoothing by adding their model contribution back afterwards, or skip the recipe if that is not possible for a ranker.

**Test with registry data only.** Apply it to the existing out-of-fold predictions, smoothing among the held-out rows of each fold (about 230 rows, fewer than the 346 and 574 test rows, so the test is conservative). Report each voter and the blend on the 20 folds and on the seven held-out groups. Check separately the 27 patients with earlier therapy for advanced disease.

**Expected gain.** Probably zero on the blend. Up to +0.002 on the blend is plausible, against +0.005 for a lone tree ranker in the check.

**How it could backfire.** It dilutes rare strong signals and sharp effects, which are the reason for having trees in the blend. Distances over 60 mixed columns are noisy, and neighbours may be neighbours in irrelevant columns.

### 4. Fit the label-free steps on training plus test rows

**Implement.** Fit scalers, imputation models and any learned components (for example for the block of masked codes) on the 1,150 training rows plus the roughly 920 test rows, with the study indicator as an input to the imputation model. Keep every step that uses outcomes on the training rows only.

**Test with registry data only.** In each fold, fit these steps on training plus held-out features and compare with training-only fitting. This is a fair test because no outcome of the held-out fold is used.

**Expected gain.** About zero on both halves; +0.001 at most. Theory (section 6) says unlabeled rows help a well-specified linear model very little, and REPORT.md found no missing-value effect left after the blend.

**How it could backfire.** Trial rows are more complete and relate columns to each other differently. An imputation model dominated by them can fill registry gaps with trial-like values and change the training data for the worse. The study indicator limits this and also limits the benefit.

### 5. A two-view check of the distillation idea, as a falsification test only

**Implement.** View 1 is the history and treatment columns. View 2 is everything else. Train the teacher on view 1 with labels. Score the unlabeled rows. Fit a student on view 2 using only the unlabeled rows and the teacher's scores. Blend the student into the ranking of those rows.

**Test with registry data only.** Use each held-out fold, and then each held-out patient group, as the unlabeled target. Compare the student with an ordinary view-2 model trained with labels, and the blend with and without the student.

**Expected gain.** Zero. Section 3 explains why. Run it only to close the question with our own numbers.

**How it could backfire.** The student learns what the two views share for reasons other than outcome, such as age or recording habits, and the blend then counts those twice.

### Not on the shortlist, with the reason

| Option | Reason |
|---|---|
| Per-study standardising or ranking of all columns | Centring is a no-op for the linear ranker; rescaling is the unsupported part; it is the known failure when patient mix differs (section 1). |
| Plain quantile matching of counts | Weakest variant under a patient-mix difference and loses detail where counts are tied. |
| Self-training, pseudo-labels, entropy minimisation | Reproduces the model; the exceptions do not apply (section 2). |
| CORAL, optimal transport, subspace alignment, adversarial training | Six benchmarks without a reliable gain, and no label-free way to choose settings (section 4). |
| Published test-time adaptation methods for tables | They correct the class share, which our metric ignores, and are tested only on neural networks with large tables (section 7). |
| Deep semi-supervised survival models | Evidence only for gene data with few events and weak baselines (section 6). |

### Files

The synthetic checks are two short scripts in a temporary folder that may be cleared: `sims\unlabeled_target_sim.py` and `sims\unlabeled_target_sim2.py`. They use numpy, scipy and xgboost only and no competition data. Copy them into `research/experiments/` if the numbers in this note should stay reproducible.
