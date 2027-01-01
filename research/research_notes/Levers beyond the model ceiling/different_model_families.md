# Different model families: is any left that ranks patients differently and just as well?

Researched 1 Jan 2027. Scope: model families from 2024 to 2026 that could join the four-ranker blend (ridge Cox, pair ranker, RMST regression, boosted AFT trees) as a useful extra voter on about 1,000 patients. Not repeated here: the benchmarks and licence table already in `research/literature/05_small_data_survival_models.md` and `06_foundation_models.md`.

**One-paragraph answer.** No. I found no model family with evidence that it is both as accurate as penalised Cox or boosted trees at this size and ranks patients in a clearly different way. Every neutral benchmark from 2024 to 2026 ends in a tie with Cox on small data. Nobody has published how strongly different survival model families agree with each other, so the only measured agreement numbers are the team's own (0.87 to 0.95). Those numbers, plus simple blending arithmetic, say a new voter must be further from each current member (about 0.77 or less) than the two most different current members are from each other (0.87). A change of model family has not delivered that so far, and nothing I read suggests the remaining families would. One cheap screen is defensible (a small neural ensemble); everything else is a skip.

**How to read the tags**

| Tag | Meaning |
|---|---|
| **[V]** | Verified: I read the text of the source this session (through a page-fetch tool that returns an extract; re-check exact numbers before publishing them) |
| **[A]** | Abstract page only. The claim is the authors' summary; I did not see the tables |
| **[S]** | Search snippet only. Unverified |
| **[P]** | Carried over from the project's earlier reviews (05, 06) or from the task brief. Not re-read |

**Terms.** *Rank correlation*: how similarly two models order the patients (1 = identical order). *In-context model*: a pretrained network that reads the training table as input and predicts without any training. *Retrieval model*: a model that predicts a patient from the most similar training patients. *Inductive bias*: the kind of pattern a model finds easy to learn (a line, a yes/no split, a neighbourhood).

---

## 1. Retrieval and neighbour-based models (TabR, ModernNCA, k-nearest-neighbour survival, kernel survival, case-based reasoning)

### Takeaway
Plain neighbour methods are weak on survival tables of this size, and the strong versions get their notion of "similar patient" from a tree model or a trained network, which pulls them back towards what the blend already has. No source measures how their predictions correlate with trees or linear models.

### Cited Findings
- In the largest neutral survival benchmark (34 datasets, 20 of them under 1,500 rows), the Akritas estimator, a nearest-neighbour version of the Kaplan-Meier curve, scored only slightly above the no-feature baselines on Harrell's C. Every real model beat it. **[V]** — [Burk et al., arXiv 2406.04098v2](https://arxiv.org/html/2406.04098v2)
- In the same benchmark the survival support vector machine, the classic kernel method, was one of three models significantly worse than plain Cox on Harrell's C. **[V]** — [Burk et al.](https://arxiv.org/html/2406.04098v2)
- An older study of k-nearest-neighbour and kernel survival estimators reports that on one small dataset (PBC) weighted neighbours beat a random survival forest on C, and that a kernel learned from a survival forest performs like the forest itself. **[S]** — [Chen 2019, arXiv 1905.05285](https://arxiv.org/pdf/1905.05285)
- Survival kernets (JMLR 2024) is the modern deep kernel survival model. The authors call it competitive on time-dependent C on four datasets ranging from thousands to millions of rows. Its recommended warm start first learns the kernel with a tree ensemble such as XGBoost and then trains a network to copy that kernel. **[V]** for the design, **[A]** for the accuracy claim; I did not reach the results tables. — [arXiv 2206.10477v6](https://arxiv.org/html/2206.10477v6), [code](https://github.com/georgehc/survival-kernets) (licence not checked)
- ModernNCA (a trained nearest-neighbour network) is reported by its authors to win against CatBoost on 114 of 300 datasets and tie on 81, and to beat TabR on 123 with 108 ties. These are classification and regression tasks, not survival. **[S]** — [arXiv 2407.03257v2](https://arxiv.org/html/2407.03257v2)
- In the TabArena living benchmark, tuned and ensembled scores (Elo, Table A.1) are: plain KNN 984, linear 967, EBM 1286, ModernNCA 1425, XGBoost 1440, CatBoost 1482, LightGBM 1527, TabM 1541, RealMLP 1564. TabR is not in the benchmark. **[V]** — [TabArena v4, arXiv 2506.16791](https://arxiv.org/html/2506.16791v4)
- TabArena's cross-model ensemble puts most of its weight on ModernNCA and RealMLP. The authors attribute this largely to those models overfitting the validation data: ModernNCA is first on validation scores but sixth on test scores. **[V]** — [TabArena v4, Appendix A.6](https://arxiv.org/html/2506.16791v4)
- On 31 very small soil datasets (30 to 460 rows), modern networks including TabR and ModernNCA beat classical methods on most tasks, with TabPFN strongest overall. No per-model numbers were visible. **[A]** — [arXiv 2508.09888](https://arxiv.org/abs/2508.09888)
- xRFM is a 2025 kernel machine that learns which feature directions matter and splits the data with a tree. The authors report the best results among 31 methods on 100 regression datasets. The repository states an MIT licence. It supports regression and classification only, with no censoring support. **[A]** for results, **[V]** for licence and task support. — [arXiv 2508.10053](https://arxiv.org/abs/2508.10053), [repository](https://github.com/dmbeaglehole/xRFM)

### Inferences
- A neighbour model on the raw 60 columns weighs every column equally, so the many weak columns drown the few strong ones. That explains the weak Akritas and support-vector results. Expect a solo C-index near 0.58 to 0.61 here, not 0.64. This is my estimate, not a measurement.
- A neighbour model with a *learned* distance has to learn that distance from the same 1,146 labelled patients, and the strongest recipes borrow it from a forest or from XGBoost. Its ranking then follows the model that supplied the distance. Expect agreement with the tree members close to the agreement the tree members already have with each other.
- TabArena's evidence that retrieval models earn large ensemble weights is weaker than it looks, because the authors themselves trace it to validation overfitting. With about 1,000 patients that trap is larger, not smaller.
- By the trade-off table in section 5, a weak but very different voter could still help: a C-index of 0.62 would need a rank correlation with the blend of 0.60 or less to add about 0.004. A raw-feature neighbour model is the only candidate that could plausibly be that different. It costs seconds to fit, so it is a cheap screen, but I would not expect it to pass.

### Gaps
- No source reports the correlation between predictions of a retrieval or neighbour model and those of boosted trees or linear models, for survival or for any other task.
- No survival or ranking version of TabR or ModernNCA was found.
- Nothing usable was found on case-based reasoning for survival ranking.
- Licences of the TabR, ModernNCA and survival-kernets code were not checked.

---

## 2. Small-data deep tabular models (TabM, RealMLP, tuned MLP ensembles, FT-Transformer variants)

### Takeaway
A survival version now exists (TabSurv, May 2026), and in one independent benchmark it is among the better methods on datasets above 1,000 rows. But its own paper never compares against Cox or boosted trees, and the older neutral evidence puts trained-from-scratch survival networks 0.01 to 0.03 below elastic-net Cox at clinical sizes. This is still the only non-linear, non-tree, non-pretrained family with published evidence of complementing trees in ensembles, and that evidence is not from survival data.

### Cited Findings
- TabSurv adapts an MLP, RealMLP and a TabM-like backbone to censored data, with either a histogram loss or Weibull outputs averaged over a deep ensemble. It was tested on 10 datasets of 228 to 9,105 rows. **[V]** — [Kirpichenko, Konstantinov and Utkin, arXiv 2605.03944](https://arxiv.org/html/2605.03944v1)
- TabSurv's baselines are a random survival forest, DeepSurv, DeepHit and SurvTRACE. Cox is not a baseline, and no boosted-tree model is in the main comparison. Mean C-index across datasets appears only in a figure. **[V]** — [arXiv 2605.03944](https://arxiv.org/html/2605.03944v1)
- On METABRIC in that paper, the MLP variant scores 0.815, the forest 0.800, the RealMLP variant 0.713 and DeepSurv 0.709. The RealMLP variant is far below the plain MLP variant, so the gain does not come from the modern backbone as such. **[V]** — [arXiv 2605.03944, Appendix D](https://arxiv.org/html/2605.03944v1)
- The paper says the code is public but gives no link and no licence. **[V]** — [arXiv 2605.03944](https://arxiv.org/html/2605.03944v1)
- An independent benchmark (63 held-out datasets, each baseline tuned with 50 random-search trials) includes five TabSurv variants. On datasets above 1,000 rows the Weibull ensemble variant is named, together with the forest, among the closest runners-up to the winner on C-index. The exact order sits in a figure I could not read. TabSurv produced invalid output on 4 datasets. **[V]** — [SurvICL, arXiv 2610.22242](https://arxiv.org/html/2610.22242v1)
- In the 49-dataset benchmark already reviewed, DeepSurv is 0.014 below elastic-net Cox at ordinary clinical sizes and DeepHit 0.034 below. **[P]** — [Dening et al., arXiv 2611.24837](https://arxiv.org/abs/2611.24837)
- A 2026 repeated-evaluation study reports its deep model last on all three static clinical datasets. **[S]** — [MDPI Stats 9(5):98](https://www.mdpi.com/2571-905X/9/5/98)
- In TabArena, TabM and RealMLP reach the top three only after tuning and ensembling, and the authors state that trees and deep models both contribute to ensembles that beat either family alone. TabArena does not cover survival. **[V]** — [TabArena v4](https://arxiv.org/html/2506.16791v4)
- TabM and RealMLP (through pytabkit) are Apache-2.0 and trained from scratch, so no weight licence applies. **[P]** — [tabm](https://github.com/yandex-research/tabm), [pytabkit](https://github.com/dholzmueller/pytabkit)

### Inferences
- Why a small network could disagree with the blend: it fits smooth curves over all columns at once. It has no yes/no splits like the trees and is not limited to one weight per column like ridge Cox.
- Why it probably will not disagree enough: with little signal and strong regularisation, a small network behaves almost like a linear model. Ridge Cox and the pair ranker are already linear or close to it. My expectation is a rank correlation of 0.85 to 0.93 with the blend, which is not measured anywhere.
- With an expected solo score of 0.63 to 0.645, the trade-off table in section 5 gives a gain between about −0.002 and +0.003 as a fifth voter. I put the chance of +0.005 or more at roughly 1 in 10.
- If tested, the simplest honest version is a TabM-style ensemble with a Cox or Weibull loss, written with the Apache-2.0 `tabm` package. TabSurv's code could not be located, so nothing should be copied from it.

### Gaps
- No survival or ranking version of FT-Transformer or ModernNCA with a neutral comparison against Cox was found.
- No paper measures prediction correlation between a survival network and Cox or boosted trees.
- TabSurv versus Cox on small datasets exists only inside figures of the SurvICL paper, which I could not read.

---

## 3. Pretrained in-context models with permissive licences that were not in the tested list

### Takeaway
Two new survival-specific in-context models appeared in 2026, but neither is ready: SurvICL has no public weights that I could find, and `tabicl-survival` has BSD-3 code, an unstated weight licence, a 1,024-row limit and no published results. TabPFN v2 is usable commercially with attribution duties, but it is already known to add nothing here. Evidence from three directions says in-context models agree strongly with each other and with good classical models.

### Cited Findings
- **TabPFN v2 licence.** The weights are under the "Prior Labs License, Version 1.1" (May 2025), which describes itself as Apache 2.0 plus one added section on attribution. The text contains no field-of-use, commercial-use or production limits. **[V]** — [licence file](https://huggingface.co/Prior-Labs/TabPFN-v2-reg/blob/main/LICENSE.txt)
- The added section applies when the work, or a product containing the weights, is distributed or made available. It then requires a copy of the licence and a prominent notice reading "Built with PriorLabs-TabPFN". If the source, weights or outputs are used to create, train, fine-tune or distil an AI model that is distributed, that model's name must begin with "TabPFN". Internal benchmarking without external communication does not count as distribution. **[V]** — [licence file](https://huggingface.co/Prior-Labs/TabPFN-v2-reg/blob/main/LICENSE.txt)
- TabPFN v2 has already been tried on this competition by other teams without a visible gain (public score 0.70 against 0.71 without it). **[P]** — `06_foundation_models.md`, section 3.1
- **SurvICL** (Alberge, Bleistein, Abécassis, Le Morvan, Varoquaux, Holzmüller; 15 Oct 2026) is a survival model built on the TabICLv2 backbone. It is pretrained only on synthetic data from a proportional-odds generator, with a quantile loss, on tables of up to 1,024 rows and 100 features, and it is run with up to 4,096 context rows. **[V]** — [arXiv 2610.22242](https://arxiv.org/html/2610.22242v1)
- On 63 held-out datasets SurvICL wins 77.7% of pairwise C-index comparisons against 71.6% for the random survival forest. On datasets under 1,000 rows it matches Cox on C-index, and the authors state the difference is not statistically significant. **[V]** — [arXiv 2610.22242, sections 1 and 6.4](https://arxiv.org/html/2610.22242v1)
- The SurvICL paper promises code and checkpoints under an open-source licence "in a few weeks". Neither the paper nor the arXiv page links a repository, and my search found none. **[V]** for the paper, search result negative. — [arXiv page](https://arxiv.org/abs/2610.22242)
- **`tabicl-survival` 0.1.0** (released 31 Jan 2026) is a survival adaptation of TabICL trained with the Cox loss. Its code licence is BSD 3-Clause. The listed authors are Qu, Holzmüller, Le Morvan, Varoquaux and Altstidl. It supports at most 1,024 rows and 100 features. A checkpoint of about 325 MB downloads from Hugging Face on first use. No benchmark results, no weight licence and no offline loading path are documented. **[V]** — [PyPI metadata](https://pypi.org/pypi/tabicl-survival/json), [repository](https://github.com/taltstidl/tabicl-survival)
- **SIC** still has no licence on its model card (re-checked today). A later paper is quoted as saying its code and checkpoints were not public. **[V]** for the card, **[S]** for the second claim. — [model card](https://huggingface.co/yayapa/sic)
- A June 2026 method builds an accelerated-failure-time model from any tabular foundation model without training, using an in-context version of the Buckley-James estimator. The author calls it competitive with Cox and parametric models. No code link. **[A]** — [Vargas Vieyra, arXiv 2606.03689](https://arxiv.org/abs/2606.03689)
- Six tabular foundation models on 153 classification tasks turn out to be nearly redundant: their mean pairwise Q-statistic (an agreement measure where 1 means identical errors) is 0.961, and the best ensemble of them gains 0.18% accuracy over the best single one at 253 times the compute. **[A]** — [Tanna et al., arXiv 2605.18696](https://arxiv.org/abs/2605.18696)
- On this task, NVIDIA Kumo Tabular agreed with the blend at 0.95 and added 0.0015, and a second team found that TabICL v2 and TabDPT added nothing. **[P]** — task brief

### Inferences
- **Does the TabPFN v2 licence fit a competition whose sponsor gets a commercial licence?** On a plain reading, yes: nothing in it restricts commercial use. The duties are the problem. Handing the solution to the sponsor is distribution, so the licence copy and the notice must travel with it. If the final blend counts as a model "created" using TabPFN outputs, the naming rule could require the sponsor's model name to begin with "TabPFN". That is an awkward condition to pass on to a sponsor for a voter that adds nothing. This is my reading, not legal advice.
- In-context models are trained to imitate the best possible Bayesian prediction for data drawn from their synthetic generator. Any two good approximations of the same best prediction must agree. That is the likely reason all of them land at 0.95 with the blend, and a survival-specific version has no obvious reason to differ.
- `tabicl-survival` and SurvICL share a TabICL backbone. The task brief says TabICL v2 added nothing for another team. Prior chance of a useful gain: very low.
- The 1,024-row limit of `tabicl-survival` is below the 1,146 training patients, so it would need sub-sampled contexts. That adds variety through different patient subsets, which the team has already tested directly (five fits on 80% of patients: −0.002 to +0.001).

### Gaps
- Whether SurvICL weights have been released since October 2026 under a named licence. I found no repository.
- The Hugging Face repository and licence of the `tabicl-survival` checkpoint, and whether it can load from a local file for an offline run.
- No published agreement numbers between any in-context survival model and Cox or boosted trees.
- I did not re-check TabDPT or Mitra; both were covered in review 06.

---

## 4. Survival-specific methods with a different inductive bias (BART, Gaussian processes, RuleFit, additive models, oblique forests, survival SVM, neural ODE and mixture models)

### Takeaway
None of these has neutral evidence of beating Cox at small sizes, and most are built from the same parts as the current blend (trees, additive terms, linear scores), so they should agree with it closely. The one with a positive published result, the additive network DNAMite, was measured on a different metric by its own authors.

### Cited Findings
- The 19 models in the neutral benchmark include the oblique survival forest, a flexible spline model, model-based boosting and the survival SVM. They do not include BART, Gaussian processes or any neural network. **[V]** — [Burk et al.](https://arxiv.org/html/2406.04098v2)
- On Harrell's C, no model in that benchmark is significantly better than plain Cox. Forests and boosting sit at average ranks 6.5 to 8, not different from Cox. The flexible spline model is slightly behind. The survival SVM, cross-validated glmnet and the single tree are significantly worse. **[V]** — [Burk et al.](https://arxiv.org/html/2406.04098v2)
- The oblique forest is one of only two models better than Cox on the Brier score (a calibration-sensitive measure), not on C. **[V]** — [Burk et al.](https://arxiv.org/html/2406.04098v2)
- The original kernel survival SVM paper already noted that Cox often did very well on real datasets. **[S]** — [arXiv 1611.07054](https://arxiv.org/pdf/1611.07054)
- For BART, the only direct comparison found (BART, Cox and forest) uses simulations and one breast cancer dataset of 1,500 patients, and reports Brier-type and ROC measures instead of a multi-dataset C-index. **[S]** — [Saha, Ryu and Ebrahimi, arXiv 1910.02160](https://arxiv.org/pdf/1910.02160)
- For Gaussian-process survival models, the only comparison found is a 2016 paper on one small dataset. **[S]** — [arXiv 1611.00817](https://arxiv.org/pdf/1611.00817)
- DNAMite, an additive network (one learned curve per column), reports time-dependent AUC on METABRIC (1,981 rows, 79 columns) of 0.756, against 0.730 for a survival forest and 0.707 for Cox. On flchain it is slightly below Cox (0.950 against 0.954) and on SUPPORT above it (0.834 against 0.815, forest 0.831). These are the authors' own numbers over 5 trials, and the metric is not Harrell's C. **[V]** — [Van Ness, Block and Udell, arXiv 2411.05923](https://arxiv.org/html/2411.05923v1), [code](https://github.com/udellgroup/dnamite) (licence not stated in the paper)
- Mixture and monotone-network survival models (Deep Survival Machines, SuMo-Net) are baselines in the 63-dataset SurvICL benchmark, which concludes that Cox and the forest are the runners-up. Their individual scores are only in figures. **[V]** for inclusion and the overall conclusion. — [arXiv 2610.22242](https://arxiv.org/html/2610.22242v1)
- One single-dataset breast cancer comparison reports DeepSurv 0.642, a Bayesian Weibull model 0.628, a forest 0.623 and Cox 0.594. **[S]** — [arXiv 2509.10073](https://arxiv.org/pdf/2509.10073)

### Inferences
Expected agreement with the current members, by how each method is built. None of this is measured.

| Method | Built from | Expected agreement with the blend | Reason |
|---|---|---|---|
| BART survival | A sum of many small trees with a Bayesian penalty | Very high with boosted trees | Same function class as the boosted AFT member; only the regularisation differs |
| RuleFit | Rules cut from trees, then a lasso over rules and linear terms | Very high with both trees and ridge Cox | It is literally trees plus a linear model |
| Additive models (EBM, DNAMite, CoxNAM) | One curve per column, sometimes pairs | High | 300 boosted trees of two questions each already form curves per column plus pairwise terms. The team also found no curved effect left after the blend (43 columns tested) |
| Oblique survival forest | Forest with splits on weighted sums of columns | High | Sits between a linear score and a forest, both already present |
| Survival SVM (kernel) | Distances between patients | Lower, but the model is clearly weaker | Significantly worse than Cox in the neutral benchmark |
| Gaussian-process survival | A smooth function with a kernel prior | Unknown, probably like a small network | No recent evidence and no maintained offline package was identified |
| Neural ODE and mixture models | Networks with a flexible time shape | High with other networks, and weaker at small n | Their extra flexibility is in how risk changes over time. Harrell's C scores one fixed ranking, so that flexibility is not rewarded |

- The last row matters for this metric. The team already measured that clues fade with time, and that models allowed to change their ranking over time added −0.001 to +0.001. Neural ODE and mixture models offer the same kind of flexibility.

### Gaps
- No multi-dataset C-index comparison of BART survival against Cox was found.
- No 2024 to 2026 benchmark of Gaussian-process survival models was found.
- No survival version of RuleFit or of the explainable boosting machine with a neutral benchmark was found. The search returned nothing on either.
- No paper reports rank correlation between any of these methods and Cox or boosted trees.
- Code licences for BART packages, DNAMite and aorsf were not checked, because none reached the point of being worth a test.

---

## 5. Ensemble diversity for ranking metrics: how to build accurate but decorrelated members

### Takeaway
The literature agrees on the principle (accurate and different) but offers almost no measured gains for C-index at small n. Where gains were checked out of sample, they were small or absent. The most relevant recent results say that skilled models agree with each other *because* they are skilled, and that choosing members by low correlation does not beat picking the best single model.

### Cited Findings
- The best-known survival example is the Prostate Cancer DREAM challenge entry with 1,600 patients: six kinds of base model, diversity measured as correlation between predicted risk scores with a threshold of 0.6, and the top 5% of models by accuracy and diversity kept. It reached an integrated AUC of 0.7646, ranked 23rd, and was significantly beaten by 5 of 50 entries. The paper reports no margin over its best single model. **[V]** — [Pölsterl et al., F1000Research 5:2676](https://f1000research.com/articles/5-2676/v1)
- That method ships in scikit-survival as `EnsembleSelection`, with pruning by prediction correlation. **[S]** — [documentation](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.meta.EnsembleSelection.html)
- In simulations, stacked survival models do as well as or better than the model chosen by cross-validation. **[S]** — [Wey, Connett and Rudser, arXiv 1309.7936](https://ar5iv.arxiv.org/html/1309.7936)
- On Rotterdam breast cancer data (2,087 training patients) a super learner matched its best single member exactly (Brier 0.196 for both). **[P]** — [arXiv 2509.03315](https://arxiv.org/abs/2509.03315)
- A 2026 study of 24 scoring models found that average pairwise correlation predicts ensemble gain at a Spearman correlation of only +0.05. A model's skill predicts how much it agrees with the rest (0.84). No correlation-based selection rule beat simply taking the best single model out of sample. The task is different (detecting bad code, partial AUC), so treat it as an analogy. **[A]** — [Jha, arXiv 2608.16190](https://arxiv.org/abs/2608.16190)
- The six-foundation-model study in section 3 reaches the same conclusion for tables: a pool of strong models is nearly redundant. **[A]** — [Tanna et al., arXiv 2605.18696](https://arxiv.org/abs/2605.18696)
- For large neural ensembles, explicitly training for diverse predictions made the ensemble worse. **[S]** — [arXiv 2302.00704](https://arxiv.org/html/2302.00704v3)
- A finance paper on a low-signal ranking task reports a 13% gain in rank correlation from mixing linear and non-linear predictors, but only against a stand-alone network, and without measuring correlations between members. **[A]** — [Li, arXiv 2611.12389](https://arxiv.org/abs/2611.12389)
- A rank-based greedy model-averaging method exists for high-dimensional survival data. **[S]** — [PMC11566305](https://pmc.ncbi.nlm.nih.gov/articles/PMC11566305/)
- TabArena's all-model ensemble beats every single model, but its member selection favours models that overfit the validation data. **[V]** — [TabArena v4](https://arxiv.org/html/2506.16791v4)

### Inferences
**The bar, restated against single members.** Assume the four members agree with each other at about 0.91 on average (the reported range is 0.87 to 0.95). A new voter that agrees with *each member* at 0.87, as different from all of them as the two most different members are from each other, would still agree with the *blend* at about 0.90, because the blend is smoother than any member. To reach 0.80 with the blend, the new voter must agree with each member at about 0.77 or less. Kumo's 0.95 with the blend corresponds to about 0.92 with each member, which is just what one more ordinary member looks like. (My arithmetic, standard correlation-of-an-average formula.)

**Trade-off between accuracy and agreement.** The table gives the expected change in the blend's C-index when a fifth voter gets one vote in five. It uses a simple approximation: the C-index above 0.5 is proportional to correlation with the outcome. It reproduces both numbers the team reported (0.95 gives +0.0012 against +0.0015 observed; 0.80 gives +0.0050).

| Voter's own C-index | Agreement 0.95 | 0.90 | 0.85 | 0.80 | 0.70 | 0.60 | 0.50 |
|---|---|---|---|---|---|---|---|
| 0.649 | +0.0012 | +0.0024 | +0.0037 | +0.0050 | +0.0077 | +0.0106 | +0.0136 |
| 0.640 | −0.0006 | +0.0006 | +0.0019 | +0.0031 | +0.0058 | +0.0086 | +0.0116 |
| 0.630 | −0.0026 | −0.0014 | −0.0002 | +0.0011 | +0.0037 | +0.0065 | +0.0094 |
| 0.620 | −0.0046 | −0.0035 | −0.0022 | −0.0010 | +0.0016 | +0.0044 | +0.0072 |
| 0.610 | −0.0067 | −0.0055 | −0.0043 | −0.0031 | −0.0005 | +0.0022 | +0.0051 |
| 0.600 | −0.0087 | −0.0075 | −0.0063 | −0.0051 | −0.0026 | +0.0001 | +0.0029 |

- The table gives a fast screen. Fit the candidate once on the existing folds, read off its solo C-index and its rank correlation with the blend, and look up the cell. If the cell is under +0.004, stop. This avoids spending a 20-fold confirmation on a voter that cannot pass.
- **Why a new family is unlikely to be different enough.** Each member's error has two parts. One part comes from the model's shape (a line, a split). The other comes from the 1,146 patients: chance patterns in this sample that every flexible model chases in the same direction. The team's learning curve (still rising at 917 patients) and the 0.04 to 0.09 gap between training and new patients say the second part dominates. That part is shared across families, so changing the family barely reduces the agreement. Only different *information* does: other columns, other patients, or outside knowledge.
- The listed ways to add different information are mostly spent. Different targets are the four current members. Different patient subsets gave −0.002 to +0.001. Different seeds gave 0.000. All 18 rankings with equal votes gave +0.001.
- Random subspaces by feature group (one model per group of columns) were not in the tested list. They would give low agreement between voters, but each voter would be weak, because two groups (earlier treatment and masked codes) carry most of the signal. An average of group models is also a restricted additive model, close to what ridge Cox already does. By the table, a voter at 0.63 with agreement 0.80 adds about +0.001. I do not expect this to pass either.
- Negative correlation learning trains members to disagree on purpose. The evidence found is negative for large networks, and no small-n survival result exists.

### Gaps
- No paper reports measured C-index gains from deliberately decorrelated survival ensembles at about 1,000 patients with an out-of-sample check.
- No theory paper specific to diversity under the concordance index was found. The trade-off table is my own approximation.
- The PMC copy of the DREAM paper was blocked; the F1000 copy was read instead. The rank-based model-averaging paper was not opened.

---

## 6. Do any 2025 to 2026 benchmarks show a method beating tuned Cox or boosted trees by more than 0.01 in C-index on average?

### Takeaway
No. Six benchmarks covering 22 to 63 datasets each all end with the best new method level with Cox or a survival forest on small data, with differences that are not statistically significant.

### Cited Findings
- SurvICL benchmark, Oct 2026: 103 datasets (40 for development, 63 held out from PyCox, SurvSet and cBioPortal), 20 baselines, each tuned with 50 random-search trials. Under 1,000 rows the new model matches Cox on C-index without a significant difference. Over all sizes it wins 77.7% of pairwise C comparisons against 71.6% for the forest. **[V]** — [arXiv 2610.22242](https://arxiv.org/html/2610.22242v1)
- The same paper's abstract says that before it, no tabular foundation model beat Cox on small clinical survival data. **[A]** — [arXiv 2610.22242](https://arxiv.org/abs/2610.22242)
- Burk et al., 34 datasets and 19 models with nested tuning: no model significantly better than plain Cox on Harrell's C. **[V]** — [arXiv 2406.04098v2](https://arxiv.org/html/2406.04098v2)
- Dening et al., 49 datasets and 10 methods: the authors describe the consensus of neutral benchmarks as no modern method consistently beating Cox-based methods. Forest −0.012, boosting −0.015 to −0.018, DeepSurv −0.014 against elastic-net Cox at ordinary clinical sizes (the project's own calculation from their figures). **[P]**, consensus statement **[S]** — [arXiv 2611.24837](https://arxiv.org/abs/2611.24837)
- Kim et al., 54 SurvSet datasets: best in-context recipe 0.699 against Cox 0.695, with close to zero gain above 700 rows. **[P]** — [arXiv 2601.22259](https://arxiv.org/abs/2601.22259)
- SurvPFN, 22 datasets up to 1,000 rows: 0.672 against Cox 0.667, no pair significantly different. **[P]** — [arXiv 2606.04564](https://arxiv.org/abs/2606.04564)
- SurvivalPFN, 61 datasets: best overall rank across five metrics, but on C-index alone the forest, component-wise boosting and DeepSurv rank higher. **[P]** — [arXiv 2605.15488](https://arxiv.org/html/2605.15488v1)
- An open benchmark repository reports fold-to-fold swings of 0.01 to 0.08 in C-index and warns against reading small gaps. **[S]** — [survival-bench](https://github.com/IShauryaI/survival-bench)

### Inferences
- The largest average edge over Cox in any of these is about 0.005 (SurvPFN, Kim et al.), inside the noise, and it shrinks as the table grows past 700 rows. The training set here has 1,146.
- These benchmarks measure solo accuracy. None reports whether the new method helps an ensemble that already contains Cox and trees, which is the question that matters here. The only such measurements are the team's own, and they are all near zero.
- Single-dataset papers that show large gains over Cox (for example 0.64 against 0.59) use untuned or unpenalised Cox. They do not count against the benchmark consensus.

### Gaps
- SurvICL's per-method C-index values sit in figures I could not read, so the exact margin against Cox on small data is not known, only that it is not significant.
- No benchmark reports the gain from adding a new family to a Cox-plus-trees ensemble.
- The 2025 journal version of SurvBoard was not re-opened.

---

## Verdict

"Agreement" is the expected rank correlation with the current blend. Unless marked as measured, it is my estimate from how the model is built, because no published source measures it.

| Model | Licence (commercial use ok?) | Evidence at n of about 1,000 | Expected agreement with trees and linear | Worth a test? |
|---|---|---|---|---|
| TabM-style or MLP deep ensemble with a Cox or Weibull loss (the TabSurv idea) | `tabm` and `pytabkit`: Apache-2.0, ok **[P]**. TabSurv's own code: no link, no licence **[V]** | Named among the runners-up above 1,000 rows in one independent benchmark **[V]**. Never compared with Cox in its own paper **[V]**. Older networks are 0.014 to 0.034 below elastic-net Cox **[P]** | 0.85 to 0.93 (estimate). A regularised small network is close to linear | **Screen only.** The one family that is not linear, tree-based or pretrained. Fit once, apply the table in section 5, stop unless the cell is +0.004 or more. Chance of +0.005: about 1 in 10 |
| Neighbour or kernel survival on raw columns (Akritas, weighted k-nearest-neighbour) | Simple to write from scratch, so no licence issue | Barely above the no-feature baseline on C in the neutral benchmark **[V]** | 0.5 to 0.7 (estimate), but solo C-index likely 0.58 to 0.61 | **Screen only, low hope.** Takes seconds. Passes only if it reaches 0.62 with agreement of 0.60 or less |
| ModernNCA, TabR, survival kernets | Not checked | Competitive with CatBoost on ordinary tasks **[S]**. No survival version for the first two. Kernets borrow their kernel from XGBoost **[V]** | High with trees (estimate) | **No.** Accuracy comes from a learned distance, which copies the models already in the blend |
| xRFM kernel machine on an RMST target | MIT, ok **[V]** | None for survival. Strong on ordinary regression per its authors **[A]** | Unknown | **No.** No censoring support and no survival evidence. Only the regression target makes it usable, and that target is already a member |
| SurvICL | Promised open source. No weights or licence found **[V]** | Matches Cox under 1,000 rows, not significant **[V]** | About 0.95 (estimate, from Kumo's measured 0.95 **[P]**) | **No.** Cannot be obtained, and the same backbone added nothing for another team |
| `tabicl-survival` 0.1.0 | Code BSD 3-Clause, ok **[V]**. Weight licence not stated **[V]** | No published results. Limit of 1,024 rows **[V]** | About 0.95 (estimate) | **No.** Unclear weight licence, row limit below the training size, no evidence |
| TabPFN v2 | Prior Labs License 1.1: commercial use allowed, with a notice and a naming rule **[V]** | No gain on this competition in public notebooks **[P]** | High (estimate) | **No.** Adds duties for the sponsor and nothing for the score |
| SIC v3 | No licence on the weights **[V]** | Top of its own benchmark **[P]** | High (estimate) | **No.** Licence blocker |
| BART survival | Not checked | No multi-dataset C-index comparison found | Very high with boosted trees (estimate) | **No.** Same function class as an existing member |
| RuleFit | Not checked | None found | Very high (estimate) | **No.** Trees plus a linear model, both already present |
| Additive models (EBM on a survival target, DNAMite, CoxNAM) | DNAMite licence not stated in the paper **[V]** | Authors' own time-dependent AUC gains over Cox **[V]**, not Harrell's C, not neutral | High (estimate). The team found no curved effect left after the blend | **No** |
| Oblique survival forest (aorsf) | Not checked | Seventh on C, level with Cox, in the neutral benchmark **[P]** | High (estimate) | **No** |
| Survival SVM | Not checked | Significantly worse than Cox **[V]** | Lower, but too weak | **No** |
| Gaussian-process survival | Not checked | Nothing recent | Unknown | **No.** No evidence and no identified offline package |
| Neural ODE and mixture models | Not checked | Behind Cox and the forest in the 63-dataset benchmark's summary **[V]** | High with other networks (estimate) | **No.** Their flexibility is in time, which Harrell's C does not reward |
| Feature-group subspace voters (not a model family) | No issue | None published for C-index at small n | About 0.8 (estimate), solo C-index about 0.63 | **No.** Table gives about +0.001 |

**Conclusion.** Nothing is worth a full test. The honest expectation for any new model family as a fifth voter is 0.000 to +0.002, the same as the 18 already tried. If one hour is available, screen a TabM-style ensemble with a Cox loss and a raw-feature neighbour model with the section 5 table, and stop there.

**How sure.** About 80% that no untested model family adds 0.005 or more. The weak point of this verdict is that every "expected agreement" figure is an estimate: the literature contains no measured rank correlations between survival model families, so the only hard numbers are the team's own.
