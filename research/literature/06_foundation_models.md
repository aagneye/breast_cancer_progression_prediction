# 06. Foundation models: which open model should we use, and should we fine-tune it?

Reviewed 27 Dec 2026. Licences were read from the actual licence files or model-card metadata on GitHub and Hugging Face on that date.

**Words used here**
- **Foundation model (FM):** a large model trained once on huge data, then reused on new problems.
- **Tabular FM / PFN (prior-data fitted network):** a transformer trained on millions of *synthetic* tables. You hand it our training table as "context" and it predicts new rows in one pass. This is **zero-shot** or **in-context** use: no weights change.
- **Fine-tuning:** continuing to train the model's weights on our data.
- **Right censoring:** we know a patient had not progressed by day X, but not what happened later.
- **C-index:** the share of comparable patient pairs ranked in the right order. 0.5 is a coin flip.
- **td-CI:** a time-dependent version of the C-index. **IBS:** integrated Brier score, an accuracy-of-probabilities measure (lower is better); it does not matter for our metric.
- **Cox / RSF / GBDT:** the classic survival regression, random survival forest, and gradient-boosted trees (XGBoost, CatBoost, LightGBM).

---

## 1. Bottom line

1. **Do not fine-tune a big model on our 1,146 patients.** Use small tabular FMs zero-shot, as extra voters in the blend. In the largest fine-tuning comparison, full fine-tuning cut TabICL accuracy from 0.830 to 0.675 on tables under 1K rows and from 0.849 to 0.755 on 1K to 10K rows ([2601.09654](https://arxiv.org/html/2601.09654v1)).
2. **An FM alone will not take us from 0.73 to 0.82.** Published gains over a well-tuned Cox model are about zero at our size. One 54-dataset benchmark reports close to zero gain over the best classical model once there are more than 700 training rows ([2601.22259](https://arxiv.org/abs/2601.22259)).
3. **SurvivalPFN (Apache-2.0) is the first pick.** It handles censoring natively, runs on a CPU, and has been measured on this exact task: +0.002 to +0.014 C-index on held-out patient groups at 35% weight, but only +0.0005 on ordinary folds. It is already in the public blends, so it is table stakes and not an edge.
4. **Mitra (Amazon, Apache-2.0) with the "cumulative failure" recipe is the second pick.** It ranked 2nd of the tuned and zero-shot methods on td-CI in an independent 58-dataset test, ahead of tuned Cox. None of the 24 public notebooks we hold uses it, so it may add diversity.
5. **Licences remove most of the famous names.** TabPFN 2.5, 2.6, 3 and 3.5, Google TabFM, LimiX-2, LG EXAONE Tabular and TimesFM 3.0 are all non-commercial. MOTOR and CLMBR are CC BY-NC. Avoid them.
6. **Commercially usable options:** SurvivalPFN, Mitra v1/v2, TabICL v1/v2, NVIDIA Kumo Tabular, TabDPT, SurvPFN, TabPFN **v2 only** (with attribution), Chronos-2, TimesFM up to 2.5, MOMENT.
7. **TabPFN v2 and TabICL have already been tried here with no visible leaderboard gain.** Reported public scores stayed at 0.70 to 0.71.
8. **Skip LLMs, time-series FMs and EHR FMs.** Our columns are masked, our series have only a few visits, and the EHR models are both licence-blocked and built for medical codes we do not have. Asking an LLM to read masked columns also invites it to guess their meaning, which the host forbids.
9. **The trial half is the real problem, and FMs do not solve it.** NVIDIA's own paper reports its top model falls to 4th on grouped splits (unseen groups), behind tuned RealMLP, TabM and LightGBM.

---

## 2. Licence table (check this before anything else)

"OK" means the text permits commercial use, so the Sponsor's internal business use looks permitted. This is a plain reading, not legal advice.

| Model | Code | Weights | Verdict |
|---|---|---|---|
| [SurvivalPFN v0.1](https://github.com/rgklab/SurvivalPFN) | Apache-2.0 | [Apache-2.0](https://huggingface.co/shi-ang/SurvivalPFN) | **OK** |
| [Mitra v1](https://huggingface.co/autogluon/mitra-classifier), [v2](https://huggingface.co/autogluon/mitra-classifier-2) (Amazon) | Apache-2.0 (AutoGluon) | Apache-2.0 | **OK** |
| [Cumulative-failure code](https://github.com/dain20000222/TabularFM4Survival) | MIT | uses Mitra or TabPFN-2.5 | **OK with Mitra only** |
| [TabICL v1/v2](https://github.com/soda-inria/tabicl) (Inria) | BSD-3 (forecast folder Apache-2.0) | [BSD-3](https://huggingface.co/jingang/TabICL) | **OK** |
| [Kumo Tabular S/M/L](https://huggingface.co/nvidia/Kumo-Tabular) (NVIDIA) | Apache-2.0 | OpenMDW-1.1: use "without restriction", keep notices, rights end if you sue over the model | **OK** |
| [TabDPT](https://huggingface.co/Layer6/TabDPT) (Layer 6) | Apache-2.0 | Apache-2.0 | **OK** |
| [SurvPFN](https://github.com/genepi-freiburg/SurvPFN) | MIT | [MIT](https://huggingface.co/samuelboehm/SurvPFN) | **OK** |
| [SIC](https://github.com/yayapa/sic) | MIT | [Model card](https://huggingface.co/yayapa/sic) states **no licence** | **Unclear.** Ask the author first |
| TabPFN **v2** | Apache-2.0 | [Prior Labs License 1.1](https://huggingface.co/Prior-Labs/TabPFN-v2-reg/blob/main/LICENSE.txt): Apache-2.0 plus attribution | **OK with duties:** show "Built with PriorLabs-TabPFN"; a distributed model trained on its weights or outputs must have a name starting with "TabPFN" |
| TabPFN [2.5](https://huggingface.co/Prior-Labs/tabpfn_2_5), [2.6](https://huggingface.co/Prior-Labs/tabpfn_2_6), [3](https://huggingface.co/Prior-Labs/tabpfn_3/blob/main/LICENSE), [3.5](https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE) | Apache-2.0 | Non-commercial | **BLOCKED** (see note) |
| [TabFM 1.0](https://huggingface.co/google/tabfm-1.0.0-pytorch/blob/main/LICENSE) (Google) | Apache-2.0 | TabFM Non-Commercial v1.0 | **BLOCKED** |
| [LimiX-2](https://huggingface.co/stable-ai/LimiX-2/blob/main/LICENSE) | not checked | Non-commercial v1.0 | **BLOCKED** |
| [LimiX-16M](https://huggingface.co/stable-ai/LimiX-16M) | not checked | custom "limix-16m-license-v1.0"; text not found | **Unclear, skip** |
| [EXAONE Tabular](https://huggingface.co/LG-AI-Research/EXAONE-Tabular) (LG) | not checked | EXAONE 1.2-NC | **BLOCKED** |
| [survival-fm](https://github.com/kaylode/survival-fm) (heads on frozen FMs) | README badge says MIT, but the LICENSE file returns 404 | n/a | **Unclear.** Re-implement the idea; do not copy the code |
| [TabM](https://github.com/yandex-research/tabm), RealMLP via [pytabkit](https://github.com/dholzmueller/pytabkit) | Apache-2.0 | none (trained from scratch) | **OK** |
| [CARTE](https://github.com/soda-inria/carte) | BSD-3 | not found on Hugging Face | Code OK; weights UNVERIFIED |
| [Chronos-2](https://huggingface.co/amazon/chronos-2) (Amazon) | not checked | Apache-2.0 | **OK** |
| [TimesFM](https://github.com/google-research/timesfm) (Google) | Apache-2.0 | up to 2.5: Apache-2.0. **3.0: non-commercial** | 2.5 OK, 3.0 **BLOCKED** |
| [MOMENT](https://huggingface.co/AutonLab/MOMENT-1-large) | not checked | MIT | **OK** |
| [MOTOR-T](https://huggingface.co/StanfordShahLab/motor-t-base), [CLMBR-T](https://huggingface.co/StanfordShahLab/clmbr-t-base) (Stanford) | not checked | CC BY-NC 4.0, access approved by hand | **BLOCKED** |
| [MedGemma](https://huggingface.co/google/medgemma-1.5-4b-it) (Google) | Apache-2.0 (search snippet) | [HAI-DEF terms](https://developers.google.com/health-ai-developer-foundations/terms), click-through | Commercial use allowed per Google's FAQ (snippet), but restrictions must be passed on. Needs legal care |
| [Qwen3-Embedding-0.6B](https://huggingface.co/Qwen/Qwen3-Embedding-0.6B) | not checked | Apache-2.0 | **OK** |

**Note on TabPFN 2.5 and later.** The 2.6, 3 and 3.5 licences explicitly allow use in Kaggle-type competitions, so a participant might think they are fine. Three terms still clash with this competition:
- Results may not feed commercial decision-making, and outputs may not be used in business processes without a paid licence. That conflicts with the Sponsor's internal business use.
- Any fine-tuned version inherits the same restriction.
- The licence is not offered to private consumers under German law. An individual Kaggler may not qualify at all.

In our saved copy of the forum, a participant's question about TabPFN (topic 769986) has no host answer.

---

## 3. Evidence

### 3.1 On this exact competition (public notebooks, self-reported)

These are the most relevant numbers we have, but they are small and noisy. Scores are printed to two decimals.

| Test | Result | Source |
|---|---|---|
| SurvivalPFN at 35%, whole patient groups held out | full visit coverage +0.0065; partial coverage +0.0055; fulvestrant +0.0090; other regimens +0.0024; age 70+ +0.0113; under 70 +0.0137 | [leoprovorov](https://www.kaggle.com/code/leoprovorov/novartis-day-100-risk-set) |
| Same blend, ordinary 4-fold | +0.0005 on average | same |
| SurvivalPFN at 15% beside a probit ensemble, 25 registry folds | **-0.0014** | [prvsiyan, ensemble](https://www.kaggle.com/code/prvsiyan/rank-1-breasts-and-hope-ensemble) |
| TabPFN v2, compact table vs every column | 0.639 to 0.643 vs **0.631** | [prvsiyan](https://www.kaggle.com/code/prvsiyan/breasts-and-hope) |
| TabPFN v2 mixed into the registry half | public 0.70 vs 0.71 without | same |
| Compact model with TabICL on the trial half | public 0.70 (Cox trio: 0.71) | [helloromiro](https://www.kaggle.com/code/helloromiro/day-99-ranking-breast-cancer-progression) |
| 30% TabPFN/TabICL survival-time head added to a 0.72 recipe | public 0.71 | [superduperspacezebra](https://www.kaggle.com/code/superduperspacezebra/novartis-is-0-73-better-than-0-71-test-bench) |

Of the 24 notebooks we hold, 19 contain SurvivalPFN code and 14 contain TabPFN code. **None contains Mitra, Kumo Tabular or SIC code.**

### 3.2 Survival benchmarks

| Study | Setting | Key numbers | Caveat |
|---|---|---|---|
| [Kim et al. 2601.22259](https://arxiv.org/abs/2601.22259) | 54 static datasets, median n = 482 | C-index: **Mitra-CF 0.699**, Cox 0.695, RSF 0.692, XGBoost-CF 0.688, TabPFN-2.5 hazard version 0.675, DeepSurv 0.665, DeepHit 0.622 (standard errors about 0.016) | Mitra-CF beat XGBoost-CF on 69% of datasets. Gain over the best classical model is near zero above 700 rows |
| Same, repeated-visit data | 6 datasets | Joint model 0.712, TCSA 0.702, Mitra-CF 0.674, landmark Cox 0.652, XGBoost-CF 0.588 | Only 6 datasets, large errors |
| [SIC v3 2603.29475](https://arxiv.org/html/2603.29475v3) | 58 datasets, all rivals tuned for td-CI | td-CI Elo: **SIC 1453, Mitra-CF 1441**, Cox 1392, XGBoost 1351, RSF 1338, **SurvivalPFN 1207** | The authors rank their own model first. The top intervals overlap |
| [SurvivalPFN 2605.15488](https://arxiv.org/html/2605.15488v1) | 61 datasets, 21 methods | Best overall rank across 5 metrics. On C-index alone, the authors say RSF, component-wise boosting and DeepSurv rank higher | Best on small data; the advantage shrinks as n grows |
| [SurvPFN 2606.04564](https://arxiv.org/html/2606.04564) | 22 datasets, at most 1,000 rows and 10 features | Mean C-index: SurvPFN 0.665 to 0.672, Cox 0.667, RSF 0.652, DeepSurv 0.637 | No pairwise difference was significant |
| [Pham et al. 2606.12006](https://arxiv.org/html/2606.12006v1) | 9 datasets, 5-fold | See next table | Backbone frozen; only a small head is trained |

**SurvivalPFN by itself on datasets near our size** (from the authors' [published results file](https://github.com/rgklab/SurvivalPFN/blob/main/results/paper/benchmark_results.csv)): GBSG2 breast cancer, n = 686, 0.660 ± 0.023. METABRIC breast cancer, n = 1,981, 0.646 ± 0.023. Rotterdam breast cancer, n = 2,982, 0.655 ± 0.012. Median run time is 0.3 seconds. The file has no rival scores, so it cannot confirm the ranking claims.

**Zero-shot vs a trained survival head on frozen features** (Pham et al., C-index):

| Dataset (n) | Cox | RSF | TabICL zero-shot | TabICL + MTLR head | TabPFN zero-shot | TabPFN + MTLR head |
|---|---|---|---|---|---|---|
| Veterans (137) | 0.697 | 0.698 | 0.670 | 0.712 | 0.707 | 0.745 |
| WHAS500 (500) | 0.752 | 0.778 | **0.681** | 0.783 | **0.671** | 0.760 |
| METABRIC (1,904) | 0.614 | 0.646 | 0.651 | 0.664 | 0.659 | 0.655 |
| GBSG (2,232) | 0.643 | 0.667 | 0.672 | 0.670 | 0.670 | 0.662 |

MTLR (multi-task logistic regression) is a survival head that handles censoring directly. The lesson: naive zero-shot time-binning can fall well below Cox (WHAS500), and a light head repairs it. Fold-to-fold spread is 0.01 to 0.09, so most gaps in this table are noise.

### 3.3 Does fine-tuning help at our size?

| Evidence | Finding |
|---|---|
| [2601.09654](https://arxiv.org/html/2601.09654v1), classification, tables under 1K rows | Zero-shot to full fine-tuning: TabICL 0.830 to 0.675; TabPFN 0.833 to 0.822; TabDPT 0.833 to 0.823. The authors advise zero-shot for small data |
| Same, 1K to 10K rows | TabPFN 0.856 to 0.858 (0.864 with episodic training). TabICL 0.849 to 0.755 |
| [Mitra-v2 card](https://huggingface.co/autogluon/mitra-finetune) | The reported scores rely on a very gentle recipe: 50 steps, 8 bagged copies, learning rate 3e-6 on binary tables up to 16,384 rows. CUDA GPU required |
| [Rubachev et al. 2506.08982](https://arxiv.org/abs/2506.08982) (snippet only) | Disagrees: carefully configured full fine-tuning can win |

We are at the edge of the "small" zone, with a heavily censored target and a trial population that has no labels. Fine-tuning pulls the model toward the registry, which is the wrong direction for half the score. That last point is our inference, not a published result.

### 3.4 General tabular benchmarks (not survival)

Elo scores are only comparable inside one table.

| Board | Scores |
|---|---|
| TabArena, from the [Mitra-v2 report](https://arxiv.org/html/2609.04540) | Mitra-v2 1775, TabFM 1774, EXAONE 1749, TabPFN-3 1638, TabICLv2 1569, tuned LightGBM 1404, tuned CatBoost 1394, tuned XGBoost 1352 |
| TabArena, from the [Kumo report](https://arxiv.org/html/2611.23001) | Kumo-L 1962 [1862, 2124], LimiX-2 1952 [1866, 2082] |
| BeyondArena grouped splits, same report | Kumo-L is 4th, behind tuned RealMLP, TabM and LightGBM |

Tabular FMs clearly beat tuned GBDTs on ordinary classification and regression. That advantage mostly disappears on censored survival data of our size (section 3.2).

---

## 4. Model by model

"Offline" means weights can be attached to the notebook as a Kaggle dataset. Memory is marked UNVERIFIED where we found no published figure for our size.

| Model | What it is | Censoring | Size and memory | Offline on Kaggle | Call |
|---|---|---|---|---|---|
| SurvivalPFN v0.1 | Survival PFN with 1,024 time bins | Native | 18.8M parameters, 75 MB; CPU is enough | Yes, already done publicly | **USE** |
| Mitra v1 / v2 | Amazon tabular PFN with row and column attention | Via cumulative failure (section 5) | 76M parameters, about 300 MB. All 54 benchmark datasets took about 3 minutes on an A100. 4 GB: UNVERIFIED | Should work; not tested | **USE v1**, test v2 |
| TabICLv2 | Fast open tabular PFN; also has SHAP support | Via cumulative failure or a frozen-feature head | About 27M; 4 GB plausible, UNVERIFIED | Yes (public TabICL use exists) | **MAYBE** |
| Kumo Tabular S/M/L | NVIDIA's tabular PFN | Same | 27M / 61M / 214M; files 110 / 246 / 855 MB. L with 100 features fits 100K rows in 24 GB | Should work; not tested | **MAYBE** (try S or M) |
| SIC v3 | Survival PFN started from TabICL weights | Native | 333 MB checkpoint | Should work | **MAYBE**, only once the weights licence is confirmed |
| TabPFN v2 | The original small-data PFN | Censoring-aware targets | Runs on CPU; most of a one-hour public notebook | Yes, already done | **MAYBE**, low value |
| TabDPT | PFN trained on real tables | Via binning | 814 MB repository | Should work | **SKIP**: weakest zero-shot of the three FMs in Pham et al. |
| SurvPFN | Small survival PFN | Native | 4.4M; runs out of 49 GB beyond 2,000 rows | Yes | **SKIP**: built for at most 10 features |
| TabM, RealMLP | Modern neural nets, *not* pretrained | Cox loss or binning | Small | Yes | **MAYBE** later, for shift robustness |
| CARTE | Pretrained on text-rich tables | None | n/a | n/a | **SKIP**: masked columns carry no text |
| Chronos-2, TimesFM 2.5, MOMENT | Forecasting models for long, regular series | None | 119M / 231M / 346M | Yes | **SKIP** |
| MOTOR, CLMBR | EHR models that read coded histories | MOTOR is time-to-event | CLMBR 142M | Access is gated | **BLOCKED** |
| MedGemma, Qwen embeddings | LLMs that read a patient as text | None | MedGemma 4B or more: too big for 4 GB | Possible | **SKIP** |
| TabPFN 2.5+, TabFM, LimiX-2, EXAONE | Strongest general tabular FMs | n/a | n/a | n/a | **BLOCKED** |

**Microsoft and Meta.** Our searches found no open tabular or survival FM from either. We did not search their catalogues exhaustively.

**Why skip time-series FMs.** They are built to forecast long series, and we have a handful of visits per patient. On irregular ICU data with 10% of the labels, a purpose-built irregular-series model beat the LLM-based methods ([2601.16516](https://arxiv.org/html/2601.16516)). Simple features (last value, slope, change from baseline) are the better tool.

**Why skip LLMs and EHR models.**
- On EHRSHOT, Qwen3-Embedding-0.6B, the size we could run, scored 0.722 AUROC against 0.719 for simple counts with a GBDT. Only the 8B model (0.761) approached CLMBR (0.769) ([2502.17403](https://arxiv.org/html/2502.17403v4)).
- The closest oncology success is Genie Digital Twin: C-index 0.703 vs 0.662 for RSF. It was trained on 93,054 cancer patients, not 1,146. On outside trials the margin was smaller: 0.672 fine-tuned, 0.656 zero-shot, 0.648 RSF ([2601.20906](https://arxiv.org/html/2601.20906v2)). We could not confirm whether its weights are public.
- LLMs work from the meaning of column names. Ours are masked, so that signal is gone.

---

## 5. What to build

### Pick 1: SurvivalPFN as a trial-half voter (confidence: medium that it helps slightly; high that it runs)

1. Attach the checkpoint and source as a Kaggle dataset. Check the file hash: `a7b844809ad2dc5a675384704f7b6d85dfb88e96b82031c4542ce90a4fd439bb`.
2. The pip package asks for PyTorch 2.15 or later. Public notebooks avoid this by adding the source folder to `sys.path`.
3. Use a **compact table** of features that mean the same thing in both studies. Drop columns that are constant in train, impute, and scale. Above a built-in column limit the code silently compresses features with SVD, so do not feed it all 295 columns.
4. Set time to `PROGRESSDAY - 99`, because everyone is progression-free at day 99.
5. Rank by the average of the median-time rank and the restricted-mean-time rank.

```python
import sys, numpy as np
sys.path.insert(0, SRC_DIR)                       # attached offline source
from survivalpfn import SurvivalEstimator
from scipy.stats import rankdata

def survivalpfn_risk(Xtr, day, event, Xte, ckpt):
    keep = Xtr.columns[Xtr.nunique() > 1]
    m = SurvivalEstimator(device="cpu", model_path=ckpt).fit(
        X=Xtr[keep].values.astype(np.float32),
        T=(day - 99).astype(np.float32), delta=event.astype(np.float32))
    d = m.predict_event_distribution(Xte[keep].values.astype(np.float32))
    r = lambda v: rankdata(-v.detach().cpu().numpy()) / len(Xte)
    return 0.5 * r(d.median()) + 0.5 * r(d.rmst())   # higher = earlier progression
```

Where we can improve on the public version: average over several feature subsets and context resamples, and choose the weight on group-held-out folds. Start at 15 to 35% of the trial blend and 0 to 10% of the registry blend.

### Pick 2: Mitra with cumulative failure (confidence: medium-low for a gain; medium for useful diversity)

The recipe turns survival into yes/no questions: "has this patient progressed by day t?"

1. Choose K = 5 time points at equal steps of the Kaplan-Meier curve (the estimated share still progression-free over time).
2. For each patient and time point, label 1 if progressed by then, 0 if still progression-free, and **drop the row if the patient was censored earlier**.
3. Add the time point as a feature and stack the rows. K = 5 gives at most 5,730 rows, inside the 8,192-row context the authors used for Mitra. K = 10 can exceed it.
4. Risk is the mean predicted probability over the K time points.

```python
import numpy as np
def stack_cf(X, day, event, grid):
    rows, ys = [], []
    for k, t in enumerate(grid):
        known = (day > t) | (event == 1)             # drop patients censored before t
        rows.append(np.column_stack([X[known], np.full(known.sum(), k)]))
        ys.append(((day <= t) & (event == 1))[known].astype(int))
    return np.vstack(rows), np.concatenate(ys)

# clf = any in-context classifier loaded from local weights (Mitra v1 first)
Z, y = stack_cf(Xtr, day, event, grid); clf.fit(Z, y)
risk = np.mean([clf.predict_proba(np.column_stack([Xte, np.full(len(Xte), k)]))[:, 1]
                for k in range(len(grid))], axis=0)
```

- Dropping early-censored rows over-represents patients who progressed. As a check, resample the context with inverse-censoring weights, or use the hazard version ("progressed in this interval, given still at risk"). This check is our suggestion, not part of the paper.
- Split folds **by patient before stacking**, or the same patient leaks across folds.
- Run Mitra zero-shot (`fine_tune: False`). Then swap in TabICLv2 and Kumo-S/M with the same code.
- Use a Kaggle T4. The GTX 1650 is fine for SurvivalPFN and plausible for TabICLv2 or Kumo-S.

### Optional third step: a small survival head on frozen TabICL features (confidence: low-medium)

Freeze TabICL, extract each patient's representation, and train only a penalised MTLR or Cox head. This was the best-ranked approach in Pham et al. (average rank 2.22 of 14). Build the training representations out-of-fold, so that no patient's own label sits in the context.

### Acceptance test for every FM

1. Repeated 5-fold on the registry, plus group-held-out folds (visit coverage, regimen, age) as a stand-in for the trial shift.
2. Keep the model only if the blend improves on most repeats in **both** tests. Judge the blend, not the solo score.
3. Do not use the public leaderboard to decide. With about 120 public trial patients (35% of 346), changes under 0.01 are noise.

---

## 6. What not to do

- **Do not use TabPFN 2.5 or later, Google TabFM, LimiX-2, EXAONE Tabular, TimesFM 3.0, MOTOR or CLMBR.** Licence blockers. Do not distil from them either; the TabPFN and TabFM licences exclude training other models for commercial use.
- **Do not fully fine-tune any FM on the 1,146 patients.** Evidence in section 3.3.
- **Do not feed all columns to a PFN.** TabPFN v2 lost about 0.01 here when given everything.
- **Do not send masked columns to an LLM.** Little signal, and it risks breaking the unmasking rule.
- **Do not expect FM features to fix the trial half.** The context holds only registry patients.
- **Do not train deep survival nets from scratch as a main model.** DeepSurv and DeepHit were among the weakest at small n.
- **Do not load weights from the internet at run time.** The rerun is offline. Many libraries download by default.

---

## 7. Ranked recommendation

| Rank | Model | Call | Reason |
|---|---|---|---|
| 1 | SurvivalPFN v0.1 | **Use** | Clean licence, runs on CPU, small measured gains under shift on this task |
| 2 | Mitra v1 + cumulative failure (then v2) | **Use** | Clean licence, best independent ranking evidence, unused in the public notebooks we hold |
| 3 | TabICLv2 / Kumo Tabular S or M | **Maybe** | Clean licences, same code as rank 2; TabICL has shown no public gain here |
| 4 | SIC v3 | **Maybe** | Top td-CI ranking, but the weights licence must be confirmed |
| 5 | Frozen TabICL + survival head | **Maybe** | Promising, more work, higher leakage risk |
| 6 | TabPFN v2 | **Maybe** | Allowed with attribution; no visible gain here |
| 7 | TabM / RealMLP | **Maybe, later** | Not pretrained; did better on unseen groups |
| 8 | TabDPT, SurvPFN, CARTE, time-series FMs, LLMs | **Skip** | Weak fit |
| 9 | TabPFN 2.5+, TabFM, LimiX-2, EXAONE, TimesFM 3.0, MOTOR, CLMBR | **Blocked** | Non-commercial |

**Expected effect on our score (our judgement, not a measurement):** ranks 1 and 2 together are worth perhaps 0 to +0.01. Spend more effort on features that hold up in the trial population than on model shopping.

**Needs a person:**
- Ask the SIC author to state a licence for the weights.
- Get a host ruling on pretrained models, since the forum question has no answer in our copy.
- Upload the chosen weights as a Kaggle dataset.

---

## 8. Sources

**Read directly, in the parts used here (text, tables or licence files):**
- [Kim et al., Tabular FMs Can Do Survival Analysis, 2601.22259v3](https://arxiv.org/abs/2601.22259)
- [Pham et al., Survival-Aware Adaptation, 2606.12006](https://arxiv.org/html/2606.12006v1)
- [SurvivalPFN, 2605.15488](https://arxiv.org/html/2605.15488v1), with its repository and results file
- [SIC v3, 2603.29475](https://arxiv.org/html/2603.29475v3), with its repository
- [Exploring Fine-Tuning for Tabular FMs, 2601.09654](https://arxiv.org/html/2601.09654v1)
- [Kumo Tabular, 2611.23001](https://arxiv.org/html/2611.23001)
- [Mitra-v2, 2609.04540](https://arxiv.org/html/2609.04540), with its model cards
- [LLMs as EHR encoders, 2502.17403](https://arxiv.org/html/2502.17403v4)
- [LLMs for irregular ICU series, 2601.16516](https://arxiv.org/html/2601.16516)
- [TwinWeaver / Genie Digital Twin, 2601.20906](https://arxiv.org/html/2601.20906v2)
- Licence files and model-card metadata linked in section 2
- Public Kaggle notebooks linked in section 3.1, from our local copies

**Read through an automated page summary:** [SurvPFN, 2606.04564](https://arxiv.org/html/2606.04564)

**Snippet only:**
- [Rubachev et al., 2506.08982](https://arxiv.org/abs/2506.08982)
- MedGemma commercial-use FAQ and code licence

**Not established:** GPU memory for Mitra, TabICLv2 and Kumo at our exact table size; whether Genie Digital Twin weights are public; the LimiX-16M licence text; SurvivalPFN's exact column limit. No model was run for this review.
