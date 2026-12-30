# Day-99 progression ranking

Entry for the Kaggle competition "Novartis - Breast Cancer Progression Prediction". Start with [research/REPORT.md](research/REPORT.md).

## Layout

| Path | What it is |
|---|---|
| `src/pfs99/schema.py` | Column names from the data description |
| `src/pfs99/features.py` | One row of features per patient, in named blocks |
| `src/pfs99/prep.py` | Fills gaps and scales, using training statistics only |
| `src/pfs99/cox.py`, `models.py` | Ridge Cox with priors, pair ranker, RMST model, boosted trees |
| `src/pfs99/pipeline.py` | Registry blend, trial blend, the recipe, and the parts that combine them (`Mixed`, `Lifted`, `Checked`, `Without`); submission file |
| `src/pfs99/metric.py`, `validation.py` | Competition metric, repeated cross-validation, shift tests |
| `scripts/audit.py` | Data checks. Run first |
| `scripts/run_cv.py` | Compares all models |
| `scripts/build_notebook.py` | Packs `src/` into `notebooks/submission.ipynb` |
| `research/experiments/` | Variants we tried. `exp4.py` chose the trial blend, `exp5.py` to `exp7.py` test outside models, `exp8.py` a trial model with many more columns, `exp9.py` adapting to the hidden patients. `exp10.py` reads our leaderboard place, `exp11.py` shows single clues and which columns the model relies on. `exp12.py` measures where the rankers fail, `exp13.py` to `exp22.py` test fixes for it (specialist models, new rankers, bagging, new columns), and `exp17.py` and `exp18.py` are the nested tests that rejected the best-looking swap. `exp23.py` measures version 5, the model with all column groups (`scripts/build_notebook.py --registry WideBlend --trial WideBlend`). `exp24.py` measures the trial blends of versions 7 to 9 (`--trial PanelBlend`, `CompactPanelBlend`, `MixedTrialBlend`); `--registry ConstantRisk` builds the file that measures the trial half alone. `exp25.py` checks our closer copy of the public clinical panel (`RecipeBlend`, versions 8 and 9) against its published results. `exp26.py` to `exp33.py` look deeper into the data: how far ahead the model can rank, luck in the folds, training size, patients treated before for advanced disease, and the check that tells hidden patients from training patients. `exp34.py` to `exp36.py` score the parts built for versions 10 and later: averages of the compact blend and the recipe, seed noise, and the cost of leaving out age |
| `external/`, `.venv-fm/` | Downloaded outside models and their own Python environment. Not part of the submission |
| `tests/synth.py` | Fake data with the real schema, for testing |

## Run

```powershell
.venv\Scripts\python.exe scripts\audit.py data\raw
```

```powershell
.venv\Scripts\python.exe scripts\run_cv.py --data data\raw
```

```powershell
.venv\Scripts\python.exe scripts\build_notebook.py
```

Upload the notebook to Kaggle (private, internet off), then submit the version it reports. Scores go in the log in `research/REPORT.md`.

```powershell
.venv\Scripts\kaggle.exe kernels push -p notebooks
```

Tests, one process per file: `sh scripts/test.sh` in Git Bash.

## House rules

1. Masked columns are numbered codes. Never name, guess or group them by meaning.
2. Scripts print totals only. No patient rows in logs, notebooks or chats.
3. Do not share code or data outside the team. `data/` is git-ignored.
4. Record the licence of any outside model or data. No non-commercial licences.
5. Do not copy feature code from public notebooks; many break rule 1.
