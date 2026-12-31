"""Pack src/pfs99 into one self-contained Kaggle notebook (no internet, no extra packages).

    python scripts/build_notebook.py [out.ipynb] [--registry WideBlend] [--trial WideBlend]"""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).parents[1]
MODULES = ["__init__", "schema", "metric", "cox", "features", "prep", "models", "validation", "pipeline"]
MAIN = '''import os
from pathlib import Path

from pfs99.pipeline import MODEL_NAMES, load_split, predict, write_submission

CANDIDATES = [os.environ.get("PFS99_DATA"), "/kaggle/input/novartis-breastcancer",
              "/kaggle/input/competitions/novartis-breastcancer"]
root = next(Path(p) for p in CANDIDATES if p and (Path(p) / "train.csv").exists())
train, test = load_split(root, "train"), load_split(root, "test")

prediction = predict(train, test, registry=REGISTRY_MODEL, trial=TRIAL_MODEL)
write_submission(prediction, test["base"], "submission.csv")
print("rows:", len(prediction), "| studies:", test["base"]["STUDYTYPE"].value_counts().to_dict())
'''
INTRO = """# Day-99 risk ranking
REGISTRY_TEXT
TRIAL_TEXT
Masked columns are used only as numbered codes; none is given a meaning."""
PANEL_TEXT = ("ridge Cox, Cox-loss boosted trees and extra trees on martingale residuals, with missing-value "
              "flags and trends over the 99 days. Recipe after the public notebook Clinical Cox + Domain Ranks "
              "(kalidenaiarys); code, settings and equal weights are ours.")
RECIPE_TEXT = ("equal blend of ridge Cox, Cox-loss boosted trees, extra trees on martingale residuals and a booster "
               "on clinical history. Columns and model sizes follow the public notebook Clinical Cox + Domain Ranks "
               "(kalidenaiarys) on the feature builder of Breasts and Hope (prvsiyan); the code and the equal "
               "weights are ours.")
COMPACT_TEXT = "equal blend of ridge Cox, pair ranker, RMST pseudo-values and boosted AFT"
PRETREATED_TEXT = ("patients whose earlier medicine has the documented setting \"other\", which we read as treatment "
                   "for advanced disease")
REGISTRY_TEXT = {
    "CheckedRegistry": "Registry patients: three quarters the compact blend (" + COMPACT_TEXT + "), one quarter "
                       "the wider blend named below (ridge Cox, Cox-loss boosted trees, extra trees on residuals, "
                       "a booster on clinical history). If a classifier can tell the registry patients in the "
                       "test file from the training patients, the two are mixed half and half.",
    "ShiftCheckedRegistry": "Registry patients: " + COMPACT_TEXT + ". If a classifier can tell the registry patients "
                            "in the test file from the training patients, the wider blend below is used instead.",
    "HedgedRegistry": "Registry patients: half the compact blend (" + COMPACT_TEXT + "), half a second, wider "
                      "blend: " + RECIPE_TEXT,
    "LeanRegistry": "Registry patients: three quarters the compact blend (" + COMPACT_TEXT + "), one quarter a "
                    "second, wider blend: " + RECIPE_TEXT,
    "RecipeBlend": "Registry patients: " + RECIPE_TEXT,
    "PanelBlend": "Registry patients: " + PANEL_TEXT,
    "ConstantRisk": "Registry patients: the same value for everyone. This file only measures the trial half "
                    "of the score and is not a final submission.",
    "Blend": "Registry patients: equal blend of ridge Cox, pair ranker, RMST pseudo-values and boosted AFT.",
    "WideBlend": "Registry patients: equal blend of ridge Cox, pair ranker, RMST pseudo-values and boosted AFT, "
                 "on every group of columns except visit counts.",
}
LIFT_TEXT = (" standard deviations are added to the score of " + PRETREATED_TEXT + ", if 15% to 45% of the trial "
             "patients are such patients. Published trial results put their extra risk at a log hazard ratio of "
             "about 0.50, and the blend's own score carries only a part of that.")
HEDGED_TEXT = "Trial patients: half the compact blend without study-protocol columns, half this one: " + RECIPE_TEXT
TRIAL_TEXT = {
    "LiftedHedgedTrial": HEDGED_TEXT + " Then 0.3" + LIFT_TEXT,
    "HalfLiftedHedgedTrial": HEDGED_TEXT + " Then 0.15" + LIFT_TEXT,
    "HalfLiftedRecipe": "Trial patients: " + RECIPE_TEXT + " Then 0.25" + LIFT_TEXT,
    "LiftedTrial": "Trial patients: the compact blend (" + COMPACT_TEXT + ") without study-protocol columns. A "
                   "tenth of a standard deviation is added to the score of " + PRETREATED_TEXT + ": published "
                   "trial results put their extra risk at a log hazard ratio of about 0.50, and the blend's own "
                   "score carries 0.44 of it.",
    "RecipeWithoutAge": "Trial patients: " + RECIPE_TEXT + " The age group is left out: older patients do "
                        "better in the registry data, and the trial's published model found no age effect.",
    "FlagCheckedTrial": "Trial patients: " + RECIPE_TEXT + " This applies if 15% to 45% of the trial patients are "
                        + PRETREATED_TEXT + ". Otherwise the compact blend without study-protocol columns is used.",
    "HedgedTrial": HEDGED_TEXT,
    "LiftedRecipe": "Trial patients: " + RECIPE_TEXT + " Then half a standard deviation is added to the score of "
                    + PRETREATED_TEXT + ". Published trial results put their extra risk at a log hazard ratio of "
                    "about 0.50, and the blend's own score carries about half of that.",
    "RecipeBlend": "Trial patients: " + RECIPE_TEXT,
    "PanelBlend": "Trial patients: " + PANEL_TEXT,
    "CompactPanelBlend": "Trial patients: ridge Cox, Cox-loss boosted trees and extra trees on martingale "
                         "residuals, without columns that describe the study protocol.",
    "MixedTrialBlend": "Trial patients: average of the four-model blend and the panel blend.",
    "WideBlend": "Trial patients: the same four models on every group of columns except visit counts.",
    "TrialBlend": "Trial patients: the same four models, without columns that describe the study protocol.",
    "RmstTreesTrialBlend": "Trial patients: RMST pseudo-values and boosted AFT only, without columns that describe the study protocol.",
    "PriorTrialBlend": "Trial patients: ridge Cox that starts from published hazard ratios, plus a small share of trees.",
    "DataOnlyTrialBlend": "Trial patients: ridge Cox learned from the training data only, plus a small share of trees.",
}


def cell(kind, text):
    c = {"cell_type": kind, "metadata": {}, "source": text.splitlines(keepends=True)}
    return c | ({"outputs": [], "execution_count": None} if kind == "code" else {})


def main(out, registry, trial):
    intro = INTRO.replace("REGISTRY_TEXT", REGISTRY_TEXT[registry]).replace("TRIAL_TEXT", TRIAL_TEXT[trial])
    cells = [cell("markdown", intro)]
    for m in MODULES:
        body = (ROOT / f"src/pfs99/{m}.py").read_text(encoding="utf-8") or "\n"
        cells.append(cell("code", f"%%writefile pfs99/{m}.py\n{body}"))
    # %%writefile does not create folders
    cells.insert(1, cell("code", 'import os\nos.makedirs("pfs99", exist_ok=True)\n'))
    names = ", ".join(dict.fromkeys([registry, trial]))
    main_cell = MAIN.replace("MODEL_NAMES", names).replace("REGISTRY_MODEL", registry).replace("TRIAL_MODEL", trial)
    cells.append(cell("code", main_cell))
    nb = {"cells": cells, "nbformat": 4, "nbformat_minor": 5, "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}}}
    Path(out).write_text(json.dumps(nb, indent=1), encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out", nargs="?", default=ROOT / "notebooks/submission.ipynb")
    p.add_argument("--registry", choices=REGISTRY_TEXT, default="Blend")
    p.add_argument("--trial", choices=TRIAL_TEXT, default="TrialBlend")
    a = p.parse_args()
    main(a.out, a.registry, a.trial)
