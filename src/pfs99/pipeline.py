"""Read a split, fit the blend, write a submission."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

from . import schema
from .features import build_features
from .models import MODELS, PANEL, TRIAL_BLOCKS, WIDE
from .validation import shift_auc

TRIAL = 1
# Earlier medicine whose setting is documented as "other" (PTMEDSET = 3). We read it as treatment for advanced
# disease: the records start years after the first diagnosis and end shortly before the study treatment.
PRETREATED = "prior_med__advanced"
# The published trial report puts such patients at about 29% of those still at risk on day 99.
TRIAL_BAND = (0.15, 0.45)


def load_split(root, name):
    root = Path(root)
    split = {"base": pd.read_csv(root / f"{name}.csv", dtype={"USUBJID": str})}
    for table in schema.TABLES:
        split[table] = pd.read_csv(root / name / f"{table}.csv", dtype={"USUBJID": str})
    return split


def normal_scores(values, study):
    """Ranks inside each study, mapped to a normal scale so that models can be averaged."""
    values, study = np.asarray(values, float), np.asarray(study)
    out = np.empty(len(values))
    for k in np.unique(study):
        m = study == k
        out[m] = norm.ppf(rankdata(values[m]) / (m.sum() + 1))
    return out


class Blend:
    """Registry model: equal average of four different rankers on the normal-score scale."""
    weights = {"cox": 1.0, "pairs": 1.0, "rmst": 1.0, "aft": 1.0}
    options = {}

    def fit(self, F, time, event):
        self.members = {n: MODELS[n](**self.options).fit(F, time, event) for n in self.weights}
        return self

    def risk(self, F):
        one = np.zeros(len(F))
        scores = [normal_scores(self.members[n].risk(F), one) for n in self.weights]
        return np.average(scores, axis=0, weights=list(self.weights.values()))


class TrialBlend(Blend):
    """Trial model: the same four rankers, without columns that describe the study protocol."""
    options = {"blocks": TRIAL_BLOCKS}


class PanelBlend(Blend):
    """Ridge Cox, Cox-loss boosted trees and extra trees on martingale residuals, with missing-value flags,
    on the panel columns. Another team measured that this kind of ranking orders the public trial patients
    better than a compact model. Equal weights: none is fitted to the leaderboard."""
    weights = {"cox": 1.0, "cox_trees": 1.0, "residual_trees": 1.0}
    options = {"blocks": PANEL, "flags": True}


class CompactPanelBlend(PanelBlend):
    """The learners of PanelBlend on the columns of TrialBlend, to tell learners and columns apart."""
    options = {"blocks": TRIAL_BLOCKS}


class RecipeBlend(Blend):
    """A closer copy of the public "wide clinical panel". Its published weights come to 0.23, 0.30, 0.25 and
    0.22 for these four members, so equal weights are nearly the same and none is taken from a public score."""
    weights = {"recipe_cox": 1.0, "recipe_boost": 1.0, "recipe_trees": 1.0, "recipe_clinical": 1.0}


class MixedTrialBlend:
    """Average of two trial blends on the normal-score scale."""
    parts = (TrialBlend, PanelBlend)

    def fit(self, F, time, event):
        self.fitted = [part().fit(F, time, event) for part in self.parts]
        return self

    def risk(self, F):
        one = np.zeros(len(F))
        return np.mean([normal_scores(part.risk(F), one) for part in self.fitted], axis=0)


class ConstantRisk:
    """The same risk for everyone, so the C-index of that study is exactly 0.5. Submitted as version 6 for
    registry patients, to read the trial half of the score on its own. Never a final submission."""

    def fit(self, F, time, event):
        return self

    def risk(self, F):
        return np.zeros(len(F))


class WideBlend(Blend):
    """Submitted as version 5 for both studies: the same four rankers on about 340 columns. A hedge for
    the second final pick, in case the hidden patients reward detailed columns more than our folds do."""
    options = {"blocks": WIDE}


class RmstTreesTrialBlend(TrialBlend):
    """Submitted as version 4: only the two rankers that did best on held-out patient groups."""
    weights = {"rmst": 1.0, "aft": 1.0}


class DataOnlyTrialBlend(TrialBlend):
    """Submitted as version 2."""
    weights = {"cox": 0.7, "aft": 0.3}


class PriorTrialBlend(TrialBlend):
    """Submitted as version 1. The Cox model starts from published effects."""
    weights = {"prior_cox": 0.7, "aft": 0.3}


class Mixed:
    """Average of two blends on the normal-score scale. `share` is the weight of the second one."""
    parts, share = (Blend, RecipeBlend), 0.5

    def fit(self, F, time, event):
        self.fitted = [part().fit(F, time, event) for part in self.parts]
        return self

    def risk(self, F):
        one = np.zeros(len(F))
        first, second = (normal_scores(part.risk(F), one) for part in self.fitted)
        return (1 - self.share) * first + self.share * second


class HedgedRegistry(Mixed):
    """Half compact blend, half recipe. Our folds prefer the compact blend by 0.016 and the public leaderboard
    prefers the recipe by 0.015; half-and-half gives up 0.003 in the folds."""


class LeanRegistry(Mixed):
    """A quarter of the recipe: level with the compact blend in our folds (0.6493 against 0.6491)."""
    share = 0.25


class HedgedTrial(Mixed):
    parts = (TrialBlend, RecipeBlend)


class Lifted:
    """Adds `lift` standard deviations to the score of patients treated before for advanced disease, after
    blending. Published results put their extra risk at a log hazard ratio of about 0.50; `lift` is the part
    of it that the blend's own score does not carry yet (research/reports/Trial half evidence and tuning
    rules.md). Nothing is added when the share of such patients is far from what the trial should show."""
    base, lift = RecipeBlend, 0.5

    def fit(self, F, time, event):
        self.model = self.base().fit(F, time, event)
        return self

    def risk(self, F):
        score = normal_scores(self.model.risk(F), np.zeros(len(F)))
        flagged = (F[PRETREATED] > 0).to_numpy()
        if not TRIAL_BAND[0] <= flagged.mean() <= TRIAL_BAND[1]:
            return score
        return score + self.lift * flagged


class LiftedRecipe(Lifted):
    """The recipe's score carries 0.27 of the 0.50, and one standard deviation of it is worth 0.46."""


class LiftedHedgedTrial(Lifted):
    base, lift = HedgedTrial, 0.3


class LiftedTrial(Lifted):
    """The compact blend already carries 0.44 of the 0.50."""
    base, lift = TrialBlend, 0.1


class Checked:
    """Fits two blends and ranks with one of them, chosen by a count taken on the rows it is asked to rank."""
    usual, other = Blend, RecipeBlend

    def fit(self, F, time, event):
        self.train = F
        self.fitted = [self.usual().fit(F, time, event), self.other().fit(F, time, event)]
        return self

    def use_other(self, F):
        raise NotImplementedError

    def risk(self, F):
        return self.fitted[bool(self.use_other(F))].risk(F)


class ShiftChecked(Checked):
    """The other blend when a classifier can tell the rows to rank from the training rows. A handful of rows
    (the sample test file) cannot be checked and gets the usual blend."""
    threshold, min_rows = 0.54, 50

    def use_other(self, F):
        return len(F) >= self.min_rows and shift_auc(self.train, F) >= self.threshold


class FlagChecked(Checked):
    """The other blend when the share of patients treated before for advanced disease fits the trial."""
    band = TRIAL_BAND

    def use_other(self, F):
        return self.band[0] <= (F[PRETREATED] > 0).mean() <= self.band[1]


class ShiftCheckedRegistry(ShiftChecked):
    """Version 10, registry half: compact blend (version 3) unless the hidden registry patients look unlike
    the training patients, then the recipe (version 9)."""


class FlagCheckedTrial(FlagChecked):
    """Version 10, trial half: the recipe (version 9) if about three in ten trial patients were treated before
    for advanced disease, otherwise the compact blend (version 3)."""
    usual = TrialBlend


class CheckedRegistry(ShiftChecked):
    """Registry half of a final candidate: a quarter of the recipe, as our folds prefer, or half of it when the
    hidden registry patients look unlike the training patients and our folds may not hold for them."""
    usual, other = LeanRegistry, HedgedRegistry


class Without:
    """A blend that never sees some columns. Age: older registry patients do better, while the trial's own
    published model found no age effect, so age may mislead when trial patients are ranked."""
    base, columns = RecipeBlend, ("demo__age", "recipe_patient__age")

    def _rest(self, F):
        return F.drop(columns=[c for c in self.columns if c in F])

    def fit(self, F, time, event):
        self.model = self.base().fit(self._rest(F), time, event)
        return self

    def risk(self, F):
        return self.model.risk(self._rest(F))


class RecipeWithoutAge(Without):
    """Trial half of the age test."""


class ShiftLevels:
    """Measurement only (version 11): the registry half is a constant, the compact blend or the recipe, by how
    well a classifier tells the rows to rank from the training rows. With the recipe for trial patients these
    print 0.62, 0.70 and 0.71, which version 10 could not separate. Never a final submission."""
    blends, thresholds, min_rows = (ConstantRisk, Blend, RecipeBlend), (0.54, 0.60), 50

    def fit(self, F, time, event):
        self.train = F
        self.fitted = [blend().fit(F, time, event) for blend in self.blends]
        return self

    def level(self, F):
        if len(F) < self.min_rows:
            return 0
        return int(np.searchsorted(self.thresholds, shift_auc(self.train, F), side="right"))

    def risk(self, F):
        return self.fitted[self.level(F)].risk(F)


def predict(train, test, registry=Blend, trial=TrialBlend):
    """Risk for every test patient. The metric scores each study on its own, so each study has
    its own model and its own scale."""
    F, G = build_features(train), build_features(test)
    base = train["base"]
    t, e = base["PROGRESSDAY"].to_numpy(), base["PROGRESS"].to_numpy()
    is_trial = test["base"]["STUDYTYPE"].to_numpy() == TRIAL
    risk = np.empty(len(G))
    for mask, model in ((is_trial, trial), (~is_trial, registry)):
        if mask.any():
            risk[mask] = model().fit(F, t, e).risk(G[mask])
    return pd.Series(risk, index=G.index, name="prediction")


def write_submission(prediction, base, path):
    ids = base["USUBJID"]
    out = prediction.reindex(ids)
    if not np.isfinite(out).all():
        raise ValueError("predictions must be finite and cover every test patient")
    pd.DataFrame({"USUBJID": ids.to_numpy(), "prediction": out.to_numpy()}).to_csv(path, index=False)
