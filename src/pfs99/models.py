"""Four deliberately different rankers. Each has fit(F, time, event) and risk(F), where a
higher risk means earlier progression."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge

from .cox import fit_cox
from .features import block
from .prep import Prep, RawColumns
from .schema import LANDMARK

# Visit counts, ECG and masked detail counts are left out: they describe the protocol, add
# nothing in published ablations, or are too sparse to learn from 606 events.
CORE = ("demo", "disease", "codes", "partner", "action", "burden", "ecog",
        "prior_med", "prior_rad", "prior_sur")
# Driven by how a study records things, so they never reach the model that ranks trial patients.
PROCESS = ("schedule", "burden", "action", "sparse")
TRIAL_BLOCKS = ("demo", "disease", "codes", "partner", "ecog", "prior_med", "prior_rad", "prior_sur")
# Every group of columns except visit counts, about 340 columns. Worse than CORE in our own folds.
WIDE = CORE + ("sparse", "vitals", "ecg", "qol")
# Every group except visit counts and sparse masked codes, with trends over the 99 days. Meant for the
# trial half: another team measured that rankers on such columns order the public trial patients better
# than a compact model, although they lose in registry folds (Kaggle notebook "The Trial Half, Measured").
PANEL = ("demo", "disease", "codes", "partner", "action", "burden", "ecog", "vitals", "ecg", "qol",
         "prior_med", "prior_rad", "prior_sur", "contrast", "trend")
# The columns of the public "wide clinical panel", rebuilt by features._recipe.
RECIPE = ("recipe_patient", "recipe_counts", "recipe_vitals", "recipe_ecg", "recipe_state", "recipe_prior")

# Published log hazard ratios for progression (mean, standard deviation). Documented columns only.
# Sources for each value: research/literature/02_priors.json and 02_prognostic_factors.md.
PRIORS = {
    "contrast__prior_advanced": (0.55, 0.13),
    "contrast__early_relapse": (0.45, 0.18),
    "contrast__ecog_1_plus": (0.40, 0.14),
    "contrast__grade3": (0.25, 0.07),
}


class _Model:
    def __init__(self, blocks=CORE, seed=0, flags=False):
        self.blocks, self.seed, self.flags = blocks, seed, flags

    def _select(self, F):
        return F[[c for c in F if block(c) in self.blocks]]

    def _new_prep(self):
        return Prep(flags=self.flags)

    def fit(self, F, time, event):
        X = self._select(F)
        self.prep = self._new_prep().fit(X)
        self._fit(self.prep.transform(X), np.asarray(time, float), np.asarray(event, int))
        return self

    def risk(self, F):
        return self._risk(self.prep.transform(self._select(F)))


class RidgeCox(_Model):
    def __init__(self, alpha=100.0, **k):
        super().__init__(**k)
        self.alpha = alpha

    def _fit(self, X, t, e):
        self.beta = fit_cox(X, t, e, alpha=self.alpha)

    def _risk(self, X):
        return X @ self.beta


class PriorCox(_Model):
    """Ridge Cox whose documented contrasts start from published effects instead of zero. The
    penalty is 1 / sd^2, so training data can overrule a prior. A factor the registry never
    shows keeps its published value."""

    def __init__(self, alpha=100.0, blocks=TRIAL_BLOCKS, **k):
        super().__init__(blocks=blocks, **k)
        self.alpha = alpha

    def _join(self, F):
        return np.hstack([self.prep.transform(self._select(F)), F[list(PRIORS)].to_numpy(float)])

    def fit(self, F, time, event):
        self.prep = Prep().fit(self._select(F))
        k = len(self.prep.columns)
        mean, sd = np.array(list(PRIORS.values())).T
        self.beta = fit_cox(self._join(F), time, event,
                            alpha=np.concatenate([np.full(k, self.alpha), 1 / sd**2]),
                            prior=np.concatenate([np.zeros(k), mean]))
        return self

    def risk(self, F):
        return self._join(F) @ self.beta

    def effect(self, contrast):
        """Fitted log hazard ratio of one contrast."""
        return float(self.beta[len(self.prep.columns) + list(PRIORS).index(contrast)])


def pair_loss(beta, X, time, event, alpha):
    """Logistic loss over the exact pairs the metric counts, scaled to the number of patients."""
    ev = np.asarray(event) == 1
    t = np.asarray(time)
    pairs = (t[ev][:, None] < t[None, :]) | ((t[ev][:, None] == t[None, :]) & ~ev[None, :])
    r = X @ beta
    gap = r[ev][:, None] - r[None, :]
    scale = len(t) / pairs.sum()
    loss = scale * (np.logaddexp(0, -gap) * pairs).sum() + 0.5 * alpha * beta @ beta
    pull = expit(-gap) * pairs
    grad_r = -pull.sum(axis=0) * -1.0
    grad_r[ev] -= pull.sum(axis=1)
    return loss, scale * (X.T @ grad_r) + alpha * beta


class PairRanker(_Model):
    """Pairwise logistic ranking on a degree-2 polynomial kernel."""

    def __init__(self, alpha=3.0, components=150, **k):
        super().__init__(**k)
        self.alpha, self.components = alpha, components

    def _kernel(self, A, B):
        return (1 + A @ B.T / B.shape[1]) ** 2 - 1

    def _fit(self, X, t, e):
        self.X = X
        lam, U = np.linalg.eigh(self._kernel(X, X))
        keep = np.argsort(lam)[::-1][: self.components]
        keep = keep[lam[keep] > 1e-8 * lam.max()]
        self.project = U[:, keep] / np.sqrt(lam[keep])
        Z = self._kernel(X, X) @ self.project
        res = minimize(pair_loss, np.zeros(Z.shape[1]), args=(Z, t, e, self.alpha), jac=True,
                       method="L-BFGS-B", options={"maxiter": 200})
        self.beta = res.x

    def _risk(self, X):
        return self._kernel(X, self.X) @ self.project @ self.beta


def rmst_pseudo_values(time, event, horizon):
    """Jackknife pseudo-values of the mean progression-free time up to the horizon. They turn a
    censored outcome into an ordinary regression target."""
    t, e = np.asarray(time, float), np.asarray(event).astype(bool)
    n = len(t)
    u = np.unique(t[e & (t < horizon)])
    width = np.diff(np.concatenate([[0.0], u, [horizon]]))
    at_risk, died = t[:, None] >= u, (t[:, None] == u) & e[:, None]
    Y, D = at_risk.sum(0), died.sum(0)

    def rmst(d, y):
        surv = np.cumprod(1 - d / np.maximum(y, 1), axis=-1)
        return width[0] + surv @ width[1:]

    return n * rmst(D, Y) - (n - 1) * rmst(D - died, Y - at_risk)


class RmstModel(_Model):
    horizons = (365, 730, 1095)

    def _fit(self, X, t, e):
        Y = np.column_stack([rmst_pseudo_values(t - LANDMARK, e, h) for h in self.horizons])
        Y = (Y - Y.mean(0)) / Y.std(0)
        self.parts = [
            Ridge(alpha=300.0).fit(X, Y),
            ExtraTreesRegressor(300, min_samples_leaf=12, max_features=0.35, n_jobs=1,
                                random_state=self.seed).fit(X, Y),
        ]

    def _risk(self, X):
        preds = [p.predict(X).mean(axis=1) for p in self.parts]
        return -np.mean([p / (p.std() or 1.0) for p in preds], axis=0)


class BoostedAft(_Model):
    """Shallow boosted trees on log time, with censored patients as open intervals."""

    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X)
        d.set_float_info("label_lower_bound", t - LANDMARK)
        d.set_float_info("label_upper_bound", np.where(e == 1, t - LANDMARK, np.inf))
        params = {"objective": "survival:aft", "aft_loss_distribution": "normal",
                  "aft_loss_distribution_scale": 1.2, "max_depth": 2, "eta": 0.03,
                  "subsample": 0.7, "colsample_bynode": 0.35, "min_child_weight": 10,
                  "lambda": 5.0, "nthread": 2, "seed": self.seed, "tree_method": "hist"}
        self.booster = xgb.train(params, d, num_boost_round=300)

    def _risk(self, X):
        import xgboost as xgb
        return -np.log(self.booster.predict(xgb.DMatrix(X)))


class CoxTrees(_Model):
    """Shallow boosted trees with the Cox loss, which uses only the order of the progression times.
    Four boosters of different depth are averaged. The recipe follows the public notebook
    "Clinical Cox + Domain Ranks" (kalidenaiarys); the code and the settings are ours."""
    depths = (1, 2, 2, 3)

    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X, label=np.where(e == 1, t, -t))    # a negative time marks a censored patient
        self.boosters = [
            xgb.train({"objective": "survival:cox", "max_depth": depth, "eta": 0.03, "subsample": 0.7,
                       "colsample_bynode": 0.35, "min_child_weight": 10, "lambda": 5.0, "nthread": 2,
                       "seed": self.seed + i, "tree_method": "hist"}, d, num_boost_round=300)
            for i, depth in enumerate(self.depths)]

    def _risk(self, X):
        import xgboost as xgb
        d = xgb.DMatrix(X)
        margins = [b.predict(d, output_margin=True) for b in self.boosters]
        return np.mean([m / (m.std() or 1.0) for m in margins], axis=0)


def martingale_residuals(time, event):
    """Events seen minus events expected for each patient's follow-up time (Nelson-Aalen estimate). High for
    a patient who progressed early, low for one followed long without progression. An ordinary regression
    target for any learner."""
    t, e = np.asarray(time, float), np.asarray(event, float)
    u, where = np.unique(t, return_inverse=True)
    at_risk = len(t) - np.searchsorted(np.sort(t), u, side="left")
    return e - np.cumsum(np.bincount(where, weights=e) / at_risk)[where]


class ResidualTrees(_Model):
    """Extra trees that predict martingale residuals."""

    def _fit(self, X, t, e):
        self.trees = ExtraTreesRegressor(300, min_samples_leaf=12, max_features=0.35, n_jobs=1,
                                         random_state=self.seed).fit(X, martingale_residuals(t, e))

    def _risk(self, X):
        return self.trees.predict(X)


# A closer copy of the public "wide clinical panel" (kalidenaiarys, on the feature builder of prvsiyan). The
# code is ours; ridge strength, tree sizes and column views follow the description of the public recipe.
class RecipeCox(_Model):
    """Ridge Cox whose penalty grows with the number of patients, about ten times ours at this size."""

    def __init__(self, blocks=RECIPE, **k):
        super().__init__(blocks=blocks, **k)

    def _new_prep(self):
        return Prep(min_count=10, clip=np.inf, flags=True, trim=0.01)

    def _fit(self, X, t, e):
        self.beta = fit_cox(X, t, e, alpha=float(len(t)))

    def _risk(self, X):
        return X @ self.beta


class RecipeTrees(_Model):
    """Two sets of extra trees on martingale residuals, averaged as ranks."""

    def __init__(self, blocks=RECIPE, **k):
        super().__init__(blocks=blocks, **k)

    def _new_prep(self):
        return Prep(min_count=10, clip=np.inf, flags=True)

    def _fit(self, X, t, e):
        y = martingale_residuals(t, e)
        self.trees = [ExtraTreesRegressor(n, min_samples_leaf=leaf, max_features=share, n_jobs=1,
                                          random_state=self.seed + i).fit(X, y)
                      for i, (n, leaf, share) in enumerate(((500, 20, 0.3), (450, 12, 0.18)))]

    def _risk(self, X):
        return np.mean([rankdata(m.predict(X)) for m in self.trees], axis=0)


class RecipeBoost(_Model):
    """Cox-loss boosted trees that see gaps as gaps. Several boosters are averaged as ranks."""
    # depth, rounds, minimum child weight, lambda
    settings = ((2, 400, 5, 5.0), (2, 340, 8, 8.0), (2, 400, 8, 8.0), (3, 245, 8, 8.0), (1, 540, 8, 8.0))

    def __init__(self, blocks=(*RECIPE, "sparse"), **k):
        super().__init__(blocks=blocks, **k)

    def _new_prep(self):
        return RawColumns()

    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X, label=np.where(e == 1, t, -t))
        self.boosters = [
            xgb.train({"objective": "survival:cox", "max_depth": depth, "eta": 0.02, "subsample": 0.8,
                       "colsample_bynode": 0.5, "min_child_weight": child, "lambda": lam, "nthread": 2,
                       "seed": self.seed + i, "tree_method": "hist"}, d, num_boost_round=rounds)
            for i, (depth, rounds, child, lam) in enumerate(self.settings)]

    def _risk(self, X):
        import xgboost as xgb
        d = xgb.DMatrix(X)
        return np.mean([rankdata(b.predict(d, output_margin=True)) for b in self.boosters], axis=0)


class RecipeClinical(RecipeBoost):
    """One booster on history, activity level and questionnaires only."""
    settings = ((2, 300, 5, 5.0),)

    def __init__(self, blocks=("recipe_patient", "recipe_prior", "recipe_state"), **k):
        super().__init__(blocks=blocks, **k)


MODELS = {"cox": RidgeCox, "pairs": PairRanker, "rmst": RmstModel, "aft": BoostedAft,
          "prior_cox": PriorCox, "cox_trees": CoxTrees, "residual_trees": ResidualTrees,
          "recipe_cox": RecipeCox, "recipe_boost": RecipeBoost, "recipe_trees": RecipeTrees,
          "recipe_clinical": RecipeClinical}
