"""Honest comparison of models: repeated folds with paired differences, and shift tests that
train on one kind of patient and score another."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict

from .features import block
from .metric import c_index
from .models import PROCESS


def make_folds(time, event, n_splits=5, seed=0):
    t, e = np.asarray(time), np.asarray(event).astype(int)
    quartile = np.zeros(len(t), int)
    for k in (0, 1):
        quartile[e == k] = pd.qcut(pd.Series(t[e == k]).rank(method="first"), 4, labels=False)
    fold = np.empty(len(t), int)
    split = StratifiedKFold(n_splits, shuffle=True, random_state=seed).split(t, 4 * e + quartile)
    for i, (_, test) in enumerate(split):
        fold[test] = i
    return fold


def cross_validate(factory, F, time, event, seeds=(0, 1, 2, 3, 4), n_splits=5):
    """fold_c is seeds x folds; oof holds one out-of-fold risk per patient and seed."""
    t, e = np.asarray(time), np.asarray(event)
    fold_c = np.empty((len(seeds), n_splits))
    oof = np.empty((len(seeds), len(t)))
    for s, seed in enumerate(seeds):
        fold = make_folds(t, e, n_splits, seed)
        for k in range(n_splits):
            tr, te = fold != k, fold == k
            oof[s, te] = factory().fit(F[tr], t[tr], e[tr]).risk(F[te])
            fold_c[s, k] = c_index(t[te], e[te], oof[s, te])
    return {"fold_c": fold_c, "oof": oof}


def compare(a, b):
    """Paired gain of b over a. The error is corrected for overlapping training sets
    (Nadeau and Bengio 2003); the usual formula is far too optimistic here."""
    d = b["fold_c"] - a["fold_c"]
    k = d.shape[1]
    se = d.std(ddof=1) * np.sqrt(1 / d.size + 1 / (k - 1))
    return {"delta": float(d.mean()), "se": float(se), "wins": f"{(d > 0).sum()}/{d.size}"}


def followup_link(column, time, event):
    """Rank correlation of a column with follow-up time, separately for censored and progressed
    patients. An undated count that kept growing after day 99 shows up as a clear positive."""
    v, t, e = np.asarray(column, float), np.asarray(time), np.asarray(event)
    return {name: float(spearmanr(v[e == k], t[e == k]).statistic)
            for k, name in ((0, "censored"), (1, "progressed"))}


def shift_groups(F):
    """Kinds of patient to hold out as a whole. Documented columns only: masked codes are not
    used to define groups."""
    records = F[[c for c in F if c.startswith("schedule__")]]
    groups = {
        "de_novo": F["disease__denovo"] == 1,
        "recurrent": F["disease__denovo"] == 0,
        "age_70_plus": F["demo__age"] >= 4,
        "ecog_0": F["ecog__last"] == 0,
        "prior_drugs": F["prior_med__n"] > 0,
        "no_prior_drugs": F["prior_med__n"] == 0,
        "trial_like": (F["ecog__last"] <= 1) & (F["disease__metastatic"] == 1) & (records > 0).all(axis=1),
    }
    return {name: mask.rename(None) for name, mask in groups.items()}


def shift_test(factory, F, time, event, min_events=40):
    """Train outside each group, score inside it: as recorded, and again with protocol-driven
    columns shuffled between patients. A model that only wins unshuffled leans on registry habits."""
    t, e = np.asarray(time), np.asarray(event)
    rows = []
    for name, mask in shift_groups(F).items():
        m = mask.to_numpy(bool)
        if min(e[m].sum(), e[~m].sum()) < min_events:
            continue
        model, G = factory().fit(F[~m], t[~m], e[~m]), F[m]
        mixed = G.copy()
        process = [c for c in F if block(c) in PROCESS]
        order = np.random.default_rng(0).permutation(len(G))
        mixed[process] = G[process].to_numpy()[order]
        rows.append({"group": name, "n": int(m.sum()), "events": int(e[m].sum()),
                     "c": c_index(t[m], e[m], model.risk(G)),
                     "c_scrambled": c_index(t[m], e[m], model.risk(mixed))})
    return pd.DataFrame(rows, columns=["group", "n", "events", "c", "c_scrambled"])


def shift_auc(train_F, test_F, seed=0):
    """Can a classifier tell the rows to rank from the training rows by their columns alone? Cross-validated
    AUC: about 0.5 when both come from one population. On the training patients, random thirds gave 0.47 to
    0.52 and a two-fold shift in one visible characteristic gave 0.55 to 0.58
    (research/experiments/exp32.py)."""
    both = pd.concat([train_F, test_F.reindex(columns=train_F.columns)])
    X = both.fillna(train_F.median()).fillna(0).to_numpy(float)
    X = X[:, X.std(0) > 0]
    unseen = np.r_[np.zeros(len(train_F), int), np.ones(len(test_F), int)]
    trees = ExtraTreesClassifier(300, min_samples_leaf=5, max_features=0.2, n_jobs=4, random_state=seed)
    folds = StratifiedKFold(5, shuffle=True, random_state=seed)
    return roc_auc_score(unseen, cross_val_predict(trees, X, unseen, cv=folds, method="predict_proba")[:, 1])
