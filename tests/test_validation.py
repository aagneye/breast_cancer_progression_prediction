import numpy as np
import pandas as pd
import pytest

import synth
from pfs99.features import build_features
from pfs99.validation import (compare, cross_validate, followup_link, make_folds, shift_groups,
                              shift_test)


@pytest.fixture(scope="module")
def data():
    s = synth.make_split(n=300, seed=4)
    return build_features(s), s["base"]["PROGRESSDAY"].to_numpy(), s["base"]["PROGRESS"].to_numpy()


class Spy:
    """Records which patients each fit saw."""
    def fit(self, F, t, e):
        self.seen = set(F.index)
        return self

    def risk(self, F):
        assert not self.seen & set(F.index), "a held-out patient was used in training"
        return F["demo__age"].to_numpy()


def test_folds_cover_everyone_once_with_balanced_event_rates(data):
    _, t, e = data
    f = make_folds(t, e, n_splits=5, seed=0)
    assert sorted(np.unique(f)) == [0, 1, 2, 3, 4]
    rates = [e[f == k].mean() for k in range(5)]
    assert max(rates) - min(rates) < 0.05


def test_cross_validate_never_scores_a_training_patient(data):
    r = cross_validate(Spy, *data, seeds=(0, 1))
    assert r["fold_c"].shape == (2, 5)
    assert np.isfinite(r["oof"]).all() and r["oof"].shape == (2, 300)


def test_compare_is_zero_for_identical_results_and_signed_for_better(data):
    a = {"fold_c": np.array([[.60, .62], [.61, .63]])}
    b = {"fold_c": a["fold_c"] + 0.01}
    assert compare(a, a)["delta"] == 0
    out = compare(a, b)
    assert out["delta"] == pytest.approx(0.01) and out["wins"] == "4/4"


def test_corrected_error_is_wider_than_the_naive_one():
    rng = np.random.default_rng(0)
    a = {"fold_c": np.zeros((5, 5))}
    b = {"fold_c": rng.normal(0, .01, (5, 5))}
    naive = b["fold_c"].std(ddof=1) / 5
    assert compare(a, b)["se"] > 1.5 * naive


def test_shift_groups_use_documented_columns_only(data):
    F, *_ = data
    blind = F.copy()
    masked = [c for c in F if c.startswith(("codes__", "sparse__", "action__"))] + ["disease__n_sites"]
    blind[masked] = np.nan
    for name, mask in shift_groups(F).items():
        pd.testing.assert_series_equal(mask, shift_groups(blind)[name])


def test_shift_test_trains_outside_the_group(data):
    r = shift_test(Spy, *data, min_events=5)
    assert len(r) >= 3 and r["c"].between(0, 1).all()


def test_followup_link_pairs_each_patient_with_their_own_time():
    t = np.arange(100, 400)
    e = np.arange(300) % 2
    counts = pd.Series(t * 2.0)  # keeps counting with follow-up: a perfect leak
    link = followup_link(counts, t, e)
    assert link["censored"] == pytest.approx(1) and link["progressed"] == pytest.approx(1)


def test_scrambling_exposes_a_model_that_leans_on_protocol_columns(data):
    F, t, e = data
    leaky = F.assign(schedule__VS_visits=-t.astype(float))

    class Leaner:
        def fit(self, *a):
            return self

        def risk(self, G):
            return G["schedule__VS_visits"].to_numpy()

    r = shift_test(Leaner, leaky, t, e, min_events=5)
    assert (r["c"] > 0.99).all() and (r["c_scrambled"] < 0.7).all()


def _frame(n, seed):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(rng.normal(size=(n, 12)), columns=[f"c{i}" for i in range(12)])


def test_shift_auc_is_near_a_half_when_both_groups_come_from_one_population():
    from pfs99.validation import shift_auc
    X = _frame(900, 0)
    assert abs(shift_auc(X[:600], X[600:]) - 0.5) < 0.06


def test_shift_auc_is_high_when_one_column_is_shifted():
    from pfs99.validation import shift_auc
    X = _frame(900, 0)
    moved = X[600:].copy()
    moved["c3"] += 1.5
    assert shift_auc(X[:600], moved) > 0.75


def test_shift_auc_copes_with_gaps_and_columns_that_never_vary():
    from pfs99.validation import shift_auc
    X = _frame(600, 1)
    X.loc[X.index % 3 == 0, "c1"] = np.nan
    X["c2"] = 7.0
    X["empty"] = np.nan
    assert 0.3 < shift_auc(X[:400], X[400:]) < 0.7
