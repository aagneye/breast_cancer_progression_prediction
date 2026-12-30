import numpy as np
import pytest
from lifelines.utils import concordance_index

from pfs99.metric import c_index, stratified_score


def _random_case(seed, n=150):
    rng = np.random.default_rng(seed)
    # coarse grids force ties in time and in risk, which is where metrics go wrong
    return rng.integers(100, 140, n), rng.integers(0, 2, n), rng.integers(0, 12, n) / 10.0


@pytest.mark.parametrize("seed", range(8))
def test_c_index_matches_lifelines_with_ties(seed):
    t, e, r = _random_case(seed)
    assert c_index(t, e, r) == pytest.approx(concordance_index(t, -r, e), abs=1e-12)


def test_same_day_event_ranks_before_censoring():
    assert c_index([200, 200], [1, 0], [2.0, 1.0]) == 1.0


def test_constant_prediction_scores_one_half():
    t, e, _ = _random_case(1)
    assert c_index(t, e, np.zeros(len(t))) == 0.5


def test_stratified_score_ignores_shift_between_studies():
    t, e, r = _random_case(3)
    s = np.where(np.arange(len(t)) % 3 == 0, 1, 2)
    base = stratified_score(t, e, r, s)
    assert stratified_score(t, e, r + 100 * (s == 1), s) == pytest.approx(base, abs=1e-12)
    parts = [c_index(t[s == k], e[s == k], r[s == k]) for k in (1, 2)]
    assert base == pytest.approx(np.mean(parts), abs=1e-12)


def test_no_permissible_pairs_is_an_error():
    with pytest.raises(ValueError, match="permissible"):
        c_index([100, 200], [0, 0], [1.0, 2.0])
