import numpy as np
import pytest
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv

from pfs99.cox import fit_cox


def _data(n=300, p=6, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p))
    beta = np.linspace(-.6, .6, p)
    t = rng.exponential(np.exp(-X @ beta)) * 100
    c = rng.exponential(150, n)
    return X, np.ceil(np.minimum(t, c)), (t <= c).astype(int)


@pytest.mark.parametrize("alpha", [0.5, 20.0])
def test_ridge_cox_matches_sksurv(alpha):
    X, t, e = _data()
    ref = CoxPHSurvivalAnalysis(alpha=alpha, ties="breslow", tol=1e-12).fit(X, Surv.from_arrays(e == 1, t))
    np.testing.assert_allclose(fit_cox(X, t, e, alpha=alpha), ref.coef_, atol=1e-5)


def test_strong_penalty_shrinks_to_the_prior():
    X, t, e = _data()
    prior = np.array([.1, -.2, .3, 0, .5, -.4])
    np.testing.assert_allclose(fit_cox(X, t, e, alpha=1e8, prior=prior), prior, atol=1e-4)


def test_integer_weights_equal_duplicated_rows():
    X, t, e = _data(n=120)
    w = np.where(np.arange(120) % 2 == 0, 2, 1)
    dup = np.repeat(np.arange(120), w)
    np.testing.assert_allclose(
        fit_cox(X, t, e, alpha=5.0, weight=w), fit_cox(X[dup], t[dup], e[dup], alpha=5.0), atol=1e-6)


def test_per_feature_penalty_can_silence_one_feature():
    X, t, e = _data()
    b = fit_cox(X, t, e, alpha=np.array([1, 1, 1, 1, 1, 1e9]))
    assert abs(b[5]) < 1e-5 < abs(b[0])
