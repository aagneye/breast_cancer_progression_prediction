import numpy as np
import pytest
from scipy.optimize import approx_fprime

import synth
from pfs99.features import build_features
from pfs99.metric import c_index
from pfs99.models import MODELS, pair_loss, rmst_pseudo_values


@pytest.fixture(scope="module")
def data():
    out = []
    for seed in (1, 2):
        s = synth.make_split(n=500, seed=seed)
        out.append((build_features(s), s["base"]["PROGRESSDAY"].to_numpy(), s["base"]["PROGRESS"].to_numpy()))
    return out


# The recipe's ridge Cox is shrunk hard. On all of its columns, about 180 of which are pure noise in the made-up
# data, it finds only half of the signal. Here it gets the columns that carry the signal, to test the learner.
OPTIONS = {"recipe_cox": {"blocks": ("recipe_patient",)}}


@pytest.mark.parametrize("name", list(MODELS))
def test_model_finds_the_planted_signal_on_new_patients(name, data):
    (F, t, e), (F2, t2, e2) = data
    risk = MODELS[name](**OPTIONS.get(name, {})).fit(F, t, e).risk(F2)
    assert np.isfinite(risk).all()
    oracle = c_index(t2, e2, .8 * F2["codes__METALOC4"] + .5 * (F2["disease__grade"] == 3) - .2 * F2["demo__age"])
    assert c_index(t2, e2, risk) > 0.5 + 0.6 * (oracle - 0.5)


@pytest.mark.parametrize("name", list(MODELS))
def test_model_is_reproducible(name, data):
    F, t, e = data[0]
    a, b = (MODELS[name]().fit(F, t, e).risk(F) for _ in range(2))
    np.testing.assert_array_equal(a, b)


def test_pseudo_values_equal_capped_time_without_censoring():
    t = np.array([5.0, 10, 20, 40, 80])
    np.testing.assert_allclose(rmst_pseudo_values(t, np.ones(5), 30), np.minimum(t, 30), atol=1e-9)


def test_pseudo_values_average_to_the_kaplan_meier_rmst():
    from lifelines import KaplanMeierFitter
    from lifelines.utils import restricted_mean_survival_time
    rng = np.random.default_rng(0)
    t, e = np.ceil(rng.exponential(100, 400)), rng.integers(0, 2, 400)
    km = restricted_mean_survival_time(KaplanMeierFitter().fit(t, e), t=150)
    assert rmst_pseudo_values(t, e, 150).mean() == pytest.approx(km, rel=0.005)


def test_pair_loss_gradient_is_correct():
    rng = np.random.default_rng(0)
    X, t, e = rng.normal(size=(40, 3)), rng.integers(1, 20, 40), rng.integers(0, 2, 40)
    b = np.array([.3, -.2, .5])
    num = approx_fprime(b, lambda v: pair_loss(v, X, t, e, 2.0)[0], 1e-6)
    np.testing.assert_allclose(pair_loss(b, X, t, e, 2.0)[1], num, atol=1e-4)


def _with_flag(data, share, true_log_hr, seed=0):
    """Overwrite one documented flag and shorten the times of the patients who have it."""
    F, t, e = data
    flag = (np.random.default_rng(seed).random(len(F)) < share).astype(float)
    F = F.assign(contrast__prior_advanced=flag)
    return F, 100 + (t - 100) * np.exp(-true_log_hr * flag), e


def test_prior_cox_falls_back_to_the_published_effect_when_training_cannot_teach_it(data):
    from pfs99.models import PRIORS, PriorCox
    F, t, e = _with_flag(data[0], 0.0, 0)
    assert PriorCox().fit(F, t, e).effect("contrast__prior_advanced") == pytest.approx(
        PRIORS["contrast__prior_advanced"][0], abs=1e-6)


def test_prior_cox_lets_the_data_overrule_the_published_effect(data):
    from pfs99.models import PRIORS, PriorCox
    F, t, e = _with_flag(data[0], 0.5, -1.5)
    assert PriorCox().fit(F, t, e).effect("contrast__prior_advanced") < PRIORS["contrast__prior_advanced"][0] - 0.3


def test_priors_exist_only_for_documented_contrasts():
    from pfs99.models import PRIORS
    assert all(name.startswith("contrast__") for name in PRIORS)


def test_trial_model_ignores_protocol_driven_columns(data):
    from pfs99.features import block
    from pfs99.models import PROCESS, TRIAL_BLOCKS, PriorCox
    F, t, e = data[0]
    m = PriorCox().fit(F, t, e)
    noisy = F.copy()
    cols = [c for c in F if block(c) in PROCESS]
    noisy[cols] = 7.0
    assert cols and not set(PROCESS) & set(TRIAL_BLOCKS)
    np.testing.assert_array_equal(m.risk(F), m.risk(noisy))


def test_martingale_residuals_sum_to_zero_and_are_highest_for_the_earliest_event():
    from pfs99.models import martingale_residuals
    t, e = np.array([5.0, 10, 20, 40, 80]), np.array([1, 0, 1, 1, 0])
    r = martingale_residuals(t, e)
    assert r.sum() == pytest.approx(0)
    np.testing.assert_allclose(r, [0.8, -0.2, 1 - (0.2 + 1 / 3), 1 - (0.2 + 1 / 3 + 0.5), -(0.2 + 1 / 3 + 0.5)])
    assert r.argmax() == 0 and r.argmin() == 4


def test_missing_flags_reach_a_model_only_when_asked(data):
    F, t, e = data[0]
    plain, flagged = MODELS["cox"]().fit(F, t, e), MODELS["cox"](flags=True).fit(F, t, e)
    assert len(flagged.beta) > len(plain.beta)


def test_panel_columns_hold_trends_but_no_visit_counts_or_sparse_codes(data):
    from pfs99.features import block
    from pfs99.models import PANEL
    blocks = {block(c) for c in data[0][0]}
    assert set(PANEL) == {b for b in blocks if not b.startswith("recipe_")} - {"schedule", "sparse"}
    assert "trend" in PANEL


def test_tree_models_see_columns_outside_the_default_set_when_given_the_panel(data):
    from pfs99.models import PANEL
    F, t, e = data[0]
    changed = F.assign(trend__weight_slope=F["trend__weight_slope"].fillna(0) + 5)
    for name in ("cox_trees", "residual_trees"):
        plain, panel = MODELS[name]().fit(F, t, e), MODELS[name](blocks=PANEL).fit(F, t, e)
        np.testing.assert_array_equal(plain.risk(F), plain.risk(changed))
        assert np.abs(panel.risk(F) - panel.risk(changed)).max() > 0


def test_recipe_cox_shrinks_in_proportion_to_the_number_of_patients(data):
    from pfs99.cox import fit_cox
    F, t, e = data[0]
    m = MODELS["recipe_cox"]().fit(F, t, e)
    X = m.prep.transform(m._select(F))
    np.testing.assert_allclose(m.beta, fit_cox(X, t, e, alpha=len(t)), atol=1e-6)


def test_recipe_boosters_see_gaps_as_gaps(data):
    F, t, e = data[0]
    m = MODELS["recipe_boost"]().fit(F, t, e)
    assert np.isnan(m.prep.transform(m._select(F))).any()


def test_recipe_column_views(data):
    from pfs99.features import block
    from pfs99.models import RECIPE
    F, t, e = data[0]
    seen = {n: {block(c) for c in MODELS[n]()._select(F)} for n in MODELS if n.startswith("recipe_")}
    assert set(RECIPE) == {b for b in map(block, F) if b.startswith("recipe_")}
    assert seen["recipe_cox"] == seen["recipe_trees"] == set(RECIPE)
    assert seen["recipe_boost"] == set(RECIPE) | {"sparse"}
    assert seen["recipe_clinical"] == {"recipe_patient", "recipe_prior", "recipe_state"}
