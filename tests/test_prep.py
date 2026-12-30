import numpy as np
import pandas as pd

from pfs99.prep import Prep


def _frame(**k):
    return pd.DataFrame(k, dtype=float)


def test_uses_training_statistics_only():
    p = Prep(min_count=1).fit(_frame(a=[0, 2, 4, np.nan]))
    out = p.transform(_frame(a=[2, np.nan, 100]))
    assert out[0, 0] == 0  # training median
    assert out[1, 0] == 0  # missing goes to the training median
    assert out[2, 0] == p.clip  # wild test values are capped


def test_column_constant_in_training_is_dropped_even_if_it_varies_in_test():
    p = Prep(min_count=1).fit(_frame(a=[0, 1, 2], trial_only=[0, 0, 0]))
    assert p.columns == ["a"]
    assert p.transform(_frame(a=[1, 1], trial_only=[0, 1])).shape == (2, 1)


def test_rare_columns_are_dropped():
    p = Prep(min_count=3).fit(_frame(common=[0, 1] * 5, rare=[1] + [0] * 9))
    assert p.columns == ["common"]


def test_column_missing_from_new_data_is_treated_as_missing():
    p = Prep(min_count=1).fit(_frame(a=[0, 1, 2], b=[0, 1, 5]))
    assert (p.transform(_frame(a=[1.0]))[:, 1] == 0).all()


def test_missing_flags_are_added_on_request_for_columns_with_many_gaps():
    rng = np.random.default_rng(0)
    frame = pd.DataFrame({"full": rng.normal(size=200), "gappy": rng.normal(size=200), "few_gaps": rng.normal(size=200)})
    frame.loc[:59, "gappy"] = np.nan
    frame.loc[:3, "few_gaps"] = np.nan
    plain = Prep().fit(frame).transform(frame)
    flagged = Prep(flags=True).fit(frame).transform(frame)
    assert plain.shape[1] == 3 and flagged.shape[1] == 4
    np.testing.assert_array_equal(flagged[:, :3], plain)
    assert flagged[:60, 3].min() > flagged[60:, 3].max()


def test_missing_flag_of_new_patients_uses_training_statistics():
    rng = np.random.default_rng(1)
    train = pd.DataFrame({"gappy": rng.normal(size=200)})
    train.loc[:59, "gappy"] = np.nan
    prep = Prep(flags=True).fit(train)
    complete = pd.DataFrame({"gappy": rng.normal(size=20)})
    present = prep.transform(train)[60:, 1]
    np.testing.assert_allclose(prep.transform(complete)[:, 1], present[0])


def test_trim_cuts_a_column_at_training_quantiles():
    train = pd.DataFrame({"a": np.arange(1001.0)})
    prep = Prep(trim=0.01).fit(train)
    low, high, beyond = prep.transform(pd.DataFrame({"a": [10.0, 990.0, 1e9]}))[:, 0]
    assert beyond == high and prep.transform(pd.DataFrame({"a": [-1e9]}))[0, 0] == low


def test_raw_columns_keep_gaps_and_use_the_training_columns():
    from pfs99.prep import RawColumns
    train = pd.DataFrame({"a": np.arange(50.0), "constant": 1.0, "rare": [1.0] * 5 + [0.0] * 45})
    raw = RawColumns().fit(train)
    assert raw.columns == ["a"]
    out = raw.transform(pd.DataFrame({"a": [np.nan, 3.0], "constant": [5.0, 6.0]}))
    assert np.isnan(out[0, 0]) and out[1, 0] == 3 and out.shape == (2, 1)
