import numpy as np
import pandas as pd
import pytest

import synth
from pfs99 import schema
from pfs99.features import build_features


@pytest.fixture
def split():
    s = synth.make_split(n=3, seed=1)
    s["ids"] = list(s["base"]["USUBJID"])
    return s


def _features(split, table=None, rows=None, **base):
    s = {k: v for k, v in split.items() if k != "ids"}
    s["base"] = s["base"].assign(**base)
    if table:
        s[table] = pd.DataFrame(rows, columns=["USUBJID", *schema.TABLES[table]])
    return build_features(s)


def test_one_row_per_patient_in_base_order(split):
    f = _features(split)
    assert list(f.index) == split["ids"]
    assert not f.columns.duplicated().any()


def test_targets_and_study_type_never_become_features(split):
    with_labels = _features(split)
    s = {k: v for k, v in split.items() if k != "ids"}
    s["base"] = s["base"].drop(columns=schema.TARGETS)
    pd.testing.assert_frame_equal(with_labels, build_features(s))
    assert not [c for c in with_labels if "PROGRESS" in c or "STUDY" in c]


def test_unknown_codes_become_missing(split):
    f = _features(split, HISTGRAD=[99, 3, 4])
    assert np.isnan(f["disease__grade"].iloc[0])
    assert list(f["disease__grade"].iloc[1:]) == [3, 3]


def test_ecog_last_change_and_worst_follow_the_calendar_not_row_order(split):
    a = split["ids"][0]
    f = _features(split, "ECOG", [(a, 80, 1), (a, -5, 0), (a, 30, 2)])
    row = f.loc[a]
    assert (row["ecog__last"], row["ecog__change"], row["ecog__worst"]) == (1, 1, 2)
    assert f["ecog__last"].iloc[1:].isna().all()


def test_change_needs_a_measurement_after_baseline(split):
    a = split["ids"][0]
    f = _features(split, "ECOG", [(a, -5, 1)])
    assert f.loc[a, "ecog__last"] == 1
    assert np.isnan(f.loc[a, "ecog__change"])


def test_records_after_the_landmark_are_ignored(split):
    a = split["ids"][0]
    f = _features(split, "ECOG", [(a, 50, 1), (a, 100, 4)])
    assert f.loc[a, "ecog__last"] == 1


def test_weight_change_is_a_percentage_of_baseline(split):
    a = split["ids"][0]
    f = _features(split, "VS", [(a, 0, 70, 80, 120, 80, 160), (a, 84, 70, 80, 120, 76, np.nan)])
    assert f.loc[a, "vitals__weight_pct"] == pytest.approx(-5.0)
    assert f.loc[a, "vitals__bmi"] == pytest.approx(76 / 1.6**2)


def test_prior_therapy_summary(split):
    a, b, c = split["ids"]
    f = _features(split, "PriorMED", [
        (a, 2, -2000, -1500, 1, 2, 2), (a, 5, -900, -730.5, 3, 4, 1), (b, 1, -400, np.nan, 3, np.nan, np.nan)])
    r = f.loc[a]
    assert (r["prior_med__n"], r["prior_med__adjuvant"], r["prior_med__advanced"]) == (2, 1, 1)
    assert r["prior_med__years_since"] == pytest.approx(2.0)
    assert r["prior_med__stopped_for_progression"] == 1
    assert f.loc[b, "prior_med__years_since"] == 0  # blank end day means still running at day 99
    assert f.loc[c, "prior_med__n"] == 0


def test_masked_families_are_handled_uniformly(split):
    f = _features(split)
    for family in (schema.METALOC, schema.RECSTATUS, *schema.COUNT_FAMILIES.values()):
        made = [c for c in f if c.split("__")[1] in family]
        assert sorted(c.split("__")[1] for c in made) == sorted(family)


def test_blank_coded_counts_are_zero(split):
    f = _features(split, SAECOUNT=0, **{c: np.nan for c in schema.COUNT_FAMILIES["SAECOUNT"]})
    assert (f[[c for c in f if "SAESOC_" in c]] == 0).all().all()


def test_empty_tables_do_not_crash(split):
    s = {k: v for k, v in split.items() if k != "ids"}
    for t in schema.TABLES:
        s[t] = s[t].iloc[:0]
    f = build_features(s)
    assert f["ecog__last"].isna().all() and (f["prior_med__n"] == 0).all()


def test_recency_is_high_for_recent_therapy_and_zero_without_any(split):
    a, b, c = split["ids"]
    f = _features(split, "PriorMED", [(a, 1, -900, -1095.75, 1, 1, 2), (b, 1, -900, -1, 1, 1, 2)])
    r = f["prior_med__recency"]
    assert r[a] == pytest.approx(0.5) and r[b] > 0.99 and r[c] == 0


def test_surgery_without_systemic_therapy_is_flagged(split):
    a, b, c = split["ids"]
    split["PriorMED"] = pd.DataFrame([(a, 1, -900, -500, 1, 1, 2)], columns=["USUBJID", *schema.TABLES["PriorMED"]])
    f = _features(split, "PriorSUR", [(a, -1000, 0), (b, -1000, 0)])
    assert list(f["prior_sur__no_systemic"]) == [0, 1, 0]


def test_documented_contrasts(split):
    a, b, c = split["ids"]
    split["ECOG"] = pd.DataFrame([(a, 1, 0), (b, 1, 2)], columns=["USUBJID", *schema.TABLES["ECOG"]])
    f = _features(split, "PriorMED", [
        (a, 1, -900, -200, 1, 1, 2),    # adjuvant therapy ended 200 days before baseline
        (b, 1, -900, -800, 1, 1, 2),    # adjuvant therapy ended long ago
        (c, 1, -900, -200, 3, 1, 2)],   # recent, but for advanced disease
        HISTGRAD=[3, 2, 99])
    assert list(f["contrast__early_relapse"]) == [1, 0, 0]
    assert list(f["contrast__prior_advanced"]) == [0, 0, 1]
    assert list(f["contrast__grade3"]) == [1, 0, 0]
    assert list(f["contrast__ecog_1_plus"]) == [0, 1, 0]


def test_trend_summarises_repeated_measurements_up_to_the_landmark(split):
    a = split["ids"][0]
    rows = [(a, 0, 70, 80, 120, 80, 160), (a, 30, 70, 80, 120, 77, 160), (a, 60, 70, 80, 120, 74, 160),
            (a, 120, 70, 80, 120, 50, 160)]
    f = _features(split, "VS", rows)
    row = f.loc[a]
    assert (row["trend__weight_min"], row["trend__weight_max"], row["trend__weight_mean"]) == (74, 80, 77)
    assert row["trend__weight_slope"] == pytest.approx(-3.0)           # per 30 days
    assert row["trend__weight_late_change"] == pytest.approx(-6.0)     # day 60 minus baseline
    assert row["trend__bmi_max"] == pytest.approx(80 / 1.6**2)
    assert f["trend__weight_mean"].iloc[1:].isna().all()


def test_trend_needs_two_days_for_a_slope_and_a_late_record_for_a_late_change(split):
    a, b = split["ids"][:2]
    f = _features(split, "ECOG", [(a, 10, 1), (b, 0, 0), (b, 40, 2)])
    assert np.isnan(f.loc[a, "trend__ecog_slope"]) and np.isnan(f.loc[a, "trend__ecog_late_change"])
    assert f.loc[b, "trend__ecog_slope"] == pytest.approx(1.5)         # 2 points in 40 days
    assert np.isnan(f.loc[b, "trend__ecog_late_change"])               # nothing from day 56 on


def test_trend_covers_vitals_ecog_ecg_and_questionnaires(split):
    names = {c.split("__")[1].rsplit("_", 1)[0].replace("_late", "") for c in _features(split) if c.startswith("trend__")}
    assert names == {"weight", "bmi", "heart_rate", "sbp", "dbp", "ecog", "qtcf",
                     "score1", "score2", "score3", "score4", "score5"}


def test_recipe_has_nine_summaries_per_measurement(split):
    a = split["ids"][0]
    rows = [(a, 0, 70, 80, 120, 80, 160), (a, 30, 70, 80, 120, 77, 160), (a, 60, 70, 80, 120, 74, 160),
            (a, 120, 70, 80, 120, 50, 160)]
    row = _features(split, "VS", rows).loc[a]
    got = {k: row[f"recipe_vitals__weight_{k}"] for k in
           ("first", "last", "min", "max", "mean", "slope", "base", "late", "late_change")}
    assert got == pytest.approx({"first": 80, "last": 74, "min": 74, "max": 80, "mean": 77, "slope": -3,
                                 "base": 80, "late": 74, "late_change": -6})
    assert row["recipe_vitals__weight_pct"] == pytest.approx(-7.5)
    assert row["recipe_vitals__bmi_first"] == pytest.approx(80 / 1.6**2)


def test_recipe_baseline_is_the_record_closest_to_day_zero_and_not_later_than_day_14(split):
    a, b, c = split["ids"]
    f = _features(split, "ECOG", [(a, -20, 2), (a, -3, 1), (a, 5, 0), (b, 10, 1), (b, 13, 0), (c, 20, 1), (c, 70, 2)])
    assert list(f["recipe_state__ecog_base"].iloc[:2]) == [1, 1]
    assert np.isnan(f.loc[c, "recipe_state__ecog_base"]) and np.isnan(f.loc[c, "recipe_state__ecog_late_change"])
    assert f.loc[c, "recipe_state__ecog_late"] == 2
    assert list(f["recipe_state__ecog_worse"]) == [0, 0, 1]


def test_recipe_counts_and_dates_of_earlier_drugs(split):
    a, b = split["ids"][:2]
    f = _features(split, "PriorMED", [(a, 2, -900, -600, 1, 2, 1), (a, 2, -400, np.nan, 3, 4, 1)])
    row = f.loc[a].filter(like="recipe_prior__med_").rename(lambda c: c.replace("recipe_prior__med_", ""))
    expected = {"n": 2, "classes": 1, "class_2": 2, "class_1": 0, "set_1": 1, "set_2": 0, "set_3": 1, "progression": 2,
                "pd": 1, "best_response": 2, "last_end": 600, "first_start": 900, "last_start": 400, "ongoing": 1,
                "recent_advanced": 1}
    assert {k: row[k] for k in expected} == expected
    assert f.loc[b, "recipe_prior__med_n"] == 0 and np.isnan(f.loc[b, "recipe_prior__med_last_end"])


def test_recipe_counts_and_dates_of_radiotherapy_and_surgery(split):
    a = split["ids"][0]
    f = _features(split, "PriorRAD", [(a, -500, -460, 1, 2), (a, -90, -60, 3, 2)])
    assert [f.loc[a, f"recipe_prior__rad_{k}"] for k in ("n", "loc_2", "set_1", "set_3", "last_end", "first_start")] == [2, 2, 1, 1, 60, 500]
    f = _features(split, "PriorSUR", [(a, -800, 1), (a, -300, 99)])
    assert [f.loc[a, f"recipe_prior__sur_{k}"] for k in ("n", "last", "first", "residual", "residual_unknown")] == [2, 300, 800, 1, 1]
    assert f.loc[a, "recipe_patient__history_days"] >= 800


def test_recipe_leaves_every_other_column_unchanged_and_survives_empty_tables(split):
    f = _features(split)
    for table in schema.TABLES:
        g = _features(split, table, [])
        assert list(g.columns) == list(f.columns)
