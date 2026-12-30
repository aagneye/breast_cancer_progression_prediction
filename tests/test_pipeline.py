import numpy as np
import pandas as pd
import pytest

import synth
from pfs99.pipeline import load_split, normal_scores, predict, write_submission


@pytest.fixture(scope="module")
def splits():
    return synth.make_split(n=300, seed=5), synth.make_split(n=60, seed=6, labels=False, trial_share=.4)


def test_prediction_for_every_test_patient(splits):
    train, test = splits
    p = predict(train, test)
    assert list(p.index) == list(test["base"]["USUBJID"])
    assert np.isfinite(p).all()


def test_each_study_is_ranked_on_its_own_scale():
    s = normal_scores(np.array([1, 2, 3, 100, 200, 300.0]), np.array([1, 1, 1, 2, 2, 2]))
    np.testing.assert_allclose(s[:3], s[3:])


def test_ties_stay_tied():
    s = normal_scores(np.array([1, 1, 2.0]), np.array([1, 1, 1]))
    assert s[0] == s[1] < s[2]


def test_works_on_the_six_patient_placeholder(splits):
    test = synth.make_split(n=6, seed=8, labels=False, trial_share=.5)
    assert np.isfinite(predict(splits[0], test)).all()


def test_works_when_a_test_table_is_empty(splits):
    train, test = splits
    test = {**test, "QS1": test["QS1"].iloc[:0], "PriorMED": test["PriorMED"].iloc[:0]}
    assert np.isfinite(predict(train, test)).all()


def test_round_trip_through_csv_files(tmp_path, splits):
    for name, split in zip(("train", "test"), splits):
        (tmp_path / name).mkdir()
        split["base"].to_csv(tmp_path / f"{name}.csv", index=False)
        for t in split:
            if t != "base":
                split[t].to_csv(tmp_path / name / f"{t}.csv", index=False)
    loaded = load_split(tmp_path, "test")
    assert set(loaded) == set(splits[1])
    out = tmp_path / "submission.csv"
    p = predict(load_split(tmp_path, "train"), loaded)
    write_submission(p, loaded["base"], out)
    sub = pd.read_csv(out)
    assert list(sub.columns) == ["USUBJID", "prediction"] and len(sub) == 60
    np.testing.assert_allclose(sub["prediction"], predict(*splits), atol=1e-6)


def test_submission_refuses_bad_values(tmp_path, splits):
    base = splits[1]["base"]
    bad = pd.Series(np.nan, index=base["USUBJID"])
    with pytest.raises(ValueError, match="finite"):
        write_submission(bad, base, tmp_path / "s.csv")



def test_registry_and_trial_patients_get_different_models(splits):
    from pfs99.pipeline import Blend
    train, test = splits
    both = predict(train, test)
    same = predict(train, test, trial=Blend)
    trial = test["base"]["STUDYTYPE"].to_numpy() == 1
    np.testing.assert_array_equal(both[~trial], same[~trial])
    assert np.abs(both[trial] - same[trial]).max() > 0.01


def test_trial_model_ignores_published_effects(splits, monkeypatch):
    from pfs99 import models
    from pfs99.pipeline import PriorTrialBlend
    train, test = splits
    trial = test["base"]["STUDYTYPE"].to_numpy() == 1
    main, prior = predict(train, test), predict(train, test, trial=PriorTrialBlend)
    np.testing.assert_array_equal(main[~trial], prior[~trial])
    assert np.abs(main[trial] - prior[trial]).max() > 0.01
    monkeypatch.setattr(models, "PRIORS", {k: (3.0, 0.01) for k in models.PRIORS})
    np.testing.assert_array_equal(predict(train, test), main)
    assert np.abs(predict(train, test, trial=PriorTrialBlend)[trial] - prior[trial]).max() > 0.01


def test_trial_model_uses_all_four_rankers_without_protocol_columns():
    from pfs99.models import TRIAL_BLOCKS
    from pfs99.pipeline import Blend, TrialBlend
    assert TrialBlend.weights == Blend.weights
    assert TrialBlend.options == {"blocks": TRIAL_BLOCKS}


def test_rmst_trees_blend_averages_only_those_two_for_trial_patients(splits):
    from pfs99.features import build_features
    from pfs99.models import MODELS, TRIAL_BLOCKS
    from pfs99.pipeline import RmstTreesTrialBlend
    train, test = splits
    trial = test["base"]["STUDYTYPE"].to_numpy() == 1
    got = predict(train, test, trial=RmstTreesTrialBlend)
    np.testing.assert_array_equal(got[~trial], predict(train, test)[~trial])
    F, G = build_features(train), build_features(test)[trial]
    t, e = train["base"]["PROGRESSDAY"].to_numpy(), train["base"]["PROGRESS"].to_numpy()
    two = [normal_scores(MODELS[m](blocks=TRIAL_BLOCKS).fit(F, t, e).risk(G), np.zeros(len(G)))
           for m in ("rmst", "aft")]
    np.testing.assert_allclose(got[trial], np.mean(two, axis=0))


def test_wide_blend_is_the_four_rankers_on_every_column_group_except_visit_counts(splits):
    from pfs99.features import build_features
    from pfs99.models import CORE, MODELS, WIDE
    from pfs99.pipeline import WideBlend
    assert set(WIDE) == set(CORE) | {"sparse", "vitals", "ecg", "qol"}
    train, test = splits
    trial = test["base"]["STUDYTYPE"].to_numpy() == 1
    got = predict(train, test, registry=WideBlend, trial=WideBlend)
    F, G = build_features(train), build_features(test)
    t, e = train["base"]["PROGRESSDAY"].to_numpy(), train["base"]["PROGRESS"].to_numpy()
    for study in (trial, ~trial):
        four = [normal_scores(MODELS[m](blocks=WIDE).fit(F, t, e).risk(G[study]), np.zeros(study.sum()))
                for m in ("cox", "pairs", "rmst", "aft")]
        np.testing.assert_allclose(got[study], np.mean(four, axis=0))


def test_wide_blend_reacts_to_a_questionnaire_column_that_the_default_blend_ignores(splits):
    from pfs99.features import block, build_features
    from pfs99.pipeline import Blend, WideBlend
    train, test = splits
    F, G = build_features(train), build_features(test)
    t, e = train["base"]["PROGRESSDAY"].to_numpy(), train["base"]["PROGRESS"].to_numpy()
    column = next(c for c in G if block(c) == "qol")
    changed = G.copy()
    changed[column] = np.where(np.arange(len(G)) % 2, F[column].max(), F[column].min())
    plain, wide = Blend().fit(F, t, e), WideBlend().fit(F, t, e)
    np.testing.assert_array_equal(plain.risk(G), plain.risk(changed))
    assert np.abs(wide.risk(G) - wide.risk(changed)).max() > 0.01


def test_constant_registry_model_ties_registry_patients_and_leaves_the_trial_ranking_alone(splits):
    from pfs99.pipeline import ConstantRisk
    train, test = splits
    trial = test["base"]["STUDYTYPE"].to_numpy() == 1
    probe, main = predict(train, test, registry=ConstantRisk), predict(train, test)
    assert probe[~trial].nunique() == 1
    np.testing.assert_array_equal(probe[trial], main[trial])


def _members(splits, names, **options):
    from pfs99.features import build_features
    from pfs99.models import MODELS
    train, test = splits
    trial = test["base"]["STUDYTYPE"].to_numpy() == 1
    F, G = build_features(train), build_features(test)[trial]
    t, e = train["base"]["PROGRESSDAY"].to_numpy(), train["base"]["PROGRESS"].to_numpy()
    return trial, np.mean([normal_scores(MODELS[m](**options).fit(F, t, e).risk(G), np.zeros(len(G)))
                           for m in names], axis=0)


def test_panel_blend_averages_three_learners_with_missing_flags_on_the_panel_columns(splits):
    from pfs99.models import PANEL
    from pfs99.pipeline import PanelBlend
    trial, expected = _members(splits, ("cox", "cox_trees", "residual_trees"), blocks=PANEL, flags=True)
    got = predict(*splits, trial=PanelBlend)
    np.testing.assert_array_equal(got[~trial], predict(*splits)[~trial])
    np.testing.assert_allclose(got[trial], expected)


def test_compact_panel_blend_puts_the_same_learners_on_the_current_trial_columns(splits):
    from pfs99.models import TRIAL_BLOCKS
    from pfs99.pipeline import CompactPanelBlend
    trial, expected = _members(splits, ("cox", "cox_trees", "residual_trees"), blocks=TRIAL_BLOCKS)
    np.testing.assert_allclose(predict(*splits, trial=CompactPanelBlend)[trial], expected)


def test_mixed_trial_blend_is_the_average_of_its_two_blends(splits):
    from pfs99.features import build_features
    from pfs99.pipeline import MixedTrialBlend
    train, test = splits
    F, G = build_features(train), build_features(test)
    t, e = train["base"]["PROGRESSDAY"].to_numpy(), train["base"]["PROGRESS"].to_numpy()
    one = np.zeros(len(G))
    a, b = (normal_scores(part().fit(F, t, e).risk(G), one) for part in MixedTrialBlend.parts)
    assert len(MixedTrialBlend.parts) == 2 and np.abs(a - b).max() > 0.01
    np.testing.assert_allclose(MixedTrialBlend().fit(F, t, e).risk(G), (a + b) / 2)


def test_recipe_blend_is_the_equal_average_of_its_four_members(splits):
    from pfs99.pipeline import RecipeBlend
    trial, expected = _members(splits, ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical"))
    got = predict(*splits, trial=RecipeBlend)
    np.testing.assert_array_equal(got[~trial], predict(*splits)[~trial])
    np.testing.assert_allclose(got[trial], expected)


def _frames(splits):
    from pfs99.features import build_features
    train, test = splits
    return (build_features(train), build_features(test), train["base"]["PROGRESSDAY"].to_numpy(),
            train["base"]["PROGRESS"].to_numpy())


def _flag(G, share):
    out = G.copy()
    out["prior_med__advanced"] = (np.arange(len(G)) % 20 < share * 20).astype(float)
    return out


def test_mixed_takes_the_share_of_its_second_blend(splits):
    from pfs99.pipeline import Blend, Mixed, TrialBlend

    class Quarter(Mixed):
        parts, share = (TrialBlend, Blend), 0.25

    F, G, t, e = _frames(splits)
    one = np.zeros(len(G))
    a, b = (normal_scores(part().fit(F, t, e).risk(G), one) for part in Quarter.parts)
    assert np.abs(a - b).max() > 0.01
    np.testing.assert_allclose(Quarter().fit(F, t, e).risk(G), 0.75 * a + 0.25 * b)


def test_the_hedged_blends_mix_the_compact_blend_with_the_recipe():
    from pfs99.pipeline import Blend, HedgedRegistry, HedgedTrial, LeanRegistry, RecipeBlend, TrialBlend
    assert (HedgedRegistry.parts, HedgedRegistry.share) == ((Blend, RecipeBlend), 0.5)
    assert (LeanRegistry.parts, LeanRegistry.share) == ((Blend, RecipeBlend), 0.25)
    assert (HedgedTrial.parts, HedgedTrial.share) == ((TrialBlend, RecipeBlend), 0.5)


def test_lifted_raises_patients_treated_before_for_advanced_disease_and_nobody_else(splits):
    from pfs99.pipeline import Lifted, TrialBlend

    class Half(Lifted):
        base, lift = TrialBlend, 0.5

    F, G, t, e = _frames(splits)
    G = _flag(G, 0.3)
    plain = normal_scores(TrialBlend().fit(F, t, e).risk(G), np.zeros(len(G)))
    np.testing.assert_allclose(Half().fit(F, t, e).risk(G) - plain, 0.5 * (G["prior_med__advanced"] > 0))


@pytest.mark.parametrize("share", [0.05, 0.8])
def test_lifted_changes_nothing_when_the_share_of_such_patients_is_not_what_the_trial_should_show(splits, share):
    from pfs99.pipeline import Lifted, TrialBlend

    class Half(Lifted):
        base, lift = TrialBlend, 0.5

    F, G, t, e = _frames(splits)
    G = _flag(G, share)
    plain = normal_scores(TrialBlend().fit(F, t, e).risk(G), np.zeros(len(G)))
    np.testing.assert_allclose(Half().fit(F, t, e).risk(G), plain)


def test_the_lifts_are_the_published_effect_minus_what_each_blend_already_carries():
    from pfs99.pipeline import HedgedTrial, LiftedHedgedTrial, LiftedRecipe, LiftedTrial, RecipeBlend, TrialBlend
    assert (LiftedRecipe.base, LiftedRecipe.lift) == (RecipeBlend, 0.5)
    assert (LiftedHedgedTrial.base, LiftedHedgedTrial.lift) == (HedgedTrial, 0.3)
    assert (LiftedTrial.base, LiftedTrial.lift) == (TrialBlend, 0.1)


def test_shift_checked_ranks_with_the_other_blend_only_when_the_rows_look_unlike_the_training_rows(splits):
    from pfs99.pipeline import Blend, ShiftChecked, TrialBlend

    class Check(ShiftChecked):
        usual, other = TrialBlend, Blend

    F, G, t, e = _frames(splits)
    usual, other = TrialBlend().fit(F, t, e), Blend().fit(F, t, e)
    assert np.abs(usual.risk(G) - other.risk(G)).max() > 0.01
    model = Check().fit(F, t, e)
    alike = F.iloc[:100]
    np.testing.assert_array_equal(model.risk(alike), usual.risk(alike))
    unlike = alike.copy()
    unlike["demo__age"] += 10
    np.testing.assert_array_equal(model.risk(unlike), other.risk(unlike))


def test_shift_checked_keeps_the_usual_blend_for_a_handful_of_rows(splits):
    from pfs99.pipeline import Blend, ShiftChecked, TrialBlend

    class Check(ShiftChecked):
        usual, other = TrialBlend, Blend

    F, G, t, e = _frames(splits)
    few = G.iloc[:6].copy()
    few["demo__age"] += 10
    np.testing.assert_array_equal(Check().fit(F, t, e).risk(few), TrialBlend().fit(F, t, e).risk(few))


@pytest.mark.parametrize("share, expected", [(0.3, "other"), (0.05, "usual"), (0.8, "usual")])
def test_flag_checked_ranks_with_the_other_blend_only_when_the_flag_share_fits_the_trial(splits, share, expected):
    from pfs99.pipeline import Blend, FlagChecked, TrialBlend

    class Check(FlagChecked):
        usual, other = TrialBlend, Blend

    F, G, t, e = _frames(splits)
    G = _flag(G, share)
    blend = {"usual": TrialBlend, "other": Blend}[expected]
    np.testing.assert_array_equal(Check().fit(F, t, e).risk(G), blend().fit(F, t, e).risk(G))


def test_version_10_chooses_between_the_compact_blend_and_the_recipe_in_each_half():
    from pfs99.pipeline import (Blend, FlagChecked, FlagCheckedTrial, RecipeBlend, ShiftChecked,
                                ShiftCheckedRegistry, TrialBlend)
    assert issubclass(ShiftCheckedRegistry, ShiftChecked) and issubclass(FlagCheckedTrial, FlagChecked)
    assert (ShiftCheckedRegistry.usual, ShiftCheckedRegistry.other) == (Blend, RecipeBlend)
    assert (FlagCheckedTrial.usual, FlagCheckedTrial.other) == (TrialBlend, RecipeBlend)
    assert ShiftChecked.threshold == 0.54 and FlagChecked.band == (0.15, 0.45)


@pytest.mark.parametrize("thresholds, expected", [((2.0, 3.0), 0), ((0.0, 2.0), 1), ((0.0, 0.0), 2)])
def test_shift_levels_ranks_with_the_blend_for_the_level_of_the_check(splits, thresholds, expected):
    from pfs99.pipeline import Blend, ConstantRisk, ShiftLevels, TrialBlend

    class Probe(ShiftLevels):
        blends = (ConstantRisk, TrialBlend, Blend)

    Probe.thresholds = thresholds
    F, G, t, e = _frames(splits)
    rows = F.iloc[:100]
    np.testing.assert_array_equal(Probe().fit(F, t, e).risk(rows), Probe.blends[expected]().fit(F, t, e).risk(rows))


def test_shift_levels_gives_everyone_the_same_value_when_the_rows_look_like_the_training_rows(splits):
    from pfs99.pipeline import ShiftLevels
    F, G, t, e = _frames(splits)

    class Probe(ShiftLevels):
        blends = ShiftLevels.blends[:1] * 3

    assert len(set(Probe().fit(F, t, e).risk(F.iloc[:100]))) == 1
    assert len(set(Probe().fit(F, t, e).risk(G.iloc[:6]))) == 1


def test_version_11_reads_the_check_as_a_constant_the_compact_blend_or_the_recipe():
    from pfs99.pipeline import Blend, ConstantRisk, RecipeBlend, ShiftLevels
    assert ShiftLevels.blends == (ConstantRisk, Blend, RecipeBlend) and ShiftLevels.thresholds == (0.54, 0.60)


def test_without_never_lets_its_blend_see_the_age_columns(splits):
    from pfs99.pipeline import TrialBlend, Without

    class NoAge(Without):
        base = TrialBlend

    F, G, t, e = _frames(splits)
    older = G.copy()
    older[["demo__age", "recipe_patient__age"]] += 2
    plain, model = TrialBlend().fit(F, t, e), NoAge().fit(F, t, e)
    assert np.abs(plain.risk(G) - plain.risk(older)).max() > 0.001
    np.testing.assert_array_equal(model.risk(G), model.risk(older))


def test_the_age_test_is_the_recipe_without_both_age_columns():
    from pfs99.pipeline import RecipeBlend, RecipeWithoutAge, Without
    assert issubclass(RecipeWithoutAge, Without) and RecipeWithoutAge.base is RecipeBlend
    assert Without.columns == ("demo__age", "recipe_patient__age")


def test_checked_registry_leans_on_our_folds_unless_the_hidden_patients_look_different():
    from pfs99.pipeline import CheckedRegistry, HedgedRegistry, LeanRegistry, ShiftChecked
    assert issubclass(CheckedRegistry, ShiftChecked)
    assert (CheckedRegistry.usual, CheckedRegistry.other) == (LeanRegistry, HedgedRegistry)
