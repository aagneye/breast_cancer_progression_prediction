"""Do the feature ideas from the second literature round add anything to the compact blend? Six small groups,
each built from documented columns or from masked scores used only as numbered scores:

  weight  change from the weight nearest day 1 to the weight nearest day 85 (at least 42 days apart), in %,
          and a cachexia flag (loss of 5% or more, or of 2% or more with a BMI under 20)
  heart   resting heart rate: median of the readings nearest days 1, 29, 57 and 85 (vitals and ECG pooled)
  resist  timing of (neo)adjuvant drug therapy, any drug class: still running at treatment start after less
          than 2 years, still running after 2 years or ended within a year, ended more than a year ago; and
          how recently it ended
  qol     one composite of the five last questionnaire scores (first principal component, sign left to the
          model); blank unless all five are there, and a blank adds nothing to the risk
  ecog    mean of all ECOG readings up to day 99, and worsening seen at two readings in a row
  sae     any serious adverse event, yes or no

Fixed before looking. A group is kept only if, added to the compact registry blend (equal four on CORE):
  1. the blend gains at least 0.003 on the 20 folds,
  2. the gain is at least 2 fold standard errors,
  3. the mean over the seven held-out groups is not below the blend's (0.001 allowed),
and, because seven candidates are tried at once (six groups and all together), only if the gain then repeats
on 20 fresh folds (seeds 31 to 34) with at least 0.003. A group that passes is then tested the same way on
the trial columns. Anything else is not kept.

  python exp41.py            the screen on the usual 20 folds and 7 held-out groups
  python exp41.py confirm <set>...   fresh folds for the sets that passed
Prints aggregates only."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, SEEDS, ProcessPoolExecutor, c_index, load_split, make_folds, normal_scores, np, pd, shift_groups
from pfs99.features import YEAR, _first_last, _numeric, _timeline, build_features

NEW = ("weight", "heart", "resist", "qol", "ecog", "sae")
SETS = {"core": CORE, **{"+" + g: CORE + ("new_" + g,) for g in NEW}, "+all": CORE + tuple("new_" + g for g in NEW)}
FRESH = (31, 32, 33, 34)


def _near(readings, target, lo, hi, ids):
    """Value and day of the reading nearest to the target day, inside a window."""
    v = readings[(readings.day >= lo) & (readings.day <= hi)]
    v = v.assign(gap=(v.day - target).abs()).sort_values("gap").groupby("USUBJID").first()
    return v.value.reindex(ids), v.day.reindex(ids)


def extras(sp, F):
    sp = {k: _numeric(v) for k, v in sp.items()}; ids = F.index; out = {}
    read = lambda t, day, col: t[["USUBJID", day, col]].dropna().set_axis(["USUBJID", "day", "value"], axis=1).query("day <= 99")
    # weight
    w0, d0 = _near(read(sp["VS"], "VSTESTDAY", "WEIGHT"), 1, -45, 28, ids); w1, d1 = _near(read(sp["VS"], "VSTESTDAY", "WEIGHT"), 85, 43, 99, ids)
    height, _ = _near(read(sp["VS"], "VSTESTDAY", "HEIGHT"), 1, -10 ** 6, 99, ids)
    pct = (100 * (w1 - w0) / w0).where((d1 - d0) >= 42); bmi = w0 / (height / 100) ** 2
    out["new_weight__pct"] = pct
    out["new_weight__cachexia"] = ((pct <= -5) | ((pct <= -2) & (bmi < 20))).astype(float).where(pct.notna())
    # resting heart rate on fixed days
    beats = pd.concat([read(sp["VS"], "VSTESTDAY", "HRTRATE"), read(sp["ECG"], "ECGDAY", "EGHEARTRAT")])
    out["new_heart__rate"] = pd.concat([_near(beats, d, d - 14, min(d + 14, 99), ids)[0] for d in (1, 29, 57, 85)], axis=1).median(axis=1)
    # timing of (neo)adjuvant drug therapy; a blank end day means it ran past day 99
    a = sp["PriorMED"]; a = a[a.PTMEDSET.isin([1, 2])]
    g = a.assign(end=a.PTMEDENDDAY.fillna(0).clip(upper=0)).groupby("USUBJID")
    gap = (-g.end.max() / YEAR).reindex(ids); on = ((g.end.max() - g.PTMEDSTARTDAY.min()).clip(lower=0) / YEAR).reindex(ids)
    running = gap <= 30 / YEAR
    out["new_resist__running_short"] = (running & (on < 2)).astype(float)
    out["new_resist__running_long_or_recent"] = ((running & ~(on < 2)) | (~running & (gap <= 1))).astype(float)
    out["new_resist__ended_long_ago"] = (gap > 1).astype(float)
    out["new_resist__recency"] = (1 / (1 + gap / 3)).fillna(0)
    # one questionnaire composite, only for patients with all five scores
    q = F[[f"qol__score{i}_last" for i in range(1, 6)]]; full = q.notna().all(axis=1)
    z = ((q - q[full].mean()) / q[full].std(ddof=0))[full]
    out["new_qol__composite"] = pd.Series(z.to_numpy() @ np.linalg.svd(z.to_numpy(), full_matrices=False)[2][0], z.index).reindex(ids)
    # ECOG, less noisy
    e = _timeline(sp["ECOG"], "ECOGDAY")[["USUBJID", "ECOGDAY", "ECOG"]].dropna()
    base = _first_last(sp["ECOG"], "ECOGDAY", "ECOG")["base"]
    post = e[e.ECOGDAY > 0]; worse = post.ECOG > post.USUBJID.map(base)
    both = worse & worse.groupby(post.USUBJID).shift(fill_value=False)
    out["new_ecog__mean"] = e.groupby("USUBJID").ECOG.mean().reindex(ids)
    out["new_ecog__confirmed_worse"] = both.groupby(post.USUBJID).max().astype(float).reindex(ids)
    # any serious adverse event
    out["new_sae__any"] = (sp["base"].set_index("USUBJID").SAECOUNT.fillna(0) > 0).astype(float).reindex(ids)
    return pd.DataFrame(out, index=ids)


def data():
    sp = load_split(ROOT + "/data/raw", "train"); b = sp["base"]; F = build_features(sp)
    return F.join(extras(sp, F)), b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy()


def splits(F, t, e, seeds, shift):
    out = {}
    for s in seeds:
        fold = make_folds(t, e, 5, s)
        for k in range(5): out[f"cv/{s}/{k}"] = (fold != k, fold == k)
    if shift:
        for g, m in shift_groups(F).items(): out[f"shift/{g}"] = (~m.to_numpy(bool), m.to_numpy(bool))
    return out


def member(job):
    name, blocks, seeds, shift = job; F, t, e = data()
    return (name, blocks), {k: normal_scores(MODELS[name](blocks=SETS[blocks]).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))
                            for k, (a, b) in splits(F, t, e, seeds, shift).items()}


def table(P, S, t, e, seeds, sets):
    blend = {s: {k: np.mean([P[m, s][k] for m in NAMES], axis=0) for k in S} for s in ["core", *sets]}
    score = lambda s, keys: np.array([c_index(t[S[k][1]], e[S[k][1]], blend[s][k]) for k in keys])
    cv = [f"cv/{s}/{k}" for s in seeds for k in range(5)]; held = [k for k in S if k.startswith("shift")]
    rows = []
    for s in sets:
        d = score(s, cv) - score("core", cv); se = d.reshape(len(seeds), 5).mean(0).std(ddof=1) / 5 ** .5
        row = {"set": s, "C": score(s, cv).mean(), "gain": d.mean(), "SE": se, "gain / SE": d.mean() / se, "folds won": f"{int((d > 0).sum())}/{len(d)}"}
        if held:
            h = score(s, held) - score("core", held); row.update({"held-out gain": h.mean(), "groups won": f"{int((h > 0).sum())}/{len(h)}"})
            row["passes the screen"] = bool(d.mean() >= .003 and d.mean() >= 2 * se and h.mean() >= -.001)
        else: row["repeats"] = bool(d.mean() >= .003)
        rows.append(row)
    print(f"compact blend alone: C {score('core', cv).mean():.4f}" + (f", held-out groups {score('core', held).mean():.4f}" if held else ""))
    print(pd.DataFrame(rows).set_index("set").round(4).to_string())


if __name__ == "__main__":
    confirm = sys.argv[1:2] == ["confirm"]; sets = sys.argv[2:] if confirm else [s for s in SETS if s != "core"]
    seeds, shift = (FRESH, False) if confirm else (SEEDS, True)
    F, t, e = data(); S = splits(F, t, e, seeds, shift); X = F[[c for c in F if c.startswith("new_")]]
    if not confirm:
        print("patients with a value, per new column:\n" + X.notna().sum().to_string())
        flags = [c for c in X if X[c].dropna().isin([0, 1]).all()]
        print("flag set, per yes/no column (under 10 hidden):\n" + X[flags].sum().astype(int).where(lambda v: v >= 10, "<10").to_string())
    with ProcessPoolExecutor(6) as ex: P = dict(ex.map(member, [(m, s, seeds, shift) for s in ["core", *sets] for m in ("rmst", "aft", "pairs", "cox")]))
    np.savez_compressed(ROOT + f"/outputs/member_new{'_fresh' if confirm else ''}.npz", **{f"{m}|{s}|{k}": v for (m, s), d in P.items() for k, v in d.items()})
    if not confirm:
        old = np.load(ROOT + "/outputs/members.npz")
        print("compact members match the cache: largest difference %.2g" % max(np.abs(P[m, "core"][k] - old[f"{m}|core|{k}"]).max() for m in NAMES for k in S))
    table(P, S, t, e, seeds, sets)
