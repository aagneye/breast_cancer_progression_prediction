"""Schema-faithful synthetic data, so the pipeline can be tested without patient rows."""
import numpy as np
import pandas as pd

from pfs99 import schema


def _table(rng, ids, rate, make_row):
    rows = []
    for pid in ids:
        for _ in range(rng.poisson(rate)):
            rows.append({"USUBJID": pid, **make_row()})
    return rows


def make_split(n=200, study=2, seed=0, labels=True, trial_share=0.0):
    """Return {"base": df, "VS": df, ...} shaped like a competition split."""
    rng = np.random.default_rng(seed)
    ids = [f"{seed:04x}{i:012x}" for i in range(n)]
    st = np.where(rng.random(n) < trial_share, 1, study)
    d = {"USUBJID": ids, "STUDYTYPE": st}
    d["ETHNIC"] = rng.choice([1, 2, 3, 97, 98], n, p=[.95, .01, .01, .02, .01])
    d["MENOSTAT"] = rng.choice([1, 2, np.nan], n, p=[.15, .8, .05])
    d["AGEGROUP"] = rng.integers(1, 6, n)
    d["STAGEINIT"] = rng.choice([1, 2, 3, 4, 5, 6, 7, 8, np.nan], n)
    d["STAGEBSL"] = np.full(n, 8)
    d["STAGEINITDAY"] = -rng.integers(1, 6000, n)
    d["META"], d["LOC"] = 1, rng.integers(0, 2, n)
    for c in schema.METALOC + schema.RECSTATUS:
        d[c] = rng.integers(0, 2, n).astype(float)
    d["HISTGRAD"] = rng.choice([1, 2, 3, 4, 99], n, p=[.1, .5, .28, .02, .1])
    d["AEACNRIB"] = rng.choice([1, 2, np.nan], n, p=[.2, .1, .7])
    for count, cols in schema.COUNT_FAMILIES.items():
        total = rng.poisson(1.0, n)
        d[count] = total
        for c in cols:
            v = (rng.random(n) < .05).astype(float)
            d[c] = np.where(total == 0, np.nan, v) if count != "CMCOUNT" else v
    for i, c in enumerate(schema.THERAPY):
        d[c] = 0 if i == 4 else rng.integers(0, 2, n)
    base = pd.DataFrame(d)
    base.loc[base.STUDYTYPE == 1, "THERAPY5"] = 1
    if labels:
        eta = .8 * base["METALOC4"] + .5 * (base["HISTGRAD"] == 3) - .2 * base["AGEGROUP"]
        t = 100 + rng.exponential(900 * np.exp(-eta.to_numpy()))
        c = 100 + rng.uniform(200, 2000, n)
        base["PROGRESS"] = (t <= c).astype(int)
        base["PROGRESSDAY"] = np.minimum(t, c).round()
    day = lambda: int(rng.integers(-20, 100))
    past = lambda: -int(rng.integers(100, 5000))
    out = {"base": base}
    out["VS"] = _table(rng, ids, 4, lambda: dict(
        VSTESTDAY=day(), HRTRATE=rng.normal(75, 10), DIABP=rng.normal(80, 8),
        SYSBP=rng.normal(130, 15), WEIGHT=rng.normal(70, 12), HEIGHT=rng.normal(164, 6)))
    out["ECOG"] = _table(rng, ids, 3, lambda: dict(ECOGDAY=day(), ECOG=int(rng.integers(0, 3))))
    out["ECG"] = _table(rng, ids, 2, lambda: dict(
        ECGDAY=day(), QTCFTIME=rng.normal(420, 20), QTINTERV=rng.normal(400, 20), QTINTERCAT=1,
        QRSINTERV=rng.normal(90, 8), PRINTERV=rng.normal(155, 15), RRINTERV=rng.normal(800, 90),
        EGHEARTRAT=rng.normal(75, 9)))
    out["QS1"] = _table(rng, ids, 2, lambda: dict(
        QSDAY=day(), SCORE1=rng.uniform(0, 100), SCORE2=rng.uniform(0, 100), SCORE3=rng.uniform(0, 100)))
    out["QS2"] = _table(rng, ids, 2, lambda: dict(
        QSDAY=day(), SCORE4=rng.uniform(0, 100), SCORE5=rng.uniform(0, 100)))

    def med():
        end = past()
        return dict(PTMEDNAM=int(rng.integers(1, 7)), PTMEDSTARTDAY=end - 300, PTMEDENDDAY=end,
                    PTMEDSET=int(rng.integers(1, 4)), PTMEDBRESP=rng.choice([1, 2, 3, 4, np.nan]),
                    PTMEDREAS=rng.choice([1, 2, np.nan]))
    out["PriorMED"] = _table(rng, ids, 1, med)

    def rad():
        end = past()
        return dict(RADIOSTARTDAY=end - 40, RADIOENDDAY=end, RADIOSET=int(rng.integers(1, 4)),
                    RADIOLOC=int(rng.integers(1, 7)))
    out["PriorRAD"] = _table(rng, ids, .7, rad)
    out["PriorSUR"] = _table(rng, ids, .8, lambda: dict(
        SURGERYDAY=past(), SURGERYRESIDIS=int(rng.choice([0, 1, 98, 99]))))
    return {k: (v if k == "base" else pd.DataFrame(v, columns=["USUBJID", *schema.TABLES[k]]))
            for k, v in out.items()}
