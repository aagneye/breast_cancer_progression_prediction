"""Per-patient features. Stateless: a patient's features depend only on their own records, so
nothing can leak between folds. Names are "<block>__<name>", so whole blocks can be ablated."""
import numpy as np
import pandas as pd

from . import schema

YEAR = 365.25
LATE = 56    # a record from this day on shows the state near the end of the 99 days


def _timeline(table, day):
    """Records up to the landmark, one row per patient and day, oldest first."""
    t = table[table[day] <= schema.LANDMARK]
    return t.groupby(["USUBJID", day], as_index=False).mean(numeric_only=True).sort_values(day)


def _first_last(table, day, col):
    """Baseline (last value up to day 0, else the first value), last value, worst value and
    change. Change is only defined when something was measured after the baseline record."""
    t = _timeline(table, day)[["USUBJID", day, col]].dropna()
    g = t.groupby("USUBJID")
    out = pd.DataFrame({"last": g[col].last(), "max": g[col].max(), "last_day": g[day].last()})
    pre = t[t[day] <= 0].groupby("USUBJID")
    out["base"] = pre[col].last().reindex(out.index).fillna(g[col].first())
    out["base_day"] = pre[day].last().reindex(out.index).fillna(g[day].first())
    out["change"] = (out["last"] - out["base"]).where(out["last_day"] > out["base_day"])
    return out


def _flag(series, value):
    return (series == value).astype(float)


def _base(b):
    f = {}
    f["demo__age"] = b["AGEGROUP"]
    f["demo__postmenopausal"] = (b["MENOSTAT"] - 1).where(b["MENOSTAT"].isin([1, 2]))
    f["disease__grade"] = b["HISTGRAD"].where(b["HISTGRAD"] <= 4).clip(upper=3)
    f["disease__denovo"] = _flag(b["STAGEINIT"], 8).where(b["STAGEINIT"].notna())
    f["disease__early_stage"] = b["STAGEINIT"].where(b["STAGEINIT"] < 8)
    f["disease__log_years_dx"] = np.log1p((-b["STAGEINITDAY"]).clip(lower=0) / YEAR)
    f["disease__local"] = b["LOC"]
    f["disease__metastatic"] = b["META"]
    f["disease__n_sites"] = b[schema.METALOC].sum(axis=1, min_count=1)
    for c in schema.METALOC + schema.RECSTATUS:
        f[f"codes__{c}"] = b[c]
    for c in schema.THERAPY:
        f[f"partner__{c}"] = b[c]
    for code in (1, 2):
        f[f"action__AEACNRIB_{code}"] = _flag(b["AEACNRIB"], code)
    for count, cols in schema.COUNT_FAMILIES.items():
        f[f"burden__{count}"] = np.log1p(b[count].fillna(0))
        for c in cols:
            f[f"sparse__{c}"] = np.log1p(b[c].fillna(0))
    return pd.DataFrame(f)


def _ecog(t):
    s = _first_last(t, "ECOGDAY", "ECOG")
    return s[["last", "change", "max"]].rename(columns={"max": "worst"}).add_prefix("ecog__")


def _vitals(t):
    w = _first_last(t, "VSTESTDAY", "WEIGHT")
    h = _first_last(t, "VSTESTDAY", "HEIGHT")
    out = pd.DataFrame({"weight_pct": 100 * w["change"] / w["base"],
                        "bmi": w["last"] / (h["last"].reindex(w.index) / 100) ** 2})
    for col, name in (("HRTRATE", "heart_rate"), ("SYSBP", "sbp"), ("DIABP", "dbp")):
        out = out.join(_first_last(t, "VSTESTDAY", col)["last"].rename(name), how="outer")
    return out.add_prefix("vitals__")


def _ecg(t):
    s = _first_last(t, "ECGDAY", "QTCFTIME")
    return s[["last", "change"]].add_prefix("ecg__qtcf_")


def _qol(t, cols):
    parts = [_first_last(t, "QSDAY", c)[["last", "change"]].add_prefix(f"qol__{c.lower()}_")
             for c in cols]
    return pd.concat(parts, axis=1)


def _trend(table, day, col, name):
    """Level and direction of repeated measurements up to the landmark: lowest, highest, average,
    slope per 30 days, and the last value from day 56 on minus the baseline."""
    t = _timeline(table, day)[["USUBJID", day, col]].dropna()
    who, g = t["USUBJID"], t.groupby("USUBJID")
    out = pd.DataFrame({"min": g[col].min(), "max": g[col].max(), "mean": g[col].mean()})
    x, y = t[day] - g[day].transform("mean"), t[col] - g[col].transform("mean")
    spread = (x * x).groupby(who).sum()
    out["slope"] = (30 * (x * y).groupby(who).sum() / spread).where(spread > 0)
    base = _first_last(table, day, col)
    late = t[t[day] >= LATE].groupby("USUBJID")
    late_value, late_day = (late[c].last().reindex(base.index) for c in (col, day))
    out["late_change"] = (late_value - base["base"]).where(late_day > base["base_day"])
    return out.add_prefix(f"trend__{name}_")


def _trends(split):
    vs = split["VS"]
    height = vs["HEIGHT"].where(vs["VSTESTDAY"] <= schema.LANDMARK).groupby(vs["USUBJID"]).transform("median")
    vs = vs.assign(BMI=vs["WEIGHT"] / (height / 100) ** 2)
    parts = [_trend(vs, "VSTESTDAY", col, name) for col, name in (
        ("WEIGHT", "weight"), ("BMI", "bmi"), ("HRTRATE", "heart_rate"), ("SYSBP", "sbp"), ("DIABP", "dbp"))]
    parts.append(_trend(split["ECOG"], "ECOGDAY", "ECOG", "ecog"))
    parts.append(_trend(split["ECG"], "ECGDAY", "QTCFTIME", "qtcf"))
    for table, cols in (("QS1", ("SCORE1", "SCORE2", "SCORE3")), ("QS2", ("SCORE4", "SCORE5"))):
        parts += [_trend(split[table], "QSDAY", c, c.lower()) for c in cols]
    return pd.concat(parts, axis=1)


def _nine(table, day, col, name):
    """First, last, lowest, highest and average value, slope per 30 days, baseline (the record closest to
    day 0, not later than day 14), last value from day 56 on, and the change between those two."""
    t = _timeline(table, day)[["USUBJID", day, col]].dropna()
    g = t.groupby("USUBJID")
    out = pd.DataFrame({k: getattr(g[col], k)() for k in ("first", "last", "min", "max", "mean")})
    x, y = t[day] - g[day].transform("mean"), t[col] - g[col].transform("mean")
    spread = (x * x).groupby(t["USUBJID"]).sum()
    out["slope"] = (30 * (x * y).groupby(t["USUBJID"]).sum() / spread).where(spread > 0)
    before = t[t[day] <= 0].groupby("USUBJID")[col].last()
    after = t[(t[day] > 0) & (t[day] <= 14)].groupby("USUBJID")[col].first()
    out["base"] = before.reindex(out.index).fillna(after.reindex(out.index))
    out["late"] = t[t[day] >= LATE].groupby("USUBJID")[col].last().reindex(out.index)
    out["late_change"] = out["late"] - out["base"]
    return out.add_prefix(f"{name}_")


def _recipe(split):
    """Columns of the public "wide clinical panel" (feature builder by prvsiyan, panel by kalidenaiarys),
    written from its description in our own code. Masked codes are used only as numbered codes."""
    b, m, r, s = split["base"].set_index("USUBJID"), split["PriorMED"], split["PriorRAD"], split["PriorSUR"]
    ids = b.index

    def count(t, mask):
        return mask.groupby(t["USUBJID"]).sum().reindex(ids).fillna(0).astype(float)

    def rows(t):
        return t.groupby("USUBJID").size().reindex(ids).fillna(0).astype(float)

    def days(t, col, how):
        return -getattr(t.groupby("USUBJID")[col], how)()

    med = {"n": rows(m),
           "classes": m.groupby("USUBJID")["PTMEDNAM"].nunique(),
           "progression": count(m, m["PTMEDREAS"] == 1), "pd": count(m, m["PTMEDBRESP"] == 4),
           "best_response": m.groupby("USUBJID")["PTMEDBRESP"].min(),
           "last_end": days(m, "PTMEDENDDAY", "max"), "first_start": days(m, "PTMEDSTARTDAY", "min"),
           "last_start": days(m, "PTMEDSTARTDAY", "max"),
           "ongoing": count(m, m["PTMEDENDDAY"].isna() | (m["PTMEDENDDAY"] > 0)),
           "recent_advanced": count(m, (m["PTMEDSET"] == 3) & (m["PTMEDSTARTDAY"] > -2 * 365))}
    med |= {f"class_{k}": count(m, m["PTMEDNAM"] == k) for k in range(1, 7)}
    med |= {f"set_{k}": count(m, m["PTMEDSET"] == k) for k in (1, 2, 3)}
    rad = {"n": rows(r), "last_end": days(r, "RADIOENDDAY", "max"),
           "first_start": days(r, "RADIOSTARTDAY", "min")}
    rad |= {f"loc_{k}": count(r, r["RADIOLOC"] == k) for k in range(1, 7)}
    rad |= {f"set_{k}": count(r, r["RADIOSET"] == k) for k in (1, 2, 3)}
    sur = {"n": rows(s), "last": days(s, "SURGERYDAY", "max"),
           "first": days(s, "SURGERYDAY", "min"), "residual": count(s, s["SURGERYRESIDIS"] == 1),
           "residual_unknown": count(s, s["SURGERYRESIDIS"] == 99)}
    prior = {f"{t}_{k}": v for t, group in (("med", med), ("rad", rad), ("sur", sur)) for k, v in group.items()}

    since = -b["STAGEINITDAY"]
    patient = {"age": b["AGEGROUP"], "menopause": b["MENOSTAT"], "ethnic_1": _flag(b["ETHNIC"], 1),
               "stage_first": b["STAGEINIT"], "denovo": _flag(b["STAGEINIT"], 8).where(b["STAGEINIT"].notna()),
               "stage_now": b["STAGEBSL"], "days_since_diagnosis": since,
               "log_days_since_diagnosis": np.log1p(since.clip(lower=0)), "metastatic": b["META"],
               "local": b["LOC"], "n_sites": b[schema.METALOC].sum(axis=1, min_count=1),
               "grade": b["HISTGRAD"].where(b["HISTGRAD"] != 99),
               "action_1": _flag(b["AEACNRIB"], 1), "action_2": _flag(b["AEACNRIB"], 2)}
    patient |= {c.lower(): b[c] for c in schema.METALOC + schema.RECSTATUS + schema.THERAPY}
    starts = [since, med["first_start"], rad["first_start"], sur["first"]]
    patient["history_days"] = pd.concat([v.reindex(ids) for v in starts], axis=1).max(axis=1)

    vs = split["VS"]
    height = vs.groupby("USUBJID")["HEIGHT"].transform("median")
    vs = vs.assign(BMI=vs["WEIGHT"] / (height / 100) ** 2)
    ecg = split["ECG"].assign(QTCFTIME=split["ECG"]["QTCFTIME"].clip(300, 650))
    vitals = pd.concat([_nine(vs, "VSTESTDAY", c, n) for c, n in (
        ("HRTRATE", "heart_rate"), ("DIABP", "dbp"), ("SYSBP", "sbp"), ("WEIGHT", "weight"), ("BMI", "bmi"))], axis=1)
    vitals["weight_pct"] = 100 * vitals["weight_late_change"] / vitals["weight_base"]
    vitals["weight_pct_last"] = 100 * (vitals["weight_last"] / vitals["weight_first"] - 1)
    heart = pd.concat([_nine(ecg, "ECGDAY", c, n) for c, n in (
        ("QTCFTIME", "qtcf"), ("QTINTERV", "qt"), ("RRINTERV", "rr"), ("EGHEARTRAT", "heart_rate"),
        ("QTINTERCAT", "qt_category"))], axis=1)
    state = pd.concat([_nine(split["ECOG"], "ECOGDAY", "ECOG", "ecog")]
                      + [_nine(split[t], "QSDAY", c, c.lower()) for t, cols in (
                          ("QS1", ("SCORE1", "SCORE2", "SCORE3")), ("QS2", ("SCORE4", "SCORE5"))) for c in cols], axis=1)
    state["ecog_worse"] = (state["ecog_last"] > state["ecog_first"]).astype(float).where(state["ecog_last"].notna())

    blocks = {"patient": pd.DataFrame({k: v.reindex(ids) for k, v in patient.items()}),
              "counts": b[list(schema.COUNT_FAMILIES)].rename(columns=str.lower),
              "vitals": vitals, "ecg": heart, "state": state,
              "prior": pd.DataFrame({k: v.reindex(ids) for k, v in prior.items()})}
    return pd.concat([d.reindex(ids).add_prefix(f"recipe_{n}__") for n, d in blocks.items()], axis=1)


def _any(t, mask):
    return mask.groupby(t["USUBJID"]).max().astype(float)


def _years_since(t, day):
    """Years from the latest record to treatment start. Blank end days were masked because the
    therapy ran past day 99, so they count as zero."""
    return (-t[day].fillna(0)).clip(lower=0).groupby(t["USUBJID"]).min() / YEAR


def _prior_med(t):
    g = t.groupby("USUBJID")
    out = {"n": g.size().astype(float), "years_since": _years_since(t, "PTMEDENDDAY")}
    for code, name in ((1, "adjuvant"), (2, "neoadjuvant"), (3, "advanced")):
        out[name] = _any(t, t["PTMEDSET"] == code)
    out["stopped_for_progression"] = _any(t, t["PTMEDREAS"] == 1)
    out["best_response_pd"] = _any(t, t["PTMEDBRESP"] == 4)
    years = (t["PTMEDENDDAY"].fillna(0) - t["PTMEDSTARTDAY"]).clip(lower=0) / YEAR
    out["log_years_on"] = np.log1p(years.groupby(t["USUBJID"]).sum())
    for code in range(1, 7):
        out[f"class_{code}"] = _any(t, t["PTMEDNAM"] == code)
    return pd.DataFrame(out).add_prefix("prior_med__")


def _early_relapse(t):
    """(Neo)adjuvant therapy that ended within a year of treatment start, or was still running."""
    recent = t["PTMEDENDDAY"].isna() | (t["PTMEDENDDAY"] >= -YEAR)
    return _any(t, t["PTMEDSET"].isin([1, 2]) & recent)


def _prior_rad(t):
    out = {"n": t.groupby("USUBJID").size().astype(float),
           "years_since": _years_since(t, "RADIOENDDAY"),
           "advanced": _any(t, t["RADIOSET"] == 3)}
    for code, name in enumerate(["nodes", "breast", "brain", "thorax", "abdomen", "other"], 1):
        out[name] = _any(t, t["RADIOLOC"] == code)
    return pd.DataFrame(out).add_prefix("prior_rad__")


def _prior_sur(t):
    out = {"n": t.groupby("USUBJID").size().astype(float),
           "years_since": _years_since(t, "SURGERYDAY"),
           "residual": _any(t, t["SURGERYRESIDIS"] == 1)}
    return pd.DataFrame(out).add_prefix("prior_sur__")


def _schedule(split):
    """How often a patient was measured. This describes the study protocol more than the
    disease, so it sits in its own block and is off by default for the trial model."""
    out = {}
    for name in ("VS", "ECOG", "ECG", "QS1", "QS2"):
        day = schema.TABLES[name][0]
        t = split[name][split[name][day] <= schema.LANDMARK]
        out[f"schedule__{name}_visits"] = t.groupby("USUBJID")[day].nunique().astype(float)
    return pd.DataFrame(out)


def _numeric(table):
    """An empty or all-blank CSV column loads as text; every column except the ID is a number."""
    cols = table.columns.drop("USUBJID")
    return table.assign(**{c: pd.to_numeric(table[c], errors="coerce") for c in cols})


def build_features(split):
    split = {name: _numeric(table) for name, table in split.items()}
    base = split["base"].set_index("USUBJID")
    parts = [_base(base), _ecog(split["ECOG"]), _vitals(split["VS"]), _ecg(split["ECG"]),
             _qol(split["QS1"], ["SCORE1", "SCORE2", "SCORE3"]),
             _qol(split["QS2"], ["SCORE4", "SCORE5"]),
             _prior_med(split["PriorMED"]), _prior_rad(split["PriorRAD"]),
             _prior_sur(split["PriorSUR"]), _schedule(split), _trends(split)]
    f = pd.concat([p.reindex(base.index) for p in parts], axis=1).astype(float)
    # "no record" is a real zero for histories and visit counts, except for time since
    zero = [c for c in f if c.startswith(("prior_", "schedule__")) and not c.endswith("years_since")]
    f[zero] = f[zero].fillna(0)
    for h in ("prior_med", "prior_rad", "prior_sur"):
        # half after three years, zero when there was never a therapy
        f[f"{h}__recency"] = (1 / (1 + f[f"{h}__years_since"] / 3)).fillna(0)
    # yes/no contrasts that published hazard ratios refer to (documented columns only)
    f["contrast__ecog_1_plus"] = (f["ecog__last"] >= 1).astype(float)
    f["contrast__grade3"] = (f["disease__grade"] == 3).astype(float)
    f["contrast__prior_advanced"] = f["prior_med__advanced"]
    f["contrast__early_relapse"] = _early_relapse(split["PriorMED"]).reindex(f.index).fillna(0)
    f["prior_sur__no_systemic"] = ((f["prior_sur__n"] > 0) & (f["prior_med__n"] == 0)).astype(float)
    return f.join(_recipe(split))


def block(name):
    return name.split("__")[0]
