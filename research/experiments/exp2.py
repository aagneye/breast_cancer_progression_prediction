"""Exploration only: tuning, seed bagging and a few treatment-history features."""
import os, sys
from functools import partial
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
import exp1
from exp1 import CORE, MODELS, ROOT, RidgeCox, PairRanker, BoostedAft, _Model, cross_validate, compare, normal_scores, LANDMARK
from pfs99.features import build_features, YEAR
from pfs99.pipeline import load_split


class Aft(_Model):
    def __init__(self, rounds=300, depth=2, sigma=1.2, bag=1, **k):
        super().__init__(**k); self.rounds, self.depth, self.sigma, self.bag = rounds, depth, sigma, bag
    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X); d.set_float_info("label_lower_bound", t - LANDMARK)
        d.set_float_info("label_upper_bound", np.where(e == 1, t - LANDMARK, np.inf))
        self.b = [xgb.train({"objective": "survival:aft", "aft_loss_distribution": "normal", "aft_loss_distribution_scale": self.sigma,
            "max_depth": self.depth, "eta": 0.03, "subsample": 0.7, "colsample_bynode": 0.35, "min_child_weight": 10, "lambda": 5.0,
            "nthread": 1, "seed": s, "tree_method": "hist"}, d, num_boost_round=self.rounds) for s in range(self.bag)]
    def _risk(self, X):
        import xgboost as xgb
        return -np.mean([np.log(b.predict(xgb.DMatrix(X))) for b in self.b], axis=0)


def extra(split, F):
    """Documented treatment-history details that the core set does not hold."""
    m = split["PriorMED"].copy(); g = m.groupby("USUBJID"); G = F[[]].copy()
    G["x1__running_at_start"] = m["PTMEDENDDAY"].isna().groupby(m.USUBJID).max().astype(float)
    G["x1__setting_unknown"] = m["PTMEDSET"].isna().groupby(m.USUBJID).max().astype(float)
    G["x1__longest_years"] = ((m.PTMEDENDDAY.fillna(0) - m.PTMEDSTARTDAY).clip(lower=0) / YEAR).groupby(m.USUBJID).max()
    G = G.fillna(0)
    rec = 1 - F["disease__denovo"].fillna(0)
    G["x2__recurrent_years_dx"] = rec * F["disease__log_years_dx"]
    G["x2__denovo_grade"] = (1 - rec) * F["disease__grade"].fillna(2)
    G["x2__denovo_sites"] = (1 - rec) * F["disease__n_sites"].fillna(0)
    G["x2__denovo_age"] = (1 - rec) * F["demo__age"]
    G["x3__no_history"] = ((F.prior_med__n == 0) & (F.prior_rad__n == 0) & (F.prior_sur__n == 0)).astype(float)
    G["x3__unrecorded"] = ((rec == 1) & (F.prior_med__n == 0)).astype(float)
    return pd.concat([F, G], axis=1)


C, P, R, A = RidgeCox, PairRanker, MODELS["rmst"], BoostedAft
ONE = {"cox100": [C], "cox50": [partial(C, alpha=50.)], "cox200": [partial(C, alpha=200.)], "cox400": [partial(C, alpha=400.)],
       "aft300": [A], "aft150": [partial(Aft, rounds=150)], "aft500": [partial(Aft, rounds=500)], "aft d1 600": [partial(Aft, depth=1, rounds=600)],
       "aft d3 200": [partial(Aft, depth=3, rounds=200)], "aft s0.8": [partial(Aft, sigma=.8)], "aft s1.8": [partial(Aft, sigma=1.8)], "aft bag5": [partial(Aft, bag=5)],
       "pairs3": [P], "pairs1": [partial(P, alpha=1.)], "pairs10": [partial(P, alpha=10.)], "pairs30": [partial(P, alpha=30.)]}
JOBS = {k: (v, CORE) for k, v in ONE.items()}
JOBS["base"] = ([C, P, R, A], CORE); JOBS["base aft bag5"] = ([C, P, R, partial(Aft, bag=5)], CORE)
JOBS["aft x2 weight"] = ([C, P, R, A, A], CORE); JOBS["cox+aft"] = ([C, A], CORE); JOBS["rmst+aft"] = ([R, A], CORE)
for x in ("x1", "x2", "x3"): JOBS[f"+{x}"] = ([C, P, R, A], CORE + (x,))
JOBS["+x1x2x3"] = ([C, P, R, A], CORE + ("x1", "x2", "x3"))
REF = lambda n: next((r for p, r in (("cox1", "cox100"), ("cox2", "cox100"), ("cox4", "cox100"), ("cox5", "cox100"), ("aft x2", "base"), ("aft", "aft300"), ("pairs", "pairs3")) if n.startswith(p) and n != "cox+aft"), "base")


class B:
    def __init__(self, ms, blocks): self.ms, self.blocks = ms, blocks
    def fit(self, F, t, e): self.f = [m(blocks=self.blocks).fit(F, t, e) for m in self.ms]; return self
    def risk(self, F): return np.mean([normal_scores(m.risk(F), np.zeros(len(F))) for m in self.f], axis=0)

def run(job):
    n, s = job; sp = load_split(ROOT + "/data/raw", "train"); b = sp["base"]; F = extra(sp, build_features(sp))
    return n, s, cross_validate(lambda: B(*JOBS[n]), F, b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy(), seeds=(s,))["fold_c"]

if __name__ == "__main__":
    seeds = range(int(sys.argv[1])); pick = sys.argv[2].split(",") if len(sys.argv) > 2 else list(JOBS)
    pick = list(dict.fromkeys(pick + [REF(p) for p in pick]))
    with ProcessPoolExecutor(int(os.environ.get("W", 9))) as ex:
        got = {(n, s): c for n, s, c in ex.map(run, [(n, s) for n in pick for s in seeds])}
    Rz = {n: {"fold_c": np.concatenate([got[n, s] for s in seeds])} for n in pick}
    print(pd.DataFrame([{"variant": n, "C": r["fold_c"].mean(), "against": REF(n), **compare(Rz[REF(n)], r)} for n, r in Rz.items()]).set_index("variant").round(4).to_string())
