"""Confirmation on folds not used so far, and calibration of the trial blend for pretreated patients."""
import os, sys
from functools import partial
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
import exp2
from exp2 import C, P, R, A, CORE, ROOT, cross_validate, compare, normal_scores
from pfs99.models import PriorCox, TRIAL_BLOCKS
from pfs99.pipeline import load_split
from pfs99.features import build_features
from pfs99.validation import shift_groups
from pfs99.metric import c_index

class W:
    def __init__(self, ms, w, blocks): self.ms, self.w, self.blocks = ms, w, blocks
    def fit(self, F, t, e): self.f = [m(blocks=self.blocks).fit(F, t, e) for m in self.ms]; return self
    def risk(self, F): return np.average([normal_scores(m.risk(F), np.zeros(len(F))) for m in self.f], axis=0, weights=self.w)

C4, P10 = partial(C, alpha=400.), partial(P, alpha=10.)
J = {"registry now": ([C, P, R, A], [1, 1, 1, 1], CORE), "registry stronger shrinkage": ([C4, P10, R, A], [1, 1, 1, 1], CORE),
     "trial now": ([PriorCox, A], [.7, .3], TRIAL_BLOCKS),
     "trial four models": ([PriorCox, A, R, P10], [.4, .2, .2, .2], TRIAL_BLOCKS)}
REF = {n: ("registry now" if n.startswith("reg") else "trial now") for n in J}

def data():
    sp = load_split(ROOT + "/data/raw", "train"); b = sp["base"]
    return build_features(sp), b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy()

def run(job):
    kind, n, s = job; F, t, e = data()
    if kind == "cv": return kind, n, s, cross_validate(lambda: W(*J[n]), F, t, e, seeds=(s,))
    m = shift_groups(F)[s].to_numpy(bool)
    return kind, n, s, c_index(t[m], e[m], W(*J[n]).fit(F[~m], t[~m], e[~m]).risk(F[m]))

if __name__ == "__main__":
    F, t, e = data(); seeds = (11, 12, 13, 14); G = list(shift_groups(F))
    jobs = [("cv", n, s) for n in J for s in seeds] + [("sh", n, g) for n in J for g in G]
    with ProcessPoolExecutor(10) as ex: out = list(ex.map(run, jobs))
    R_ = {n: {k: np.concatenate([r[k] for a, m, s, r in out if a == "cv" and m == n]) for k in ("fold_c", "oof")} for n in J}
    print(pd.DataFrame([{"model": n, "C": r["fold_c"].mean(), **compare(R_[REF[n]], r)} for n, r in R_.items()]).set_index("model").round(4).to_string())
    print(pd.DataFrame({n: {g: r for a, m, g, r in out if a == "sh" and m == n} for n in J}).round(3).to_string())
    from lifelines import CoxPHFitter
    for n in ("trial now", "trial four models"):
        d = pd.DataFrame({"risk": R_[n]["oof"].mean(0), "adv": F.contrast__prior_advanced.to_numpy(), "T": t, "E": e})
        s = CoxPHFitter().fit(d, "T", "E").summary.loc["adv"]
        q = (d.risk.rank(pct=True)[d.adv == 1]).mean()
        print(f"{n}: pretreated patients sit at mean risk percentile {q:.2f}; leftover HR after the model {s['exp(coef)']:.2f} ({s['exp(coef) lower 95%']:.2f}-{s['exp(coef) upper 95%']:.2f})")
