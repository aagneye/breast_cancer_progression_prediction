"""Three follow-ups on the folds of exp4 (seeds 21 to 24, registry columns). Prints aggregates only.
1. Blends that swap in the best candidates of exp14 (no new fits).
2. More detail from the earlier-drug table: for every drug code and setting the same columns (count, recency, duration),
   plus every response and stop-reason code. Codes are treated alike; none is given a meaning.
3. Soft inclusion: a weak column block enters the Cox model with a much stronger penalty, or the trees with a
   small chance of being picked, instead of being left out.

Fixed before looking: (1) and (2) go to confirmation on fresh folds only with a gain of at least 0.003 in the blend;
(3) only if a block adds at least 0.003 to its model at two neighbouring settings."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from pfs99.cox import fit_cox
from pfs99.features import YEAR, block, build_features
from pfs99.models import _Model
from pfs99.pipeline import load_split
from pfs99.schema import LANDMARK
from pfs99.validation import compare

def history(split, F):
    m = split["PriorMED"].copy(); m = m.assign(**{c: pd.to_numeric(m[c], errors="coerce") for c in m.columns.drop("USUBJID")})
    m["years_on"] = (m.PTMEDENDDAY.fillna(0) - m.PTMEDSTARTDAY).clip(lower=0) / YEAR; m["years_since"] = (-m.PTMEDENDDAY.fillna(0)).clip(lower=0) / YEAR
    out = {}
    def add(name, rows):
        g = rows.groupby("USUBJID")
        out[f"{name}_n"] = g.size().astype(float); out[f"{name}_recency"] = 1 / (1 + g.years_since.min() / 3); out[f"{name}_log_years_on"] = np.log1p(g.years_on.sum())
    for code in range(1, 6): add(f"class_{code}", m[m.PTMEDNAM == code])
    for code in range(1, 4): add(f"setting_{code}", m[m.PTMEDSET == code])
    for col, codes in (("PTMEDBRESP", (1, 2, 3)), ("PTMEDREAS", (2,))):
        for code in codes: out[f"{col.lower()}_{code}"] = (m[col] == code).groupby(m.USUBJID).max().astype(float)
    out["classes"] = m.groupby("USUBJID").PTMEDNAM.nunique().astype(float)
    return pd.concat([F, pd.DataFrame(out).add_prefix("hist2__").reindex(F.index).fillna(0)], axis=1)

@lru_cache
def data():
    sp = load_split(ROOT + "/data/raw", "train"); b = sp["base"]
    return history(sp, build_features(sp)), b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy()

class BlockCox(_Model):
    def __init__(self, extra=(), alpha=1000., **k): super().__init__(blocks=CORE + tuple(extra), **k); self.extra, self.alpha = extra, alpha
    def _fit(self, X, t, e): self.beta = fit_cox(X, t, e, alpha=np.array([self.alpha if block(c) in self.extra else 100. for c in self.prep.columns]))
    def _risk(self, X): return X @ self.beta

class BlockAft(_Model):
    def __init__(self, extra=(), weight=.1, **k): super().__init__(blocks=CORE + tuple(extra), **k); self.extra, self.weight = extra, weight
    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X); d.set_float_info("label_lower_bound", t - LANDMARK); d.set_float_info("label_upper_bound", np.where(e == 1, t - LANDMARK, np.inf))
        d.set_info(feature_weights=np.array([self.weight if block(c) in self.extra else 1. for c in self.prep.columns]))
        self.b = xgb.train({"objective": "survival:aft", "aft_loss_distribution": "normal", "aft_loss_distribution_scale": 1.2, "max_depth": 2, "eta": 0.03, "subsample": 0.7,
                            "colsample_bynode": 0.35, "min_child_weight": 10, "lambda": 5.0, "nthread": 1, "seed": self.seed, "tree_method": "hist"}, d, 300)
    def _risk(self, X):
        import xgboost as xgb
        return -np.log(self.b.predict(xgb.DMatrix(X)))

SOFT = {"side-effect and history detail": ("sparse",), "vital signs": ("vitals",), "ECG": ("ecg",), "questionnaires": ("qol",), "visit counts": ("schedule",), "more drug-history detail": ("hist2",)}
def jobs():
    J = {f"hist2|{m}": (lambda m=m: MODELS[m](blocks=CORE + ("hist2",))) for m in NAMES}
    for n, b in SOFT.items():
        for a in (300., 1000., 3000.): J[f"cox|{n}|{a:.0f}"] = (lambda b=b, a=a: BlockCox(b, a))
    for n, b in (("side-effect and history detail", ("sparse",)), ("vital signs, ECG, questionnaires", ("vitals", "ecg", "qol")), ("more drug-history detail", ("hist2",))):
        for w in (.05, .2): J[f"aft|{n}|{w}"] = (lambda b=b, w=w: BlockAft(b, w))
    return J

def one(job):
    name, key = job; F, t, e = data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(jobs()[name]().fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = data(); S = exp4.splits(F, t, e); keys = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz"); new = np.load(ROOT + "/outputs/member_new.npz")
    base = {m: {k: z[f"{m}|core|{k}"] for k in keys} for m in NAMES}; cand = lambda n: {k: new[f"{n}|core|{k}"] for k in keys}
    fold = lambda v: np.array([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in keys]).reshape(len(keys) // 5, 5)
    mix = lambda ms: {k: np.mean([m[k] for m in ms], axis=0) for k in keys}; ref = fold(mix(list(base.values())))
    line = lambda name, v, r=ref: {"variant": name, "C": fold(v).mean(), **compare({"fold_c": r}, {"fold_c": fold(v)})}
    steps, cat, net = cand("boosted one-column steps"), cand("catboost AFT"), cand("elastic-net Cox, sparser"); B = base
    print("1. blends, against the current four (%.4f):" % ref.mean())
    print(pd.DataFrame([line("+ catboost AFT + one-column steps", mix([*B.values(), cat, steps])), line("one-column steps instead of Cox", mix([steps, B["pairs"], B["rmst"], B["aft"]])),
                        line("one-column steps instead of Cox, + catboost AFT", mix([steps, B["pairs"], B["rmst"], B["aft"], cat])),
                        line("sparser elastic net instead of Cox", mix([net, B["pairs"], B["rmst"], B["aft"]])),
                        line("one-column steps instead of Cox and pairs, + catboost AFT", mix([steps, B["rmst"], B["aft"], cat]))]).set_index("variant").round(4).to_string())
    with ProcessPoolExecutor(14) as ex: out = {}; [out.setdefault(n, {}).__setitem__(k, v) for (n, k), v in ex.map(one, [(n, k) for n in jobs() for k in keys], chunksize=3)]
    print(f"\n2. more drug-history detail ({sum(c.startswith('hist2__') for c in F)} columns):")
    rows = [line(f"{m} with the detail", out[f"hist2|{m}"], fold(base[m])) for m in NAMES] + [line("blend with the detail", mix([out[f"hist2|{m}"] for m in NAMES]))]
    print(pd.DataFrame(rows).set_index("variant").round(4).to_string())
    print("\n3. soft inclusion, against the same model without the block (Cox %.4f, AFT trees %.4f):" % (fold(base["cox"]).mean(), fold(base["aft"]).mean()))
    rows = [line(n.replace("|", " | "), v, fold(base[n.split("|")[0]])) for n, v in out.items() if not n.startswith("hist2")]
    print(pd.DataFrame(rows).set_index("variant").round(4).to_string())
