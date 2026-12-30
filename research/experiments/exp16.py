"""Follow-up to exp14 and exp15 on the folds of exp4 (seeds 21 to 24). Prints aggregates only.
1. A plain-numpy version of the sparse linear model ("one column per step" boosting of the Cox likelihood), because
   Kaggle's offline image has no survival library. Does it match the library version?
2. Is the ridge Cox held back by scaling yes/no columns? (review 05 suggested not to z-score them)
3. The trial half: the same two candidates on the trial columns, in folds and on the seven held-out patient groups.

Screening only. Anything that looks good goes to exp17 for confirmation on fresh folds."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4, exp14
from exp4 import CORE, MODELS, NAMES, ROOT, TRIAL_BLOCKS, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import spearmanr
from pfs99.cox import fit_cox
from pfs99.models import _Model
from pfs99.prep import Prep
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)

def martingale(f, t, e):
    """Events seen minus events expected under a Cox model with linear predictor f (Breslow ties)."""
    order = np.argsort(-t, kind="stable"); ts, r, d = t[order], np.exp(f[order] - f.max()), e[order].astype(float)
    first = np.searchsorted(-ts, -ts, side="right") - 1; s0 = np.cumsum(r)[first]; haz = np.zeros(len(t)); np.add.at(haz, first, d / s0)
    out = np.empty(len(t)); out[order] = d - r * np.cumsum(haz[::-1])[::-1]
    return out

class StepCox(_Model):
    """Sparse linear Cox model: each step moves the one column that best explains what the model still gets wrong."""
    def __init__(self, steps=300, rate=0.1, share=0.7, **k): super().__init__(**k); self.steps, self.rate, self.share = steps, rate, share
    def _fit(self, X, t, e):
        rng = np.random.default_rng(self.seed); self.beta = np.zeros(X.shape[1]); n = len(t)
        for _ in range(self.steps):
            i = rng.choice(n, int(self.share * n), replace=False); Z = X[i]; g = martingale(Z @ self.beta, t[i], e[i])
            num, den = Z.T @ g, np.maximum((Z * Z).sum(0), 1e-12); j = np.argmax(num * num / den); self.beta[j] += self.rate * num[j] / den[j]
    def _risk(self, X): return X @ self.beta

class PrepBinary(Prep):
    """Like Prep, but yes/no columns are not z-scored: they all get the same scale."""
    def fit(self, frame):
        super().fit(frame); two = frame[self.columns].nunique() <= 2; self.sd = self.sd.where(~two, 0.4); return self

class BinaryCox(_Model):
    def __init__(self, alpha=100., **k): super().__init__(**k); self.alpha = alpha
    def fit(self, F, time, event):
        X = self._select(F); self.prep = PrepBinary().fit(X); self.beta = fit_cox(self.prep.transform(X), time, event, alpha=self.alpha); return self
    def _risk(self, X): return X @ self.beta

J = {**{f"steps numpy|{b}": (lambda b=b: StepCox(blocks=exp4.SETS[b])) for b in ("core", "full")},
     **{f"steps numpy, {s} steps|core": (lambda s=s: StepCox(steps=s, blocks=CORE)) for s in (150, 600)},
     "steps library|full": lambda: exp14.sk_models()["boosted one-column steps"](blocks=TRIAL_BLOCKS), "catboost AFT|full": lambda: exp14.CatAft(blocks=TRIAL_BLOCKS),
     **{f"cox, yes/no columns unscaled, penalty {a}|core": (lambda a=a: BinaryCox(a, blocks=CORE)) for a in (10, 30, 100)}}

def one(job):
    name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]; m = J[name]().fit(F[a], t[a], e[a])
    return job, normal_scores(m.risk(F[b]), np.zeros(b.sum())), (int((m.beta != 0).sum()) if hasattr(m, "beta") else 0)

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; sh = [k for k in S if k.startswith("shift")]
    z = np.load(ROOT + "/outputs/members.npz"); new = np.load(ROOT + "/outputs/member_new.npz"); out, used = {}, {}
    with ProcessPoolExecutor(14) as ex:
        for (n, k), v, u in ex.map(one, [(n, k) for n in J for k in (cv + sh if n.endswith("full") else cv)], chunksize=3): out.setdefault(n, {})[k] = v; used.setdefault(n, []).append(u)
    np.savez_compressed(ROOT + "/outputs/member_new2.npz", **{f"{n}|{k}": v for n, d in out.items() for k, v in d.items()})
    fold = lambda v: np.array([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in cv]).reshape(4, 5); mix = lambda ms, ks=cv: {k: np.mean([m[k] for m in ms], axis=0) for k in ks}
    core = {m: {k: z[f"{m}|core|{k}"] for k in cv} for m in NAMES}; full = {m: {k: z[f"{m}|full|{k}"] for k in cv + sh} for m in NAMES}
    lib = {k: new[f"boosted one-column steps|core|{k}"] for k in cv}; cat = {k: new[f"catboost AFT|core|{k}"] for k in cv}
    line = lambda name, v, r: {"variant": name, "C": fold(v).mean(), **compare({"fold_c": r}, {"fold_c": fold(v)})}
    print("1. sparse linear model on registry columns. library version %.4f, ridge Cox %.4f" % (fold(lib).mean(), fold(core["cox"]).mean()))
    for n in ("steps numpy|core", "steps numpy, 150 steps|core", "steps numpy, 600 steps|core"):
        print(f"   {n}: C {fold(out[n]).mean():.4f} | columns used {np.mean(used[n]):.0f} | rank corr with library {np.mean([spearmanr(out[n][k], lib[k])[0] for k in cv]):.3f}")
    ref = fold(mix(list(core.values()))); st = out["steps numpy|core"]
    print(pd.DataFrame([line("numpy steps instead of Cox", mix([st, core["pairs"], core["rmst"], core["aft"]]), ref), line("numpy steps instead of Cox, + catboost AFT", mix([st, core["pairs"], core["rmst"], core["aft"], cat]), ref),
                        line("numpy steps instead of Cox and pairs, + catboost AFT", mix([st, core["rmst"], core["aft"], cat]), ref), line("numpy steps added as fifth", mix([*core.values(), st]), ref),
                        line("numpy steps and catboost AFT added", mix([*core.values(), st, cat]), ref)]).set_index("variant").round(4).to_string())
    print("\n2. ridge Cox with yes/no columns left unscaled, against the current ridge Cox:")
    print(pd.DataFrame([line(n.split("|")[0], v, fold(core["cox"])) for n, v in out.items() if n.startswith("cox,")]).set_index("variant").round(4).to_string())
    print("\n3. trial columns: folds, and the seven held-out patient groups")
    st, ct = out["steps numpy|full"], out["catboost AFT|full"]; B = {"current four": list(full.values()), "+ catboost AFT": [*full.values(), ct], "+ numpy steps": [*full.values(), st], "+ both": [*full.values(), st, ct],
         "steps instead of Cox": [st, full["pairs"], full["rmst"], full["aft"]], "steps instead of Cox, + catboost AFT": [st, full["pairs"], full["rmst"], full["aft"], ct], "steps alone": [st], "catboost AFT alone": [ct], "ridge Cox alone": [full["cox"]]}
    ref = fold(mix(B["current four"])); rows = []
    for n, ms in B.items():
        v = mix(ms, cv + sh); g = {k[6:]: c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in sh}
        rows.append({**line(n, v, ref), "held-out groups": np.mean(list(g.values())), "groups won": sum(g[k] > c_index(t[S["shift/" + k][1]], e[S["shift/" + k][1]], mix(B["current four"], sh)["shift/" + k]) for k in g),
                     "trial-like group": g["trial_like"], "rank corr with current": np.mean([spearmanr(v[k], mix(B["current four"], cv)[k])[0] for k in cv])})
    print(pd.DataFrame(rows).set_index("variant").round(4).to_string())
