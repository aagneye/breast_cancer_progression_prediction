"""Does adapting to unlabelled target patients help the trial blend? The seven held-out groups play the
hidden trial: the model sees their features, never their outcomes. Also tests GuanRank (the target that won
ALS DREAM) as a fifth voter. Splits and models as in exp4; prints aggregates only.

Fixed before looking: adopt an adaptation only if it gains at least 0.007 on average over the groups and wins
in at least 5 of 7. Adopt GuanRank only if the blend also gains 0.007 in the folds."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, TRIAL_BLOCKS, ProcessPoolExecutor, c_index, normal_scores, np, pd, report
from scipy.stats import rankdata
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import LogisticRegression, Ridge
from lifelines import KaplanMeierFitter
from pfs99.models import _Model

exp4.data = lru_cache(exp4.data); BAGS = 5
new = lambda name: MODELS[name](blocks=TRIAL_BLOCKS)

def km(t, e):
    s = KaplanMeierFitter().fit(t, e).survival_function_.iloc[:, 0]; return s.index.to_numpy(float), s.to_numpy(float)

def guan_rank(t, e):
    """Average chance that a patient progressed before each other patient, given censoring."""
    u, s = km(t, e); S = np.maximum(s[np.searchsorted(u, t, side="right") - 1], 1e-9)
    a, b, ea, eb = t[:, None], t[None], e[:, None] == 1, e[None] == 1; r = S[None] / S[:, None]   # r = S(b)/S(a)
    p = np.where(ea & eb, (a < b) + .5 * (a == b), 0.)
    p = np.where(ea & ~eb, np.where(b >= a, 1., 1 / np.maximum(r, 1) ), p)      # b censored first: P(b outlives a) = S(a)/S(b)
    p = np.where(~ea & eb, np.where(a >= b, 0., 1 - np.minimum(r, 1)), p)       # a censored first: P(a fails before b)
    p = np.where(~ea & ~eb, np.where(a >= b, .5 * np.minimum(1 / np.maximum(r, 1), 1), 1 - .5 * np.minimum(r, 1)), p)
    np.fill_diagonal(p, 0); return p.sum(1) / (len(t) - 1)

class Guan(_Model):
    def _fit(self, X, t, e):
        y = guan_rank(t, e); y = (y - y.mean()) / y.std()
        self.parts = [Ridge(alpha=300.0).fit(X, y), ExtraTreesRegressor(300, min_samples_leaf=12, max_features=0.35, n_jobs=1, random_state=self.seed).fit(X, y)]
    def _risk(self, X):
        p = [m.predict(X) for m in self.parts]; return np.mean([q / (q.std() or 1.) for q in p], axis=0)

def pseudo(risk, t, e):
    """Outcomes with the training Kaplan-Meier distribution, in the order the model predicts."""
    u, s = km(t, e); q = (rankdata(-risk) - .5) / len(risk)          # high risk -> small q -> early progression
    i = np.searchsorted(1 - s, q); last = i >= len(u); return np.where(last, u[-1], u[np.minimum(i, len(u) - 1)]), np.where(last, 0, 1)

def one(job):
    kind, name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]; A, B = F[a], F[b]; z = lambda r: normal_scores(r, np.zeros(b.sum()))
    if kind == "guan": return job, z(Guan(blocks=TRIAL_BLOCKS).fit(A, t[a], e[a]).risk(B))
    if kind == "scaled":                                              # each feature on the target group's own scale
        m = new(name).fit(A, t[a], e[a]); X, Y = m.prep.transform(m._select(A)), m.prep.transform(m._select(B)); sd = Y.std(0)
        return job, z(m._risk(np.where(sd > 1e-9, (Y - Y.mean(0)) / np.where(sd > 1e-9, sd, 1) * X.std(0) + X.mean(0), Y)))
    if kind == "pseudo":                                              # learn once more from the blend's own ranking
        blend = np.mean([z(new(n).fit(A, t[a], e[a]).risk(B)) for n in NAMES], axis=0); tp, ep = pseudo(blend, t[a], e[a])
        return job, z(new(name).fit(pd.concat([A, B]), np.r_[t[a], tp], np.r_[e[a], ep]).risk(B))
    m = new("cox").fit(A, t[a], e[a]); X = np.vstack([m.prep.transform(m._select(f)) for f in (A, B)])
    odds = LogisticRegression(C=.01, max_iter=2000).fit(X, np.r_[np.zeros(len(A)), np.ones(len(B))]).predict_proba(X[:len(A)])[:, 1]
    w = np.clip(np.sqrt(odds / (1 - odds)), None, None); w = np.clip(w / np.median(w), .33, 3) if kind == "similar" else np.ones(len(A))
    out = []
    for i in range(BAGS):
        j = np.random.default_rng(i).choice(len(A), len(A), p=w / w.sum()); out.append(z(new(name).fit(A.iloc[j], t[a][j], e[a][j]).risk(B)))
    return job, np.mean(out, axis=0)

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); P = {}; G = [k for k in S if k.startswith("shift")]
    y = guan_rank(t, e); assert 0 <= y.min() and y.max() <= 1 and c_index(t, e, y) > .999
    z0 = np.load(ROOT + "/outputs/members.npz")
    for key in z0.files:
        m, b, k = key.split("|"); P.setdefault((m, b), {})[k] = z0[key]
    jobs = [("guan", "guan", k) for k in S] + [(v, m, k) for v in ("pseudo", "similar", "plain", "scaled") for m in ("rmst", "aft", "pairs", "cox") for k in G]
    with ProcessPoolExecutor(8) as ex:
        for (v, m, k), r in ex.map(one, jobs): P.setdefault((m, v), {})[k] = r
    four = lambda s: {(m, s): 1 for m in NAMES}; ref = "trial blend now used"
    report(P, {ref: four("full"), "guan alone": {("guan", "guan"): 1}, "four + guan (1/5)": {**four("full"), ("guan", "guan"): 1}}, ref, t, e, S)
    V = {ref: "full", "features on the group's own scale": "scaled", "own predictions as labels": "pseudo", "5 plain resamples": "plain", "5 resamples, similar patients favoured": "similar"}
    score = lambda s, k, j: c_index(t[S[k][1]][j], e[S[k][1]][j], np.mean([P[m, s][k] for m in NAMES], axis=0)[j])
    rng = np.random.default_rng(0); full = {k: np.arange(S[k][1].sum()) for k in G}; draws = []
    for _ in range(300):
        n = np.bincount(rng.integers(0, len(t), len(t)), minlength=len(t)); draws.append({k: np.repeat(np.arange(S[k][1].sum()), n[S[k][1]]) for k in G})
    T = {v: np.array([score(s, k, full[k]) for k in G]) for v, s in V.items()}; base = {i: np.mean([score("full", k, d[k]) for k in G]) for i, d in enumerate(draws)}
    rows = [{"variant": v, "mean C": T[v].mean(), "delta": (T[v] - T[ref]).mean(), "se": np.std([np.mean([score(s, k, d[k]) for k in G]) - base[i] for i, d in enumerate(draws)]),
             "groups won": f"{(T[v] > T[ref]).sum()}/7"} for v, s in V.items()]
    print(); print(pd.DataFrame(rows).set_index("variant").round(4).to_string()); print(pd.DataFrame(T, index=[k[6:] for k in G]).T.round(3).to_string())
