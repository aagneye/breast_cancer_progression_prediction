"""Where are the four rankers and their blend weak? Diagnostics on registry patients from the cached
out-of-fold predictions of exp4 (seeds 21 to 24), plus learning curves. Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, SEEDS, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import chi2, spearmanr
from pfs99.features import block
from pfs99.schema import LANDMARK

exp4.data = lru_cache(exp4.data)
YEAR1, YEAR2 = LANDMARK + 365, LANDMARK + 730

def curve(job):
    """One member on a share of the training fold: scores for the held-out fold, and the C on its own training data."""
    name, seed, k, frac = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[f"cv/{seed}/{k}"]
    i = np.flatnonzero(a); i = np.random.default_rng(seed * 10 + k).permutation(i)[: int(round(frac * len(i)))]
    m = MODELS[name](blocks=CORE).fit(F.iloc[i], t[i], e[i])
    return job, normal_scores(m.risk(F[b]), np.zeros(b.sum())), c_index(t[i], e[i], m.risk(F.iloc[i]))

def cox(d):
    from lifelines import CoxPHFitter
    return CoxPHFitter().fit(d, "t", "e")

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); n = len(t); z = np.load(ROOT + "/outputs/members.npz"); P = {}
    for key in z.files:
        m, b, k = key.split("|"); P.setdefault((m, b), {})[k] = z[key]
    def oof(members, seed, blocks="core"):
        out = np.empty(n)
        for k in range(5): out[S[f"cv/{seed}/{k}"][1]] = np.mean([P[m, blocks][f"cv/{seed}/{k}"] for m in members], axis=0)
        return out
    R = {m: np.stack([oof([m], s) for s in SEEDS]) for m in NAMES}; R["blend"] = np.stack([oof(NAMES, s) for s in SEEDS]); risk = R["blend"].mean(0)
    C = lambda v, m=slice(None): np.mean([c_index(t[m], e[m], r[m]) for r in v])
    rng = np.random.default_rng(0); boot = [rng.integers(0, n, n) for _ in range(200)]
    print("1. pooled out-of-fold C:", {k: round(C(v), 4) for k, v in R.items()}, "| bootstrap SE of the blend", round(np.std([c_index(t[j], e[j], risk[j]) for j in boot]), 4))
    print("   rank correlation between members:\n", pd.DataFrame({a: {b: np.mean([spearmanr(x, y)[0] for x, y in zip(R[a], R[b])]) for b in NAMES} for a in NAMES}).round(2).to_string())

    f = lambda c: F[c].to_numpy(); denovo, med = f("disease__denovo"), f("prior_med__n"); visits = F[[c for c in F if c.startswith("schedule__")]].fillna(0)
    G = {"de novo": denovo == 1, "recurrent": denovo == 0, "stage at diagnosis unknown": np.isnan(denovo), "prior drug record": med > 0, "no prior drug record": med == 0,
         "recurrent, no prior drug record": (denovo == 0) & (med == 0), "no history record at all": (med == 0) & (f("prior_rad__n") == 0) & (f("prior_sur__n") == 0),
         "ECOG 0": f("ecog__last") == 0, "ECOG 1+": f("ecog__last") >= 1, "ECOG not recorded": np.isnan(f("ecog__last")), "grade not recorded": np.isnan(f("disease__grade")),
         "age group 1-2": f("demo__age") <= 2, "age group 3": f("demo__age") == 3, "age group 4-5": f("demo__age") >= 4,
         "all five visit tables filled": (visits > 0).all(axis=1).to_numpy(), "a visit table empty": ~(visits > 0).all(axis=1).to_numpy()}
    rows = []
    for g, m in G.items():
        if m.sum() < 30: continue
        j = [b[m[b]] for b in boot]
        rows.append({"group": g, "n": int(m.sum()), "events": int(e[m].sum()), **{k: C(v, m) for k, v in R.items()}, "se": np.std([c_index(t[b], e[b], risk[b]) for b in j])})
    print("\n2. C inside each group (pairs of two patients from the same group):\n", pd.DataFrame(rows).set_index("group").round(3).to_string())

    ev = e == 1; perm = (t[ev][:, None] < t[None]) | ((t[ev][:, None] == t[None]) & ~ev[None])
    conc = np.mean([(r[ev][:, None] > r[None]) + .5 * (r[ev][:, None] == r[None]) for r in R["blend"]], axis=0)
    def kinds(masks):
        tot, bad = perm.sum(), (perm * (1 - conc)).sum()
        return pd.DataFrame([{"pairs": k, "share of pairs": (perm & m).sum() / tot, "C": (conc * (perm & m)).sum() / (perm & m).sum(), "share of errors": ((1 - conc) * (perm & m)).sum() / bad} for k, m in masks.items()]).set_index("pairs").round(3)
    lab = np.where(denovo == 1, 1, np.where(denovo == 0, 0, 2)); a, b = lab[ev][:, None], lab[None]
    print("\n3. which pairs the blend gets wrong:\n", kinds({"both de novo": (a == 1) & (b == 1), "both recurrent": (a == 0) & (b == 0), "one de novo, one recurrent": ((a == 1) & (b == 0)) | ((a == 0) & (b == 1)), "stage unknown involved": (a == 2) | (b == 2)}).to_string())
    a, b = (med > 0)[ev][:, None], (med > 0)[None]
    print(kinds({"both with drug record": a & b, "both without": ~a & ~b, "one with, one without": a ^ b}).to_string())
    a = t[ev][:, None] + 0 * t[None]
    print(kinds({"earlier event in year 1": a <= YEAR1, "in year 2": (a > YEAR1) & (a <= YEAR2), "later": a > YEAR2}).to_string())
    for k, v in R.items():
        c = [(np.mean([((r[ev][:, None] > r[None]) * (perm & m)).sum() for r in v]) / (perm & m).sum()) for m in (a <= YEAR1, (a > YEAR1) & (a <= YEAR2), a > YEAR2)]
        print(f"   {k}: C for events in year 1 / year 2 / later = " + " / ".join(f"{x:.3f}" for x in c))

    z1 = (risk - risk.mean()) / risk.std(); late = t > YEAR1
    early = cox(pd.DataFrame({"x": z1, "t": np.minimum(t, YEAR1), "e": e * (t <= YEAR1)})).summary.loc["x"]; later = cox(pd.DataFrame({"x": z1[late], "t": t[late], "e": e[late]})).summary.loc["x"]
    print(f"\n4. hazard ratio per SD of blend risk: year 1 {early['exp(coef)']:.2f} ({early['exp(coef) lower 95%']:.2f} to {early['exp(coef) upper 95%']:.2f}), after year 1 {later['exp(coef)']:.2f} ({later['exp(coef) lower 95%']:.2f} to {later['exp(coef) upper 95%']:.2f})")

    I = {**{k: G[k] for k in ("de novo", "stage at diagnosis unknown", "no prior drug record", "recurrent, no prior drug record", "no history record at all", "ECOG not recorded", "grade not recorded", "a visit table empty")},
         "no radiation record": f("prior_rad__n") == 0, "no surgery record": f("prior_sur__n") == 0, "menopause not recorded": np.isnan(f("demo__postmenopausal")),
         **{f"no {c[10:-7]} visit": visits[c].to_numpy() == 0 for c in visits}, "dose action recorded": (f("action__AEACNRIB_1") + f("action__AEACNRIB_2")) > 0,
         "any serious side effect": f("burden__SAECOUNT") > 0, "any grade 3+ side effect": f("burden__CTCCOUNT") > 0, "no medical history listed": f("burden__MHCOUNT") == 0, "no other medicines listed": f("burden__CMCOUNT") == 0}
    rows = []
    for k, m in I.items():
        if min(m.sum(), (~m).sum()) < 30: continue
        s = cox(pd.DataFrame({"x": z1, "flag": m.astype(float), "t": t, "e": e})).summary.loc["flag"]
        rows.append({"flag": k, "n": int(m.sum()), "HR left over": s["exp(coef)"], "low": s["exp(coef) lower 95%"], "high": s["exp(coef) upper 95%"], "p": s["p"]})
    print("\n5. is a group placed too high or too low? hazard ratio of the flag after the blend's risk:\n", pd.DataFrame(rows).set_index("flag").round(3).sort_values("p").to_string())

    rows = []
    for c in F:
        x = F[c]; ok = x.notna().to_numpy()
        if block(c) in ("sparse", "codes", "contrast", "partner", "action") or x.nunique() < 3 or ok.sum() < 200: continue
        q = pd.qcut(x[ok], 4, duplicates="drop") if x.nunique() > 4 else x[ok].astype("category")
        q = q.cat.remove_unused_categories(); small = q.value_counts() < 30
        if (~small).sum() < 2: continue
        d = pd.DataFrame({"x": z1[ok], "t": t[ok], "e": e[ok]}); D = pd.get_dummies(q.cat.codes.to_numpy(), prefix="b", drop_first=True).astype(float); D.index = d.index
        m0, m1 = cox(d), cox(pd.concat([d, D], axis=1)); lr = 2 * (m1.log_likelihood_ - m0.log_likelihood_)
        rows.append({"column": c, "in model": block(c) in CORE, "n": int(ok.sum()), "bins": len(D.columns) + 1, "p": chi2.sf(lr, len(D.columns)),
                     "HR by bin, lowest first": " ".join(f"{v:.2f}" for v in np.exp(m1.params_[D.columns]))})
    T = pd.DataFrame(rows).set_index("column").sort_values("p")
    print(f"\n6. signal left in a column after the blend's risk ({len(T)} columns tested, so expect {len(T) * .05:.0f} below 0.05 by luck):\n", T[T.p < .1].round(4).to_string())

    jobs = [(m, s, k, fr) for m in NAMES for s in SEEDS[:2] for k in range(5) for fr in (.25, .5, .75, 1.)]
    with ProcessPoolExecutor(10) as ex: out = {j: (r, c) for j, r, c in ex.map(curve, jobs, chunksize=2)}
    rows = []
    for fr in (.25, .5, .75, 1.):
        row = {"share of training data": fr, "patients": int(round(fr * n * .8))}
        for m in NAMES + ("blend",):
            ms = NAMES if m == "blend" else (m,)
            row[m] = np.mean([c_index(t[S[f"cv/{s}/{k}"][1]], e[S[f"cv/{s}/{k}"][1]], np.mean([out[x, s, k, fr][0] for x in ms], axis=0)) for s in SEEDS[:2] for k in range(5)])
        rows.append(row)
    print("\n7. learning curve, C on held-out folds:\n", pd.DataFrame(rows).set_index("share of training data").round(4).to_string())
    print("   C on the model's own training data:", {m: round(np.mean([out[m, s, k, 1.][1] for s in SEEDS[:2] for k in range(5)]), 3) for m in NAMES})
