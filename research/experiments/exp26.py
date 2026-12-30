"""Why do our folds and the leaderboard disagree about the recipe blend (versions 8 and 9)? Uses the cached fold
predictions of exp4, exp24 and exp25, so nothing is refitted. Prints aggregates only; groups under 10 are hidden.

1. Shape of the outcome: when events and censoring happen.
2. C-index by horizon: the same predictions scored only on early events, as a test set with short follow-up would.
3. C-index inside patient groups.
4. Where the patients treated before for advanced disease sit in each ranking."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, c_index, np, pd

F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]
z, zr, zp = (np.load(ROOT + f"/outputs/{n}.npz") for n in ("members", "member_recipe", "member_panel"))
mean = lambda get: {k: np.mean([get(m, k) for m in get.names], axis=0) for k in cv}
def blend(names, get):
    get.names = names; return mean(get)
R = {"version 3 registry blend": blend(NAMES, lambda m, k: z[f"{m}|core|{k}"]),
     "version 3 trial blend": blend(NAMES, lambda m, k: z[f"{m}|full|{k}"]),
     "panel blend (version 7)": blend(("cox", "cox_trees", "residual_trees"), lambda m, k: zp[f"{m}|panel|{k}"]),
     "recipe blend (versions 8, 9)": blend(("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical"), lambda m, k: zr[f"{m}|{k}"])}
REF = "version 3 registry blend"

print("1. OUTCOME. Days are counted from treatment start; every patient is progression-free at day 99.")
q = lambda v: np.quantile(v, [.1, .25, .5, .75, .9]).round().astype(int).tolist()
print(f"   patients {len(t)}, events {int(e.sum())}; event days 10/25/50/75/90%: {q(t[e == 1])}; censoring days: {q(t[e == 0])}")
edges = [100, 190, 280, 465, 830, 1195, 2600]
print("   " + " | ".join(f"day {a}-{b - 1}: {int(((t >= a) & (t < b) & (e == 1)).sum())} events, {int(((t >= a) & (t < b) & (e == 0)).sum())} censored" for a, b in zip(edges, edges[1:])))

def horizon_c(v, k, tau):
    b = S[k][1]; tt, ee = t[b], e[b]
    return c_index(np.minimum(tt, tau), ee * (tt <= tau), v[k])
print("\n2. C-INDEX BY HORIZON (20 folds). Events after the horizon count as censored at the horizon.")
rows = []
for tau, label in ((190, "3 months after day 99"), (280, "6 months"), (465, "1 year"), (830, "2 years"), (1195, "3 years"), (9999, "all follow-up")):
    c = {n: np.array([horizon_c(v, k, tau) for k in cv]) for n, v in R.items()}
    ev = int(((t <= tau) & (e == 1)).sum())
    row = {"horizon": label, "events": ev, **{n: c[n].mean() for n in R}}
    for n in R:
        if n != REF: row[f"{n.split(' (')[0]} minus registry blend"] = f"{(c[n] - c[REF]).mean():+.4f} (se {(c[n] - c[REF]).reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5:.4f})"
    rows.append(row)
print(pd.DataFrame(rows).set_index("horizon").round(4).T.to_string())

print("\n3. C-INDEX INSIDE PATIENT GROUPS (pairs inside the group only, all follow-up and 1 year)")
tables = (F[[c for c in F if c.startswith("schedule__")]] > 0)
G = {"all": np.ones(len(t), bool), "de novo": (F["disease__denovo"] == 1).to_numpy(), "recurrent": (F["disease__denovo"] == 0).to_numpy(),
     "all five visit tables filled": tables.all(axis=1).to_numpy(), "a visit table empty": (~tables.all(axis=1)).to_numpy(),
     "no questionnaire": (~(tables["schedule__QS1_visits"] | tables["schedule__QS2_visits"])).to_numpy(),
     "ECOG 0 at last visit": (F["ecog__last"] == 0).to_numpy(), "ECOG 1 or more": (F["ecog__last"] >= 1).to_numpy()}
rows = []
for g, m in G.items():
    row = {"group": g, "patients": int(m.sum()), "events": int(e[m].sum())}
    for tau, lab in ((9999, "all"), (465, "1y")):
        for n, v in R.items():
            if "panel" in n: continue
            cs = []
            for k in cv:
                b = S[k][1]; mm = m[b]; tt, ee = t[b][mm], e[b][mm]
                if (ee * (tt <= tau)).sum() >= 8: cs.append(c_index(np.minimum(tt, tau), ee * (tt <= tau), v[k][mm]))
            row[f"{n.split(' (')[0].replace('version 3 ', 'v3 ')} {lab}"] = np.mean(cs) if len(cs) >= 10 else np.nan
    rows.append(row)
print(pd.DataFrame(rows).set_index("group").round(3).to_string())

print("\n4. PATIENTS TREATED BEFORE FOR ADVANCED DISEASE: average percentile of risk given by each ranking (50 = middle)")
adv = (F["prior_med__advanced"] > 0).to_numpy(); print(f"   patients: {int(adv.sum())}, events {int(e[adv].sum())}")
for n, v in R.items():
    pct = []
    for k in cv:
        b = S[k][1]; r = pd.Series(v[k]).rank(pct=True).to_numpy() * 100; pct.extend(r[adv[b]])
    print(f"   {n:30s} {np.mean(pct):5.1f}")
