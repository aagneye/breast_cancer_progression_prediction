"""Feature ideas from the clinical literature review (research note "clinical_predictors_weak_groups"), aimed at
the groups our model ranks worst: the youngest patients, de novo patients and patients with ECOG 1 or higher.
Each idea is an explicit interaction or band built from columns the model already has. Registry columns, folds of
exp4 (seeds 21 to 24). Prints aggregates only.

Fixed before looking: a group of columns goes to confirmation on fresh folds only if it adds at least 0.005 to the
blend, as for every earlier feature group."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from pfs99.features import build_features
from pfs99.pipeline import load_split
from pfs99.validation import compare

GROUPS = {"young": ("young",), "de novo": ("dn",), "ECOG and body weight": ("frail",), "all three": ("young", "dn", "frail")}

@lru_cache
def data():
    sp = load_split(ROOT + "/data/raw", "train"); b = sp["base"]; F = build_features(sp); f = lambda c: F[c]
    young, dn, sites, ecog = (f("demo__age") <= 2).astype(float), f("disease__denovo").fillna(0), f("disease__n_sites"), (f("ecog__last") >= 1).astype(float)
    bmi = f("vitals__bmi"); gap = np.expm1(f("disease__log_years_dx"))
    new = {"young__grade3": young * (f("disease__grade") >= 3), "young__youngest": (f("demo__age") == 1).astype(float),
           "dn__one_site": dn * (sites == 1), "dn__three_sites": dn * (sites >= 3), "dn__surgery": dn * (f("prior_sur__n") > 0), "dn__radiotherapy": dn * (f("prior_rad__n") > 0),
           "dn__gap_3_months": dn * (gap > .25), "dn__gap_1_year": dn * (gap > 1), "frail__one_site": (sites == 1).astype(float), "frail__three_sites": (sites >= 3).astype(float),
           "frail__ecog_old": ecog * (f("demo__age") >= 4), "frail__ecog_three_sites": ecog * (sites >= 3), "frail__ecog_improved": (f("ecog__change") < 0).astype(float),
           "frail__bmi_under_20": (bmi < 20).astype(float).where(bmi.notna()), "frail__bmi_25_plus": (bmi >= 25).astype(float).where(bmi.notna())}
    return pd.concat([F, pd.DataFrame(new).astype(float)], axis=1), b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy()

def one(job):
    g, m, key = job; F, t, e = data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(MODELS[m](blocks=CORE + GROUPS[g]).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = data(); S = exp4.splits(F, t, e); keys = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz")
    print("patients per new column (10 or more shown):", {c: (int(v) if v >= 10 else "<10") for c, v in F[[c for c in F if c.split("__")[0] in ("young", "dn", "frail")]].sum().items()})
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 4))) as ex: out = dict(ex.map(one, [(g, m, k) for g in GROUPS for m in NAMES for k in keys], chunksize=2))
    fold = lambda v: np.array([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in keys]).reshape(4, 5); rows = []
    base = {m: {k: z[f"{m}|core|{k}"] for k in keys} for m in NAMES}; mix = lambda d: {k: np.mean([d[m][k] for m in NAMES], axis=0) for k in keys}; ref = fold(mix(base))
    young = (F["demo__age"] <= 2).to_numpy(); dn = (F["disease__denovo"] == 1).to_numpy(); ec = (F["ecog__last"] >= 1).to_numpy()
    inside = lambda v, m: np.mean([c_index(t[S[k][1] & m], e[S[k][1] & m], v[k][m[S[k][1]]]) for k in keys])
    for g in GROUPS:
        new = {m: {k: out[g, m, k] for k in keys} for m in NAMES}; v = mix(new)
        rows.append({"columns added": g, "blend": fold(v).mean(), **compare({"fold_c": ref}, {"fold_c": fold(v)}), **{f"{m} change": fold(new[m]).mean() - fold(base[m]).mean() for m in NAMES},
                     "inside young": inside(v, young) - inside(mix(base), young), "inside de novo": inside(v, dn) - inside(mix(base), dn), "inside ECOG 1+": inside(v, ec) - inside(mix(base), ec)})
    print(f"current blend {ref.mean():.4f}"); print(pd.DataFrame(rows).set_index("columns added").round(4).to_string())
