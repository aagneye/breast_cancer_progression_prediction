"""Which two of our scored submissions should be the final picks? Kaggle counts the better of the two, so the
question is what the second pick insures against. No competition data is read; the inputs are aggregates that
research/REPORT.md already records.

A submission is a registry half and a trial half. Each half comes in three kinds:
  registry: compact blend, lean (three quarters compact, one quarter recipe), recipe
  trial:    compact blend, hedged (half compact, half recipe), recipe

What we know about each kind.
  Registry halves: our folds on 1,146 training patients (recipe is 0.0163 behind the compact blend, lean is level)
  and the public board on about 201 patients (version 8 to 9: the recipe is 0.0146 ahead). Both are estimates of
  the same thing with different sample sizes, and are combined by their precision.
  Trial halves: only the public board on about 121 patients (version 3 to 8: the recipe is 0.0088 ahead). Folds on
  registry patients cannot rank trial models. A prior says true differences between trial halves are small (SD TAU).
  A half-and-half mix usually beats the midpoint of its two parts. On registry patients the hedged trial half is
  0.005 above that midpoint; BONUS is what is assumed for trial patients (0.005, or 0 as the cautious case).

How far luck moves two rankings apart (exp39.py): SD of the C-index difference = K * sqrt(1 - rank correlation),
with K = 0.032 for 373 patients, scaled by the square root of the sample size for other sizes. The trial half is
assumed to follow the same rule. Rank correlations between the kinds are measured on registry patients.

Printed: the expected final score of the better pick of each pair, minus that of version 3 alone. Versions 12 and 14
are the picks settled on 1 January; 9 and 12 are what Kaggle takes if nothing is ticked (our two best public scores)."""
import itertools
import numpy as np

K, N_REG, N_TRI = 0.032, 373, 225                     # final ranking: about 373 registry and 225 trial patients
k = lambda n: K * np.sqrt(N_REG / n)
RHO_REG = {("compact", "lean"): .990, ("compact", "recipe"): .843, ("lean", "recipe"): .906}
RHO_TRI = {("compact", "hedged"): .956, ("compact", "recipe"): .834, ("hedged", "recipe"): .955}
VERSIONS = {"3": ("compact", "compact"), "8": ("compact", "recipe"), "9": ("recipe", "recipe"), "12": ("recipe", "hedged"),
            "14": ("lean", "hedged"), "15": ("lean", "compact")}
PUBLIC = {"3": .6949, "8": .6993, "9": .7066, "12": .7081, "14": .70, "15": .70}
SHOWN = (("8", "15"), ("3", "8"), ("8", "14"), ("3", "14"), ("8", "12"), ("3", "9"), ("12", "14"), ("9", "12"))


def combine(estimates):
    """Precision-weighted mean and SD of independent estimates (value, SD)."""
    w = np.array([1 / s ** 2 for _, s in estimates]); return float(np.sum(w * [v for v, _ in estimates]) / w.sum()), float(w.sum() ** -.5)


def belief(registry="both", tau=.015):
    """Mean and SD of the true gap to the compact kind, for the recipe registry half and the recipe trial half."""
    folds = (-.0163, k(1146) * np.sqrt(1 - .843)); board = (.0146, k(201) * np.sqrt(1 - .843))
    reg = combine({"both": [folds, board], "folds": [folds], "board": [board]}[registry])
    tri = combine([(0.0, tau), (.0088, k(121) * np.sqrt(1 - .834))])
    return reg, tri


def draws(rho, scale, recipe, middle, n, rng):
    """Final C-index of the three kinds minus the compact kind's, with a drawn true gap and the luck of the final patients.
    `middle` gives the true gap of the mixed kind from the recipe's drawn gap."""
    a, b = [x for x in ("lean", "hedged", "recipe") if ("compact", x) in rho]    # middle kind, recipe
    var = lambda x, y: scale ** 2 * (1 - rho[x, y])
    cov = .5 * (var("compact", a) + var("compact", b) - var(a, b))
    luck = rng.multivariate_normal([0, 0], [[var("compact", a), cov], [cov, var("compact", b)]], n)
    gap = rng.normal(recipe[0], recipe[1], n)
    return {"compact": np.zeros(n), a: middle(gap, rng) + luck[:, 0], b: gap + luck[:, 1]}


def table(registry, tau, bonus, n=400_000, seed=0):
    rng = np.random.default_rng(seed); reg, tri = belief(registry, tau)
    lean = lambda gap, rng: rng.normal(.0001, k(1146) * np.sqrt(1 - .990), n)       # measured in the folds: level with compact
    R = draws(RHO_REG, k(N_REG), reg, lean, n, rng); Q = draws(RHO_TRI, k(N_TRI), tri, lambda gap, rng: .5 * gap + bonus, n, rng)
    T = {v: .5 * R[r] + .5 * Q[q] for v, (r, q) in VERSIONS.items()}
    rows = [(float(np.maximum(T[a], T[b]).mean()), a, b, float((T[a] - T[b]).std())) for a, b in itertools.combinations(VERSIONS, 2)]
    print(f"belief about the recipe, against the compact kind: registry half {reg[0]:+.4f} (SD {reg[1]:.4f}), trial half {tri[0]:+.4f} (SD {tri[1]:.4f})")
    print("  single picks, expected final score minus version 3: " + ", ".join(f"v{v} {T[v].mean():+.4f}" for v in VERSIONS))
    best = max(rows)
    for gain, a, b, spread in [r for want in SHOWN for r in rows if {r[1], r[2]} == set(want)]:
        print(f"  versions {a:>2} and {b:<2}  better of the two {gain:+.4f}   spread between them {spread:.4f}   public scores {PUBLIC[a]:.3f} and {PUBLIC[b]:.3f}")
    print(f"  best of all 15 pairs: versions {best[1]} and {best[2]} at {best[0]:+.4f}")


if __name__ == "__main__":
    for registry, tau, bonus, label in (("both", .015, .005, "MAIN: folds and public board combined; true gaps between trial halves about 0.015; mixing helps trial patients too"),
                                        ("both", .015, 0.0, "as MAIN, but mixing two trial models gives no bonus"),
                                        ("both", .005, .005, "as MAIN, but trial halves truly almost equal (0.005)"), ("both", .030, .005, "as MAIN, but trial halves may truly differ a lot (0.030)"),
                                        ("folds", .015, .005, "as MAIN, but registry half judged by our folds only"), ("board", .015, .005, "as MAIN, but registry half judged by the public board only")):
        print(label); table(registry, tau, bonus); print()
