"""Small neural networks, the one model family never tried here, and a blend that stacks several small gains.

Four networks, our own code. All train on every patient at once (no mini-batches), for a fixed number of steps,
with the weights averaged over the last quarter of training and 8 random starts averaged:
  res    a straight line plus half a small network, Cox loss, compact columns (CORE)
  wide   the same on the recipe's columns without vital signs and ECG
  pair   a small network with the pair loss our pair ranker uses, compact columns
  tabm   8 networks that share most weights and differ by a scaling per member, Cox loss, compact columns

Settings. Width 64, two layers. The number of steps and the dropout come from a pilot on folds of seed 99, by the
network's own C-index, before any blend is looked at. The first pilot (100, 250 or 600 steps, weight decay 0.01 or
0.3) chose the shortest training for all four networks and showed no effect of the decay, so the range was widened
downwards and the decay replaced by dropout. The blend run of the first pilot was stopped before it printed anything.
A network whose own C-index in the pilot is below 0.62 stays out of the average and is not tried as a voter.

Candidates, fixed before looking, all equal votes added to the compact blend (cox, pairs, rmst, aft):
  +res, +wide, +pair, +tabm    one network as a fifth voter
  +nets                        the average of the networks as a fifth voter
  +nets +kumo                  that average and NVIDIA's Kumo Tabular (cached, exp37.py) as fifth and sixth voters
  all small gains              as the line above, with the multi-target linear model (exp44.py) in place of ridge Cox
Bar: gain of at least 0.003 on the 20 folds and at least 2 fold standard errors, held-out groups not worse than
-0.001. Up to seven candidates are tried at once, so whatever passes must gain at least 0.003 again on fresh folds (seeds
31 to 34; for Kumo that needs a new run on Kaggle). Prints aggregates only.

Needs torch: .venv-fm/Scripts/python.exe exp43.py pilot | run | confirm <candidate>..."""
import json, os, sys
from functools import lru_cache
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exp4
from exp4 import CORE, NAMES, ROOT, SEEDS, ProcessPoolExecutor, c_index, make_folds, np, pd
from scipy.stats import norm, rankdata, spearmanr
from pfs99.features import block
from pfs99.prep import Prep

NETS = {"res": (CORE, "cox"), "wide": (("recipe_patient", "recipe_counts", "recipe_state", "recipe_prior"), "cox"),
        "pair": (CORE, "pair"), "tabm": (CORE, "cox")}
LENGTHS, DROPS = (15, 30, 50, 75, 100, 150), (.2, .4, .7)
STARTS, WIDTH, DECAY, RATE, EARLY, FRESH = 8, 64, .1, 2e-3, 96, (31, 32, 33, 34)
CHOSEN = ROOT + "/outputs/exp43_pilot.json"
ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1))
data = lru_cache(1)(exp4.data)


def train(kind, X, t, e, new, lengths, drop, seed=0):
    """Average standardised risk of the new patients over all random starts, for each length of training. One run
    serves all lengths: the weights are averaged over the last quarter before each length is reached."""
    import torch
    from torch.nn import functional as f
    torch.set_num_threads(2); g = torch.Generator().manual_seed(seed); loss_kind = NETS[kind][1]; line = kind in ("res", "wide")
    X, new, e = torch.tensor(X, dtype=torch.float32), torch.tensor(new, dtype=torch.float32), torch.tensor(e, dtype=torch.float32)
    t = torch.tensor(t, dtype=torch.float32); d = X.shape[1]; S = STARTS
    draw = lambda *s, scale: (torch.randn(*s, generator=g) * scale).requires_grad_()
    own = 1 if kind == "tabm" else S                                   # tabm shares the big matrices between members
    W = [draw(own, d, WIDTH, scale=d ** -.5), draw(own, WIDTH, WIDTH, scale=WIDTH ** -.5), draw(S, WIDTH, 1, scale=.01)]
    B = [torch.zeros(S, 1, WIDTH, requires_grad=True) for _ in range(2)]
    R = [(1 + .5 * torch.randn(S, 1, k, generator=g)).requires_grad_() for k in (d, WIDTH)] if kind == "tabm" else []
    L = [torch.zeros(S, d, 1, requires_grad=True)] if line else []
    params = W + B + R + L

    def net(x, training):
        h = x.expand(S, *x.shape)
        for i in range(2):
            if R: h = h * R[i]
            h = f.silu(h @ W[i] + B[i])
            if training: h = h * (torch.rand(h.shape, generator=g) > drop) / (1 - drop)
        out = h @ W[2]
        return (x @ L[0] + .5 * out if line else out)[..., 0]

    order = torch.argsort(t, descending=True); ts = t[order]; ev = e == 1
    last = torch.searchsorted(-ts, -t[ev], right=True) - 1             # everyone still followed on that day, ties included
    rows = torch.nonzero(ev)[:, 0]; later = (t[ev][:, None] < t[None, :]) | ((t[ev][:, None] == t[None, :]) & ~ev[None, :])

    def loss(r):
        if loss_kind == "pair":
            some = torch.randperm(len(rows), generator=g)[:EARLY]      # a fresh draw of progressed patients at every step
            return (f.softplus(-(r[:, rows[some]][:, :, None] - r[:, None, :])) * later[some]).sum((1, 2)) / later[some].sum()
        return -(r[:, ev] - torch.logcumsumexp(r[:, order], 1)[:, last]).mean(1)

    opt = torch.optim.AdamW([{"params": W + L, "weight_decay": DECAY}, {"params": B + R, "weight_decay": 0.}], lr=RATE)
    mean, n, done = {k: [torch.zeros_like(p) for p in params] for k in lengths}, dict.fromkeys(lengths, 0), {}
    for step in range(1, max(lengths) + 1):
        opt.zero_grad(); loss(net(X, True)).sum().backward(); opt.step()
        with torch.no_grad():
            for k in lengths:
                if .75 * k < step <= k:
                    n[k] += 1
                    for m, p in zip(mean[k], params): m += (p - m) / n[k]
            if step in lengths:
                now = [p.clone() for p in params]
                for p, m in zip(params, mean[step]): p.copy_(m)
                fit, out = net(X, False), net(new, False)
                done[step] = ((out - fit.mean(1, keepdim=True)) / fit.std(1, keepdim=True).clamp_min(1e-6)).mean(0).numpy()
                for p, m in zip(params, now): p.copy_(m)
    return done


def folds(t, e, seeds):
    return {f"cv/{s}/{k}": (make_folds(t, e, 5, s) != k, make_folds(t, e, 5, s) == k) for s in seeds for k in range(5)}


def fit(job):
    kind, key, seeds, lengths, drop = job; F, t, e = data()
    a, b = (exp4.splits(F, t, e) if key.startswith("shift") else folds(t, e, seeds))[key]
    X = F[[c for c in F if block(c) in NETS[kind][0]]]; p = Prep().fit(X[a])
    out = train(kind, p.transform(X[a]), t[a].astype(float), e[a].astype(float), p.transform(X[b]), lengths, drop)
    return (kind, key, drop), {k: ns(v) for k, v in out.items()}


def classic(job):
    m, key, seeds = job; F, t, e = data(); a, b = folds(t, e, seeds)[key]
    return (m, key), ns(exp4.MODELS[m](blocks=CORE).fit(F[a], t[a], e[a]).risk(F[b]))


def main(mode, names):
    F, t, e = data()
    if mode == "pilot":
        S = folds(t, e, (99,))
        with ProcessPoolExecutor(5) as ex: got = dict(ex.map(fit, [(k, s, (99,), LENGTHS, d) for k in NETS for d in DROPS for s in S]))
        grid = [(n, d) for n in LENGTHS for d in DROPS]
        T = pd.DataFrame({k: [np.mean([c_index(t[S[s][1]], e[S[s][1]], got[k, s, d][n]) for s in S]) for n, d in grid] for k in NETS}, index=[f"{n} steps, dropout {d}" for n, d in grid])
        print(T.round(4).to_string()); json.dump({k: grid[int(T[k].to_numpy().argmax())] for k in NETS if T[k].max() >= .62}, open(CHOSEN, "w")); print("chosen:", open(CHOSEN).read()); return
    chosen = json.load(open(CHOSEN)); fresh = mode == "confirm"; seeds = FRESH if fresh else SEEDS
    use = list(chosen); S = folds(t, e, seeds) if fresh else exp4.splits(F, t, e)
    with ProcessPoolExecutor(5) as ex:
        got = {(k, s): v[chosen[k][0]] for (k, s, d), v in ex.map(fit, [(k, s, seeds, (chosen[k][0],), chosen[k][1]) for k in use for s in S])}
        if fresh: old = dict(ex.map(classic, [(m, s, seeds) for m in NAMES for s in S]))
    if not fresh:
        z = np.load(ROOT + "/outputs/members.npz"); old = {(m, s): z[f"{m}|core|{s}"] for m in NAMES for s in S}
    np.savez_compressed(ROOT + f"/outputs/member_nets{'_fresh' if fresh else ''}.npz", **{f"{k}|{s}": v for (k, s), v in got.items()})
    four = {s: [ns(old[m, s]) for m in NAMES] for s in S}; nets = {s: ns(np.mean([got[k, s] for k in use], axis=0)) for s in S}
    C = {"compact blend": {s: np.mean(four[s], axis=0) for s in S}, **{f"+{k}": {s: np.mean(four[s] + [got[k, s]], axis=0) for s in S} for k in use},
         "+nets": {s: np.mean(four[s] + [nets[s]], axis=0) for s in S}}
    if not fresh:
        q = np.load(ROOT + "/outputs/member_kumo.npz")
        C["+nets +kumo"] = {s: np.mean(four[s] + [nets[s], ns(q[f"kumo|core|{s}"])], axis=0) for s in S}
        m = np.load(ROOT + "/outputs/member_sample.npz")
        C["all small gains"] = {s: np.mean([v for n, v in zip(NAMES, four[s]) if n != "cox"] + [m[f"multi|{s}"], nets[s], ns(q[f"kumo|core|{s}"])], axis=0) for s in S}
    cv, held = [s for s in S if s.startswith("cv")], [s for s in S if s.startswith("shift")]
    score = lambda P, keys: np.array([c_index(t[S[s][1]], e[S[s][1]], P[s]) for s in keys]); base = C["compact blend"]
    print("each network alone, and its rank correlation with the compact blend:")
    for k in [*use, "average of them"]:
        P = {s: nets[s] if k.startswith("average") else got[k, s] for s in S}
        print(f"  {k:20} C {score(P, cv).mean():.4f}" + (f"  held-out {score(P, held).mean():.4f}" if held else "") + f"  agreement {np.mean([spearmanr(P[s], base[s])[0] for s in cv]):.3f}")
    print(f"compact blend C {score(base, cv).mean():.4f}" + (f", held-out {score(base, held).mean():.4f}" if held else "")); rows = []
    for n in (names if fresh and names else [c for c in C if c != "compact blend"]):
        d = score(C[n], cv) - score(base, cv); se = d.reshape(len(seeds), 5).mean(0).std(ddof=1) / 5 ** .5
        r = {"candidate": n, "C": score(C[n], cv).mean(), "gain": d.mean(), "SE": se, "folds won": f"{int((d > 0).sum())}/20"}
        if held:
            h = score(C[n], held) - score(base, held); r.update({"held-out gain": h.mean(), "groups won": f"{int((h > 0).sum())}/7", "passes": bool(d.mean() >= .003 and d.mean() >= 2 * se and h.mean() >= -.001)})
        else: r["repeats"] = bool(d.mean() >= .003)
        rows.append(r)
    print(pd.DataFrame(rows).set_index("candidate").round(4).to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
