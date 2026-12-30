# Paired C-index simulation: SD of the difference between two correlated risk scores,
# and the chance that a true gain shows up on a public (n=121) / private (n=225) trial set.
# Assumptions: exponential event times, proportional hazards on a latent score u ~ N(0,1),
# independent exponential censoring tuned to a 50% event rate, Gaussian model noise.
import numpy as np, sys, json, time
from scipy.optimize import brentq
t0 = time.time()

def cindex_batch(t, e, r):
    order = np.argsort(t, axis=1)
    e_s = np.take_along_axis(e, order, 1).astype(np.float64)
    r_s = np.take_along_axis(r, order, 1)
    R, n = t.shape
    iu = np.triu(np.ones((n, n), dtype=bool), 1)
    gt = (r_s[:, :, None] > r_s[:, None, :]) & iu
    conc = gt.sum(2)
    num = (conc * e_s).sum(1)
    den = (e_s * (n - 1 - np.arange(n))).sum(1)
    return num / den

def draw(rng, R, n, beta, gA, gB, re):
    u = rng.standard_normal((R, n))
    eA = rng.standard_normal((R, n))
    eB = re * eA + np.sqrt(max(0.0, 1 - re * re)) * rng.standard_normal((R, n))
    sA = u + gA * eA
    sB = u + gB * eB
    T = rng.exponential(1.0, (R, n)) / np.exp(beta * u)
    Cn = rng.exponential(1.0, (R, n))          # lambda_c = 1 gives 50% events by symmetry
    t = np.minimum(T, Cn); e = (T <= Cn)
    return t, e, sA, sB

def run(seed, R, n, beta, gA, gB, re, chunk):
    rng = np.random.default_rng(seed)
    cA = []; cB = []; cM = []; ev = []
    done = 0
    while done < R:
        r = min(chunk, R - done)
        t, e, sA, sB = draw(rng, r, n, beta, gA, gB, re)
        cA.append(cindex_batch(t, e, sA)); cB.append(cindex_batch(t, e, sB))
        cM.append(cindex_batch(t, e, 0.5 * (sA + sB))); ev.append(e.mean())
        done += r
    return np.concatenate(cA), np.concatenate(cB), np.concatenate(cM), float(np.mean(ev))

def trueC(beta, g, seed=7, R=40, n=2500):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(R // 4):
        t, e, sA, _ = draw(rng, 4, n, beta, g, g, 0.0)
        out.append(cindex_batch(t, e, sA))
    return float(np.mean(np.concatenate(out)))

def re_for(rho_s, gA, gB):
    rho_p = 2 * np.sin(np.pi * rho_s / 6)
    return (rho_p * np.sqrt((1 + gA**2) * (1 + gB**2)) - 1) / (gA * gB)

res = {}
GA = float(sys.argv[1]); NS = tuple(int(x) for x in sys.argv[2].split(","))
for gA in (GA,):
    beta = brentq(lambda b: trueC(b, gA) - 0.74, 0.3, 6.0, xtol=1e-3)
    cbase = trueC(beta, gA)
    gains = {0.0: gA}
    for d in (0.01, 0.02, 0.03):
        try:
            gains[d] = brentq(lambda g: trueC(beta, g) - (cbase + d), 0.02, gA, xtol=1e-3)
        except Exception as ex:
            gains[d] = None
    print(f"# gA={gA} beta={beta:.3f} trueC={cbase:.4f} gB={gains} t={time.time()-t0:.0f}s", flush=True)
    res[gA] = dict(beta=beta, cbase=cbase, gains=gains, rows=[])
    deltas = (0.0, 0.01, 0.02, 0.03) if gA == 0.75 else (0.0,)
    ns = NS
    for n in ns:
        for rho in (0.80, 0.90, 0.95, 0.99):
            sd0 = None
            for d in deltas:
                gB = gains[d]
                if gB is None: continue
                re = re_for(rho, gA, gB)
                if abs(re) > 1:
                    print(f"n={n} rho={rho} gain={d} infeasible re={re:.3f}", flush=True); continue
                R = 20000 if gA == 0.75 else 8000
                cA, cB, cM, ev = run(1000 + int(rho * 100) + n + int(d * 1000), R, n, beta, gA, gB, re, 250 if n > 200 else 600)
                diff = cB - cA
                if d == 0.0: sd0 = diff.std()
                row = dict(gA=gA, n=n, rho=rho, gain=d, ev=ev, mA=cA.mean(), mB=cB.mean(), sdA=cA.std(), sdB=cB.std(),
                           mdiff=diff.mean(), sddiff=diff.std(), p_pos=(diff > 0).mean(),
                           p_1se=(diff > sd0).mean(), p_2se=(diff > 2 * sd0).mean(), p_half=(diff > 0.5 * sd0).mean(),
                           blend_vs_A=(cM - cA).mean(), blend_vs_B=(cM - cB).mean(), sd_blend_minus_A=(cM - cA).std(),
                           corr_AB=float(np.corrcoef(cA, cB)[0, 1]))
                res[gA]["rows"].append(row)
                print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items()}), flush=True)
json.dump(res, open("paired_c_results_%s_%s.json" % (sys.argv[1], sys.argv[2].replace(",", "_")), "w"), default=float)
print("done", time.time() - t0)
