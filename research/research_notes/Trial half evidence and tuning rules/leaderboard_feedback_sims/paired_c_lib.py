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

