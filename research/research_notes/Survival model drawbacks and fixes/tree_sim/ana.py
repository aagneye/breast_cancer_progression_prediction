import json, sys, numpy as np

for f in sys.argv[1:]:
    R = json.load(open(f))
    n = len(R)
    w = R[0]["world"]
    print(f"\n=== world {w}  reps {n}  censoring {np.mean([r['cens'] for r in R]):.3f}  AFT initial pred {R[0]['aft_initial_pred']}")
    print("train C:", {k: round(float(np.mean([r['train_c'][k] for r in R])), 4) for k in R[0]['train_c']})
    keys = list(R[0]["c"].keys())
    ref = "aft_basescore"

    def col(d, k):
        return np.array([r[d][k] for r in R])
    b2 = np.array([r["blend2"] for r in R])
    print(f"blend(cox+aft_basescore): test {b2[:,0].mean():.4f}  shifted {b2[:,1].mean():.4f}")
    print(f"{'model':22s} {'C':>7s} {'d_vs_aft':>9s} {'se':>6s} {'wins':>5s} | {'C_shift':>7s} {'d_shift':>8s} {'se':>6s} | {'rho_cox':>7s} {'rho_aft':>7s} | {'blend3-blend2':>13s} {'se':>6s} {'wins':>5s} | {'shift b3-b2':>11s} {'se':>6s}")
    for k in keys:
        c = col("c", k); cs = col("c_shift", k)
        d = c - col("c", ref); ds = cs - col("c_shift", ref)
        line = f"{k:22s} {c.mean():7.4f} {d.mean():+9.4f} {d.std(ddof=1)/np.sqrt(n):6.4f} {int((d>0).sum()):>3d}/{n} | {cs.mean():7.4f} {ds.mean():+8.4f} {ds.std(ddof=1)/np.sqrt(n):6.4f} | {col('rho_cox',k).mean():7.3f} {col('rho_aft',k).mean():7.3f} | "
        if k in R[0]["blend3"]:
            g = col("blend3", k) - b2[:, 0]; gs = col("blend3_shift", k) - b2[:, 1]
            line += f"{g.mean():+13.4f} {g.std(ddof=1)/np.sqrt(n):6.4f} {int((g>0).sum()):>3d}/{n} | {gs.mean():+11.4f} {gs.std(ddof=1)/np.sqrt(n):6.4f}"
        print(line)
    # paired: aft_user vs aft_basescore ; seeds vs bags
    for a, b in (("aft_basescore", "aft_user"), ("aft_10bags80", "aft_10seeds"), ("aft_10seeds", "aft_basescore"), ("oblique_rsf", "rsf_leaf20"), ("xgb_cox", "aft_basescore"), ("xgb_gehan", "aft_basescore")):
        if a in keys and b in keys:
            d = col("c", a) - col("c", b)
            print(f"paired {a} - {b}: {d.mean():+.4f} (se {d.std(ddof=1)/np.sqrt(n):.4f}), wins {(d>0).sum()}/{n}")
    print("mean fit seconds:", {k: round(float(np.mean([r['time'][k] for r in R])), 1) for k in R[0]['time']})
