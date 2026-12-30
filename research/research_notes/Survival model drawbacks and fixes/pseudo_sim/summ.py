import sys, numpy as np
for f in sys.argv[1:]:
    z = np.load(f, allow_pickle=True); A = z['A']; names = list(z['names']); R = A.shape[0]
    print(f"\n===== {f}: reps={R}")
    m = z['misc'].mean(0)
    print(f"events {m[0]:.3f}  events<=365 {m[1]:.3f}  median censored {m[2]:.0f}  median event {m[3]:.0f}  at risk at 365: n={m[4]:.0f} events after={m[5]:.0f}; at 730: n={m[6]:.0f} events after={m[7]:.0f}")
    print("pair share train", np.round(z['share'].mean(0), 3), "test", np.round(z['share_te'].mean(0), 3))
    print("RMST PV sd at 365/730/1095/1460/1825", np.round(z['pv_sd'].mean(0), 0), " min", np.round(z['pv_min'].mean(0), 1), " max", np.round(z['pv_max'].mean(0), 1))
    print("S(t) PV at 180/365/545/730/1095/1460: share outside [-0.02,1.02]", np.round(z['ps_out'].mean(0), 3), " min", np.round(z['ps_min'].mean(0), 2), " max", np.round(z['ps_max'].mean(0), 2), " sd", np.round(z['ps_sd'].mean(0), 2))
    mean = A.mean(0)
    def d(ref):
        j = names.index(ref); D = A - A[:, j:j+1, :]; return D.mean(0), D.std(0, ddof=1) / np.sqrt(R)
    dc, dcs = d('cox'); dr, drs = d('rmst_cur'); db, dbs = d('BL_base')
    print(f"{'model':30s} C_all  yr1    yr2    later | vsCox all(se)   | vsRMSTcur all(se) later(se)       | vsBLbase all(se) later(se)")
    for j, n in enumerate(names):
        print(f"{n:30s} {mean[j,0]:.4f} {mean[j,1]:.4f} {mean[j,2]:.4f} {mean[j,3]:.4f} | {dc[j,0]:+.4f}({dcs[j,0]:.4f}) | {dr[j,0]:+.4f}({drs[j,0]:.4f}) {dr[j,3]:+.4f}({drs[j,3]:.4f}) | {db[j,0]:+.4f}({dbs[j,0]:.4f}) {db[j,3]:+.4f}({dbs[j,3]:.4f})")
