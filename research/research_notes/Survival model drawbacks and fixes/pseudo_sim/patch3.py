s = open('sim.py', encoding='utf-8').read()
def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a, s.count(a))
    s = s.replace(a, b)
rep("NTR, NTE, PC, PB = 1146, 3000, 12, 48", "NTR, NTE, PC, PB = 1146, 2500, 12, 48")
rep("n_jobs=-1, random_state=seed)", "n_jobs=3, random_state=seed)")
rep("verbosity=0, nthread=4)", "verbosity=0, nthread=2)")
rep("    for a in (30.0, 100.0, 1000.0):", "    for a in (30.0, 3000.0):")
rep("    for leaf in (5, 25, 50):", "    for leaf in (5, 40):")
rep("    for depth in (1, 2, 3):", "    for depth in (1, 2):")
rep("""    sc["rmst_6h_to1460"] = fit_pv(Ztr, P6, Zte, seed)
""", "")
rep("""    sc["survprob_6t_pairw"] = fit_pv(Ztr, PS, Zte, seed, w=pair_w[:6] + 1e-9)
    PSc = np.clip(PS, 0, 1); sc["survprob_6t_clipped"] = fit_pv(Ztr, PSc, Zte, seed)
""", "")
rep("""        r, inf = run_rep(s); allres.append(r); infos.append(inf)
""", """        r, inf = run_rep(s); allres.append(r); infos.append(inf)
        np.savez(OUT, A=np.array([[rr[n] for n in rr] for rr in allres]), names=np.array(list(r.keys())),
                 share=np.array([i["share"] for i in infos]), share_te=np.array([i["share_te"] for i in infos]),
                 misc=np.array([[i["ev"], i["ev365"], i["med_cens"], i["med_ev"], i["n_lm365"], i["ev_lm365"], i["n_lm730"], i["ev_lm730"]] for i in infos]),
                 pv_sd=np.array([i["pv5_sd"] for i in infos]), pv_min=np.array([i["pv_min"] for i in infos]), pv_max=np.array([i["pv_max"] for i in infos]),
                 ps_out=np.array([i["ps_out"] for i in infos]), ps_min=np.array([i["ps_min"] for i in infos]), ps_max=np.array([i["ps_max"] for i in infos]), ps_sd=np.array([i["ps_sd"] for i in infos]))
""")
rep("""    np.savez(OUT, A=A, names=np.array(names))
""", "")
open('sim.py', 'w', encoding='utf-8').write(s)
print('patched3')
