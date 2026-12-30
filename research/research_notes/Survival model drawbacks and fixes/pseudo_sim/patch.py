import re
s = open('sim.py', encoding='utf-8').read()
def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a, s.count(a))
    s = s.replace(a, b)
rep("LAM1, LAM2 = 0.00085, 0.00050", "LAM1, LAM2, LAM3 = 0.00060, 0.00060, 0.00040")
rep("""    r1 = LAM1 * np.exp(etaE); r2 = LAM2 * np.exp(etaL)
    H1 = r1 * 365.0
    t = np.where(E < H1, E / r1, 365.0 + (E - H1) / r2)
    c = rng.uniform(500, 2400, n)""",
"""    r1 = LAM1 * np.exp(etaE); r2 = LAM2 * np.exp(etaL); r3 = LAM3 * np.exp(etaL)
    H1 = r1 * 365.0; H2 = r2 * 365.0
    t = np.where(E < H1, E / r1, np.where(E < H1 + H2, 365.0 + (E - H1) / r2, 730.0 + (E - H1 - H2) / r3))
    c = rng.uniform(700, 2200, n)""")
rep("EDGES = np.array([0, 180, 365, 545, 730, 1095, 1460, 2400.0])", "EDGES = np.array([0, 180, 365, 545, 730, 1095, 1460, 2200.0 * 3])")
rep("""        for nm, v in dt_summaries(h, pair_w).items():
            sc[f"dtxgb_d{depth}_{nm}"] = v""",
"""        for nm, v in dt_summaries(h, pair_w).items():
            if depth == 2 or nm == "EM":
                sc[f"dtxgb_d{depth}_{nm}"] = v""")
rep("ps_out=((PS < 0) | (PS > 1)).mean(0))", "ps_out=((PS < -0.02) | (PS > 1.02)).mean(0), ps_min=PS.min(0), ps_max=PS.max(0), ps_sd=PS.std(0))")
rep("""    print("share of surv-prob pseudo-values outside [0,1] at", "(180,365,545,730,1095,1460):", np.round(np.mean([i["ps_out"] for i in infos], 0), 3))""",
"""    print("share of surv-prob pseudo-values outside [-0.02,1.02] at (180,365,545,730,1095,1460):", np.round(np.mean([i["ps_out"] for i in infos], 0), 3))
    print("surv-prob PV min", np.round(np.mean([i["ps_min"] for i in infos], 0), 3), "max", np.round(np.mean([i["ps_max"] for i in infos], 0), 3), "sd", np.round(np.mean([i["ps_sd"] for i in infos], 0), 3))""")
open('sim.py', 'w', encoding='utf-8').write(s)
print('patched')
