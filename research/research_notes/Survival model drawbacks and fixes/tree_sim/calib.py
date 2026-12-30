import sys, os, numpy as np
import sim
for world in ("A", "B"):
    cmax, cr = sim.find_cmax(world)
    out = []
    for rep in range(4):
        rng = np.random.default_rng(500 + rep)
        Xtr, t, e, _ = sim.make_data(world, rng, sim.N_TRAIN, cmax=cmax)
        Xte, tt, te, eta = sim.make_data(world, rng, 4000, cmax=cmax)
        c = sim.m_cox(Xtr, t, e, [Xte])[0]; a = sim.m_aft(Xtr, t, e, [Xte, Xtr])
        out.append([sim.cidx(tt, te, eta), sim.cidx(tt, te, c), sim.cidx(tt, te, a[0]), sim.cidx(t, e, a[1])])
    print(world, "signal", sim.SIGNAL, "nonlin", sim.NONLIN, "cmax", cmax, "cens", round(cr, 3),
          "oracle/cox/aft/aft_train", np.round(np.mean(out, 0), 4))
