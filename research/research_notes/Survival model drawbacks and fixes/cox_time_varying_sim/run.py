"""Robust runner: one JSON line per repetition, seeds outer / scenarios inner, so stopping early leaves balanced results."""
import sys, json, time
which, reps = sys.argv[1], int(sys.argv[2])
if which == "nph":
    import sim; scen = [(1.0, 0.55), (0.7, 0.55), (0.3, 0.55), (0.0, 0.8)]; f = lambda s, a, b: sim.one_rep(1000 + s, a, b)
else:
    import sim2; scen = [(0.15, 300), (0.0, 0), (0.15, 15)]; f = lambda s, a, b: sim2.one_rep(500 + s, a, b)
out = open(f"rows_{which}.jsonl", "a")
for s in range(reps):
    for a, b in scen:
        r = None
        for attempt in range(6):
            try:
                r = f(s, a, b); break
            except MemoryError:
                time.sleep(30)
        if r is None: continue
        out.write(json.dumps(dict(scen=[a, b], seed=s, **{k: float(v) for k, v in r.items()})) + "\n"); out.flush()
