"""Repeated cross-validation and shift tests for every model and their blend.

    python scripts/run_cv.py --data data/raw [--seeds 5]

Models run in parallel processes. Prints and saves aggregates only, never patient rows."""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
ROOT = Path(__file__).parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

import numpy as np
import pandas as pd

from pfs99.features import build_features
from pfs99.models import MODELS
from pfs99.pipeline import Blend, PriorTrialBlend, TrialBlend, load_split
from pfs99.validation import compare, cross_validate, shift_test


# blends first: they take longest, so the pool stays busy
ALL = {"registry_blend": Blend, "trial_blend": TrialBlend,
       "prior_trial_blend": PriorTrialBlend, **MODELS}


def load(path):
    if path == "synthetic":
        import synth
        split = synth.make_split(n=1146, seed=0)
    else:
        split = load_split(path, "train")
    b = split["base"]
    return build_features(split), b["PROGRESSDAY"].to_numpy(), b["PROGRESS"].to_numpy()


def cv_job(args):
    path, name, seed = args
    return name, seed, cross_validate(ALL[name], *load(path), seeds=(seed,))


def shift_job(args):
    path, name = args
    return name, shift_test(ALL[name], *load(path))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="data/raw")
    p.add_argument("--seeds", type=int, default=5)
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args()
    names, seeds = list(ALL), range(a.seeds)
    with ProcessPoolExecutor(a.workers) as pool:
        cv = pool.map(cv_job, [(a.data, n, s) for n in names for s in seeds])
        shift = pool.map(shift_job, [(a.data, n) for n in names])
        parts = {(n, s): r for n, s, r in cv}
        shifts = dict(shift)

    res = {n: {k: np.concatenate([parts[n, s][k] for s in seeds]) for k in ("fold_c", "oof")} for n in names}
    rows = []
    for n, r in res.items():
        d = compare(res["cox"], r)
        rho = np.mean([pd.Series(x).corr(pd.Series(y), method="spearman")
                       for x, y in zip(r["oof"], res["registry_blend"]["oof"])])
        rows.append({"model": n, "C": r["fold_c"].mean(), "seed_sd": r["fold_c"].mean(1).std(),
                     "vs_cox": d["delta"], "se": d["se"], "wins": d["wins"], "rho_blend": rho})
    table = pd.DataFrame(rows).set_index("model")
    groups = pd.concat({n: s.set_index("group")["c"] for n, s in shifts.items()}, axis=1)
    mixed = pd.concat({n: s.set_index("group")["c_scrambled"] for n, s in shifts.items()}, axis=1)
    groups.insert(0, "n", shifts["cox"].set_index("group")["n"])
    print(table.round(4).to_string(), "\n\nTrained outside the group, scored inside it:")
    print(groups.round(3).to_string())
    print("\nSame, with protocol-driven columns shuffled between patients:")
    print(mixed.round(3).to_string())
    out = ROOT / "outputs"
    out.mkdir(exist_ok=True)
    (out / "cv.json").write_text(json.dumps(
        {"data": a.data, "cv": table.to_dict("index"), "shift": groups.to_dict("index"),
         "shift_scrambled": mixed.to_dict("index")}, indent=1))


if __name__ == "__main__":
    main()
