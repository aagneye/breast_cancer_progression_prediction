"""SurvivalPFN v0.1 as an extra voter, on the splits of exp4. Run with .venv-fm; prints aggregates only."""
import os, sys, time
os.environ["HF_HUB_OFFLINE"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exp4 import ROOT, SETS, data, normal_scores, splits
sys.path.insert(0, ROOT + "/external/survivalpfn/repo")
import numpy as np, torch
from scipy.stats import rankdata
from survivalpfn import SurvivalEstimator
from pfs99.features import block
from pfs99.prep import Prep

def main(limit=None):
    torch.set_num_threads(8)
    F, t, e = data(); S = splits(F, t, e); out = {}; t0 = time.time()
    est = SurvivalEstimator(device="cpu", model_path=ROOT + "/external/survivalpfn/survivalpfn_v0.1.pt")
    jobs = [(s, k) for s in ("full", "core") for k in S if s == "full" or k.startswith("cv")]
    for i, (s, k) in enumerate(jobs[:limit]):
        X = F[[c for c in F if block(c) in SETS[s]]]; a, b = S[k]
        p = Prep().fit(X[a]); A, B = (p.transform(X[m]).astype(np.float32) for m in (a, b))
        est.fit(X=A, T=(t[a] - 99).astype(np.float32), delta=e[a].astype(np.float32))
        d = est.predict_event_distribution(B)
        r = lambda v: rankdata(-v.detach().cpu().numpy().ravel())
        out[f"spfn|{s}|{k}"] = normal_scores(r(d.median()) + r(d.rmst()), np.zeros(len(B)))
        if i == 0: print("columns", A.shape[1], "| limit", est.max_feature_size, "| first split", round(time.time() - t0, 1), "s", flush=True)
    print("splits", len(out), "| seconds", round(time.time() - t0))
    if limit is None: np.savez_compressed(ROOT + "/outputs/member_spfn.npz", **out)

if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else None)
