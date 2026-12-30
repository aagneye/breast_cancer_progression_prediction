"""Amazon Mitra v1 and v2, without fine-tuning, as extra voters on the splits of exp4. Survival becomes
the question "progressed by day t?" at 5 time points (equal steps of the Kaplan-Meier curve); the risk is
the mean predicted probability. Patients censored before t are left out of that question.
Needs a GPU (about 10 minutes a split on a laptop CPU); prints aggregates only. With MITRA_TEST=1 it runs
one split per table on 60 patients, to check the script itself."""
import os, sys, time
os.environ["HF_HUB_OFFLINE"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exp4 import ROOT, SETS, data, normal_scores, splits
sys.path.insert(0, ROOT + "/external/autogluon/x")
import numpy as np, torch
from lifelines import KaplanMeierFitter
from pfs99.features import block
from pfs99.prep import Prep
from autogluon.tabular.models.mitra._internal.models.tab2d import Tab2D

K = 5
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
TEST = bool(os.environ.get("MITRA_TEST"))
SECONDS = float(os.environ.get("MITRA_SECONDS", "inf"))

def grid(t, e):
    s = KaplanMeierFitter().fit(t, e).survival_function_.iloc[:, 0]
    return [s.index[np.argmax(s.to_numpy() <= q)] for q in np.linspace(1, max(s.min(), .1), K + 2)[1:-1]]

def stack(X, t, e, g):
    keep = [(t > d) | (e == 1) for d in g]
    return (np.vstack([np.column_stack([X[k], np.full(k.sum(), i)]) for i, k in enumerate(keep)]).astype(np.float32),
            np.concatenate([((t <= d) & (e == 1))[k] for d, k in zip(g, keep)]).astype(np.int64))

def forward(model, **k):
    """Full precision first; half precision if the GPU runs out of memory."""
    try:
        return model(**k)
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache()
    with torch.autocast("cuda", torch.float16):
        return model(**k)

@torch.inference_mode()
def risk(model, A, t, e, B):
    Z, y = stack(A, t, e, grid(t, e))
    Q = np.vstack([np.column_stack([B, np.full(len(B), i)]) for i in range(K)]).astype(np.float32)
    put = lambda v: torch.tensor(v, device=DEVICE)[None]
    no = lambda n: torch.zeros((1, n), dtype=torch.bool, device=DEVICE)
    out = forward(model, x_support=put(Z), y_support=put(y), x_query=put(Q), padding_features=no(Z.shape[1]),
                  padding_obs_support=no(len(Z)), padding_obs_query__=no(len(Q)))
    return torch.softmax(out[0, :, :2].float(), -1)[:, 1].cpu().numpy().reshape(K, -1).mean(0), Z.shape

if __name__ == "__main__":
    torch.set_num_threads(8); F, t, e = data(); S = splits(F, t, e); out = {}; start = time.time()
    for version in sys.argv[1:]:
        # .to() matters: from_pretrained reads the weights onto the device but leaves the model on the CPU
        model = Tab2D.from_pretrained(f"{ROOT}/external/{version}", device=DEVICE).to(DEVICE).eval()
        for blocks in ("full", "core"):
            X = F[[c for c in F if block(c) in SETS[blocks]]]
            # held-out groups stand in for the trial, so the registry table only needs the folds
            for k in [k for k in S if blocks == "full" or k.startswith("cv")][:1 if TEST else None]:
                if time.time() - start > SECONDS: print("time is up", flush=True); sys.exit()
                a, b = S[k]; t0 = time.time()
                if TEST: a, b = a & (np.cumsum(a) <= 60), b & (np.cumsum(b) <= 12)
                p = Prep().fit(X[a]); r, shape = risk(model, p.transform(X[a]), t[a], e[a], p.transform(X[b]))
                assert np.isfinite(r).all() and r.std() > 0
                out[f"{version}|{blocks}|{k}"] = normal_scores(r, np.zeros(len(r)))
                print(version, blocks, k, "context", shape, round(time.time() - t0), "s", flush=True)
                if not TEST: np.savez_compressed(ROOT + "/outputs/member_mitra.npz", **out)
    print("done:", len(out), "splits on", DEVICE)
