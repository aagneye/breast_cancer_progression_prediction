"""NVIDIA Kumo Tabular (large, no fine-tuning) as an extra voter on the splits of exp4. The settings were fixed
beforehand and follow a public report (forum topic 775231): three questions, "progressed by day 365 / 730 /
1095?"; a patient who left before that day has no answer and is left out of that question; 8 estimators, 3 runs;
the risk is the mean probability. The training part of a split is shown as examples, its scoring part is ranked.
Runs on Kaggle's GPU through exp37_kaggle.py and leaves outputs/member_kumo.npz; exp38.py reads it. Prints
aggregates only. KUMO_TEST=1 runs one small split per table to check the script itself."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exp4 import ROOT, SETS, c_index, data, normal_scores, splits
import numpy as np, pandas as pd, torch, sdm
from pfs99.features import block

DAYS, RUNS, ESTIMATORS = (365, 730, 1095), 3, 8
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
TEST = bool(os.environ.get("KUMO_TEST"))


@torch.inference_mode()
def answer(model, known, yes, new, seed):
    """Probability of "yes" for the rows of `new`, given the rows of `known` with their answers."""
    both = pd.concat([known.assign(target=np.asarray(yes, int)), new.assign(target=0)], ignore_index=True)
    stypes = sdm.infer_stypes(both, overrides={**{c: "numerical" for c in known.columns}, "target": "categorical"})
    table = sdm.TableTensor.from_pandas(df=both, stypes=stypes, device=DEVICE)
    n = len(known)
    with torch.amp.autocast(DEVICE.type, dtype=torch.float16, enabled=DEVICE.type == "cuda"):
        p = model(x_context=table[:n].drop_columns("target"), y_context=table[:n, "target"],
                  x_query=table[n:].drop_columns("target"), num_estimators=ESTIMATORS,
                  generator=torch.Generator(device=DEVICE).manual_seed(seed))
    p = p.to_pandas(); p.columns = [str(c) for c in p.columns]
    if len(p) != len(new) or sorted(p.columns) != ["0", "1"]:   # shapes, labels and counts only: never a patient's row
        raise RuntimeError(f"answer {p.shape} labels {list(p.columns)[:4]} for {len(new)} rows; examples {len(known)}, yes {int(np.sum(yes))}")
    # by label, never by position: the order of the two columns changes from run to run (see probe)
    return p["1"].to_numpy(float)


def probe(model):
    """Which column of the answer is "yes"? On a toy table that ships with scikit-learn, with and without a seed."""
    import inspect
    from sklearn.datasets import load_breast_cancer
    from sklearn.metrics import roc_auc_score
    df = load_breast_cancer(as_frame=True).frame; truth = df.target.to_numpy()[300:]
    for name, frame in (("target 0/1", df), ("target flipped", df.assign(target=1 - df.target)), ("first rows all 1", df.sort_values("target", ascending=False, kind="stable"))):
        table = sdm.TableTensor.from_pandas(df=frame, stypes=sdm.infer_stypes(frame, overrides={"target": "categorical"}), device=DEVICE)
        want = frame.target.to_numpy()[300:]
        for seed in (None, 0, 1, 2, 3):
            more = {} if seed is None else {"generator": torch.Generator(device=DEVICE).manual_seed(seed)}
            with torch.inference_mode(), torch.amp.autocast(DEVICE.type, dtype=torch.float16, enabled=DEVICE.type == "cuda"):
                out = model(x_context=table[:300].drop_columns("target"), y_context=table[:300, "target"], x_query=table[300:].drop_columns("target"), num_estimators=ESTIMATORS, **more)
            f = out.to_pandas(); auc = [round(float(roc_auc_score(want, f.iloc[:, j])), 3) if len(set(want)) > 1 else None for j in range(f.shape[1])]
            print("probe:", name, "| seed", seed, "| labels", [repr(c) for c in f.columns], "| AUC for target = 1, by position", auc,
                  "| context classes", sorted(set(frame.target.to_numpy()[:300])), "| names", getattr(out, "columns", None) or getattr(out, "column_names", None), flush=True)
    seen = 0
    for cls in type(model).__mro__:
        for what in ("forward", "__call__", "_postprocess", "postprocess", "predict"):
            if what in vars(cls) and seen < 16000:
                src = inspect.getsource(vars(cls)[what]); seen += len(src); print(f"--- {cls.__name__}.{what}\n{src[:6000]}", flush=True)


def risk(model, known, t, e, new):
    """Mean probability over the three questions and the runs."""
    out = []
    for day in DAYS:
        has_answer = (t > day) | (e == 1)
        out += [answer(model, known[has_answer], ((t <= day) & (e == 1))[has_answer], new, seed) for seed in range(RUNS)]
    return np.mean(out, axis=0), np.corrcoef(out[0], out[1])[0, 1]


if __name__ == "__main__":
    F, t, e = data(); S = splits(F, t, e); out, start = {}, time.time()
    model = sdm.models.KumoTabular(task="classification", device=DEVICE)
    if TEST: probe(model)
    for blocks in ("core", "full"):
        X = F[[c for c in F if block(c) in SETS[blocks]]].astype(float); scores = []
        for k, (a, b) in list(S.items())[:1 if TEST else None]:
            if TEST: a, b = a & (np.cumsum(a) <= 120), b & (np.cumsum(b) <= 40)
            t0 = time.time(); r, between_runs = risk(model, X[a], t[a], e[a], X[b])
            assert np.isfinite(r).all() and r.std() > 0
            out[f"kumo|{blocks}|{k}"] = normal_scores(r, np.zeros(len(r))); scores.append(c_index(t[b], e[b], r))
            print(blocks, k, "examples", int(a.sum()), "ranked", int(b.sum()), "columns", X.shape[1], "C", round(scores[-1], 4),
                  "runs agree", round(float(between_runs), 3), round(time.time() - t0), "s", flush=True)
            if not TEST: np.savez_compressed(ROOT + "/outputs/member_kumo.npz", **out)
        print(blocks, "mean C over", len(scores), "splits:", round(float(np.mean(scores)), 4), flush=True)
    # a stand-in for the hidden test at full size: all training patients as examples, 920 rows to rank
    X = F[[c for c in F if block(c) in SETS["core"]]].astype(float); rows = np.random.default_rng(0).integers(0, len(X), 920)
    if DEVICE.type == "cuda": torch.cuda.reset_peak_memory_stats()
    t0 = time.time(); r, _ = risk(model, X, t, e, X.iloc[rows[:40 if TEST else None]])
    print("full size:", len(X), "examples,", len(r), "ranked,", round(time.time() - t0), "s, finite", bool(np.isfinite(r).all()),
          "| peak GPU memory", round(torch.cuda.max_memory_allocated() / 1e9, 2) if DEVICE.type == "cuda" else None, "GB")
    print("done:", len(out), "splits on", DEVICE, "in", round((time.time() - start) / 60), "minutes")
