"""Two private Kaggle scripts for exp37: python exp37_kaggle.py fetch|run <folder> <kaggle user>, then
kaggle kernels push -p <folder>.

fetch: with internet. Gets NVIDIA Kumo Tabular from its two official sources inside Kaggle (the package
structured-data-models from PyPI, the weights from Hugging Face nvidia/Kumo-Tabular), runs it once on a toy table
that ships with scikit-learn, and leaves wheels, weights and a list of hashes as its output. No competition data.
run: without internet, on a GPU. Installs from the output of fetch and runs exp37.py on the competition data.
Both are tests, not submissions."""
import base64, io, json, sys, zipfile
from pathlib import Path

ROOT = Path(__file__).parents[2]
FILES, TEST = "day-99-kumo-files", "day-99-kumo-fold-test"
PACKAGE = "structured-data-models==0.4.0"

FETCH = '''import glob, hashlib, inspect, json, os, shutil, subprocess, sys, time
W = "/kaggle/working"; os.environ["HF_HOME"] = W + "/cache"
def pip(*a):
    r = subprocess.run([sys.executable, "-m", "pip", *a], capture_output=True, text=True)
    print("pip", a[0], "exit", r.returncode, (r.stdout + r.stderr)[-1500:], flush=True); r.check_returncode()
def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for part in iter(lambda: f.read(1 << 22), b""): h.update(part)
    return h.hexdigest()

# what pip would add to Kaggle's own packages; the big libraries must stay as they are
pip("install", "--dry-run", "--quiet", "--report", W + "/plan.json", "PACKAGE")
new = [f"{i['metadata']['name']}=={i['metadata']['version']}" for i in json.load(open(W + "/plan.json"))["install"]]
print("pip would add:", new, flush=True)
core = ("torch", "numpy", "pandas", "scipy", "scikit-learn", "xgboost", "lifelines")
assert not [n for n in new if n.split("==")[0].lower() in core or n.lower().startswith("nvidia-")], "would replace a core library"
os.makedirs(W + "/wheels"); pip("download", "--quiet", "--no-deps", "-d", W + "/wheels", *new)
pip("install", "--quiet", "--no-index", "--no-deps", "--find-links", W + "/wheels", *new)   # as the offline script will

import numpy as np, torch, sdm
from huggingface_hub import snapshot_download
from sklearn.datasets import load_breast_cancer
from sklearn.metrics import roc_auc_score
print("python", sys.version.split()[0], "| torch", torch.__version__, "| sdm", getattr(sdm, "__version__", "?"),
      "| gpu", torch.cuda.get_device_name(0) if torch.cuda.is_available() else None, flush=True)
snapshot_download("nvidia/Kumo-Tabular")
K = sdm.models.KumoTabular
print("signature:", inspect.signature(K)); print(inspect.getdoc(K))
try: print(inspect.getsource(K)[:7000], flush=True)
except Exception as err: print("no source:", repr(err)[:200])

df = load_breast_cancer(as_frame=True).frame; device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
table = sdm.TableTensor.from_pandas(df=df, stypes=sdm.infer_stypes(df, overrides={"target": "categorical"}), device=device)
t0 = time.time(); model = K(task="classification", device=device)
try: print("parameters:", sum(p.numel() for p in model.parameters()), "| load", round(time.time() - t0), "s")
except Exception as err: print("no parameter count:", repr(err)[:200])
def ask(seed, **more):
    with torch.inference_mode(), torch.amp.autocast(device.type, dtype=torch.float16, enabled=device.type == "cuda"):
        return model(x_context=table[:300].drop_columns("target"), y_context=table[:300, "target"],
                     x_query=table[300:].drop_columns("target"), num_estimators=8,
                     generator=torch.Generator(device=device).manual_seed(seed), **more)
def plain(p):
    for name, how in (("to_pandas", lambda: p.to_pandas().to_numpy(dtype=float)), ("as_subclass", lambda: p.as_subclass(torch.Tensor).float().cpu().numpy())):
        try: out = how(); print("read with", name); return out
        except Exception as err: print(name, "failed:", repr(err)[:200])
    raise RuntimeError("no way to read the answer")
t0 = time.time(); p = ask(0); print("answer:", type(p), getattr(p, "shape", None), getattr(p, "dtype", None), "|", round(time.time() - t0, 1), "s")
try: print(p.to_pandas().head(3))
except Exception as err: print("no frame:", repr(err)[:200])
a = plain(p); truth = df.target.to_numpy()[300:]; print("rows sum to", a.sum(1)[:3])
print("AUC of each column against target = 1:", [round(float(roc_auc_score(truth, a[:, j])), 4) for j in range(a.shape[1])])
b, c = plain(ask(0)), plain(ask(1))
print("same seed, largest difference:", float(abs(a - b).max()), "| other seed:", float(abs(a - c).max()), flush=True)

# keep real files only: Kaggle does not keep links
os.makedirs(W + "/hf"); hub = W + "/cache/hub"
for f in glob.glob(hub + "/**", recursive=True):
    rel = os.path.relpath(f, hub)
    if os.path.isfile(f) and "blobs" not in rel.split(os.sep) and ".locks" not in rel.split(os.sep):
        os.makedirs(os.path.dirname(W + "/hf/" + rel), exist_ok=True); shutil.copyfile(f, W + "/hf/" + rel)
shutil.rmtree(W + "/cache")
files = sorted(f for d in ("wheels", "hf") for f in glob.glob(f"{W}/{d}/**", recursive=True) if os.path.isfile(f))
manifest = {os.path.relpath(f, W).replace(os.sep, "/"): [os.path.getsize(f), sha(f)] for f in files}
json.dump({"packages": new, "files": manifest}, open(W + "/manifest.json", "w"), indent=1)
for k, (size, h) in manifest.items(): print(f"{size:>12} {h[:16]} {k}")
print("done:", len(manifest), "files,", round(sum(s for s, _ in manifest.values()) / 1e6), "MB")
'''

RUN = '''import base64, glob, hashlib, io, json, os, shutil, subprocess, sys, zipfile
R = "/tmp/p"
for d in ("data", "outputs"): os.makedirs(f"{R}/{d}")
zipfile.ZipFile(io.BytesIO(base64.b64decode("PAYLOAD"))).extractall(R)
os.symlink(os.path.dirname(glob.glob("/kaggle/input/**/train.csv", recursive=True)[0]), R + "/data/raw")
src = os.path.dirname(glob.glob("/kaggle/input/**/manifest.json", recursive=True)[0]); m = json.load(open(src + "/manifest.json"))
PINNED = HASHES
for name, h in PINNED.items():
    assert m["files"][name][1] == h, name   # the wheel and the weights are the ones recorded on the first fetch
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "--no-index", "--no-deps", "--find-links", src + "/wheels", *m["packages"]], check=True)
shutil.copytree(src + "/hf", "/tmp/hf/hub", ignore=shutil.ignore_patterns("small", "medium", "regressor.pt"))
env = {**os.environ, "HF_HOME": "/tmp/hf", "HF_HUB_OFFLINE": "1", **ENV}
try:
    subprocess.run([sys.executable, "-u", R + "/research/experiments/exp37.py"], check=True, env=env)
finally:
    # keep whatever was finished, even after an error
    for f in glob.glob(R + "/outputs/member_kumo*.npz"): shutil.copy(f, "/kaggle/working/")
'''


def metadata(slug, user, title, **more):
    return json.dumps({"id": f"{user}/{slug}", "title": title, "code_file": "run.py", "language": "python", "kernel_type": "script",
                       "is_private": True, "enable_gpu": True, "dataset_sources": [], "model_sources": [], **more}, indent=1)


# sha256 of the two files the test uses, as the first fetch of 1 January 2027 recorded them
HASHES = {
 "hf/models--nvidia--Kumo-Tabular/snapshots/3c3e10bbdb590ace29e7026847f92db3c603096d/large/classifier.pt": "cc21484316949641cc3d65a7bb6c36cdea854cc569435755ff23b850018ec613",
 "wheels/structured_data_models-0.4.0-py3-none-any.whl": "97f9422389a6dab2b26835a363d4f9630b05e7f599f07d40a08c0f9db017ef42"
}


def main(what, folder, user, env="{}"):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    if what == "fetch":
        code = FETCH.replace("PACKAGE", PACKAGE)
        meta = metadata(FILES, user, "Day 99 Kumo files", enable_internet=True, competition_sources=[], kernel_sources=[])
    else:
        b = io.BytesIO()
        with zipfile.ZipFile(b, "w", zipfile.ZIP_DEFLATED) as z:
            for f in [*(ROOT / "src/pfs99").glob("*.py"), *(ROOT / "research/experiments" / n for n in ("exp4.py", "exp37.py"))]:
                z.write(f, f.relative_to(ROOT).as_posix())
        # the payload goes in last: its text could contain the other two markers by chance
        code = RUN.replace("HASHES", json.dumps(HASHES)).replace("ENV", env).replace("PAYLOAD", base64.b64encode(b.getvalue()).decode())
        meta = metadata(TEST, user, "Day 99 Kumo fold test", enable_internet=False, competition_sources=["novartis-breastcancer"],
                        kernel_sources=[f"{user}/{FILES}"])
    (folder / "run.py").write_text(code, encoding="utf-8"); (folder / "kernel-metadata.json").write_text(meta)


if __name__ == "__main__":
    main(*sys.argv[1:])
