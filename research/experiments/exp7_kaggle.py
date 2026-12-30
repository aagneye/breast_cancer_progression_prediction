"""Pack exp7 into a private Kaggle script with a GPU and internet: python exp7_kaggle.py <folder> <kaggle user>.
Then: kaggle kernels push -p <folder>. It is a test, not a submission. Downloads are checked by hash."""
import base64, io, json, sys, zipfile
from pathlib import Path

ROOT = Path(__file__).parents[2]
RUN = '''import base64, glob, hashlib, io, os, shutil, subprocess, sys, urllib.request, zipfile
R = "/tmp/p"
for d in ("data", "outputs", "external/mitra", "external/mitra2", "external/autogluon"): os.makedirs(f"{R}/{d}")
zipfile.ZipFile(io.BytesIO(base64.b64decode("PAYLOAD"))).extractall(R)
os.symlink(os.path.dirname(glob.glob("/kaggle/input/**/train.csv", recursive=True)[0]), R + "/data/raw")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "einx", "loguru", "lifelines", "einops", "safetensors"], check=True)
def get(url, path, sha=None):
    urllib.request.urlretrieve(url, path)
    if sha: assert hashlib.sha256(open(path, "rb").read()).hexdigest() == sha, path
for folder, repo, sha in (
        ("mitra", "mitra-classifier/resolve/c425e9fa0910a6be1c494321792e7ba2a1367b1a", "e06a055e91a3baeffc37f9cf634d9e69a27d904b6686131dc3b702f9c0126b19"),
        ("mitra2", "mitra-classifier-2/resolve/edada0d20759c58ada8c8605c25f22f6e98ea5f0", "5ffab0e2cf52f61c5b7c7eb1e8542996736d1023a0212190cc09abc2119a1e09")):
    for f, h in (("config.json", None), ("model.safetensors", sha)):
        get(f"https://huggingface.co/autogluon/{repo}/{f}", f"{R}/external/{folder}/{f}", h)
get("https://files.pythonhosted.org/packages/1d/cf/253c2814211059164793754d15ea8909a39b0b7563965d8046fe20c57404/autogluon_tabular-1.6.4-py3-none-any.whl",
    "/tmp/w.whl", "f3fc6e4ee0baf16c1d7558b4c386ba540fb77669e0f9a3dedf58d213962b7746")
z = zipfile.ZipFile("/tmp/w.whl"); z.extractall(R + "/external/autogluon/x", [n for n in z.namelist() if "/mitra/" in n])
try:
    subprocess.run([sys.executable, "-u", R + "/research/experiments/exp7.py", "mitra", "mitra2"],
                   check=True, env={**os.environ, "MITRA_SECONDS": "6000"})
finally:
    # keep whatever was finished, even after an error
    if os.path.exists(R + "/outputs/member_mitra.npz"): shutil.copy(R + "/outputs/member_mitra.npz", "/kaggle/working/")
'''

def main(folder, user):
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w", zipfile.ZIP_DEFLATED) as z:
        for f in [*(ROOT / "src/pfs99").glob("*.py"), *(ROOT / "research/experiments" / n for n in ("exp4.py", "exp7.py"))]:
            z.write(f, f.relative_to(ROOT).as_posix())
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    (folder / "run.py").write_text(RUN.replace("PAYLOAD", base64.b64encode(b.getvalue()).decode()), encoding="utf-8")
    (folder / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{user}/day-99-extra-voter-test", "title": "Day 99 extra voter test", "code_file": "run.py",
        "language": "python", "kernel_type": "script", "is_private": True, "enable_gpu": True,
        "enable_internet": True, "competition_sources": ["novartis-breastcancer"], "dataset_sources": [],
        "kernel_sources": [], "model_sources": []}, indent=1))

if __name__ == "__main__":
    main(*sys.argv[1:])
