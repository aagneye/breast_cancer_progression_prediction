import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import synth
from pfs99 import pipeline

ROOT = Path(__file__).parents[1]


@pytest.mark.parametrize("registry, trial", [("Blend", "TrialBlend"), ("Blend", "RmstTreesTrialBlend"),
                                             ("WideBlend", "WideBlend"), ("ConstantRisk", "TrialBlend"),
                                             ("Blend", "PanelBlend"), ("PanelBlend", "MixedTrialBlend"),
                                             ("Blend", "RecipeBlend"), ("RecipeBlend", "RecipeBlend"),
                                             ("ShiftCheckedRegistry", "FlagCheckedTrial"), ("RecipeBlend", "HedgedTrial"),
                                             ("RecipeBlend", "LiftedRecipe"), ("RecipeBlend", "FlagCheckedTrial"),
                                             ("RecipeBlend", "RecipeWithoutAge"), ("CheckedRegistry", "LiftedTrial")])
def test_built_notebook_runs_alone_and_writes_a_valid_submission(tmp_path, registry, trial):
    nb = tmp_path / "submission.ipynb"
    subprocess.run([sys.executable, ROOT / "scripts/build_notebook.py", nb, "--registry", registry,
                    "--trial", trial], check=True)
    data = tmp_path / "input"
    train, test = synth.make_split(n=250, seed=1), synth.make_split(n=40, seed=2, labels=False, trial_share=.4)
    for name, split in (("train", train), ("test", test)):
        (data / name).mkdir(parents=True)
        split["base"].to_csv(data / f"{name}.csv", index=False)
        for t in split:
            if t != "base":
                split[t].to_csv(data / name / f"{t}.csv", index=False)
    work = tmp_path / "work"
    work.mkdir()
    for cell in json.loads(nb.read_text(encoding="utf-8"))["cells"]:
        src = "".join(cell["source"])
        if cell["cell_type"] != "code":
            continue
        if src.startswith("%%writefile "):
            head, body = src.split("\n", 1)
            path = work / head.split(" ", 1)[1]
            path.parent.mkdir(exist_ok=True)
            path.write_text(body, encoding="utf-8")
        else:
            (work / "main.py").write_text(src, encoding="utf-8")
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"} | {"PFS99_DATA": str(data)}
    out = subprocess.run([sys.executable, "main.py"], cwd=work, env=env, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    sub = pd.read_csv(work / "submission.csv")
    assert set(sub["USUBJID"]) == set(test["base"]["USUBJID"]) and sub["prediction"].notna().all()
    assert not [i for i in test["base"]["USUBJID"] if i in out.stdout], "patient IDs must not be printed"
    loaded = [pipeline.load_split(data, n) for n in ("train", "test")]
    expected = pipeline.predict(*loaded, registry=getattr(pipeline, registry), trial=getattr(pipeline, trial))
    np.testing.assert_allclose(sub.set_index("USUBJID")["prediction"].reindex(expected.index), expected, atol=1e-6)


def _builder():
    import importlib.util
    spec = importlib.util.spec_from_file_location("build_notebook", ROOT / "scripts" / "build_notebook.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("name", ["LeanRegistry", "HedgedRegistry"])
def test_intro_of_a_mixed_registry_blend_names_the_members_of_both_blends(name):
    text = _builder().REGISTRY_TEXT[name]
    assert "pair ranker" in text and "Cox-loss boosted trees" in text and "below" not in text


@pytest.mark.parametrize("name, amount", [("LiftedHedgedTrial", "0.3"), ("HalfLiftedRecipe", "0.25"),
                                          ("HalfLiftedHedgedTrial", "0.15")])
def test_builder_describes_every_lifted_trial_blend_with_its_amount(name, amount):
    text = _builder().TRIAL_TEXT[name]
    assert amount + " standard deviations" in text and hasattr(pipeline, name)
