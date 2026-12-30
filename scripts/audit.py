"""Data audit. Prints aggregates only; any group smaller than 10 patients is hidden.

    python scripts/audit.py data/raw"""
import sys
from pathlib import Path

ROOT = Path(__file__).parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

import numpy as np
import pandas as pd

from pfs99 import schema
from pfs99.features import block, build_features
from pfs99.metric import c_index
from pfs99.models import CORE
from pfs99.pipeline import load_split
from pfs99.validation import followup_link

path = sys.argv[1] if len(sys.argv) > 1 else "data/raw"
if path == "synthetic":
    import synth
    split = synth.make_split(n=1146, seed=0)
else:
    split = load_split(path, "train")
base = split["base"]
t, e = base["PROGRESSDAY"].to_numpy(), base["PROGRESS"].to_numpy()

print("1. SCHEMA")
print("  missing columns:", sorted(set(schema.TRAIN_COLUMNS) - set(base)) or "none",
      "| unexpected:", sorted(set(base) - set(schema.TRAIN_COLUMNS)) or "none")
print(f"  patients {len(base)}, duplicate IDs {base['USUBJID'].duplicated().sum()}, events {e.sum()} ({e.mean():.1%}),"
      f" days {t.min()} to {t.max()}, studies {base['STUDYTYPE'].unique().tolist()}")
print("  constant columns:", int((base.nunique(dropna=False) == 1).sum()))

print("\n2. DAY-99 CHECK. Rows after day 99 per table (should be 0):")
for name, cols in schema.TABLES.items():
    days = [c for c in cols if c.endswith("DAY")]
    print(f"  {name:9s} rows {len(split[name]):6d}  patients {split[name]['USUBJID'].nunique():5d}  "
          f"after day 99: {int((split[name][days] > schema.LANDMARK).any(axis=1).sum())}")
print("  Undated columns against follow-up among censored patients. A clear positive link would mean"
      "\n  the column kept counting after day 99 and leaks the outcome:")
for c in [*schema.COUNT_FAMILIES, "AEACNRIB"]:
    v = base[c].notna().astype(int) if c == "AEACNRIB" else base[c].fillna(0)
    r = followup_link(v, t, e)
    print(f"  {c:9s} censored {r['censored']:+.3f}   progressed {r['progressed']:+.3f}   (noise is about +/-0.09)")

print("\n3. ONE FEATURE AT A TIME (C-index, 0.5 = no signal; noise is about +/-0.025)")
F = build_features(split)
rows = []
for c in F:
    v = F[c]
    if block(c) == "sparse" or v.notna().sum() < 100 or v.nunique() < 2:
        continue
    small = v.nunique() == 2 and v.value_counts().min() < 10
    ok = v.notna().to_numpy()
    rows.append((c, "core" if block(c) in CORE else "", f"{v.isna().mean():.0%}",
                 "<10" if small else int((v.fillna(0) != 0).sum()),
                 np.nan if small else c_index(t[ok], e[ok], v[ok])))
out = pd.DataFrame(rows, columns=["feature", "set", "missing", "nonzero", "C"]).set_index("feature")
print(out.loc[(out["C"] - .5).abs().sort_values(ascending=False).index].round(3).to_string())
