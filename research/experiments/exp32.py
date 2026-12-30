"""Calibration for a check that will run inside the Kaggle notebook: can a classifier tell hidden registry patients
from training patients by their columns alone? Here both groups come from the training patients, so we know the
truth. "No difference": a random third is called "hidden". "Shifted": the hidden third is drawn with a preference
for a kind of patient. The classifier's cross-validated AUC is the number the notebook would act on.
Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import np, pd
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict

F, t, e = exp4.data()
X = F.fillna(F.median()).fillna(0).to_numpy(float); X = X[:, X.std(0) > 0]
def auc(hidden, seed):
    clf = ExtraTreesClassifier(300, min_samples_leaf=5, max_features=0.2, n_jobs=4, random_state=seed)
    p = cross_val_predict(clf, X, hidden, cv=StratifiedKFold(5, shuffle=True, random_state=seed), method="predict_proba")[:, 1]
    return roc_auc_score(hidden, p)
def draw(weight, rng):
    p = weight / weight.sum(); h = np.zeros(len(t), int); h[rng.choice(len(t), len(t) // 3, replace=False, p=p)] = 1; return h
tables = (F[[c for c in F if c.startswith("schedule__")]] > 0).all(axis=1).to_numpy()
visits = F[[c for c in F if c.startswith("schedule__")]].sum(axis=1).to_numpy()
CASES = {"no difference": np.ones(len(t)), "hidden patients 1.5 times as likely to have all visit tables filled": np.where(tables, 1.5, 1.0),
         "2 times as likely": np.where(tables, 2.0, 1.0), "2 times as likely to be de novo": np.where(F["disease__denovo"] == 1, 2.0, 1.0),
         "2 times as likely to have many visits (top half)": np.where(visits > np.median(visits), 2.0, 1.0), "2 times as likely to be in the later half of follow-up (a time split)": np.where(t > np.median(t), 2.0, 1.0)}
rows = []
for name, w in CASES.items():
    a = [auc(draw(w, np.random.default_rng(s)), s) for s in range(12 if name == "no difference" else 6)]
    rows.append({"case": name, "AUC mean": np.mean(a), "lowest": np.min(a), "highest": np.max(a), "SD": np.std(a)})
print(f"columns used: {X.shape[1]}"); print(pd.DataFrame(rows).set_index("case").round(3).to_string())
