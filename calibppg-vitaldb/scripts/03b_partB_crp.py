"""Part B: do device-derived cardiac-function measures add information on preop CRP beyond clinical variables?
(mirrors EchoCRP-UQ). Usage: python 03b_partB_crp.py --out results"""
import argparse, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier as HGBC
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
from calibppg.stats import clf_metrics

SEED = 20261210
A = ["age", "male", "bmi", "asa", "emop", "preop_htn", "preop_dm"]
B = A + ["preop_hb", "preop_alb", "preop_cr", "preop_plt", "preop_na", "preop_k", "preop_gluc", "preop_ast", "preop_alt", "preop_bun"]
C = ["sv_med", "svi_med"]
SETS = {"A": A, "A+cardiac": A + C, "B": B, "B+cardiac": B + C, "cardiac_only": C}
MODELS = {"logreg": lambda: make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(), LogisticRegression(C=0.1, max_iter=3000)),
          "hgb": lambda: HGBC(max_depth=3, learning_rate=0.05, max_iter=150, min_samples_leaf=15, l2_regularization=1.0, random_state=SEED)}
ap = argparse.ArgumentParser(); ap.add_argument("--out", default="results")
ap.add_argument("--reps", type=int, default=5); ap.add_argument("--boot", type=int, default=1000)
a = ap.parse_args()
t = pd.read_csv(f"{a.out}/crp_table.csv"); t["emop"] = pd.to_numeric(t.emop, errors="coerce")
for col in ["asa", "preop_htn", "preop_dm"]: t[col] = pd.to_numeric(t[col], errors="coerce")
t = t[t.sv_med.notna()].reset_index(drop=True)
R = dict(n=len(t), crp_mgdl_quantiles=t.crp_mgdl.quantile([.05, .25, .5, .75, .95]).round(3).tolist(),
         crp_dt_days_median=float(t.crp_dt.median() / 86400))


def boot_delta(y, p1, p0):
    r = np.random.default_rng(SEED); n = len(y); v = []
    for _ in range(a.boot):
        i = r.integers(0, n, n)
        if y[i].min() == y[i].max(): continue
        v.append(roc_auc_score(y[i], p1[i]) - roc_auc_score(y[i], p0[i]))
    return float(np.mean(v)), [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


for thr, tag in [(0.5, "crp_gt_0.5mgdl_(5mgL)"), (1.0, "crp_gt_1.0mgdl_(10mgL)")]:
    y = (t.crp_mgdl > thr).astype(int).values
    out = dict(events=int(y.sum()), non_events=int((1 - y).sum()), models={})
    if min(y.sum(), (1 - y).sum()) < 30:
        out["skipped"] = "too few events or non-events"; R[tag] = out; continue
    for mname, make in MODELS.items():
        P = {}
        for sname, cols in SETS.items():
            X = t[cols].values.astype(float); s, n = np.zeros(len(t)), np.zeros(len(t))
            for tr, te in RepeatedStratifiedKFold(n_splits=5, n_repeats=a.reps, random_state=SEED).split(X, y):
                s[te] += make().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]; n[te] += 1
            P[sname] = s / n
        res = {k: clf_metrics(y, p) for k, p in P.items()}
        res["delta_auroc"] = {"A+cardiac_vs_A": dict(zip(["mean", "ci"], boot_delta(y, P["A+cardiac"], P["A"]))),
                              "B+cardiac_vs_B": dict(zip(["mean", "ci"], boot_delta(y, P["B+cardiac"], P["B"])))}
        out["models"][mname] = res
    R[tag] = out
# adjusted association (HC3): svi_med ~ log10(CRP) + covariates
d = t.dropna(subset=["svi_med", "crp_mgdl", "age", "male", "bmi", "asa", "emop"]); d = d[d.crp_mgdl > 0]
X = np.column_stack([np.ones(len(d)), np.log10(d.crp_mgdl), d.age, d.male, d.bmi, d.asa, d.emop]); yv = d.svi_med.values
XtXi = np.linalg.pinv(X.T @ X); beta = XtXi @ X.T @ yv; h = np.einsum("ij,jk,ik->i", X, XtXi, X)
e = (yv - X @ beta) / (1 - h); cov = XtXi @ (X.T * e ** 2) @ X @ XtXi; se = np.sqrt(np.diag(cov))
R["association_svi_vs_log10crp"] = dict(n=len(d), beta_per_log10_unit=float(beta[1]), ci=[float(beta[1] - 1.96 * se[1]), float(beta[1] + 1.96 * se[1])],
                                        spearman_unadjusted=float(spearmanr(d.svi_med, d.crp_mgdl)[0]))
json.dump(R, open(f"{a.out}/partB_results.json", "w"), indent=1)
print(json.dumps(R))
