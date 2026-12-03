"""Part A: PPG -> stroke volume with subject-disjoint evaluation, conformal intervals, abstention.
Usage: python 02_partA_ppg_sv.py --vdb /content/vdb --out results"""
import argparse, json
import numpy as np, pandas as pd
from sklearn.linear_model import Ridge
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import HistGradientBoostingRegressor as HGB
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from calibppg.features import FEATURES
from calibppg.stats import reg_metrics, subject_bootstrap, conformal_q

SEED = 20261210
BASE = ["age", "male", "height", "weight", "bmi"]
SETS = {"base": BASE, "ppg": FEATURES, "base+ppg": BASE + FEATURES}
MODELS = {"mean_baseline": lambda: DummyRegressor(),
          "ridge": lambda: make_pipeline(StandardScaler(), Ridge(alpha=10.0)),
          "hgb": lambda: HGB(max_depth=3, learning_rate=0.05, max_iter=200, min_samples_leaf=40,
                             l2_regularization=1.0, random_state=SEED)}
ap = argparse.ArgumentParser(); ap.add_argument("--vdb", default="/content/vdb"); ap.add_argument("--out", default="results")
ap.add_argument("--boot", type=int, default=500); ap.add_argument("--reps", type=int, default=3)
a = ap.parse_args()
w = pd.read_csv(f"{a.out}/windows.csv"); c = pd.read_csv(f"{a.vdb}/cases.csv")
d = w.merge(c[["caseid", "subjectid", "age", "sex", "height", "weight", "bmi"]], on="caseid")
d["male"] = (d.sex == "M").astype(float); d["svi"] = d.sv / np.sqrt(d.height * d.weight / 3600)
d = d.dropna(subset=BASE + FEATURES + ["sv"]).reset_index(drop=True)
subj = np.unique(d.subjectid); rng = np.random.default_rng(SEED); rng.shuffle(subj)
test_s = set(subj[:int(0.2 * len(subj))])
te_m = d.subjectid.isin(test_s).values; dev, test = d[~te_m].reset_index(drop=True), d[te_m].reset_index(drop=True)
R = dict(n_windows=len(d), n_subjects=int(len(subj)), n_dev_subjects=int(dev.subjectid.nunique()),
         n_test_subjects=int(test.subjectid.nunique()), n_test_windows=len(test))


def oof(df, cols, make, target, group=True):
    X, y, g = df[cols].values.astype(float), df[target].values, df.subjectid.values
    s, n = np.zeros(len(df)), np.zeros(len(df))
    for r in range(a.reps):
        rr = np.random.default_rng(SEED + r)
        if group:
            u = np.unique(g); rr.shuffle(u); fm = {k: i % 5 for i, k in enumerate(u)}; f = np.array([fm[k] for k in g])
        else:
            f = rr.integers(0, 5, len(df))
        for k in range(5):
            tr, te = f != k, f == k
            s[te] += make().fit(X[tr], y[tr]).predict(X[te]); n[te] += 1
    return s / n


for target in ["sv", "svi"]:
    T = {}; P = {}; y, g = dev[target].values, dev.subjectid.values
    for sname, cols in SETS.items():
        for mname, make in MODELS.items():
            if mname == "mean_baseline" and sname != "base": continue
            p = oof(dev, cols, make, target); P[(sname, mname)] = p
            m = reg_metrics(y, p)
            _, lo, hi = subject_bootstrap(g, lambda i: np.abs(y[i] - p[i]).mean(), a.boot)
            m.update(mae_ci=[lo, hi]); T[f"{sname}|{mname}"] = m
    deltas = {}
    for mname in ["ridge", "hgb"]:
        p1, p0 = P[("base+ppg", mname)], P[("base", mname)]
        pt, lo, hi = subject_bootstrap(g, lambda i: np.abs(y[i] - p1[i]).mean() - np.abs(y[i] - p0[i]).mean(), a.boot)
        deltas[mname] = dict(delta_mae_base_plus_ppg_minus_base=pt, ci=[lo, hi])
    pn = P[("base", "mean_baseline")]
    for mname in ["ridge", "hgb"]:
        p0 = P[("base", mname)]
        pt, lo, hi = subject_bootstrap(g, lambda i: np.abs(y[i] - p0[i]).mean() - np.abs(y[i] - pn[i]).mean(), a.boot)
        deltas[mname + "_base_vs_mean"] = dict(delta_mae=pt, ci=[lo, hi])
    R[target] = dict(cv_dev=T, deltas=deltas)
    # locked test: fit on dev, predict test once
    LT = {}
    for sname, cols in SETS.items():
        for mname, make in MODELS.items():
            if mname == "mean_baseline" and sname != "base": continue
            p = make().fit(dev[cols].values.astype(float), y).predict(test[cols].values.astype(float))
            LT[f"{sname}|{mname}"] = reg_metrics(test[target].values, p)
    R[target]["locked_test"] = LT
    if target == "sv":
        # H1: random-window split vs subject-disjoint split (same model)
        pr = oof(dev, SETS["base+ppg"], MODELS["hgb"], "sv", group=False)
        R["H1_leakage"] = dict(subject_disjoint=reg_metrics(y, P[("base+ppg", "hgb")]), random_windows=reg_metrics(y, pr))
        # H3: split-conformal on locked test (calibration on held-out dev subjects)
        ds = np.unique(dev.subjectid); rng2 = np.random.default_rng(SEED + 1); rng2.shuffle(ds)
        cal_s = set(ds[:int(0.25 * len(ds))]); cm = dev.subjectid.isin(cal_s).values
        cols = SETS["base+ppg"]; mdl = MODELS["hgb"]().fit(dev.loc[~cm, cols].values.astype(float), dev.loc[~cm, "sv"].values)
        res = np.abs(dev.loc[cm, "sv"].values - mdl.predict(dev.loc[cm, cols].values.astype(float)))
        cal_sqi = dev.loc[cm, "sqi"].values; cuts = np.quantile(cal_sqi, [1 / 3, 2 / 3])
        qg = conformal_q(res); pt = mdl.predict(test[cols].values.astype(float)); rt = np.abs(test.sv.values - pt)
        tb = np.digitize(test.sqi.values, cuts); cb = np.digitize(cal_sqi, cuts)
        qm = [conformal_q(res[cb == k]) for k in range(3)]
        cov_m = np.array([rt[i] <= qm[tb[i]] for i in range(len(rt))])
        R["H3_conformal"] = dict(alpha=0.1, n_cal_windows=int(cm.sum()), q_global=qg,
                                 coverage_global=float((rt <= qg).mean()),
                                 coverage_global_by_sqi_tercile=[float((rt[tb == k] <= qg).mean()) for k in range(3)],
                                 coverage_mondrian=float(cov_m.mean()),
                                 coverage_mondrian_by_tercile=[float(cov_m[tb == k].mean()) for k in range(3)],
                                 half_width_mondrian_by_tercile=[float(q) for q in qm], n_test_by_tercile=[int((tb == k).sum()) for k in range(3)])
        # H4: abstention by SQI on pooled out-of-fold dev predictions
        p = P[("base+ppg", "hgb")]; order = np.argsort(-dev.sqi.values); ab = {}
        for frac in [1.0, 0.75, 0.5, 0.25]:
            keep = np.zeros(len(dev), bool); keep[order[:int(frac * len(dev))]] = True
            gk, yk, pk = g[keep], y[keep], p[keep]
            pt0, lo, hi = subject_bootstrap(g, lambda i: np.abs(y[i] - p[i]).mean(), a.boot) if frac == 1.0 else (None, None, None)
            ab[str(frac)] = dict(mae_kept=float(np.abs(yk - pk).mean()), n_kept=int(keep.sum()))
        R["H4_abstention_by_sqi"] = ab
        # abstention gain vs random with CI at 50% coverage
        keep50 = np.zeros(len(dev), bool); keep50[order[:len(dev) // 2]] = True
        def gain(i):
            kk = keep50[i]
            return np.abs(y[i] - p[i]).mean() - np.abs(y[i][kk] - p[i][kk]).mean()
        pt2, lo2, hi2 = subject_bootstrap(g, gain, a.boot); R["H4_abstention_by_sqi"]["gain_mae_at_50pct"] = dict(est=pt2, ci=[lo2, hi2])
json.dump(R, open(f"{a.out}/partA_results.json", "w"), indent=1)
print(json.dumps(R))
