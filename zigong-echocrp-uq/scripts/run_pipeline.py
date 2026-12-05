#!/usr/bin/env python3
"""EchoCRP-UQ pipeline on Zigong HF v1.3. RUN LOCALLY. Prints/saves aggregates only.
Usage:  python run_pipeline.py --dir <folder with dat.csv> --out results [--dry-run] [--reps 3] [--boot 500]
Pre-specified (see preregistration.md): fixed hyperparameters, no tuning, seed fixed.
"""
import argparse, json, os, re, warnings
import numpy as np, pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold, train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss

warnings.filterwarnings("ignore")
SEED = 20261210
CRP, ID = "high.sensitivity.protein", "inpatient.number"
PRIMARY_THR, SENS_THR = 10.0, 5.0

EXCL_RE = re.compile(r"death|readmi|re\.?admission|discharge|outcome|emergency|^Unnamed|admission\.date|glasgow|GCS|^eye\.opening$|^verbal\.response$|^movement$", re.I)
BASE_RE = re.compile(r"(age\w*|gender|BMI|weight|height|body\.temperature|pulse|respiration|systolic\.blood\.pressure|"
                     r"diastolic\.blood\.pressure|map|admission\.way|type\.of\.heart\.failure|"
                     r"NYHA\.cardiac\.function\.classification|Killip\.grade|visit\.times)", re.I)
COMORB_RE = re.compile(r"obstructive|renal\.failure|myocardial|congestive|peripheral.?vascular|cerebrovascular|dementia|copd|chronic.?pulmonary|"
                       r"connective|peptic|diabetes|kidney|hemiplegia|leuk|lymphoma|tumou?r|liver.?disease|^aids$|CCI|charlson", re.I)
ECHO_RE = re.compile(r"LVEF|ejection|end.?diastolic|mitral|^EA$|tricuspid", re.I)
THREE_RE = re.compile(r"end.?diastolic|mitral.*EMS|tricuspid.*(vel|speed)", re.I)


# ---------------- features ----------------
def build(d, cols):
    parts = []
    for c in cols:
        s = d[c]; nn = s.notna().sum()
        num = pd.to_numeric(s, errors="coerce")
        if nn and num.notna().sum() >= 0.95 * nn:
            parts.append(num.rename(c))
        elif nn and s.nunique() <= 10:
            parts.append(pd.get_dummies(s.where(s.notna()), prefix=c, dtype=float))
    return pd.concat(parts, axis=1) if parts else pd.DataFrame(index=d.index)

def groups(d):
    cols = [c for c in d.columns if c not in (CRP, ID) and not EXCL_RE.search(c)]
    echo = [c for c in cols if ECHO_RE.search(c)]
    rest = [c for c in cols if c not in echo]
    base = [c for c in rest if BASE_RE.fullmatch(c)]
    comorb = [c for c in rest if COMORB_RE.search(c) and c not in base]
    labs = []
    for c in rest:
        if c in base or c in comorb: continue
        s = d[c]
        if s.notna().mean() < 0.10 or s.nunique(dropna=True) < 2: continue
        if pd.to_numeric(s, errors="coerce").notna().sum() < 0.95 * s.notna().sum(): continue
        labs.append(c)
    three = [c for c in echo if THREE_RE.search(c)]
    return dict(base=base, comorb=comorb, labs=labs, echo=echo, three=three)

# ---------------- models ----------------
def lr():
    return make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(),
                         LogisticRegression(C=0.1, max_iter=3000))
def hgb():
    return HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=150, min_samples_leaf=20,
                                          l2_regularization=1.0, random_state=SEED)
MODELS = {"logreg": lr, "hgb": hgb}

# ---------------- metrics ----------------
def ece(y, p, bins=10):
    q = np.quantile(p, np.linspace(0, 1, bins + 1)); q[-1] += 1e-9
    idx = np.clip(np.searchsorted(q, p, side="right") - 1, 0, bins - 1)
    return float(sum(abs(y[idx == b].mean() - p[idx == b].mean()) * (idx == b).mean() for b in range(bins) if (idx == b).any()))

def metrics(y, p):
    return dict(auroc=float(roc_auc_score(y, p)), auprc=float(average_precision_score(y, p)),
                brier=float(brier_score_loss(y, p)), ece=ece(y, p))

def oof(X, y, make, reps, seed=SEED):
    X = X.values.astype(float); n = len(y); s = np.zeros(n); c = np.zeros(n)
    for tr, te in RepeatedStratifiedKFold(n_splits=5, n_repeats=reps, random_state=seed).split(X, y):
        m = make().fit(X[tr], y[tr]); s[te] += m.predict_proba(X[te])[:, 1]; c[te] += 1
    return s / c

def boot_ci(y, preds, boot, seed=SEED):
    """preds: dict name->prob. Returns auroc CI per name and delta CI vs first name (paired, same resamples)."""
    r = np.random.default_rng(seed); n = len(y); names = list(preds)
    A = {k: [] for k in names}
    for _ in range(boot):
        i = r.integers(0, n, n)
        if y[i].min() == y[i].max(): continue
        for k in names: A[k].append(roc_auc_score(y[i], preds[k][i]))
    out = {k: [float(np.percentile(A[k], 2.5)), float(np.percentile(A[k], 97.5))] for k in names}
    ref = names[0]; delta = {}
    for k in names[1:]:
        dd = np.array(A[k]) - np.array(A[ref]); delta[k] = dict(
            mean=float(dd.mean()), ci=[float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5))])
    return out, delta

def compare(name, d, mask, y_all, sets, args, weights=None):
    """sets: ordered dict label->DataFrame (first is reference). Returns result dict."""
    y = y_all[mask].values.astype(int); n = int(len(y))
    res = dict(n=n, events=int(y.sum()), non_events=int(n - y.sum()), models={})
    if n < 60 or y.sum() < 15 or (n - y.sum()) < 15:
        res["skipped"] = "too few events/non-events"; return res
    for mname, make in MODELS.items():
        preds = {lab: oof(X[mask.values], y, make, args.reps) for lab, X in sets.items()}
        ci, delta = boot_ci(y, preds, args.boot)
        res["models"][mname] = {lab: dict(**metrics(y, p), auroc_ci=ci[lab]) for lab, p in preds.items()}
        res["models"][mname]["delta_auroc_vs_" + list(sets)[0]] = delta
        if weights is not None:
            w = weights[mask.values]
            for lab, p in preds.items():
                res["models"][mname][lab]["auroc_ipw"] = float(roc_auc_score(y, p, sample_weight=w))
        res["_preds_" + mname] = preds
    res["_y"] = y
    return res

def conformal(Xtr, ytr, Xte, yte, make, alpha=0.1, seed=SEED):
    Xp, Xc, yp, yc = train_test_split(Xtr, ytr, test_size=0.25, stratify=ytr, random_state=seed)
    m = make().fit(Xp, yp)
    pc = m.predict_proba(Xc)[:, 1]; sc = np.where(yc == 1, 1 - pc, pc)
    k = int(np.ceil((len(sc) + 1) * (1 - alpha))); q = np.sort(sc)[min(k, len(sc)) - 1]
    pt = m.predict_proba(Xte)[:, 1]
    inc1, inc0 = (1 - pt) <= q, pt <= q
    cover = np.where(yte == 1, inc1, inc0)
    size = inc1.astype(int) + inc0.astype(int)
    return dict(alpha=alpha, coverage=float(cover.mean()), mean_set_size=float(size.mean()),
                frac_singleton=float((size == 1).mean()), frac_both=float((size == 2).mean()), n_test=int(len(yte)))

def locked_test(X, y, args):
    out = {}
    tr, te = train_test_split(np.arange(len(y)), test_size=0.25, stratify=y, random_state=SEED)
    Xv = X.values.astype(float)
    for mname, make in MODELS.items():
        m = make().fit(Xv[tr], y[tr]); p = m.predict_proba(Xv[te])[:, 1]
        ci, _ = boot_ci(y[te], {"m": p}, args.boot)
        out[mname] = dict(**metrics(y[te], p), auroc_ci=ci["m"], n_test=int(len(te)),
                          conformal=conformal(Xv[tr], y[tr], Xv[te], y[te], make))
    return out

def reliability(path, y, preds_by_label, min_bin=10):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.figure(figsize=(5, 5)); plt.plot([0, 1], [0, 1], "k:", lw=1)
    for lab, p in preds_by_label.items():
        q = np.quantile(p, np.linspace(0, 1, 6)); q[-1] += 1e-9
        idx = np.clip(np.searchsorted(q, p, side="right") - 1, 0, 4)
        pts = [(p[idx == b].mean(), y[idx == b].mean()) for b in range(5) if (idx == b).sum() >= min_bin]
        if pts: plt.plot(*zip(*pts), "o-", label=lab)
    plt.xlabel("Mean predicted P(CRP elevated)"); plt.ylabel("Observed fraction"); plt.legend(fontsize=7)
    plt.title("Out-of-fold calibration (primary, 5 quantile bins)"); plt.tight_layout(); plt.savefig(path, dpi=150); plt.close()

# ---------------- main ----------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="."); ap.add_argument("--out", default="results")
    ap.add_argument("--reps", type=int, default=3); ap.add_argument("--boot", type=int, default=500)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    d = pd.read_csv(os.path.join(args.dir, "dat.csv"), low_memory=False)
    g = groups(d)
    print({k: len(v) for k, v in g.items()})
    for k, v in g.items(): print(f"[{k}] " + ", ".join(v))
    if args.dry_run: print("dry run only: confirm groups above before running the full pipeline."); return
    os.makedirs(args.out, exist_ok=True)
    crp = pd.to_numeric(d[CRP], errors="coerce"); obs = crp.notna()
    XA = build(d, g["base"] + g["comorb"]); XB = build(d, g["base"] + g["comorb"] + g["labs"])
    XE = build(d, g["echo"]); XE3 = build(d, g["three"])
    flags = pd.DataFrame({f"{c}__present": pd.to_numeric(d[c], errors="coerce").notna().astype(float) for c in g["echo"]})
    anyecho = XE.notna().any(axis=1) if len(XE.columns) else pd.Series(False, index=d.index)
    all3 = XE3.notna().all(axis=1) if len(XE3.columns) else pd.Series(False, index=d.index)

    # selection weights: P(CRP observed | A) via logistic regression, clipped
    pobs = oof(XA, obs.values.astype(int), lr, 1)
    w_all = 1 / np.clip(pobs, np.quantile(pobs, .01), 1)
    R = dict(meta=dict(seed=SEED, reps=args.reps, boot=args.boot, n_rows=int(len(d)), n_unique_ids=int(d[ID].nunique()),
                       n_crp_observed=int(obs.sum()), groups={k: len(v) for k, v in g.items()},
                       echo_any_among_crp=int((obs & anyecho).sum()), echo_3_complete_among_crp=int((obs & all3).sum()),
                       selection_model_auroc=float(roc_auc_score(obs.astype(int), pobs))))
    for thr, tag in ((PRIMARY_THR, "primary"), (SENS_THR, "sensitivity")):
        y_all = (crp > thr).astype(float).where(obs)
        yy = y_all.fillna(0)
        T = {}
        # P1: routine-data model, all CRP-observed
        T["P1_routine"] = compare("P1", d, obs, yy, {"A_vitals_comorb": XA, "B_plus_labs": XB}, args, w_all)
        # P2: echo add-on among CRP + any echo
        S2 = {"A": XA, "A+echo": pd.concat([XA, XE], axis=1), "A+echo_present_flags_only": pd.concat([XA, flags], axis=1),
              "B": XB, "B+echo": pd.concat([XB, XE], axis=1)}
        m2 = obs & anyecho
        T["P2_echo_addon_any_echo"] = compare("P2", d, m2, yy, S2, args, w_all)
        # P2b: informative missingness among all CRP-observed (echo flags only vs A)
        T["P2b_echo_flags_all_crp"] = compare("P2b", d, obs, yy, {"A": XA, "A+echo_present_flags_only": pd.concat([XA, flags], axis=1)}, args, w_all)
        # P3: complete 3-feature subset (exploratory)
        m3 = obs & all3
        T["P3_complete_3echo"] = compare("P3", d, m3, yy, {"A": XA, "A+3echo": pd.concat([XA, XE3], axis=1)}, args, w_all)
        if tag == "primary":
            yv = yy[obs].values.astype(int)
            T["P1_locked_test_A"] = locked_test(XA[obs.values], yv, args)
            T["P1_locked_test_B"] = locked_test(XB[obs.values], yv, args)
            P = T["P1_routine"]
            if "_preds_logreg" in P:
                pl = {f"{m}:{lab}": p for m in MODELS for lab, p in P["_preds_" + m].items()}
                reliability(os.path.join(args.out, "calibration_primary.png"), P["_y"], pl)
        for v in T.values():
            if isinstance(v, dict):
                for k in [k for k in v if k.startswith("_")]: v.pop(k)
        R[f"{tag}_crp_gt_{thr:g}"] = T
    with open(os.path.join(args.out, "results.json"), "w") as f: json.dump(R, f, indent=1)
    print("saved", os.path.join(args.out, "results.json"), "(aggregates only; no patient rows)")

if __name__ == "__main__":
    main()
