"""Metrics, subject-level bootstrap, split-conformal utilities."""
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss


def reg_metrics(y, p):
    r = y - p
    ss = ((y - y.mean()) ** 2).sum()
    return dict(mae=float(np.abs(r).mean()), rmse=float(np.sqrt((r ** 2).mean())),
                r2=float(1 - (r ** 2).sum() / ss), r=float(np.corrcoef(y, p)[0, 1]))


def subject_bootstrap(groups, fn, boot=500, seed=0):
    """fn(index_array) -> float. Resamples whole subjects. Returns (point, lo, hi)."""
    rng = np.random.default_rng(seed)
    u = np.unique(groups)
    members = {g: np.flatnonzero(groups == g) for g in u}
    vals = []
    for _ in range(boot):
        pick = rng.choice(u, len(u), replace=True)
        vals.append(fn(np.concatenate([members[g] for g in pick])))
    vals = np.array(vals)
    return float(fn(np.arange(len(groups)))), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def conformal_q(abs_resid, alpha=0.1):
    n = len(abs_resid)
    k = int(np.ceil((n + 1) * (1 - alpha)))
    return float(np.sort(abs_resid)[min(k, n) - 1])


def ece(y, p, bins=10):
    q = np.quantile(p, np.linspace(0, 1, bins + 1)); q[-1] += 1e-9
    i = np.clip(np.searchsorted(q, p, side="right") - 1, 0, bins - 1)
    return float(sum(abs(y[i == b].mean() - p[i == b].mean()) * (i == b).mean() for b in range(bins) if (i == b).any()))


def clf_metrics(y, p):
    return dict(auroc=float(roc_auc_score(y, p)), auprc=float(average_precision_score(y, p)),
                brier=float(brier_score_loss(y, p)), ece=ece(y, p))
