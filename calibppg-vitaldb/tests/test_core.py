import numpy as np
from calibppg.features import feats, FS2
from calibppg.stats import conformal_q, subject_bootstrap, reg_metrics


def synth(hr=72, noise=0.02, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(0, 10, 1 / FS2)
    ph = (t * hr / 60) % 1
    x = np.exp(-((ph - 0.2) / 0.08) ** 2) + 0.4 * np.exp(-((ph - 0.5) / 0.1) ** 2)
    return x + noise * rng.standard_normal(len(t))


def test_hr_recovered():
    f = feats(synth(72))
    assert f is not None and abs(f["hr"] - 72) < 3 and f["sqi"] > 0.7


def test_noise_lowers_sqi():
    assert feats(synth(72, 0.3))["sqi"] < feats(synth(72, 0.01))["sqi"]


def test_flat_rejected():
    f = feats(np.zeros(1000) + 1e-9 * np.random.default_rng(0).standard_normal(1000))
    assert f is None or f["sqi"] < 0.6


def test_conformal_coverage():
    rng = np.random.default_rng(1)
    cal, te = np.abs(rng.standard_normal(2000)), np.abs(rng.standard_normal(20000))
    assert abs((te <= conformal_q(cal, 0.1)).mean() - 0.9) < 0.02


def test_bootstrap_groups():
    g = np.repeat(np.arange(20), 5); y = np.random.default_rng(0).standard_normal(100)
    pt, lo, hi = subject_bootstrap(g, lambda i: y[i].mean(), boot=200)
    assert lo <= pt <= hi


def test_metrics_perfect():
    y = np.arange(10.0)
    assert reg_metrics(y, y)["r2"] == 1.0
