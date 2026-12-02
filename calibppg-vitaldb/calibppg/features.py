"""PPG window features and VitalDB access (open data, https://api.vitaldb.net)."""
import io, gzip, urllib.request
import numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks, decimate
from scipy.stats import skew, kurtosis

_trap = getattr(np, "trapezoid", None) or np.trapz

API = "https://api.vitaldb.net/"
FS, WIN, DEC = 500, 10, 5
FS2 = FS // DEC
SOS = butter(3, [0.5, 8], btype="band", fs=FS2, output="sos")
FEATURES = ["hr", "sdnn", "rmssd", "amp", "amp_cv", "rise", "rise_frac", "width50", "area_norm",
            "maxslope", "skew", "kurt", "sqi"]


def fetch(tid):
    b = urllib.request.urlopen(API + tid, timeout=600).read()
    try:
        b = gzip.decompress(b)
    except Exception:
        pass
    return pd.read_csv(io.BytesIO(b))


def feats(x):
    """x: band-passed 10 s window at 100 Hz. Returns dict of features or None if unusable."""
    pk, _ = find_peaks(x, distance=int(0.33 * FS2), prominence=0.3 * np.std(x))
    if len(pk) < 7:
        return None
    ibi = np.diff(pk) / FS2
    if ibi.min() < 0.33 or ibi.max() > 1.5:
        return None
    feet = [pk[j] + int(np.argmin(x[pk[j]:pk[j + 1]])) for j in range(len(pk) - 1)]
    amps, rises, durs, w50, area, slope, beats = [], [], [], [], [], [], []
    for k in range(len(feet) - 1):
        a, b, p = feet[k], feet[k + 1], pk[k + 1]
        seg = x[a:b + 1]
        amp = x[p] - x[a]
        if amp <= 0 or len(seg) < 10:
            continue
        amps.append(amp); rises.append((p - a) / FS2); durs.append((b - a) / FS2)
        w50.append(np.sum(seg > x[a] + 0.5 * amp) / FS2)
        area.append(_trap(seg - seg.min()) / FS2 / (amp * durs[-1]))
        slope.append(np.max(np.diff(x[a:p + 1])) * FS2 / amp)
        s = np.interp(np.linspace(0, len(seg) - 1, 100), np.arange(len(seg)), seg)
        beats.append((s - s.min()) / (np.ptp(s) + 1e-9))
    if len(beats) < 5:
        return None
    B = np.array(beats); tmpl = B.mean(0)
    sqi = float(np.mean([np.corrcoef(b, tmpl)[0, 1] for b in B]))
    amps, rises, durs = np.array(amps), np.array(rises), np.array(durs)
    return dict(hr=60 / ibi.mean(), sdnn=float(ibi.std()), rmssd=float(np.sqrt(np.mean(np.diff(ibi) ** 2))),
                amp=float(amps.mean()), amp_cv=float(amps.std() / amps.mean()), rise=float(rises.mean()),
                rise_frac=float((rises / durs).mean()), width50=float(np.mean(w50)),
                area_norm=float(np.mean(area)), maxslope=float(np.mean(slope)),
                skew=float(skew(x)), kurt=float(kurtosis(x)), sqi=sqi)


def window_features(raw500):
    """raw500: 12 s of raw PPG at 500 Hz (1 s margin each side). Returns features or None."""
    y = decimate(raw500.astype(np.float64), DEC, zero_phase=True)
    z = sosfiltfilt(SOS, y)[FS2:FS2 * (WIN + 1)]
    return feats(z)


def case_windows(caseid, tid_ppg, tid_sv, n_win=30, seed=0):
    rng = np.random.default_rng(seed + int(caseid))
    sv = fetch(tid_sv).dropna()
    sv = sv[(sv.iloc[:, 1] >= 20) & (sv.iloc[:, 1] <= 200)]
    ppg = fetch(tid_ppg)
    tcol = ppg.iloc[:, 0].values
    idx = np.flatnonzero(~np.isnan(tcol))
    if len(idx) == 0 or len(sv) == 0:
        return []
    t0 = tcol[idx[0]] - idx[0] / FS
    x = ppg.iloc[:, 1].values.astype(np.float32)
    tend = t0 + len(x) / FS
    cand = sv[(sv.iloc[:, 0] >= t0 + 12) & (sv.iloc[:, 0] <= tend - 2)]
    if len(cand) == 0:
        return []
    take = cand.sample(min(len(cand), n_win * 3), random_state=int(rng.integers(1_000_000_000)))
    out = []
    for t, v in zip(take.iloc[:, 0], take.iloc[:, 1]):
        a, b = int((t - 11 - t0) * FS), int((t + 1 - t0) * FS)
        w = x[a:b]
        if len(w) < (WIN + 2) * FS or np.isnan(w).any() or np.ptp(w) == 0:
            continue
        f = window_features(w)
        if f is None:
            continue
        f.update(caseid=int(caseid), t=float(t), sv=float(v))
        out.append(f)
        if len(out) >= n_win:
            break
    return out
