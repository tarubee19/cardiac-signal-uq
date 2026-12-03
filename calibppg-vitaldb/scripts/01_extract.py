"""Sample subjects and extract PPG-window features paired with device stroke volume (SV).
Usage: python 01_extract.py --vdb /content/vdb --out results [--n-subj 250] [--n-win 30]"""
import argparse, time, json
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from calibppg.features import case_windows

ap = argparse.ArgumentParser()
ap.add_argument("--vdb", default="/content/vdb"); ap.add_argument("--out", default="results")
ap.add_argument("--n-subj", type=int, default=250); ap.add_argument("--n-win", type=int, default=30)
ap.add_argument("--workers", type=int, default=3); ap.add_argument("--seed", type=int, default=20261210)
a = ap.parse_args()
cases = pd.read_csv(f"{a.vdb}/cases.csv"); trks = pd.read_csv(f"{a.vdb}/trks.csv")
ppg = trks[trks.tname == "SNUADC/PLETH"].drop_duplicates("caseid").set_index("caseid").tid
sv = trks[trks.tname.isin(["EV1000/SV", "Vigileo/SV"])].drop_duplicates("caseid").set_index("caseid")
ids = sorted(set(ppg.index) & set(sv.index))
c = cases[cases.caseid.isin(ids)].drop_duplicates("subjectid").sort_values("caseid")   # one case per subject
rng = np.random.default_rng(a.seed)
pick = c.caseid.values[rng.permutation(len(c))[:a.n_subj]]
print(f"eligible cases {len(ids)}, eligible subjects {len(c)}, sampled {len(pick)}", flush=True)
t0 = time.time(); rows, fails = [], 0


def work(cid):
    try:
        return case_windows(cid, ppg[cid], sv.loc[cid, "tid"], n_win=a.n_win, seed=a.seed)
    except Exception as e:
        return str(e)[:80]


with ThreadPoolExecutor(a.workers) as ex:
    for i, r in enumerate(ex.map(work, pick), 1):
        if isinstance(r, str): fails += 1
        else: rows += r
        if i % 25 == 0: print(f"{i}/{len(pick)} cases, {len(rows)} windows, {fails} failed, {time.time()-t0:.0f}s", flush=True)
df = pd.DataFrame(rows); df.to_csv(f"{a.out}/windows.csv", index=False)
print(json.dumps(dict(cases_sampled=len(pick), cases_with_windows=int(df.caseid.nunique()), windows=len(df), failed=fails,
                      windows_per_case_median=float(df.groupby("caseid").size().median()),
                      sv_quantiles=df.sv.quantile([.05, .5, .95]).round(1).tolist())))
