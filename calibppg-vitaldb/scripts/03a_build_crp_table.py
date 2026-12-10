"""Part B step 1: case-level table of preop CRP and device stroke volume (open VitalDB).
Usage: python 03a_build_crp_table.py --vdb /content/vdb --out results"""
import argparse, io, gzip, urllib.request
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from calibppg.features import fetch

ap = argparse.ArgumentParser(); ap.add_argument("--vdb", default="/content/vdb"); ap.add_argument("--out", default="results")
a = ap.parse_args()
cases = pd.read_csv(f"{a.vdb}/cases.csv"); trks = pd.read_csv(f"{a.vdb}/trks.csv"); labs = pd.read_csv(f"{a.vdb}/labs.csv")
sv = trks[trks.tname.isin(["EV1000/SV", "Vigileo/SV"])].drop_duplicates("caseid")
crp = labs[(labs.name == "crp") & (labs.dt < 0) & (labs.dt >= -30 * 86400)].sort_values("dt").groupby("caseid").tail(1)
crp = crp.rename(columns={"result": "crp_mgdl", "dt": "crp_dt"})[["caseid", "crp_mgdl", "crp_dt"]]
ids = sorted(set(sv.caseid) & set(crp.caseid))
c = cases[cases.caseid.isin(ids)].drop_duplicates("subjectid").caseid.values
print(f"cases with SV: {sv.caseid.nunique()}, with preop CRP <=30d: {len(ids)}, one per subject: {len(c)}", flush=True)
tid = sv.set_index("caseid").tid


def med(cid):
    try:
        v = fetch(tid[cid]).dropna().iloc[:, 1].values
        v = v[(v >= 20) & (v <= 200)]
        return (cid, float(np.median(v)), len(v)) if len(v) >= 150 else (cid, np.nan, len(v))
    except Exception:
        return (cid, np.nan, 0)


with ThreadPoolExecutor(4) as ex:
    out = list(ex.map(med, c))
s = pd.DataFrame(out, columns=["caseid", "sv_med", "n_sv"])
t = s.merge(crp, on="caseid").merge(cases, on="caseid")
t["male"] = (t.sex == "M").astype(float); t["svi_med"] = t.sv_med / np.sqrt(t.height * t.weight / 3600)
t.to_csv(f"{a.out}/crp_table.csv", index=False)
print("rows", len(t), "with valid SV", int(t.sv_med.notna().sum()), "crp>0.5:", int((t.crp_mgdl > 0.5).sum()), "crp>1.0:", int((t.crp_mgdl > 1.0).sum()))
