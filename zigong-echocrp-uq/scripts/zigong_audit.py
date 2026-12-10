#!/usr/bin/env python3
"""Counts-only feasibility audit for Zigong HF v1.3 (run locally; never upload the data).

Prints aggregates only (counts, missingness, quantiles). Cells with n<5 are shown as '<5'.
Usage: python zigong_audit.py --csv dat.csv [--crp COL] [--id COL] [--echo COL1 COL2 ...]
Columns are auto-suggested by regex; confirm against the data dictionary and override.
"""
import argparse, re, sys
import pandas as pd
import numpy as np

def sup(n):
    return "<5" if 0 < n < 5 else str(n)

def find(cols, pat):
    return [c for c in cols if re.search(pat, c, re.I)]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--crp"); ap.add_argument("--id")
    ap.add_argument("--echo", nargs="*")
    ap.add_argument("--thresholds", nargs="*", type=float, default=[3, 10])
    a = ap.parse_args()
    df = pd.read_csv(a.csv, low_memory=False)
    cols = list(df.columns)
    print(f"rows={len(df)} cols={len(cols)}")

    # --- column discovery (names only) ---
    crp_c = find(cols, r"crp|c.?reactive|high.?sens.*prot|hs.?prot")
    id_c = find(cols, r"inpatient|patient.?id|^id$|subject|admission.?id|mrn")
    echo_c = find(cols, r"lvef|ejection|ventricular.*diam|lvedd|mitral|^ea$|e.?a.?ratio|tricuspid")
    print("CRP candidates:", crp_c); print("ID candidates:", id_c); print("Echo candidates:", echo_c)
    crp = a.crp or (crp_c[0] if crp_c else None)
    idc = a.id or (id_c[0] if id_c else None)
    echo = a.echo or echo_c
    if not crp: sys.exit("No CRP column found; stop and use --crp.")

    # --- ID / repeat structure ---
    if idc:
        u = df[idc].nunique(dropna=True)
        print(f"[ID] col={idc} unique={u} rows={len(df)} missing_id={df[idc].isna().sum()}")
        vc = df[idc].value_counts()
        print("[ID] admissions-per-ID distribution:", {int(k): int(v) for k, v in vc.value_counts().sort_index().items()})
    else:
        print("[ID] no patient ID column -> patient-level split NOT verifiable")
    for c in find(cols, r"visit.?times"):
        print(f"[visit.times] {c}:", {str(k): sup(int(v)) for k, v in df[c].value_counts().sort_index().items()})

    # --- CRP ---
    x = pd.to_numeric(df[crp], errors="coerce")
    nraw = df[crp].notna().sum(); nnum = x.notna().sum()
    print(f"[CRP] col={crp} dtype={df[crp].dtype} non-missing={nraw} numeric={nnum} missing%={100*(1-nnum/len(df)):.1f}")
    if nnum:
        q = x.quantile([0, .05, .25, .5, .75, .95, 1]).round(3).to_dict()
        print("[CRP] quantiles:", q, " n<=0:", int((x <= 0).sum()))
        for t in a.thresholds:
            k = int((x > t).sum())
            print(f"[CRP] >{t:g}: n={sup(k)} prevalence={100*k/nnum:.1f}%")

    # --- echo ---
    print("[ECHO] missing% / numeric n:")
    ev = {}
    for c in echo:
        v = pd.to_numeric(df[c], errors="coerce"); ev[c] = v
        print(f"   {c}: n={int(v.notna().sum())} missing%={100*(1-v.notna().mean()):.1f}")
    if ev:
        E = pd.DataFrame(ev)
        has_all = E.notna().all(axis=1); has_any = E.notna().any(axis=1)
        print(f"[PAIRED] CRP & >=1 echo: {int((x.notna() & has_any).sum())}")
        print(f"[PAIRED] CRP & ALL echo: {int((x.notna() & has_all).sum())}")
        lv = [c for c in echo if re.search(r"lvef|ejection", c, re.I)]
        if lv:
            print(f"[PAIRED] CRP & {lv[0]}: {int((x.notna() & E[lv[0]].notna()).sum())}")
        for t in a.thresholds:
            m = x.notna() & has_any
            k = int((x[m] > t).sum()); n = int(m.sum())
            print(f"[PAIRED] CRP>{t:g} events among CRP&>=1 echo: {sup(k)}/{n}; non-events: {sup(n-k)}")
        if idc:
            m = x.notna() & has_any
            print(f"[PAIRED] unique patients in paired set: {df.loc[m, idc].nunique()}")

    # --- inflammatory alternatives ---
    for c in find(cols, r"sedimentation|esr|white.?blood|neutrophil|lymphocyte|fibrinogen|procalcitonin"):
        v = pd.to_numeric(df[c], errors="coerce")
        print(f"[ALT] {c}: missing%={100*(1-v.notna().mean()):.1f}")

if __name__ == "__main__":
    main()
