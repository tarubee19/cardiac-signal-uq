#!/usr/bin/env python3
"""Local gap audit for Zigong HF v1.3. Counts only; cells <5 suppressed. Do not upload data.
Usage: python zigong_gaps.py --dir <folder with dat.csv and dataDictionary.csv>
"""
import argparse, os, re
import pandas as pd

S = lambda n: "<5" if 0 < n < 5 else str(int(n))
ap = argparse.ArgumentParser(); ap.add_argument("--dir", default=".")
ap.add_argument("--crp", default="high.sensitivity.protein"); ap.add_argument("--id", default="inpatient.number")
a = ap.parse_args()
d = pd.read_csv(os.path.join(a.dir, "dat.csv"), low_memory=False)
cols = list(d.columns)
echo = [c for c in cols if re.search(r"LVEF|ejection|end.?diastolic|mitral.*(E|A)|^EA$|tricuspid", c, re.I)]
print("echo columns:", echo)

# 1) full dictionary text for key variables (documentation only)
dd = pd.read_csv(os.path.join(a.dir, "dataDictionary.csv"), low_memory=False)
pat = "|".join(re.escape(x) for x in [a.crp, a.id, "visit.times"] + echo)
mask = dd.astype(str).apply(lambda r: bool(re.search(pat, " ".join(r))), axis=1)
print("\n--- dictionary rows for key variables ---")
with pd.option_context("display.max_colwidth", None, "display.width", 250):
    print(dd[mask].to_string(index=False))

# 2) class counts in echo subsets
x = pd.to_numeric(d[a.crp], errors="coerce")
E = d[echo].apply(pd.to_numeric, errors="coerce")
sets = {"CRP observed": x.notna(),
        "CRP + any echo": x.notna() & E.notna().any(axis=1),
        "CRP + all 7 echo": x.notna() & E.notna().all(axis=1)}
three = [c for c in echo if re.search(r"end.?diastolic|mitral.*E|tricuspid.*(vel|speed)", c, re.I)]
if len(three) >= 3:
    sets["CRP + diameter/E/TR-vel (check cols)"] = x.notna() & E[three].notna().all(axis=1)
    print("3-feature set uses:", three)
print("\n--- class counts ---")
for name, m in sets.items():
    n = int(m.sum()); line = f"{name}: n={n}"
    for t in (3, 5, 10):
        k = int((x[m] > t).sum()); line += f" | >{t}: events={S(k)} non={S(n-k)}"
    print(line)

# 3) does CRP missingness depend on patient characteristics? (standardised mean difference)
print("\n--- CRP observed vs missing: top standardised differences (numeric cols) ---")
obs = x.notna(); rows = []
for c in cols:
    if c in (a.crp, a.id) or re.search(r"death|readmi|discharge|outcome|emergency|^Unnamed", c, re.I): continue
    v = pd.to_numeric(d[c], errors="coerce")
    if v.notna().sum() < 100 or v.nunique() < 2: continue
    g1, g0 = v[obs].dropna(), v[~obs].dropna()
    if len(g1) < 20 or len(g0) < 20: continue
    sd = ((g1.var() + g0.var()) / 2) ** .5
    if sd > 0: rows.append((c, (g1.mean() - g0.mean()) / sd))
for c, s in sorted(rows, key=lambda r: -abs(r[1]))[:12]:
    print(f"   {c}: SMD={s:+.2f}")
print("echo present rate | CRP observed vs missing:",
      {c: (round(E.loc[obs, c].notna().mean() * 100, 1), round(E.loc[~obs, c].notna().mean() * 100, 1)) for c in echo})
