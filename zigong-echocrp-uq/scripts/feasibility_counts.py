"""Counts-only feasibility check for CRP-echo pairing in MIMIC-IV.

Run on YOUR machine, after PhysioNet credentialing. Prints aggregate counts only.
Nothing is uploaded and no patient-level rows are written.

Step 1: list candidate CRP lab items
    python feasibility_counts.py items --hosp-dir /path/mimiciv/3.1/hosp

Step 2: inspect the echo files' real column names before using them
    python feasibility_counts.py peek --file /path/structured_measurement.csv

Step 3: count pairs. Column names for the echo table come from step 2.
    python feasibility_counts.py pairs --hosp-dir ... --crp-itemids 50889 \
        --echo-file /path/echo-study-list.csv --echo-subject-col subject_id \
        --echo-time-col <time column from step 2> --windows-hours 24 72 168
"""
import argparse
import sys

import pandas as pd


def cmd_items(a):
    d = pd.read_csv(f"{a.hosp_dir}/d_labitems.csv.gz")
    m = d[d["label"].str.contains("reactive|crp", case=False, na=False)]
    print(m.to_string(index=False))


def cmd_peek(a):
    df = pd.read_csv(a.file, nrows=5)
    print("columns:", list(df.columns))
    print(df.head(3).to_string(index=False))  # inspect locally; do not paste into any LLM


def cmd_pairs(a):
    labs = pd.read_csv(
        f"{a.hosp_dir}/labevents.csv.gz",
        usecols=["subject_id", "itemid", "charttime", "valuenum", "valueuom"],
        parse_dates=["charttime"],
    )
    crp = labs[labs["itemid"].isin(a.crp_itemids)].dropna(subset=["valuenum"])
    print("CRP rows:", len(crp), "| patients with CRP:", crp["subject_id"].nunique())
    print("CRP units:", crp["valueuom"].value_counts().to_dict())
    echo = pd.read_csv(a.echo_file, parse_dates=[a.echo_time_col])
    echo = echo[[a.echo_subject_col, a.echo_time_col]].drop_duplicates()
    print("echo studies:", len(echo), "| patients:", echo[a.echo_subject_col].nunique())
    both = set(crp["subject_id"]) & set(echo[a.echo_subject_col])
    print("patients with both (any time):", len(both))
    m = echo.merge(crp, left_on=a.echo_subject_col, right_on="subject_id")
    m["dt_h"] = (m["charttime"] - m[a.echo_time_col]).abs().dt.total_seconds() / 3600
    for w in a.windows_hours:
        s = m[m["dt_h"] <= w]
        print(f"window <= {w} h: pairs={len(s)} patients={s['subject_id'].nunique()}")


p = argparse.ArgumentParser()
sub = p.add_subparsers(dest="cmd", required=True)
x = sub.add_parser("items"); x.add_argument("--hosp-dir", required=True); x.set_defaults(f=cmd_items)
x = sub.add_parser("peek"); x.add_argument("--file", required=True); x.set_defaults(f=cmd_peek)
x = sub.add_parser("pairs")
x.add_argument("--hosp-dir", required=True)
x.add_argument("--crp-itemids", type=int, nargs="+", required=True)
x.add_argument("--echo-file", required=True)
x.add_argument("--echo-subject-col", required=True)
x.add_argument("--echo-time-col", required=True)
x.add_argument("--windows-hours", type=float, nargs="+", default=[24, 72, 168])
x.set_defaults(f=cmd_pairs)
a = p.parse_args()
sys.exit(a.f(a))
