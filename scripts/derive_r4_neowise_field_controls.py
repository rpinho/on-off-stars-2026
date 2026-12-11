#!/usr/bin/env python3
"""Derive data/r4_neowise_field_controls.csv (Rank 4 NEOWISE x.0 vs x.5 scan-parity field controls).

Inputs (bundled, offline default):
  data/r4_field_controls/allwise_field_controls.csv   4 AllWISE field stars (designation, ra, dec, w1mpro, w1rchi2)
  data/r4_field_controls/<designation>_neowise.csv    NEOWISE-R single-exposure photometry (IRSA neowiser_p1bs_psd,
                                                      2.88" cone, same query as data/candidates/*/neowise_r.csv)
  data/candidates/5362426995896831104/neowise_r.csv   Rank 4 itself (for the target row printed to stdout)

Method (identical for target and controls):
  frames with qual_frame > 0 and finite w1mpro; visits = runs separated by > 30 d gaps;
  visit W1 = median of frames; visit epoch = median MJD -> decimal year;
  parity '.5' if round(2*yr) is odd else '.0';
  w1_med_int / w1_med_half = median of visit W1 over '.0' / '.5' visits; delta = half - int;
  visit_w1_std = sample std (ddof=1) of visit W1; visit_w1_range = max - min.

--fetch re-downloads the NEOWISE light curves from IRSA TAP into data/r4_field_controls/ (network).
"""
import argparse
import io
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
FC = os.path.join(DATA, "r4_field_controls")
R4 = (5362426995896831104, 165.449359, -48.116754)
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"


def ang_sep_as(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0


def visit_stats(nw):
    d = nw[(nw["qual_frame"] > 0)].dropna(subset=["w1mpro"]).sort_values("mjd")
    vid = (d["mjd"].diff() > 30.0).cumsum()
    g = d.groupby(vid).agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), n=("w1mpro", "size"))
    g["yr"] = 2000.0 + (g["mjd"] - 51544.5) / 365.25
    half = (np.round(g["yr"] * 2.0).astype(int) % 2) == 1
    w_int = float(g.loc[~half, "w1"].median())
    w_half = float(g.loc[half, "w1"].median())
    return {
        "n_frames": int(len(d)), "n_visits": int(len(g)),
        "w1_med_int": round(w_int, 4), "w1_med_half": round(w_half, 4),
        "delta_half_minus_int": round(w_half - w_int, 4),
        "visit_w1_std": round(float(g["w1"].std(ddof=1)), 4),
        "visit_w1_range": round(float(g["w1"].max() - g["w1"].min()), 4),
    }


def fetch(ctrl):
    import requests
    os.makedirs(FC, exist_ok=True)
    for _, r in ctrl.iterrows():
        q = ("SELECT mjd, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, qi_fact, saa_sep, moon_masked, nb, na "
             f"FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra:.6f}, {r.dec:.6f}, 0.0008))=1")
        resp = requests.get(IRSA_TAP, params={"QUERY": q, "FORMAT": "csv"}, timeout=300)
        resp.raise_for_status()
        df = pd.read_csv(io.StringIO(resp.text))
        if df.empty or "w1mpro" not in df.columns:
            sys.exit(f"FAIL-CLOSED: empty NEOWISE reply for {r.designation}")
        df.sort_values("mjd").to_csv(os.path.join(FC, f"{r.designation}_neowise.csv"), index=False)
        print(f"fetched {r.designation}: {len(df)} frames")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true", help="re-download NEOWISE light curves from IRSA")
    ap.add_argument("--out", default=os.path.join(DATA, "r4_neowise_field_controls.csv"))
    a = ap.parse_args()
    ctrl = pd.read_csv(os.path.join(FC, "allwise_field_controls.csv"))
    if a.fetch:
        fetch(ctrl)
    rows = []
    for _, r in ctrl.iterrows():
        fp = os.path.join(FC, f"{r.designation}_neowise.csv")
        if not os.path.exists(fp):
            sys.exit(f"FAIL-CLOSED: missing {fp} (run with --fetch)")
        st = visit_stats(pd.read_csv(fp))
        rows.append({"AllWISE": r.designation, "ra": round(float(r.ra), 6), "dec": round(float(r.dec), 6),
                     "sep_arcsec": round(ang_sep_as(R4[1], R4[2], r.ra, r.dec), 1),
                     "W1_allwise": round(float(r.w1mpro), 3), "chi2W1": round(float(r.w1rchi2), 2), **st})
    out = pd.DataFrame(rows).sort_values("sep_arcsec")
    out.to_csv(a.out, index=False)
    tgt = visit_stats(pd.read_csv(os.path.join(DATA, "candidates", str(R4[0]), "neowise_r.csv")))
    print("Rank 4 target:", tgt)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
