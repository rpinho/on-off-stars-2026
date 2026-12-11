#!/usr/bin/env python3
"""Derive data/rank5_doy_pairs.csv (Rank 5 matched day-of-year check) offline.

Input: data/candidates/5830729339150263040/gaia_ep.csv (Gaia DR4 epoch photometry, bundled).
Method (verbatim from the v2 working script 12b_finish_aux.py (not bundled; this script reproduces its output byte-identically) section 3):
  yr = 2010 + g_obs_time/365.25 ; doy = frac(yr)*365.25
  bright plateau = 2015.7 <= yr <= 2017.6 ; faint interval = 2018.0 <= yr <= 2019.4
  for every faint transit, bright transits with |doy_bright - doy_faint| < 12 d are matched;
  row = (faint_yr, doy, faint_G, median G of matched bright transits, n matched).
Also prints the 106.5-min FoV-pair statistics quoted in the report (dt < 0.15 d).
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
SID = 5830729339150263040


def main():
    fp = os.path.join(DATA, "candidates", str(SID), "gaia_ep.csv")
    if not os.path.exists(fp):
        sys.exit(f"FAIL-CLOSED: missing {fp}")
    ep = pd.read_csv(fp).dropna(subset=["g_mag"]).sort_values("g_obs_time").copy()
    ep["yr"] = 2010.0 + ep["g_obs_time"] / 365.25
    ep["doy"] = (ep["yr"] % 1.0) * 365.25
    ep["dt"] = ep["g_obs_time"].diff()
    ep["dg"] = ep["g_mag"].diff()
    bright = ep[(ep["yr"] >= 2015.7) & (ep["yr"] <= 2017.6)]
    faint = ep[(ep["yr"] >= 2018.0) & (ep["yr"] <= 2019.4)]
    rows = []
    for _, fr in faint.iterrows():
        m = bright[(bright["doy"] - fr["doy"]).abs() < 12.0]
        if not m.empty:
            rows.append({"faint_yr": round(fr["yr"], 3), "doy": round(fr["doy"], 1), "faint_G": round(fr["g_mag"], 3),
                         "bright_med_G": round(m["g_mag"].median(), 3), "n_bright_match": len(m)})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "rank5_doy_pairs.csv"), index=False)
    print(out.to_string(index=False))
    d = out["faint_G"] - out["bright_med_G"]
    print(f"N pairs = {len(out)}, median(faint - bright) = {np.median(d):.3f} mag")
    fov = ep[ep["dt"] < 0.15]
    print(f"FoV pairs (dt<0.15 d): N={len(fov)}, med |dG|={fov['dg'].abs().median():.4f}, max |dG|={fov['dg'].abs().max():.4f}")


if __name__ == "__main__":
    main()
