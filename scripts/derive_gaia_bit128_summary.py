#!/usr/bin/env python3
"""Derive data/gaia_bit128_summary.csv (Gaia DR4 phot_ccd_proc_flags Bit 7 = 128 audit) offline.

Inputs (bundled):
  data/candidates/<sid>/gaia_ep.csv   Ranks 1-7 (+ strict survivor 5811690505027078400)
  data/controls_ep/<sid>.csv          positive controls
  data/comp_ep/<sid>.csv              29 comparison stars + 2 extra quiet faint stars around Rank 1

Bit test: a CCD is flagged when (value & 128) != 0. The flag column is parsed with a regex
so that BOTH bundled serialisations are handled: tuple "(0, 0, 128, ...)" and numpy
"[   0    0  128 ...]". (The original v2 working script (12b, not bundled) split on "," and compared to the
literal "128"; on the space-separated comp_ep files this never matched, so the comparison
aggregate was always 0 regardless of content -> fail-open. This script fixes that.)
A transit counts as flagged when >= 5 of its CCD entries carry Bit 7.
"faint" = g_mag > median(g_mag) + 0.5; "bright" = the rest.

Also writes data/gaia_bit128_flagged_comparison_transits.csv listing every flagged comparison
transit, and fails closed if any expected input is missing.
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")

CANDS = [("R1", 2241990009599974656), ("R2", 6808071240643214976), ("R3", 5233906662288464000),
         ("R4", 5362426995896831104), ("R5", 5830729339150263040), ("R6", 5872697663637652864),
         ("R7", 5823009702380708864), ("S8_new", 5811690505027078400)]
POS = [420785642573832576, 6847340813826419200, 728670102601913728, 5714152755501738368]
QUIET = [2241988562194132608, 2241985194939654912, 2241984443322312704]
NUM = re.compile(r"-?\d+")


def n_bit7(s):
    return sum(1 for x in NUM.findall(str(s)) if int(x) & 128)


def load(fp):
    if not os.path.exists(fp):
        sys.exit(f"FAIL-CLOSED: missing input {fp}")
    df = pd.read_csv(fp).dropna(subset=["g_mag"]).reset_index(drop=True)
    if "phot_ccd_proc_flags" not in df.columns:
        sys.exit(f"FAIL-CLOSED: no phot_ccd_proc_flags in {fp}")
    df["n128"] = df["phot_ccd_proc_flags"].apply(n_bit7)
    return df


def row(grp, sid, df):
    med = float(df["g_mag"].median())
    faint = df["g_mag"] > med + 0.5
    fl = df["n128"] >= 5
    return {"group": grp, "source_id": sid, "n_ep": len(df), "g_med": round(med, 2),
            "n_ge5_ccd128_total": int(fl.sum()), "n_bright": int((~faint).sum()),
            "n_ge5_ccd128_bright": int((fl & ~faint).sum()), "n_faint_plus0.5": int(faint.sum()),
            "n_ge5_ccd128_faint": int((fl & faint).sum())}


def main():
    rows = []
    for grp, sid in CANDS:
        rows.append(row(grp, sid, load(os.path.join(DATA, "candidates", str(sid), "gaia_ep.csv"))))
    for sid in POS:
        rows.append(row("PosCtrl", sid, load(os.path.join(DATA, "controls_ep", f"{sid}.csv"))))
    for sid in QUIET:
        rows.append(row("QuietFaintCtrl", sid, load(os.path.join(DATA, "comp_ep", f"{sid}.csv"))))

    comp_files = sorted(fp for fp in glob.glob(os.path.join(DATA, "comp_ep", "*.csv"))
                        if os.path.basename(fp)[:-4].isdigit())
    comp_in = pd.read_csv(os.path.join(DATA, "comparison_stars_input.csv"))
    expected = set(comp_in["comp_sid"].astype(int)) | set(QUIET)
    have = {int(os.path.basename(fp)[:-4]) for fp in comp_files}
    if expected - have:
        sys.exit(f"FAIL-CLOSED: comparison EP files missing for {sorted(expected - have)}")
    n_tot = n_fl = n_faint = n_fl_faint = 0
    flagged = []
    for fp in comp_files:
        sid = int(os.path.basename(fp)[:-4])
        df = load(fp)
        med = float(df["g_mag"].median())
        fl = df["n128"] >= 5
        faint = df["g_mag"] > med + 0.5
        n_tot += len(df); n_fl += int(fl.sum())
        n_faint += int(faint.sum()); n_fl_faint += int((fl & faint).sum())
        for _, t in df[fl].iterrows():
            tgt = comp_in.loc[comp_in["comp_sid"] == sid, ["rank", "target_sid"]]
            flagged.append({"comp_sid": sid, "comp_of_rank": int(tgt["rank"].iloc[0]) if len(tgt) else -1,
                            "g_obs_time_tcb_d": round(float(t["g_obs_time"]), 6),
                            "decimal_year": round(2010.0 + float(t["g_obs_time"]) / 365.25, 4),
                            "g_mag": round(float(t["g_mag"]), 4), "g_med_star": round(med, 4),
                            "n_ccd_bit7": int(t["n128"]), "phot_ccd_proc_flags": str(t["phot_ccd_proc_flags"])})
    rows.append({"group": "All_comp_and_faint_ep", "source_id": 0, "n_ep": n_tot, "g_med": np.nan,
                 "n_ge5_ccd128_total": n_fl, "n_bright": n_tot - n_faint, "n_ge5_ccd128_bright": n_fl - n_fl_faint,
                 "n_faint_plus0.5": n_faint, "n_ge5_ccd128_faint": n_fl_faint})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "gaia_bit128_summary.csv"), index=False)
    pd.DataFrame(flagged, columns=["comp_sid", "comp_of_rank", "g_obs_time_tcb_d", "decimal_year", "g_mag",
                                   "g_med_star", "n_ccd_bit7", "phot_ccd_proc_flags"]).to_csv(
        os.path.join(DATA, "gaia_bit128_flagged_comparison_transits.csv"), index=False)
    print(out.to_string(index=False))
    print(f"\nComparison/quiet-star transits with >=5 Bit-7 CCDs: {n_fl}/{n_tot} (from {len(comp_files)} stars)")
    for f in flagged:
        print("  flagged:", f)


if __name__ == "__main__":
    main()
