#!/usr/bin/env python3
"""Rank 4 (5362426995896831104): every Gaia DR4 vari_* / spurious_signal / classifier row, live from the Gaia TAP
(R5 fixes 1 and 9: Ovr classifier probabilities and the spurious_signal entry). Output: data/v3/r4_dr4_entries.csv"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v3_novelty_common import V3, gaia_tap, now_utc

SID = 5362426995896831104
rows = []
for t in ("vari_classifier_result", "spurious_signal", "vari_rotation_modulation", "vari_short_timescale", "vari_flaring_star", "vari_yso", "vari_unsupervised", "ap_emission"):
    st, df = gaia_tap(f"SELECT * FROM gaiadr4.{t} WHERE source_id = {SID}", service=f"Gaia_TAP_{t}")
    if st != "OK":
        rows.append({"table": t, "status": f"UNVERIFIED ({st})", "utc": now_utc()}); continue
    if df is None or len(df) == 0:
        rows.append({"table": t, "status": "OK", "n_rows": 0, "utc": now_utc()}); continue
    for _, r in df.iterrows():
        keep = {k: v for k, v in r.items() if pd.notna(v) and k not in ("solution_id", "source_id") and not (k.startswith("prob_") and k != "prob_cv" and float(v) < 1e-3)}
        rows.append({"table": t, "status": "OK", "n_rows": len(df), "values": "; ".join(f"{k}={v}" for k, v in keep.items())[:3000], "utc": now_utc()})
out = pd.DataFrame(rows); out.to_csv(os.path.join(V3, "r4_dr4_entries.csv"), index=False)
print(out.to_string())
