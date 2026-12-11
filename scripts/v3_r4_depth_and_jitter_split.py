#!/usr/bin/env python3
"""Rank 4 dip depth below the median and FoV-pair jitter split by dip state (R5 fixes 4 and 9), from the bundled
Gaia DR4 epoch photometry data/candidates/5362426995896831104/gaia_ep.csv.
Depth: median G, deepest excursion below it, peak-to-peak range. Jitter: consecutive transits < 0.085 d apart,
|dG| / quadrature error > 5 (same error model as v3_jitter_baseline.py); a pair is 'in dip' if either transit is
> 0.5 mag fainter than the median. Output: data/v3/r4_depth_and_jitter_split.csv"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ep = pd.read_csv(os.path.join(ROOT, "data", "candidates", "5362426995896831104", "gaia_ep.csv"))
ep = ep.dropna(subset=["g_mag", "g_flux_over_error"])
ep = ep[ep.g_flux_over_error > 0].sort_values("g_obs_time").reset_index(drop=True)
med = float(ep.g_mag.median())
i = int(ep.g_mag.idxmax())
yr = 2010.0 + (ep.g_obs_time + 2455197.5 - 2455197.5) / 365.25  # Gaia TCB days since 2010.0
sig = 1.0857 / ep.g_flux_over_error
dt = ep.g_obs_time.diff(); dg = ep.g_mag.diff().abs()
m = dt < 0.085
z = dg / np.hypot(sig, sig.shift(1))
deep = (ep.g_mag - med) > 0.5
indip = (deep | deep.shift(1, fill_value=False))
row = {"n_transits": len(ep), "G_median": round(med, 3), "G_min": round(float(ep.g_mag.min()), 3), "G_max": round(float(ep.g_mag.max()), 3),
       "deepest_below_median": round(float(ep.g_mag.max()) - med, 3), "deepest_epoch_yr": round(float(yr[i]), 2),
       "peak_to_peak": round(float(ep.g_mag.max() - ep.g_mag.min()), 3),
       "brightest_above_median": round(med - float(ep.g_mag.min()), 3),
       "pairs_in_dip": int((m & indip).sum()), "pairs_in_dip_gt5sig": int((m & indip & (z > 5)).sum()),
       "pairs_out_dip": int((m & ~indip).sum()), "pairs_out_dip_gt5sig": int((m & ~indip & (z > 5)).sum())}
out = pd.DataFrame([row]); out.to_csv(os.path.join(ROOT, "data", "v3", "r4_depth_and_jitter_split.csv"), index=False)
print(out.T.to_string())
