#!/usr/bin/env python3
"""Common-proper-motion companion check for 5811690505027078400 (newly unclaimed strict survivor).
Gaia DR4 5811690505026748928 (G=12.96, plx 8.333+/-0.007 mas, pm -61.39/-70.50 mas/yr, RV -12.17+/-0.34 km/s) lies 18.45"
from the target (plx 8.354+/-0.031, pm -62.00/-71.31, RV -11.2+/-3.4): a wide bound pair (~2,200 au projected).
Tests whether the target's Gaia dips appear in the companion on the same scans (scan-systematic test) and records
that ASAS-SN Sky Patrol V3 has no separate entry for the target (its nearest V3 star is the companion, 18.4").
Output: data/v3/new_strict_5811690505027078400_companion.csv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gaia_cdn import CDN_EP, fetch_cdn_table  # noqa: E402
from v3_novelty_common import DATA, V3  # noqa: E402

T, C = 5811690505027078400, 5811690505026748928
cdir = os.path.join(DATA, "candidates", str(T))
cfp = os.path.join(cdir, f"cpm_companion_{C}_gaia_ep.csv")
out = fetch_cdn_table(CDN_EP, [C], ("source_id", "g_obs_time", "g_mag", "bp_mag", "rp_mag", "g_flux_over_error"), return_dict=True)
c = out[C].dropna(subset=["g_mag"]).sort_values("g_obs_time")
c.to_csv(cfp, index=False)
t = pd.read_csv(os.path.join(cdir, "gaia_ep_live_with_errors.csv")).dropna(subset=["g_mag"]).sort_values("g_obs_time")
m = pd.merge_asof(t[["g_obs_time", "g_mag"]], c[["g_obs_time", "g_mag"]].rename(columns={"g_mag": "g_c", "g_obs_time": "tc"}),
                  left_on="g_obs_time", right_on="tc", direction="nearest", tolerance=0.01).dropna()
base = float(np.quantile(t.g_mag, 0.2))
d = m[m.g_mag > base + 0.5]
cm = float(c.g_mag.median())
res = {"target": T, "companion": C, "companion_sep_as": 18.45, "companion_G": 12.964, "companion_n": len(c),
       "companion_g_p5_p95": round(float(np.percentile(c.g_mag, 95) - np.percentile(c.g_mag, 5)), 4),
       "n_matched_scans": len(m), "corr_target_companion_G": round(float(np.corrcoef(m.g_mag, m.g_c)[0, 1]), 3),
       "n_target_dip_transits_ge0p5": len(d), "companion_dev_in_target_dips_median": round(float((d.g_c - cm).median()), 4),
       "companion_dev_in_target_dips_maxabs": round(float((d.g_c - cm).abs().max()), 4),
       "asassn_v3_note": "no V3 entry within 10\" of target; nearest V3 star AV3_171509.55-680354.6 is the companion (18.4\", same pm) -> ASAS-SN photometry of target not separable (blend)"}
pd.DataFrame([res]).to_csv(os.path.join(V3, f"new_strict_{T}_companion.csv"), index=False)
print(res)
