#!/usr/bin/env python3
"""Small consistency numbers for release v3 (R4 referee fix 11).

1. Rank 3 absolute magnitude M_G under explicit choices of brightness state,
   distance percentile and extinction (SFD vs GSP-Phot).
2. Rank 7 nearest Gaia neighbours (<6") straight from data/neighbors_lt15_detailed.csv.
Output: data/v3/small_fixes.csv
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
rows = []

# --- Rank 3 M_G ---
dd = pd.read_csv(os.path.join(DATA, "distances_and_dust_7cands.csv"))
r3 = dd[dd["rank"] == 3].iloc[0]
ep = pd.read_csv(os.path.join(DATA, "candidates", "5233906662288464000", "gaia_ep.csv"))
g = ep["g_mag"].dropna().values
states = {"bright_state_G_p05": np.percentile(g, 5), "catalogue_G_mean": 16.239735}
dists = {"d16": r3.d_edsd_pc - r3.d_edsd_err_lo, "d50": r3.d_edsd_pc, "d84": r3.d_edsd_pc + r3.d_edsd_err_hi}
AG_PER_EBV = 2.45  # A_G / E(B-V) for R_V = 3.1 (approx. 0.789 x 3.1)
ext = {"A_G_SFD": AG_PER_EBV * r3.ebv_sfd, "A_G_GSPPhot": r3.ag_gsp}
for sn, G in states.items():
    for dn, d in dists.items():
        for en, A in ext.items():
            rows.append(dict(item="rank3_M_G", state=sn, G=round(G, 3), dist=dn, d_pc=round(d, 1), ext=en,
                             A_G=round(A, 3), M_G=round(G - 5 * np.log10(d / 10.0) - A, 2)))
mg = [r["M_G"] for r in rows]
rows.append(dict(item="rank3_M_G_range", M_G=f"{min(mg):+.2f} to {max(mg):+.2f}"))

# --- Rank 7 neighbours ---
nb = pd.read_csv(os.path.join(DATA, "neighbors_lt15_detailed.csv"))
n7 = nb[(nb["rank"] == 7) & (nb.sep_as < 6.0)].sort_values("sep_as")
for _, r in n7.iterrows():
    rows.append(dict(item="rank7_neighbour_lt6as", sep_as=r.sep_as, nb_G=r.nb_G, flux_ratio=r.flux_ratio_to_target))

out = pd.DataFrame(rows)
os.makedirs(os.path.join(DATA, "v3"), exist_ok=True)
out.to_csv(os.path.join(DATA, "v3", "small_fixes.csv"), index=False)
print(out.to_string())
