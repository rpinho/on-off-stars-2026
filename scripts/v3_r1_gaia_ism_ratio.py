#!/usr/bin/env python3
"""SED-adapted Gaia ISM reference for Rank 1 (R5 fix 5).
E(BP-RP)/A_G for a cool dwarf from the dustapprox precomputed Kurucz + Fitzpatrick (1999) polynomial model
(Fouesneau et al. 2022; model grid floor Teff = 3,500 K), R0 = 3.1, over A0 = 0.5-3. Compared with Rank 1's
Gaia d(BP-RP)/dG Theil-Sen slope from data/v3/r1_colour_estimators.csv. Output: data/v3/r1_gaia_ism_ratio.csv"""
import os
import pandas as pd
from dustapprox import models

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V3 = os.path.join(ROOT, "data", "v3")
lib = models.PrecomputedModel()
rec = lib.find(passband="GAIA")[0]
mg, mb, mr = (lib.load_model(rec, passband=f"GAIA_GAIA3.{p}") for p in ("G", "Gbp", "Grp"))
est = pd.read_csv(os.path.join(V3, "r1_colour_estimators.csv"))
g = est[(est.calib == "Gaia_DR4_EP") & (est.colour == "BP-RP")].iloc[0]
lo, hi = [float(x) for x in g.ci95.strip("[]").split(",")]
rows = []
for teff in (3500, 3700):
    for a0 in (0.5, 1.0, 2.0, 3.0):
        df = pd.DataFrame({"teff": [teff], "A0": [a0], "R0": [3.1]})
        kg, kb, kr = (float(m.predict(df)[0]) for m in (mg, mb, mr))
        ism = (kb - kr) / kg
        rows.append({"teff": teff, "A0": a0, "kG": round(kg, 4), "kBP": round(kb, 4), "kRP": round(kr, 4),
                     "ism_EBPRP_over_AG": round(ism, 4), "r1_slope": g.value, "r1_ci95_lo": lo, "r1_ci95_hi": hi,
                     "frac_ism": round(g.value / ism, 3), "frac_ism_ci95": f"[{lo / ism:.2f},{hi / ism:.2f}]",
                     "ism_inside_ci95": lo <= ism <= hi})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(V3, "r1_gaia_ism_ratio.csv"), index=False)
print(out.to_string(index=False))
