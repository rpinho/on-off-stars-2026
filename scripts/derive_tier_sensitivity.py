#!/usr/bin/env python3
"""Derive data/tier_sensitivity_7cands.csv (astrometric zero-point sensitivity of |Z|), referee R4 fix 12.

Inputs (bundled, offline default):
  data/gaia_dr4_7cands.csv                              Gaia DR4 parallax, error, tentative_parallax_bias, b (Ranks 1-7)
  data/candidates/5811690505027078400/gaia_source.csv   same columns for strict survivor 5811690505027078400
  data/gaia_dr3_astrometry_8.csv                        Gaia DR3 gaia_source rows (ESA TAP) for the same 8 stars,
                                                        incl. the inputs of the Lindegren+2021 zero point
--fetch re-queries data/gaia_dr3_astrometry_8.csv from the ESA Gaia TAP service (network).

Distance estimator: EDSD prior, L = 1.35 kpc, identical to scripts/reproduce_all.py::edsd_dist
(posterior grid 5-25000 pc, 200000 points; median, 16th, 84th percentiles).
Galactic height: Z = d sin(b) + 20.8 pc (z_sun = +20.8 pc), |Z| = abs(Z), evaluated at the
distance median and at the 16th / 84th distance percentiles (as in reproduce_all.py). Because
|Z| is monotonic in d for all 8 stars here, |Z|(d16) and |Z|(d84) are its 16th/84th percentiles.
b is the DR4 Galactic latitude in every model (DR3 and DR4 b agree to < 1e-5 deg).

Models (corrected parallax = parallax - zero_point):
  DR4_ZP      DR4 parallax - tentative_parallax_bias (bundle baseline)
  DR4_noZP    DR4 parallax, no correction
  DR4_bias_m01 / DR4_bias_p01   DR4 parallax - (tentative_parallax_bias -/+ 0.01 mas)
  DR3_noZP    DR3 parallax, no correction
  DR3_L21     DR3 parallax - Lindegren et al. 2021 (A&A 649, A4) zero point
              (gaiadr3-zeropoint package, zpt.get_zpt(G, nu_eff, pseudocolour, ecl_lat, astrometric_params_solved))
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
Z_SUN = 20.8
TIER2_MIN_Z = 350.0
RANKS = [(1, 2241990009599974656), (2, 6808071240643214976), (3, 5233906662288464000),
         (4, 5362426995896831104), (5, 5830729339150263040), (6, 5872697663637652864),
         (7, 5823009702380708864), (8, 5811690505027078400)]
DR3_FP = os.path.join(DATA, "gaia_dr3_astrometry_8.csv")
DR3_COLS = ("source_id, ra, dec, l, b, ecl_lat, parallax, parallax_error, ruwe, phot_g_mean_mag, bp_rp, "
            "nu_eff_used_in_astrometry, pseudocolour, astrometric_params_solved")


def edsd_dist(plx_corr, err, L=1350.0):
    """Verbatim copy of scripts/reproduce_all.py::edsd_dist."""
    if not (np.isfinite(plx_corr) and np.isfinite(err) and err > 0):
        return np.nan, np.nan, np.nan
    dg = np.linspace(5.0, 25000.0, 200000)
    log_p = 2.0 * np.log(dg) - dg / L - 0.5 * ((plx_corr - 1000.0 / dg) / err) ** 2
    log_p -= np.max(log_p)
    p = np.exp(log_p)
    cdf = np.cumsum(p)
    cdf /= cdf[-1]
    return float(dg[np.searchsorted(cdf, 0.5)]), float(dg[np.searchsorted(cdf, 0.16)]), float(dg[np.searchsorted(cdf, 0.84)])


def abs_z(d, b):
    return abs(d * math.sin(math.radians(b)) + Z_SUN)


def fetch_dr3():
    import requests
    ids = ",".join(str(s) for _, s in RANKS)
    q = f"SELECT {DR3_COLS} FROM gaiadr3.gaia_source WHERE source_id IN ({ids})"
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                      data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=120)
    r.raise_for_status()
    d = pd.read_csv(io.StringIO(r.text))
    if len(d) != len(RANKS):
        sys.exit(f"FAIL-CLOSED: DR3 TAP returned {len(d)} rows, expected {len(RANKS)}")
    d.to_csv(DR3_FP, index=False)
    print(f"fetched {len(d)} DR3 rows -> {DR3_FP}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true", help="re-query Gaia DR3 astrometry from ESA TAP")
    a = ap.parse_args()
    if a.fetch:
        fetch_dr3()
    from zero_point import zpt
    zpt.load_tables()

    g4 = pd.read_csv(os.path.join(DATA, "gaia_dr4_7cands.csv"))
    s8 = pd.read_csv(os.path.join(DATA, "candidates", "5811690505027078400", "gaia_source.csv"))
    dr4 = pd.concat([g4, s8], ignore_index=True).drop_duplicates("source_id").set_index("source_id")
    dr3 = pd.read_csv(DR3_FP).set_index("source_id")
    missing = [s for _, s in RANKS if s not in dr4.index or s not in dr3.index]
    if missing:
        sys.exit(f"FAIL-CLOSED: missing astrometry for {missing}")

    rows = []
    for rk, sid in RANKS:
        r4, r3 = dr4.loc[sid], dr3.loc[sid]
        b = float(r4["b"])
        bias = float(r4["tentative_parallax_bias"])
        # get_zpt wants numpy arrays (scalar Python floats break np.can_cast under NumPy >= 2)
        zp_l21 = float(zpt.get_zpt(np.array([r3["phot_g_mean_mag"]], dtype=float),
                                   np.array([r3["nu_eff_used_in_astrometry"]], dtype=float),
                                   np.array([r3["pseudocolour"]], dtype=float),
                                   np.array([r3["ecl_lat"]], dtype=float),
                                   np.array([r3["astrometric_params_solved"]], dtype=int))[0])
        if not np.isfinite(zp_l21):
            sys.exit(f"FAIL-CLOSED: Lindegren+2021 zero point undefined for {sid}")
        models = {
            "DR4_ZP": (float(r4["parallax"]) - bias, float(r4["parallax_error"])),
            "DR4_noZP": (float(r4["parallax"]), float(r4["parallax_error"])),
            "DR4_bias_m01": (float(r4["parallax"]) - (bias - 0.01), float(r4["parallax_error"])),
            "DR4_bias_p01": (float(r4["parallax"]) - (bias + 0.01), float(r4["parallax_error"])),
            "DR3_noZP": (float(r3["parallax"]), float(r3["parallax_error"])),
            "DR3_L21": (float(r3["parallax"]) - zp_l21, float(r3["parallax_error"])),
        }
        row = {"rank": rk if rk <= 7 else "new", "source_id": sid, "b": round(b, 3),
               "dr4_plx": round(float(r4["parallax"]), 4), "dr4_plx_err": round(float(r4["parallax_error"]), 4),
               "dr4_tentative_parallax_bias": round(bias, 4),
               "dr3_plx": round(float(r3["parallax"]), 4), "dr3_plx_err": round(float(r3["parallax_error"]), 4),
               "dr3_zp_lindegren21": round(zp_l21, 4)}
        below = []
        for m, (plx, err) in models.items():
            d50, d16, d84 = edsd_dist(plx, err)
            z50, z16, z84 = abs_z(d50, b), abs_z(d16, b), abs_z(d84, b)
            row[f"Z_{m}"] = round(z50, 1)
            row[f"Z_{m}_p16"] = round(min(z16, z84), 1)
            row[f"Z_{m}_p84"] = round(max(z16, z84), 1)
            if z50 < TIER2_MIN_Z:
                below.append(m)
        tier1 = abs(b) >= 15.0
        row["tier"] = "Tier1_|b|>=15" if tier1 else ("Tier2_all_models" if not below else
                                                     ("Fails_Tier2_all_models" if len(below) == len(models) else
                                                      "Tier2_model_dependent:<350_in_" + "+".join(below)))
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "tier_sensitivity_7cands.csv"), index=False)
    show = ["rank", "b", "dr3_zp_lindegren21"] + [c for c in out.columns if c.startswith("Z_")] + ["tier"]
    with pd.option_context("display.width", 250, "display.max_columns", 50):
        print(out[show].to_string(index=False))


if __name__ == "__main__":
    main()
