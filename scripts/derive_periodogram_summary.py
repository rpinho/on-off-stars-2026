#!/usr/bin/env python3
"""Derive data/periodogram_summary.csv (Lomb-Scargle checks of the Gaia DR4 vari_rotation_modulation periods) offline.

All periodograms: astropy LombScargle, unweighted (no dy), default floating mean / standard normalisation.
Inputs (bundled): data/r1_ztf_forced_2comp.csv, data/candidates/<sid>/{gaia_ep.csv, asassn_v3.csv, ztf_snad.json}.

Rows 1-4 (verbatim from the v2 working script 12b_finish_aux.py (not bundled; this script reproduces its output byte-identically) section 4; autopower grid):
  1  R1 forced-PSF ZTF r (flt == 'zr', finite mag_t), minus quadratic trend in obsjd; f = 1/200 .. 2 d^-1
  4  R4 Gaia DR4 G epoch photometry; f = 1/500 .. 2 d^-1
  2,3  R2/R3 ASAS-SN g (quality == 0, detected == 1, mag_err < 0.25), mag; f = 1/500 .. 2 d^-1
Rows 5-7 (DR4-period refutation tests; fixed grid P = linspace(1.5, 100, 20000) d, i.e. f = 1/P):
  5  R1 SNAD ZTF r (all 'zr' points), minus centred 60-day rolling median (pandas time-based window)
  6  R1 Gaia DR4 G, ON plateau only (g_obs_time < 2700 d)
  7  R4 ASAS-SN g forced flux (quality == 0), out-of-dip epochs (yr < 2020.5 or yr >= 2023.0), flux (mJy)
power_at_dr4_period = LombScargle.power(1/P_DR4) evaluated exactly at the DR4 period (grid independent).
The CSV keeps 4 decimals; the unrounded value is printed (R4: 1.55e-4, which rounds to 0.0002, not 0.0001).
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
C = os.path.join(DATA, "candidates")
R1, R2, R3, R4 = 2241990009599974656, 6808071240643214976, 5233906662288464000, 5362426995896831104
P_DR4 = {1: 31.663, 4: 2.774}
GRID_P = np.linspace(1.5, 100.0, 20000)


def need(fp):
    if not os.path.exists(fp):
        sys.exit(f"FAIL-CLOSED: missing {fp}")
    return fp


def best(t, y, freq=None, fmin=None, fmax=None):
    ls = LombScargle(np.asarray(t, float), np.asarray(y, float))
    if freq is None:
        freq, pwr = ls.autopower(minimum_frequency=fmin, maximum_frequency=fmax)
    else:
        pwr = ls.power(freq)
    i = int(np.argmax(pwr))
    return ls, float(1.0 / freq[i]), float(pwr[i])


def main():
    rows, raw = [], {}
    # 1. R1 forced ZTF r detrended
    z = pd.read_csv(need(os.path.join(DATA, "r1_ztf_forced_2comp.csv")))
    zr = z[z["flt"] == "zr"].dropna(subset=["mag_t"]).sort_values("obsjd")
    res = zr["mag_t"] - np.polyval(np.polyfit(zr["obsjd"], zr["mag_t"], 2), zr["obsjd"])
    _, p, w = best(zr["obsjd"], res, fmin=1 / 200.0, fmax=2.0)
    rows.append(dict(rank=1, dataset="ZTF_forced_r_detrended", n=len(zr), best_period_d=round(p, 5), ls_power=round(w, 4),
                     dr4_rot_period_d=P_DR4[1], power_at_dr4_period=np.nan, note="52-frame forced r; sidereal half-day alias"))
    # 2. R4 Gaia G
    ep4 = pd.read_csv(need(os.path.join(C, str(R4), "gaia_ep.csv"))).dropna(subset=["g_mag"])
    _, p, w = best(ep4["g_obs_time"], ep4["g_mag"], fmin=1 / 500.0, fmax=2.0)
    rows.append(dict(rank=4, dataset="Gaia_DR4_G", n=len(ep4), best_period_d=round(p, 5), ls_power=round(w, 4),
                     dr4_rot_period_d=P_DR4[4], power_at_dr4_period=np.nan, note="Weak aliased Gaia peak"))
    # 3-4. R2/R3 ASAS-SN g mag
    notes = {2: "Aperiodic dipper", 3: "Secular blackout decline"}
    for rk, sid in ((2, R2), (3, R3)):
        a = pd.read_csv(need(os.path.join(C, str(sid), "asassn_v3.csv")), comment="#")
        s = a[(a["band"] == "g") & (a["quality"] == 0) & (a["detected"] == 1) & (a["mag_err"] < 0.25)]
        _, p, w = best(s["bjd"], s["mag"], fmin=1 / 500.0, fmax=2.0)
        rows.append(dict(rank=rk, dataset="ASASSN_g", n=len(s), best_period_d=round(p, 5), ls_power=round(w, 4),
                         dr4_rot_period_d=np.nan, power_at_dr4_period=np.nan, note=notes[rk]))
    # 5. R1 SNAD ZTF r, 60-d centred running median removed
    jz = json.load(open(need(os.path.join(C, str(R1), "ztf_snad.json"))))
    pts = [(v["meta"]["filter"], pt["mjd"], pt["mag"]) for v in jz.values() for pt in v.get("lc", []) if pt.get("mag") is not None]
    sn = pd.DataFrame(pts, columns=["flt", "mjd", "mag"])
    sr = sn[sn["flt"] == "zr"].sort_values("mjd").reset_index(drop=True)
    ser = pd.Series(sr["mag"].to_numpy(), index=pd.to_datetime(sr["mjd"].to_numpy(), unit="D", origin=pd.Timestamp("1858-11-17")))
    res5 = sr["mag"].to_numpy() - ser.rolling("60D", center=True).median().to_numpy()
    ls, p, w = best(sr["mjd"], res5, freq=1.0 / GRID_P)
    raw["R1_SNAD"] = float(ls.power(1.0 / P_DR4[1]))
    rows.append(dict(rank=1, dataset="ZTF_SNAD_r_60d_detrended", n=len(sr), best_period_d=round(p, 4), ls_power=round(w, 4),
                     dr4_rot_period_d=P_DR4[1], power_at_dr4_period=round(raw["R1_SNAD"], 4),
                     note="Refutes DR4 vari_rotation_modulation P=31.663d"))
    # 6. R1 Gaia ON plateau
    ep1 = pd.read_csv(need(os.path.join(C, str(R1), "gaia_ep.csv"))).dropna(subset=["g_mag"])
    on = ep1[ep1["g_obs_time"] < 2700.0]
    ls, p, w = best(on["g_obs_time"], on["g_mag"], freq=1.0 / GRID_P)
    raw["R1_GaiaON"] = float(ls.power(1.0 / P_DR4[1]))
    rows.append(dict(rank=1, dataset="Gaia_DR4_G_ON_lt2700d", n=len(on), best_period_d=round(p, 4), ls_power=round(w, 4),
                     dr4_rot_period_d=P_DR4[1], power_at_dr4_period=round(raw["R1_GaiaON"], 4),
                     note="~half 63d Gaia precession alias"))
    # 7. R4 ASAS-SN g flux out of dip
    a4 = pd.read_csv(need(os.path.join(C, str(R4), "asassn_v3.csv")), comment="#")
    a4["yr"] = 2000.0 + (a4["bjd"] - 2451544.5) / 365.25
    g4 = a4[(a4["band"] == "g") & (a4["quality"] == 0)]
    base = g4[(g4["yr"] < 2020.5) | (g4["yr"] >= 2023.0)]
    ls, p, w = best(base["bjd"], base["flux"], freq=1.0 / GRID_P)
    raw["R4_ASASSN"] = float(ls.power(1.0 / P_DR4[4]))
    rows.append(dict(rank=4, dataset="ASASSN_g_flux_out_of_dip", n=len(base), best_period_d=round(p, 4), ls_power=round(w, 4),
                     dr4_rot_period_d=P_DR4[4], power_at_dr4_period=round(raw["R4_ASASSN"], 4),
                     note="Refutes DR4 vari_rotation_modulation P=2.774d"))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "periodogram_summary.csv"), index=False)
    print(out.to_string(index=False))
    print("Unrounded power at DR4 period:", {k: f"{v:.3e}" for k, v in raw.items()})


if __name__ == "__main__":
    main()
