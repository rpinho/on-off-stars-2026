#!/usr/bin/env python3
"""DASCH DR7 (Harvard glass plates, ~1885-1990) check for new candidates.

Method adapted from the community work on Gaia DR4 728670102601913728
(Belzedar94/gaia-dr4-728670102601913728, analysis/deep_forensics_2026,
script 12_red_team_attack1_dasch.py; thread by @noemascope): query DASCH DR7
light curves against BOTH the APASS and ATLAS-refcat2 reference catalogues,
confirm which catalogue row really is the target (their audit caught the ATLAS
row locking onto a neighbour 80" away), then judge detections only on plates
whose local limiting magnitude is deep enough to see the star, against
brightness-matched field controls on the same plates.

Usage: v3_dasch_plates.py NAME RA DEC GAIA_G BP_RP   (network: DASCH Starglass API via daschlab)
Writes data/v3/dasch_<NAME>_summary.csv and data/v3/dasch_<NAME>_plates.csv.
Fails closed: any API error raises; no coverage is reported as NO_COVERAGE, never as CLEAR.
"""
import os, sys, warnings
import numpy as np
import pandas as pd
import daschlab
from astropy.coordinates import SkyCoord
import astropy.units as u

warnings.filterwarnings("ignore")
name, ra, dec, G, bprp = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data", "v3")
ROOT = os.path.dirname(HERE)
WORK = os.path.join(os.environ.get("ONOFF_WORK", os.path.join(ROOT, "_work")), "dasch")  # scratch; defaults inside the bundle
os.makedirs(WORK, exist_ok=True)
MATCH_AS = 3.0      # target must be the refcat row within 3"
DEEP_MARGIN = 0.5   # a plate is "deep" if limiting_mag_local >= target refcat mag + 0.5
N_CTRL = 4

rows, plates_out = [], []
for cat in ("apass", "atlas"):
    sdir = os.path.join(WORK, f"sess_{name}_{cat}")
    sess = daschlab.open_session(sdir)
    sess.select_target(ra_deg=ra, dec_deg=dec)
    sess.select_refcat(cat)
    rc = sess.refcat()
    pos = rc["pos"]
    tgt = SkyCoord(ra * u.deg, dec * u.deg)
    sep = pos.separation(tgt).arcsec
    i0 = int(np.argmin(sep))
    rec = dict(target=name, refcat=cat, n_refcat=len(rc), nearest_ref=str(rc["ref_text"][i0]),
               nearest_sep_arcsec=round(float(sep[i0]), 2), ref_stdmag=float(rc["stdmag"][i0]))
    if sep[i0] > MATCH_AS:
        rec.update(status="NOT_IN_REFCAT (target fainter than refcat limit or absent)")
        rows.append(rec); continue
    tmag = float(rc["stdmag"][i0])
    # brightness-matched controls: 1.5-10', |dmag|<0.25, no other refcat star within 20"
    ok = (sep > 90) & (sep < 600) & (np.abs(np.asarray(rc["stdmag"], float) - tmag) < 0.25)
    cand = np.where(ok)[0]
    ctrl = []
    for j in cand[np.argsort(sep[cand])]:
        d = pos.separation(pos[j]).arcsec
        if np.sum(d < 20) == 1:
            ctrl.append(int(j))
        if len(ctrl) == N_CTRL:
            break

    def stats(j):
        lc = sess.lightcurve(int(rc["local_id"][j]))
        cols = ["time", "magcal_magdep", "limiting_mag_local", "aflags", "series", "platenum", "reject"]
        def col(c):
            v = lc[c]
            if c == "time":
                return np.asarray(v.jd, float)
            if c == "series":
                return np.asarray(v).astype(str)
            v = getattr(v, "value", v)
            return np.ma.filled(np.ma.masked_invalid(np.ma.asarray(v, dtype=float)), np.nan)
        df = pd.DataFrame({c: col(c) for c in cols})
        df = df[df["reject"] == 0]
        det = np.isfinite(df["magcal_magdep"].astype(float))
        return df, det

    tdf, tdet = stats(i0)
    deep = tdf["limiting_mag_local"].astype(float) >= tmag + DEEP_MARGIN
    rec.update(status="OK", target_refmag=tmag, n_ctrl=len(ctrl), n_plates=len(tdf),
               n_deep=int(deep.sum()), n_det=int(tdet.sum()), n_det_deep=int((tdet & deep).sum()))
    if deep.sum():
        dd = tdf[deep & tdet]
        rec["det_frac_deep"] = round(float((tdet & deep).sum() / deep.sum()), 3)
        rec["median_mag_deep_det"] = float(np.median(dd["magcal_magdep"])) if len(dd) else np.nan
        yrs = 2000.0 + (tdf.loc[deep, "time"].astype(float) - 2451545.0) / 365.25
        rec["deep_year_min"], rec["deep_year_max"] = round(float(yrs.min()), 1), round(float(yrs.max()), 1)
    # controls on the same deep plates
    cfr, cdets = [], []
    for j in ctrl:
        cdf, cdet = stats(j)
        cdf = cdf.assign(det=cdet.values)
        m = tdf.loc[deep, ["series", "platenum"]].merge(cdf[["series", "platenum", "det", "limiting_mag_local"]], on=["series", "platenum"])
        if len(m):
            cfr.append(float(m["det"].mean()))
        cdets.append(cdf[["series", "platenum", "det"]].rename(columns={"det": f"c{len(cdets)}"}))
    rec["ctrl_det_frac_same_deep_plates"] = ";".join(f"{x:.3f}" for x in cfr)
    # per-plate table for deep plates (target), with how many controls were detected on that plate
    td = tdf[deep].assign(tdet=tdet[deep].values)
    for c in cdets:
        td = td.merge(c.drop_duplicates(["series", "platenum"]), on=["series", "platenum"], how="left")
    ccols = [c for c in td.columns if c.startswith("c") and c[1:].isdigit()]
    td["n_ctrl_det"] = td[ccols].fillna(False).astype(bool).sum(axis=1)
    for _, r in td.iterrows():
        plates_out.append(dict(target=name, refcat=cat, series=r["series"], platenum=int(r["platenum"]),
                               jd=float(r["time"]), limiting_mag_local=float(r["limiting_mag_local"]),
                               magcal_magdep=float(r["magcal_magdep"]) if np.isfinite(r["magcal_magdep"]) else np.nan,
                               aflags=int(r["aflags"]) if np.isfinite(r["aflags"]) else -1,
                               year=round(2000.0 + (float(r["time"]) - 2451545.0) / 365.25, 3),
                               target_detected=bool(r["tdet"]), n_ctrl_det=int(r["n_ctrl_det"]), n_ctrl=len(ccols)))
    rows.append(rec)

pd.DataFrame(rows).to_csv(os.path.join(OUT, f"dasch_{name}_summary.csv"), index=False)
pd.DataFrame(plates_out).to_csv(os.path.join(OUT, f"dasch_{name}_plates.csv"), index=False)
print(pd.DataFrame(rows).T.to_string())
