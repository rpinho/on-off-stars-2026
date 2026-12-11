#!/usr/bin/env python3
"""Two-component forced Moffat PSF deblending of Rank 1 (2241990009599974656) and its 7.55"
neighbor in raw IRSA NEOWISE-R W1 & W2 cutouts across 2014-2024.44."""
import os
import time
import requests
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from scipy.optimize import least_squares

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
NW_DIR = os.path.join(DATA, "cache_neowise_cutouts_r1")
os.makedirs(NW_DIR, exist_ok=True)

RA_T, DEC_T = 292.026704, 63.279716
RA_N7, DEC_N7 = 292.029546, 63.281449
RA_REF, DEC_REF, W1_REF, W2_REF = 292.028637, 63.296463, 11.562, 11.652


def moffat2d(X, Y, x0, y0, f, alpha, beta):
    r2 = (X - x0) ** 2 + (Y - y0) ** 2
    norm = (beta - 1.0) / (np.pi * alpha ** 2)
    return f * norm * (1.0 + r2 / (alpha ** 2)) ** (-beta)


def main():
    sess = requests.Session()
    sess.headers["User-Agent"] = "on-off-stars-2026/2.0"

    ri = sess.get("https://irsa.ipac.caltech.edu/ibe/search/wise/neowiser/p1bm_frm", params={"POS": f"{RA_T},{DEC_T}"}, timeout=45)
    t_nw = Table.read(ri.text, format="ipac").to_pandas()
    t_nw["yr"] = 2000.0 + (t_nw["mjd_obs"] - 51544.5) / 365.25
    good_nw = t_nw[(t_nw["qual_frame"] >= 5) & (t_nw["saa_sep"] > 5) & (t_nw["moon_sep"] > 20)].copy()

    sel = []
    for bnd in [1, 2]:
        sub = good_nw[good_nw["band"] == bnd]
        sel.append(sub[sub["yr"] < 2016.8].sort_values("mjd_obs").iloc[::3].head(15))
        sel.append(sub[(sub["yr"] >= 2019.0) & (sub["yr"] < 2021.0)].sort_values("mjd_obs").iloc[::3].head(10))
        sel.append(sub[(sub["yr"] >= 2023.0) & (sub["yr"] <= 2024.1)].sort_values("mjd_obs").iloc[::2].head(15))
        sel.append(sub[sub["yr"] > 2024.1].sort_values("mjd_obs"))
    df_sel = pd.concat(sel, ignore_index=True).drop_duplicates(["scan_id", "frame_num", "band"])

    rows = []
    for _, r in df_sel.iterrows():
        sg = str(r["scangrp"])
        sid = str(r["scan_id"])
        fn_num = f"{int(r['frame_num']):03d}"
        bnd = int(r["band"])
        fn = f"{sid}{fn_num}-w{bnd}"
        fp = os.path.join(NW_DIR, f"{fn}.fits")
        if not os.path.exists(fp):
            url = f"https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/{sg}/{sid}/{fn_num}/{sid}{fn_num}-w{bnd}-int-1b.fits"
            time.sleep(0.25)
            resp = sess.get(url, params={"center": f"{RA_T},{DEC_T}", "size": "150arcsec", "gzip": "false"}, timeout=25)
            if resp.status_code == 200 and resp.content[:6] == b"SIMPLE":
                open(fp, "wb").write(resp.content)
        if not os.path.exists(fp):
            continue

        with fits.open(fp) as hdul:
            img = hdul[0].data.astype(np.float64)
            hdr = hdul[0].header
        wcs = WCS(hdr)
        ny, nx = img.shape
        Y_full, X_full = np.mgrid[0:ny, 0:nx]
        _, med_bg, _ = sigma_clipped_stats(img[np.isfinite(img)], sigma=3.0)
        xr, yr_p = map(float, wcs.world_to_pixel_values(RA_REF, DEC_REF))
        if not (5 < xr < nx - 5 and 5 < yr_p < ny - 5):
            continue
        mr = (np.abs(X_full - xr) <= 4) & (np.abs(Y_full - yr_p) <= 4) & np.isfinite(img)
        if mr.sum() < 40:
            continue
        Xr, Yr, Zr = X_full[mr], Y_full[mr], img[mr] - med_bg
        rp = least_squares(
            lambda p: moffat2d(Xr, Yr, p[0], p[1], p[2], p[3], p[4]) + p[5] - Zr,
            [xr, yr_p, max(50.0, float(Zr.sum())), 1.3, 2.5, 0.0],
            bounds=([xr - 1.5, yr_p - 1.5, 0.0, 0.6, 1.5, -500], [xr + 1.5, yr_p + 1.5, 1e8, 3.5, 8.0, 500]),
        )
        dx_ast, dy_ast = rp.x[0] - xr, rp.x[1] - yr_p
        f_ref, alpha, beta = rp.x[2], rp.x[3], rp.x[4]

        xt, yt = [c + d for c, d in zip(map(float, wcs.world_to_pixel_values(RA_T, DEC_T)), (dx_ast, dy_ast))]
        x7, y7 = [c + d for c, d in zip(map(float, wcs.world_to_pixel_values(RA_N7, DEC_N7)), (dx_ast, dy_ast))]
        xc, yc = 0.5 * (xt + x7), 0.5 * (yt + y7)
        mb = ((X_full - xc) ** 2 + (Y_full - yc) ** 2 <= 5.5 ** 2) & np.isfinite(img)
        if mb.sum() < 45:
            continue
        Xb, Yb, Zb = X_full[mb], Y_full[mb], img[mb] - med_bg
        Mt = moffat2d(Xb, Yb, xt, yt, 1.0, alpha, beta)
        M7 = moffat2d(Xb, Yb, x7, y7, 1.0, alpha, beta)
        ft, f7, _ = np.linalg.lstsq(np.column_stack([Mt, M7, np.ones_like(Mt)]), Zb, rcond=None)[0]
        ft_blend = np.linalg.lstsq(np.column_stack([Mt, np.ones_like(Mt)]), Zb, rcond=None)[0][0]
        yr = float(r["yr"])
        m_ref = W1_REF if bnd == 1 else W2_REF
        grp = "ON_14_16" if yr < 2016.8 else ("MID_19_20" if yr < 2021.0 else ("OFF_23" if yr < 2024.1 else "OFF_24_44"))
        rows.append({
            "frame_key": fn, "mjd_obs": float(r["mjd_obs"]), "yr": yr, "band": bnd, "epoch_grp": grp,
            "mag_t": m_ref - 2.5 * np.log10(ft / f_ref) if (ft > 0 and f_ref > 0) else np.nan,
            "mag_n7": m_ref - 2.5 * np.log10(f7 / f_ref) if (f7 > 0 and f_ref > 0) else np.nan,
            "mag_blend": m_ref - 2.5 * np.log10(ft_blend / f_ref) if (ft_blend > 0 and f_ref > 0) else np.nan,
            "f_ratio_t": ft / f_ref, "f_ratio_n7": f7 / f_ref, "alpha": alpha, "beta": beta,
        })

    out_fp = os.path.join(DATA, "r1_neowise_deblend_2comp_all.csv")
    pd.DataFrame(rows).sort_values(["band", "yr"]).to_csv(out_fp, index=False)
    print(f"Saved {out_fp} ({len(rows)} frames)")


if __name__ == "__main__":
    main()
