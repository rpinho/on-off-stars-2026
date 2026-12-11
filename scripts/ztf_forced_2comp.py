#!/usr/bin/env python3
"""Two-component forced Moffat PSF photometry on ZTF cutouts for Rank 1 (2241990009599974656)
and its 2.54" G=20.42 neighbor across 2018-2025, plus the 7.75" neighbor and faint control FC1."""
import io
import math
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
CUT_DIR = os.path.join(DATA, "cache_ztf_cutouts_r1")
os.makedirs(CUT_DIR, exist_ok=True)

SID_T = 2241990009599974656
SID_N2 = 2241990005309718528
SID_N7 = 2241990009599974784
SID_REF = 2241990043959712256
SID_FC1 = 2241988562194132608
RA_T, DEC_T = 292.026704, 63.279716


def prop_radec(row, obsjd):
    yr = 2000.0 + (obsjd - 2451545.0) / 365.25
    dt = yr - float(row["ref_epoch"])
    pmra = float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0
    ra = float(row["ra"]) + (pmra * dt / 3.6e6) / math.cos(math.radians(float(row["dec"])))
    dec = float(row["dec"]) + (pmdec * dt / 3.6e6)
    return ra, dec


def moffat2d(X, Y, x0, y0, f, alpha, beta):
    r2 = (X - x0) ** 2 + (Y - y0) ** 2
    norm = (beta - 1.0) / (np.pi * alpha ** 2)
    return f * norm * (1.0 + r2 / (alpha ** 2)) ** (-beta)


def main():
    sess = requests.Session()
    sess.headers["User-Agent"] = "on-off-stars-2026/2.0"

    q_f = (
        f"SELECT source_id, ra, dec, pmra, pmdec, ref_epoch, phot_g_mean_mag, bp_rp "
        f"FROM gaiadr4.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA_T},{DEC_T},{60.0/3600.0:.6f}))=1"
    )
    stars = pd.read_csv(io.StringIO(sess.post(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_f}, timeout=30
    ).text))

    ri = sess.get("https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci", params={"POS": f"{RA_T},{DEC_T}"}, timeout=60)
    t_ibe = Table.read(ri.text, format="ipac").to_pandas()
    t_ibe["yr"] = 2000.0 + (t_ibe["obsjd"] - 2451545.0) / 365.25
    clean = t_ibe[(t_ibe["infobits"] == 0) & (t_ibe["seeing"] <= 2.3) & (t_ibe["maglimit"] >= 19.8)].copy()

    zg_df = clean[clean["filtercode"] == "zg"].sort_values("obsjd")
    zr_df = clean[clean["filtercode"] == "zr"].sort_values("obsjd")
    zi_df = clean[clean["filtercode"] == "zi"].sort_values("obsjd")

    pairs = pd.merge_asof(
        zg_df.assign(obsjd_g=zg_df["obsjd"]), zr_df.assign(obsjd_r=zr_df["obsjd"]),
        on="obsjd", tolerance=0.25, direction="nearest", suffixes=("_g", "_r")
    ).dropna(subset=["filefracday_r"])
    pairs["yr_int"] = pairs["yr_g"].astype(int)

    sel_pairs = []
    for _, grp in pairs.groupby("yr_int"):
        g_sorted = grp.assign(score=grp["seeing_g"] + grp["seeing_r"]).sort_values("score")
        seen_nids = set()
        for _, row in g_sorted.iterrows():
            if row["nid_g"] not in seen_nids:
                sel_pairs.append(row)
                seen_nids.add(row["nid_g"])
                if len(seen_nids) >= 6:
                    break

    zi_pairs = pd.merge_asof(
        zi_df.assign(obsjd_i=zi_df["obsjd"]), zr_df.assign(obsjd_r=zr_df["obsjd"]),
        on="obsjd", tolerance=0.25, direction="nearest", suffixes=("_i", "_r")
    ).dropna(subset=["filefracday_r"])
    zi_pairs["yr_int"] = zi_pairs["yr_i"].astype(int)
    sel_zi = []
    for _, grp in zi_pairs.groupby("yr_int"):
        g_sorted = grp.assign(score=grp["seeing_i"] + grp["seeing_r"]).sort_values("score")
        seen_nids = set()
        for _, row in g_sorted.iterrows():
            if row["nid_i"] not in seen_nids:
                sel_zi.append(row)
                seen_nids.add(row["nid_i"])
                if len(seen_nids) >= 3:
                    break

    img_rows = {}
    for row in sel_pairs:
        for suf in ("_g", "_r"):
            ff = str(row["filefracday" + suf]).split(".")[0]
            key = (ff, int(row["field" + suf]), row["filtercode" + suf], int(row["ccdid" + suf]), int(row["qid" + suf]))
            img_rows[key] = {k: row[k + suf] for k in ["field", "filtercode", "ccdid", "qid", "imgtypecode", "obsjd", "seeing", "maglimit"]}
            img_rows[key]["filefracday"] = ff
    for row in sel_zi:
        for suf in ("_i", "_r"):
            ff = str(row["filefracday" + suf]).split(".")[0]
            key = (ff, int(row["field" + suf]), row["filtercode" + suf], int(row["ccdid" + suf]), int(row["qid" + suf]))
            img_rows[key] = {k: row[k + suf] for k in ["field", "filtercode", "ccdid", "qid", "imgtypecode", "obsjd", "seeing", "maglimit"]}
            img_rows[key]["filefracday"] = ff

    row_t = stars[stars["source_id"] == SID_T].iloc[0]
    row_n2 = stars[stars["source_id"] == SID_N2].iloc[0]
    row_n7 = stars[stars["source_id"] == SID_N7].iloc[0]
    row_ref = stars[stars["source_id"] == SID_REF].iloc[0]
    row_fc1 = stars[stars["source_id"] == SID_FC1].iloc[0]

    results = []
    for _, info in img_rows.items():
        ff = info["filefracday"]
        fn = f"{ff}_{int(info['field']):06d}_{info['filtercode']}_c{int(info['ccdid']):02d}_q{int(info['qid'])}.fits"
        fp = os.path.join(CUT_DIR, fn)
        if not os.path.exists(fp):
            url = (
                f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{ff[:4]}/{ff[4:8]}/{ff[8:]}/"
                f"ztf_{ff}_{int(info['field']):06d}_{info['filtercode']}_c{int(info['ccdid']):02d}_{info['imgtypecode']}_q{int(info['qid'])}_sciimg.fits"
            )
            time.sleep(0.35)
            r = sess.get(url, params={"center": f"{RA_T},{DEC_T}", "size": "130arcsec", "gzip": "false"}, timeout=25)
            if r.status_code == 200 and r.content[:6] == b"SIMPLE":
                open(fp, "wb").write(r.content)
        if not os.path.exists(fp):
            continue
        with fits.open(fp) as hdul:
            img = hdul[0].data.astype(np.float64)
            hdr = hdul[0].header
        wcs = WCS(hdr)
        magzp = float(hdr.get("MAGZP", np.nan))
        seeing_hdr = float(hdr.get("SEEING", info["seeing"]))
        gain = float(hdr.get("GAIN", 6.2))
        if not np.isfinite(magzp):
            continue
        _, med_bg, std_bg = sigma_clipped_stats(img[np.isfinite(img)], sigma=3.0)
        ny, nx = img.shape
        Y_full, X_full = np.mgrid[0:ny, 0:nx]

        rap, decp = prop_radec(row_ref, info["obsjd"])
        xp, yp = map(float, wcs.world_to_pixel_values(rap, decp))
        if not (7 < xp < nx - 7 and 7 < yp < ny - 7):
            rap, decp = prop_radec(row_n7, info["obsjd"])
            xp, yp = map(float, wcs.world_to_pixel_values(rap, decp))
        if not (7 < xp < nx - 7 and 7 < yp < ny - 7):
            continue
        mp = (np.abs(X_full - xp) <= 6) & (np.abs(Y_full - yp) <= 6) & np.isfinite(img)
        if mp.sum() < 100:
            continue
        Xp, Yp, Zp = X_full[mp], Y_full[mp], img[mp] - med_bg
        resp = least_squares(
            lambda p: moffat2d(Xp, Yp, p[0], p[1], p[2], p[3], p[4]) + p[5] - Zp,
            [xp, yp, max(100.0, float(Zp.sum())), max(0.8, seeing_hdr / 1.01), 2.5, 0.0],
            bounds=([xp - 1.5, yp - 1.5, 0.0, 0.5, 1.4, -1000], [xp + 1.5, yp + 1.5, 1e8, 5.0, 10.0, 1000]),
        )
        alpha, beta = resp.x[3], resp.x[4]

        ra7, dec7 = prop_radec(row_n7, info["obsjd"])
        x7, y7 = map(float, wcs.world_to_pixel_values(ra7, dec7))
        m7 = (np.abs(X_full - x7) <= 5) & (np.abs(Y_full - y7) <= 5) & np.isfinite(img)
        if m7.sum() < 80:
            continue
        X7, Y7, Z7 = X_full[m7], Y_full[m7], img[m7] - med_bg
        res7 = least_squares(
            lambda p: moffat2d(X7, Y7, p[0], p[1], p[2], alpha, beta) + p[3] - Z7,
            [x7, y7, max(50.0, float(Z7.sum())), 0.0],
            bounds=([x7 - 1.5, y7 - 1.5, 0.0, -500], [x7 + 1.5, y7 + 1.5, 1e8, 500]),
        )
        dx_ast, dy_ast, f_n7 = res7.x[0] - x7, res7.x[1] - y7, res7.x[2]

        rat, dect = prop_radec(row_t, info["obsjd"])
        ran2, decn2 = prop_radec(row_n2, info["obsjd"])
        xt, yt = [c + d for c, d in zip(map(float, wcs.world_to_pixel_values(rat, dect)), (dx_ast, dy_ast))]
        xn2, yn2 = [c + d for c, d in zip(map(float, wcs.world_to_pixel_values(ran2, decn2)), (dx_ast, dy_ast))]
        xc, yc = 0.5 * (xt + xn2), 0.5 * (yt + yn2)
        mb = ((X_full - xc) ** 2 + (Y_full - yc) ** 2 <= 6.5 ** 2) & np.isfinite(img)
        if mb.sum() < 80:
            continue
        Xb, Yb, Zb = X_full[mb], Y_full[mb], img[mb] - med_bg
        Mt = moffat2d(Xb, Yb, xt, yt, 1.0, alpha, beta)
        Mn2 = moffat2d(Xb, Yb, xn2, yn2, 1.0, alpha, beta)
        Mn7 = moffat2d(Xb, Yb, res7.x[0], res7.x[1], 1.0, alpha, beta)
        A = np.column_stack([Mt, Mn2, Mn7, np.ones_like(Mt)])
        c0 = np.linalg.lstsq(A, Zb, rcond=None)[0]
        W = 1.0 / np.maximum(std_bg ** 2 + np.maximum(A @ c0 + med_bg, 0.0) / gain, 1.0)
        cov = np.linalg.inv(A.T @ (A * W[:, None]))
        ft, fn2, _, _ = cov @ ((A * W[:, None]).T @ Zb)
        err_t = math.sqrt(max(cov[0, 0], 0.0))
        err_n2 = math.sqrt(max(cov[1, 1], 0.0))

        A1 = np.column_stack([Mt, Mn7, np.ones_like(Mt)])
        cov1 = np.linalg.inv(A1.T @ (A1 * W[:, None]))
        ft_blend = (cov1 @ ((A1 * W[:, None]).T @ Zb))[0]

        scale = 10 ** (-0.4 * (magzp - 25.0))
        fc1_cal = efc1_cal = np.nan
        raf1, decf1 = prop_radec(row_fc1, info["obsjd"])
        xf1, yf1 = [c + d for c, d in zip(map(float, wcs.world_to_pixel_values(raf1, decf1)), (dx_ast, dy_ast))]
        if 6 < xf1 < nx - 6 and 6 < yf1 < ny - 6:
            mf1 = ((X_full - xf1) ** 2 + (Y_full - yf1) ** 2 <= 5.5 ** 2) & np.isfinite(img)
            if mf1.sum() >= 60:
                Mf1 = moffat2d(X_full[mf1], Y_full[mf1], xf1, yf1, 1.0, alpha, beta)
                Af1 = np.column_stack([Mf1, np.ones_like(Mf1)])
                Zf1 = img[mf1] - med_bg
                cf1 = np.linalg.lstsq(Af1, Zf1, rcond=None)[0]
                Wf1 = 1.0 / np.maximum(std_bg ** 2 + np.maximum(Af1 @ cf1 + med_bg, 0.0) / gain, 1.0)
                covf1 = np.linalg.inv(Af1.T @ (Af1 * Wf1[:, None]))
                ff1 = (covf1 @ ((Af1 * Wf1[:, None]).T @ Zf1))[0]
                ef1 = math.sqrt(max(covf1[0, 0], 0.0))
                fc1_cal, efc1_cal = ff1 * scale, ef1 * scale

        results.append({
            "obsjd": info["obsjd"], "yr": 2000.0 + (info["obsjd"] - 2451545.0) / 365.25,
            "flt": info["filtercode"], "seeing": seeing_hdr, "magzp": magzp,
            "alpha": alpha, "beta": beta, "std_bg": std_bg, "dx_ast": dx_ast, "dy_ast": dy_ast,
            "ft_cal": ft * scale, "et_cal": err_t * scale,
            "fn2_cal": fn2 * scale, "en2_cal": err_n2 * scale,
            "ft_blend_cal": ft_blend * scale, "fn7_cal": f_n7 * scale,
            "fc1_cal": fc1_cal, "efc1_cal": efc1_cal,
            "mag_t": 25.0 - 2.5 * np.log10(ft * scale) if ft > 0 else np.nan,
            "mag_n2": 25.0 - 2.5 * np.log10(fn2 * scale) if fn2 > 0 else np.nan,
            "mag_n7": 25.0 - 2.5 * np.log10(f_n7 * scale) if f_n7 > 0 else np.nan,
            "mag_t_blend": 25.0 - 2.5 * np.log10(ft_blend * scale) if ft_blend > 0 else np.nan,
            "mag_fc1": 25.0 - 2.5 * np.log10(fc1_cal) if (pd.notna(fc1_cal) and fc1_cal > 0) else np.nan,
        })

    out_fp = os.path.join(DATA, "r1_ztf_forced_2comp.csv")
    pd.DataFrame(results).to_csv(out_fp, index=False)
    print(f"Saved {out_fp} ({len(results)} measurements)")


if __name__ == "__main__":
    main()
