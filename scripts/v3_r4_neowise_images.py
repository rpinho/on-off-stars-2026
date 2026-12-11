#!/usr/bin/env python3
"""v3 Rank 4 (Gaia DR4 5362426995896831104) NEOWISE-R image-level check (referee R4 fix 5).

Question: is the ~0.55 mag W1 visit-parity swing (x.0 vs x.5 visits) an artifact of the bright WISE
stars at 79" (W1=8.75) and 153" (W1=7.25) -- diffraction spikes / scattered light / ghosts whose
footprint rotates with the ~180 deg scan-direction flip between parities -- or intrinsic?

Method
  1. IRSA IBE search of NEOWISE-R L1b frames covering the target (all 22 visits, W1+W2); download
     480" cutouts of every frame with qual_frame > 0 (cached in $ONOFF_WORK/r4_nw/frames, default _work/ in the bundle).
  2. Per frame: astrometric re-centre on the W1=8.75 star; forced aperture photometry (r = 2.5 px =
     6.9") with a local sigma-clipped annulus (25"-41") on (a) target, (b) the 4 bundled field
     controls (74"-119"), (c) 4 extra 'spike-matched' controls: AllWISE stars of W1 12.5-14 lying
     60-170" from the bright star; (d) 72 blank-sky apertures on a ring of radius 79.1" around the
     W1=8.75 star (every 5 deg; positions within 15" of any AllWISE source masked) and a 153.3" ring
     around the W1=7.25 star -> measures spike/scattered-light surface brightness at the target's
     separation as a function of position angle, per parity.  Also a Gaussian-PSF + plane fit
     (FWHM fixed 6.1"/6.4") of target centroid & flux, to test for elongation/centroid shifts.
  3. Differential magnitudes of target vs ensemble of controls per frame -> per-visit medians.
  4. Sky-grid resampled, zero-point-normalised median stacks per parity -> difference image.
Outputs: data/v3/r4_neowise_image_photometry.csv (per frame), data/v3/r4_neowise_image_visits.csv,
         data/v3/r4_neowise_ring_profile.csv, figures/r4_neowise_images.png
"""
import io
import os
import time
import threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.io import ascii, fits
from astropy.wcs import WCS
from astropy.stats import sigma_clipped_stats
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BASE = os.path.dirname(ROOT)
OUT = os.path.join(ROOT, "data", "v3")
WD = os.path.join(os.environ.get("ONOFF_WORK", os.path.join(ROOT, "_work")), "r4_nw")  # scratch; defaults inside the bundle
FR = os.path.join(WD, "frames")
os.makedirs(FR, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

RA0, DEC0 = 165.449359, -48.116754
S1 = (165.481643, -48.112476, 8.746)   # 79.1"  PA 78.8
S2 = (165.486921, -48.082340, 7.251)   # 153.3" PA 36.1
PIX = 2.75
SIZE = 480
_tls = threading.local()


def sess():
    s = getattr(_tls, "s", None)
    if s is None:
        s = requests.Session()
        s.headers["User-Agent"] = "on-off-stars-v3/1.0"
        _tls.s = s
    return s


def irsa_tap(q):
    r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync",
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=90)
    print("IRSA TAP HTTP", r.status_code)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def sep_pa(ra, dec, ra0, dec0):
    dx = (np.asarray(ra) - ra0) * np.cos(np.radians(dec0)) * 3600
    dy = (np.asarray(dec) - dec0) * 3600
    return np.hypot(dx, dy), np.degrees(np.arctan2(dx, dy)) % 360


def offset(ra0, dec0, sep, pa):
    dec = dec0 + sep * np.cos(np.radians(pa)) / 3600
    ra = ra0 + sep * np.sin(np.radians(pa)) / 3600 / np.cos(np.radians(dec0))
    return ra, dec


def get_meta():
    fp = os.path.join(WD, "ibe_meta.tbl")
    if not os.path.exists(fp):
        r = requests.get("https://irsa.ipac.caltech.edu/ibe/search/wise/neowiser/p1bm_frm",
                         params={"POS": f"{RA0},{DEC0}"}, timeout=120)
        print("IBE search HTTP", r.status_code)
        r.raise_for_status()
        open(fp, "w").write(r.text)
    t = ascii.read(fp, format="ipac").to_pandas()
    t["yr"] = 2000 + (t.mjd_obs - 51544.5) / 365.25
    t["visit"] = np.round(t.yr * 2) / 2
    t["parity"] = np.where((t.visit % 1) == 0, "x.0", "x.5")
    return t


def fname(r):
    return os.path.join(FR, f"{r.scan_id}{int(r.frame_num):03d}-w{int(r.band)}.fits")


def download(r):
    fp = fname(r)
    if os.path.exists(fp) and os.path.getsize(fp) > 5000:
        return 200
    fn = f"{int(r.frame_num):03d}"
    url = (f"https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/{r.scangrp}/{r.scan_id}/"
           f"{fn}/{r.scan_id}{fn}-w{int(r.band)}-int-1b.fits")
    code = None
    for att in range(4):
        try:
            time.sleep(0.15)
            resp = sess().get(url, params={"center": f"{RA0},{DEC0}", "size": f"{SIZE}arcsec",
                                           "gzip": "false"}, timeout=60)
            code = resp.status_code
            if code == 200 and resp.content[:6] == b"SIMPLE":
                open(fp, "wb").write(resp.content)
                return 200
        except Exception as e:
            code = str(e)[:60]
        time.sleep(1.0 * (att + 1))
    return code


def aper(img, x, y, r=2.5, rin=9.1, rout=14.9):
    ny, nx = img.shape
    Y, X = np.mgrid[0:ny, 0:nx]
    d = np.hypot(X - x, Y - y)
    ma = (d <= r) & np.isfinite(img)
    mb = (d >= rin) & (d <= rout) & np.isfinite(img)
    if ma.sum() < 0.8 * np.pi * r * r or mb.sum() < 50:
        return np.nan, np.nan, np.nan
    _, bg, sd = sigma_clipped_stats(img[mb], sigma=2.5)
    f = np.nansum(img[ma] - bg)
    return f, bg, sd * np.sqrt(ma.sum())


def gfit(img, x, y, fwhm_px, bgsd):
    ny, nx = img.shape
    Y, X = np.mgrid[0:ny, 0:nx]
    m = (np.abs(X - x) <= 4) & (np.abs(Y - y) <= 4) & np.isfinite(img)
    if m.sum() < 60:
        return [np.nan] * 5
    Xs, Ys, Z = X[m], Y[m], img[m]
    s = fwhm_px / 2.3548

    def model(p):
        return p[2] * np.exp(-((Xs - p[0]) ** 2 + (Ys - p[1]) ** 2) / (2 * s * s)) / (2 * np.pi * s * s) \
            + p[3] + p[4] * (Xs - x) + p[5] * (Ys - y)
    p0 = [x, y, max(10.0, float(np.nansum(Z - np.median(Z)))), float(np.median(Z)), 0, 0]
    try:
        res = least_squares(lambda p: model(p) - Z, p0,
                            bounds=([x - 2, y - 2, -1e7, -1e6, -1e4, -1e4], [x + 2, y + 2, 1e8, 1e6, 1e4, 1e4]))
        # second moments of residual-free source for elongation
        return [res.x[0] - x, res.x[1] - y, res.x[2], res.x[4], res.x[5]]
    except Exception:
        return [np.nan] * 5


def recentre(img, w, ra, dec):
    x, y = [float(v) for v in w.world_to_pixel_values(ra, dec)]
    ny, nx = img.shape
    Y, X = np.mgrid[0:ny, 0:nx]
    m = (np.hypot(X - x, Y - y) <= 3) & np.isfinite(img)
    if m.sum() < 15:
        return 0.0, 0.0
    _, bg, _ = sigma_clipped_stats(img, sigma=3)
    wts = np.clip(img[m] - bg, 0, None)
    if wts.sum() <= 0:
        return 0.0, 0.0
    return float((X[m] * wts).sum() / wts.sum() - x), float((Y[m] * wts).sum() / wts.sum() - y)


def main():
    t = get_meta()
    t = t[t.qual_frame > 0].reset_index(drop=True)
    print("frames qual>0:", len(t))
    with ThreadPoolExecutor(4) as ex:
        codes = list(ex.map(download, [r for _, r in t.iterrows()]))
    t["http"] = codes
    print("download status counts:", pd.Series(codes).astype(str).value_counts().to_dict())

    # AllWISE sources in field for masks / extra controls
    aw = irsa_tap(f"SELECT designation,ra,dec,w1mpro,w2mpro,cc_flags,w1rchi2 FROM allwise_p3as_psd WHERE "
                  f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA0},{DEC0},0.085))=1")
    aw["sep_t"], _ = sep_pa(aw.ra, aw.dec, RA0, DEC0)
    aw["sep_s1"], _ = sep_pa(aw.ra, aw.dec, S1[0], S1[1])
    aw.to_csv(os.path.join(WD, "allwise_field_300as.csv"), index=False)
    fc = pd.read_csv(os.path.join(ROOT, "data", "r4_neowise_field_controls.csv"))
    ctrls = [(r.AllWISE, r.ra, r.dec, "bundled_field_ctrl") for _, r in fc.iterrows()]
    ex2 = aw[(aw.w1mpro.between(12.3, 14.2)) & (aw.sep_s1.between(55, 175)) & (aw.sep_t > 25)]
    ex2 = ex2[~ex2.designation.isin([c[0] for c in ctrls])].copy()
    # isolation: no other AllWISE source within 18"
    iso = []
    for _, r in ex2.iterrows():
        s, _ = sep_pa(aw.ra, aw.dec, r.ra, r.dec)
        iso.append(((s > 0.5) & (s < 18)).sum() == 0)
    ex2 = ex2[np.array(iso, bool)].sort_values("sep_s1")
    for _, r in ex2.head(6).iterrows():
        ctrls.append((r.designation, r.ra, r.dec, f"spike_matched_ctrl(cc={r.cc_flags},sep_s1={r.sep_s1:.0f})"))
    # NOTE: the bundled r4_neowise_field_controls.csv quotes sep 74-119" but its RA/Dec are 236-430" from
    # the target (only one lies inside a 480" cutout).  Add local isolated AllWISE stars 40-200" away.
    loc = aw[(aw.w1mpro.between(12.0, 14.5)) & (aw.sep_t.between(40, 200)) & (aw.sep_s1 > 40)].copy()
    loc = loc[~loc.designation.isin([c[0] for c in ctrls])]
    iso = []
    for _, r in loc.iterrows():
        s, _ = sep_pa(aw.ra, aw.dec, r.ra, r.dec)
        s2, _ = sep_pa(S2[0], S2[1], r.ra, r.dec)
        iso.append(((s > 0.5) & (s < 18)).sum() == 0 and float(s2) > 40)
    loc = loc[np.array(iso, bool)].sort_values("sep_t")
    for _, r in loc.head(8).iterrows():
        ctrls.append((r.designation, r.ra, r.dec, f"local_isolated_ctrl(W1={r.w1mpro:.2f},sep_t={r.sep_t:.0f})"))
    print("controls:", [(c[0], c[3]) for c in ctrls])

    # ring positions
    rings = []
    for star, rad, tag in [(S1, 79.1, "S1_79as"), (S2, 153.3, "S2_153as")]:
        for pa in np.arange(0, 360, 5.0):
            ra, dec = offset(star[0], star[1], rad, pa)
            s, _ = sep_pa(aw.ra, aw.dec, ra, dec)
            st, _ = sep_pa(ra, dec, RA0, DEC0)
            if (s < 15).any():   # mask every catalogued source, including the target itself
                continue
            rings.append((tag, pa, ra, dec, float(st)))
    _, pa_t_s1 = sep_pa(RA0, DEC0, S1[0], S1[1])
    _, pa_t_s2 = sep_pa(RA0, DEC0, S2[0], S2[1])
    print(f"target PA from S1 {float(pa_t_s1):.1f}, from S2 {float(pa_t_s2):.1f}")

    rows, ringrows = [], []
    grid_n = 251
    gx = (np.arange(grid_n) - grid_n // 2) * (PIX / 2)
    GX, GY = np.meshgrid(gx, gx)
    gdec = DEC0 + GY / 3600
    gra = RA0 - GX / 3600 / np.cos(np.radians(DEC0))   # east to the left
    stacks = {}
    for _, r in t.iterrows():
        fp = fname(r)
        if not os.path.exists(fp):
            continue
        try:
            with fits.open(fp) as h:
                img = h[0].data.astype(float)
                hdr = h[0].header
        except Exception:
            continue
        w = WCS(hdr)
        zp = float(hdr.get("MAGZP", r.magzp))
        b = int(r.band)
        dx, dy = recentre(img, w, S1[0], S1[1])
        if abs(dx) > 2 or abs(dy) > 2:
            dx, dy = 0.0, 0.0
        # detector orientation: PA of +y detector axis on sky
        xa, ya = [float(v) for v in w.world_to_pixel_values(RA0, DEC0)]
        ra_b, dec_b = w.pixel_to_world_values(xa, ya + 10)
        _, pa_y = sep_pa(ra_b, dec_b, RA0, DEC0)
        _, gbg, gsd = sigma_clipped_stats(img, sigma=3)
        rec = dict(scan_id=r.scan_id, frame_num=int(r.frame_num), band=b, mjd=r.mjd_obs, yr=r.yr,
                   visit=r.visit, parity=r.parity, qual_frame=int(r.qual_frame), magzp=zp,
                   moon_sep=r.moon_sep, saa_sep=r.saa_sep, det_y_pa_deg=float(pa_y),
                   recentre_dx=dx, recentre_dy=dy, global_bg=gbg, global_sd=gsd)
        xt, yt = xa + dx, ya + dy
        f, bg, ef = aper(img, xt, yt)
        rec.update(t_flux=f, t_bg_ann=bg, t_eflux=ef, t_bg_minus_global=bg - gbg,
                   t_mag_zp=zp - 2.5 * np.log10(f) if f > 0 else np.nan)
        fw = 6.1 / PIX if b == 1 else 6.4 / PIX
        gdx, gdy, gf, sx, sy = gfit(img, xt, yt, fw, gsd)
        rec.update(t_psf_dx_px=gdx, t_psf_dy_px=gdy, t_psf_flux=gf, t_bg_grad_x=sx, t_bg_grad_y=sy)
        cfl = []
        for i, (nm, cra, cdec, role) in enumerate(ctrls):
            cx, cy = [float(v) for v in w.world_to_pixel_values(cra, cdec)]
            cf, cbg, _ = aper(img, cx + dx, cy + dy)
            rec[f"c{i}_flux"] = cf
            rec[f"c{i}_bg_minus_global"] = cbg - gbg if cbg == cbg else np.nan
            cfl.append(cf)
        cfl = np.array(cfl, float)
        good = np.isfinite(cfl) & (cfl > 0)
        if good.sum() >= 2 and f > 0:
            # ensemble: sum of control flux -> differential mag
            rec["t_dmag_vs_ens"] = -2.5 * np.log10(f / np.nansum(cfl[good])) 
            rec["n_ctrl"] = int(good.sum())
        # star flux (S1) for normalisation of scattered light
        sx1, sy1 = [float(v) for v in w.world_to_pixel_values(S1[0], S1[1])]
        rec["s1_flux"], _, _ = aper(img, sx1 + dx, sy1 + dy, r=4.0, rin=12, rout=18)
        rows.append(rec)
        for tag, pa, ra, dec, st in rings:
            x, y = [float(v) for v in w.world_to_pixel_values(ra, dec)]
            if not (3 < x < img.shape[1] - 3 and 3 < y < img.shape[0] - 3):
                continue
            Y, X = np.mgrid[0:img.shape[0], 0:img.shape[1]]
            m = (np.hypot(X - x - dx, Y - y - dy) <= 2.5) & np.isfinite(img)
            ringrows.append(dict(ring=tag, pa=pa, band=b, parity=r.parity, visit=r.visit,
                                 sb=float(np.nanmean(img[m]) - gbg) / gsd if gsd > 0 else np.nan,
                                 sep_target=st))
        # stack
        X_, Y_ = w.world_to_pixel_values(gra.ravel(), gdec.ravel())
        samp = map_coordinates(img, [np.asarray(Y_) + dy, np.asarray(X_) + dx], order=1,
                               cval=np.nan).reshape(GX.shape)
        samp = (samp - gbg) * 10 ** (0.4 * ((20.5 if b == 1 else 19.5) - zp))
        stacks.setdefault((b, r.parity), []).append(samp.astype(np.float32))

    df = pd.DataFrame(rows)
    ctab = pd.DataFrame([dict(idx=i, name=c[0], ra=c[1], dec=c[2], role=c[3]) for i, c in enumerate(ctrls)])
    ctab.to_csv(os.path.join(OUT, "r4_neowise_image_controls.csv"), index=False)
    df.to_csv(os.path.join(OUT, "r4_neowise_image_photometry.csv"), index=False)
    rg = pd.DataFrame(ringrows)
    rprof = rg.groupby(["ring", "band", "parity", "pa"]).sb.median().reset_index()
    rprof.to_csv(os.path.join(OUT, "r4_neowise_ring_profile.csv"), index=False)

    # per-visit summary
    vis = []
    for (b, v), g in df.groupby(["band", "visit"]):
        g = g[g.t_flux > 0]
        if len(g) < 3:
            continue
        d = dict(band=b, visit=v, parity=g.parity.iloc[0], n=len(g),
                 det_y_pa=float(np.median(g.det_y_pa_deg)),
                 t_mag_zp_med=float(np.median(g.t_mag_zp)),
                 t_dmag_ens_med=float(np.nanmedian(g.t_dmag_vs_ens)),
                 t_dmag_ens_sem=float(1.2533 * np.nanstd(g.t_dmag_vs_ens) / np.sqrt(len(g))),
                 t_bg_minus_global_med=float(np.median(g.t_bg_minus_global)),
                 t_psf_dx=float(np.nanmedian(g.t_psf_dx_px)), t_psf_dy=float(np.nanmedian(g.t_psf_dy_px)),
                 s1_mag_zp=float(np.median(g.magzp - 2.5 * np.log10(g.s1_flux.clip(1e-3)))))
        for i in range(len(ctrls)):
            cf = g[f"c{i}_flux"]
            d[f"c{i}_mag_zp"] = float(np.nanmedian(g.magzp - 2.5 * np.log10(cf.where(cf > 0))))
        vis.append(d)
    vis = pd.DataFrame(vis)
    vis.to_csv(os.path.join(OUT, "r4_neowise_image_visits.csv"), index=False)

    print("\n=== per-visit (W1) ===")
    pd.set_option("display.width", 250)
    print(vis[vis.band == 1].round(3).to_string())
    for b in [1, 2]:
        v = vis[vis.band == b]
        a = v[v.parity == "x.0"]
        c = v[v.parity == "x.5"]
        print(f"W{b}: target zp-mag  x.5 - x.0 = {c.t_mag_zp_med.mean() - a.t_mag_zp_med.mean():+.3f};"
              f" differential vs ens x.5-x.0 = {c.t_dmag_ens_med.mean() - a.t_dmag_ens_med.mean():+.3f};"
              f" local-bg excess x.5-x.0 = {c.t_bg_minus_global_med.mean() - a.t_bg_minus_global_med.mean():+.2f} DN;"
              f" det PA x.0={a.det_y_pa.median():.1f} x.5={c.det_y_pa.median():.1f}")
        for i in range(len(ctrls)):
            print(f"   ctrl{i} {ctrls[i][0]} x.5-x.0 = {c[f'c{i}_mag_zp'].mean() - a[f'c{i}_mag_zp'].mean():+.3f}  visit std={v[f'c{i}_mag_zp'].std():.3f}")
    # ring at target PA
    for tag, pat in [("S1_79as", float(pa_t_s1)), ("S2_153as", float(pa_t_s2))]:
        for b in [1, 2]:
            for p in ["x.0", "x.5"]:
                q = rprof[(rprof.ring == tag) & (rprof.band == b) & (rprof.parity == p)]
                if len(q) == 0:
                    continue
                dpa = np.abs(((q.pa - pat + 180) % 360) - 180)
                near = q[dpa <= 12].sb.median()
                print(f"{tag} W{b} {p}: ring SB (sigma units) median all PA={q.sb.median():+.3f}, "
                      f"max={q.sb.max():+.3f} at PA {q.pa[q.sb.idxmax()]:.0f}; within 12deg of target PA={near:+.3f}")

    # stacks
    med = {k: np.nanmedian(np.array(v), axis=0) for k, v in stacks.items()}
    np.savez_compressed(os.path.join(WD, "parity_stacks.npz"),
                        **{f"w{k[0]}_{k[1]}": v for k, v in med.items()})
    make_plot(med, vis, rprof, float(pa_t_s1), float(pa_t_s2), gx)


def make_plot(med, vis, rprof, pa1, pa2, gx):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 4, figsize=(20, 15))
    ext = [gx[0], gx[-1], gx[0], gx[-1]]
    sx1, sy1 = -(S1[0] - RA0) * np.cos(np.radians(DEC0)) * 3600, (S1[1] - DEC0) * 3600
    sx2, sy2 = -(S2[0] - RA0) * np.cos(np.radians(DEC0)) * 3600, (S2[1] - DEC0) * 3600
    for j, b in enumerate([1, 2]):
        a, c = med.get((b, "x.0")), med.get((b, "x.5"))
        if a is None or c is None:
            continue
        sd = np.nanstd(a[np.abs(a) < np.nanpercentile(np.abs(a), 80)])
        for k, (im, ttl) in enumerate([(a, f"W{b} median stack x.0 visits"), (c, f"W{b} median stack x.5 visits")]):
            axx = ax[j, k]
            axx.imshow(np.arcsinh(im / (3 * sd)), origin="lower", extent=ext, cmap="gray_r", vmin=-1, vmax=6)
            axx.set_title(ttl)
        diff = c - a
        axx = ax[j, 2]
        axx.imshow(diff, origin="lower", extent=ext, cmap="RdBu_r", vmin=-8 * sd, vmax=8 * sd)
        axx.set_title(f"W{b}: x.5 - x.0 (red = brighter in x.5)")
        for axx in ax[j, :3]:
            axx.invert_xaxis()
            axx.plot(0, 0, "o", mfc="none", mec="lime", ms=14)
            axx.plot(sx1, sy1, "+", c="orange", ms=12)
            axx.plot(sx2, sy2, "+", c="red", ms=12)
            axx.set_xlabel('West offset ["] (east to the right)'); axx.set_ylabel('North offset ["]')
            axx.set_xlim(gx[-1], gx[0])
        # zoom residual on target
        axx = ax[j, 3]
        n = len(gx) // 2
        z = 22
        axx.imshow(diff[n - z:n + z + 1, n - z:n + z + 1], origin="lower", cmap="RdBu_r",
                   vmin=-np.nanmax(np.abs(diff[n - z:n + z + 1, n - z:n + z + 1])),
                   vmax=np.nanmax(np.abs(diff[n - z:n + z + 1, n - z:n + z + 1])),
                   extent=[gx[n - z], gx[n + z], gx[n - z], gx[n + z]])
        axx.set_xlim(gx[n + z], gx[n - z])
        axx.set_title(f"W{b} x.5-x.0 zoom on target (point-like => intrinsic)")
    # visit light curve
    axx = ax[2, 0]
    for b, col in [(1, "k"), (2, "m")]:
        v = vis[vis.band == b]
        for p, mk in [("x.0", "o"), ("x.5", "s")]:
            q = v[v.parity == p]
            axx.errorbar(q.visit, q.t_dmag_ens_med - v.t_dmag_ens_med.median(), q.t_dmag_ens_sem, fmt=mk,
                         c=col, mfc=col if p == "x.0" else "none", label=f"W{b} {p}")
        ccols = [c for c in v.columns if c.startswith("c") and c.endswith("_mag_zp")]
        for cc in ccols:
            axx.plot(v.visit, v[cc] - v[cc].median() + (0.9 if b == 1 else 1.3), ".-", c="gray" if b == 1 else "pink", lw=0.5)
    axx.invert_yaxis(); axx.set_xlabel("visit"); axx.set_ylabel("target - ensemble (mag, offset)")
    axx.set_title("Forced aperture: target (points) vs controls (offset lines)")
    axx.legend(fontsize=7)
    axx = ax[2, 1]
    for b, col in [(1, "k"), (2, "m")]:
        v = vis[vis.band == b]
        axx.scatter(v.det_y_pa, v.t_dmag_ens_med, c=col, s=12, label=f"W{b}")
    axx.invert_yaxis(); axx.set_xlabel("detector +y PA on sky (deg)"); axx.set_ylabel("target-ens dmag")
    axx.legend(); axx.set_title("Target vs scan orientation")
    for k, (tag, pat) in enumerate([("S1_79as", pa1), ("S2_153as", pa2)]):
        axx = ax[2, 2 + k]
        for b, ls in [(1, "-"), (2, ":")]:
            for p, col in [("x.0", "b"), ("x.5", "r")]:
                q = rprof[(rprof.ring == tag) & (rprof.band == b) & (rprof.parity == p)]
                axx.plot(q.pa, q.sb, ls, c=col, label=f"W{b} {p}")
        axx.axvline(pat, c="g", lw=2, label="target PA")
        axx.set_xlabel("PA around bright star (deg)"); axx.set_ylabel("median sky SB in r=2.5px aper (global sigma)")
        axx.set_title(f"Ring {tag}: spike/scattered-light profile"); axx.legend(fontsize=7)
    plt.tight_layout()
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    fp = os.path.join(ROOT, "figures", "r4_neowise_images.png")
    plt.savefig(fp, dpi=90)
    print("saved", fp)


if __name__ == "__main__":
    main()
