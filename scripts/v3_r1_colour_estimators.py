#!/usr/bin/env python3
"""Rank 1 (Gaia DR4 2241990009599974656) colour change under several estimators.

Addresses R4 referee fix 6: report the colour change under several estimators,
apply the per-frame ZTF photometric colour terms, and reframe the dust as
"greyer than interstellar" rather than "refuting grey dust".

Inputs (bundled, offline):
  data/r1_ztf_forced_2comp.csv        3-component forced-PSF fluxes (ZP-only calibration, ZP=25 scale)
  data/v3/r1_ztf_colour_terms.csv     per-frame MAGZP, CLRCOEFF, PCOLOR read from the IRSA cutout headers
                                      (regenerate with --fetch-headers DIR, DIR = folder of the 133 cutouts
                                      written by scripts/ztf_forced_2comp.py)
  data/candidates/2241990009599974656/gaia_ep.csv   Gaia DR4 epoch photometry
  data/r1_neowise_deblend_2comp_all.csv             deblended NEOWISE W1/W2

ZTF calibration convention (ZTF Science Data System Explanatory Supplement):
  m_cal = -2.5 log10(counts) + MAGZP + CLRCOEFF * c_PS1
  with c = (g - r) for zg and zr frames, c = (r - i) for zi frames.
The bundled forced fluxes already include MAGZP but NOT the colour term, so we add
CLRCOEFF * c iteratively, using the target's own (evolving) colour per epoch.

Output: data/v3/r1_colour_estimators.csv  (one row per estimator x colour)
"""
import os, sys, glob, math
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(DATA, "v3")
os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(20261210)
NBOOT = 4000

# Interstellar (R_V = 3.1) reference slopes used throughout the bundle
ISM = {"g-r": 0.37, "r-i": 0.27, "BP-RP": 0.50}
# A_W1/A_r for R_V=3.1 (Yuan+2013 / Wang & Chen 2019: A_W1/A_V ~0.039-0.065, A_r/A_V ~0.86) -> ~0.05-0.08
ISM_W1_over_r = 0.07


def fetch_headers(cutdir):
    from astropy.io import fits
    rows = []
    for f in sorted(glob.glob(os.path.join(cutdir, "*.fits"))):
        h = fits.getheader(f)
        rows.append({"obsjd": float(h["OBSJD"]), "filter": h["FILTER"], "magzp": float(h["MAGZP"]),
                     "clrcoeff": float(h["CLRCOEFF"]), "clrcounc": float(h.get("CLRCOUNC", np.nan)),
                     "pcolor": h.get("PCOLOR"), "file": os.path.basename(f)})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "r1_ztf_colour_terms.csv"), index=False)
    print("wrote", len(df), "header rows")


def load():
    d = pd.read_csv(os.path.join(DATA, "r1_ztf_forced_2comp.csv"))
    ct = pd.read_csv(os.path.join(OUT, "r1_ztf_colour_terms.csv"))
    fmap = {"ZTF_g": "zg", "ZTF_r": "zr", "ZTF_i": "zi"}
    ct["flt"] = ct["filter"].map(fmap)
    d = d.sort_values("obsjd").reset_index(drop=True)
    ct = ct.sort_values("obsjd").reset_index(drop=True)
    m = pd.merge_asof(d, ct[["obsjd", "flt", "clrcoeff", "magzp"]].rename(columns={"magzp": "magzp_hdr"}),
                      on="obsjd", by="flt", tolerance=1e-4, direction="nearest")
    if m["clrcoeff"].isna().any():
        raise SystemExit(f"FAIL-CLOSED: {m['clrcoeff'].isna().sum()} frames lack a colour term")
    if (m["magzp"] - m["magzp_hdr"]).abs().max() > 1e-4:
        raise SystemExit("FAIL-CLOSED: MAGZP mismatch between forced table and headers")
    # same quality cut as the bundle: reference neighbour N7 stable within 0.15 mag of its band median
    keep = []
    for f, s in m.groupby("flt"):
        keep.append(s[(s.mag_n7 - s.mag_n7.median()).abs() < 0.15])
    m = pd.concat(keep).sort_values("obsjd").reset_index(drop=True)
    m = m[m.ft_cal > 0].copy()
    m["m0"] = 25.0 - 2.5 * np.log10(m.ft_cal)
    m["e0"] = 1.0857 * m.et_cal / m.ft_cal
    m["yint"] = m.yr.astype(int)
    return m


def apply_colour_terms(m, niter=6):
    """Iteratively add CLRCOEFF*colour using the target's per-year colour."""
    m = m.copy()
    m["mc"] = m["m0"]
    for _ in range(niter):
        yr = m.groupby(["yint", "flt"]).mc.median().unstack()
        gr = (yr.get("zg") - yr.get("zr"))
        ri = (yr.get("zr") - yr.get("zi"))
        # fill missing years by nearest available year
        gr = gr.reindex(range(2018, 2026)).interpolate(limit_direction="both")
        ri = ri.reindex(range(2018, 2026)).interpolate(limit_direction="both")
        c = np.where(m.flt == "zi", m.yint.map(ri), m.yint.map(gr))
        m["mc"] = m["m0"] + m["clrcoeff"] * c
    return m


def paired(m, a, b, col):
    A = m[m.flt == a].sort_values("obsjd"); B = m[m.flt == b].sort_values("obsjd")
    p = pd.merge_asof(A, B, on="obsjd", tolerance=0.25, direction="nearest", suffixes=("_a", "_b")).dropna(subset=[col + "_b"])
    p["c"] = p[col + "_a"] - p[col + "_b"]
    p["ce"] = np.hypot(p.e0_a, p.e0_b)
    p["rmag"] = p[col + "_b"] if b == "zr" else p[col + "_a"]
    p["y"] = p.yint_a
    return p


def boot_ci(fn, *arrs):
    n = len(arrs[0]); vals = []
    for _ in range(NBOOT):
        idx = RNG.integers(0, n, n)
        try:
            vals.append(fn(*[x[idx] for x in arrs]))
        except Exception:
            pass
    vals = np.array(vals); vals = vals[np.isfinite(vals)]
    return np.percentile(vals, [16, 50, 84]), np.std(vals)


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "--fetch-headers":
        fetch_headers(sys.argv[2])
    m0 = load()
    rows = []
    for label, m in (("no_colour_term", m0.assign(mc=m0.m0)), ("with_ZTF_colour_term", apply_colour_terms(m0))):
        for cname, (a, b) in {"g-r": ("zg", "zr"), "r-i": ("zr", "zi")}.items():
            p = paired(m, a, b, "mc")
            # (1) paired-night estimator, 2018 vs 2024 yearly means (bundle's original estimator)
            y18, y24 = p[p.y == 2018], p[p.y == 2024]
            d1 = y24.c.mean() - y18.c.mean()
            e1 = math.hypot(y24.c.std(ddof=1) / math.sqrt(len(y24)), y18.c.std(ddof=1) / math.sqrt(len(y18)))
            rows.append(dict(calib=label, colour=cname, estimator="paired_nights_yearly_mean_2024_minus_2018",
                             value=d1, err=e1, sigma=d1 / e1, n=f"{len(y18)}+{len(y24)}"))
            # (2) difference of single-band yearly medians (no pairing), bootstrap errors
            def ymed(flt, y):
                s = m[(m.flt == flt) & (m.yint == y)].mc.values
                return s
            ga18, gb18, ga24, gb24 = ymed(a, 2018), ymed(b, 2018), ymed(a, 2024), ymed(b, 2024)
            d2 = (np.median(ga24) - np.median(gb24)) - (np.median(ga18) - np.median(gb18))
            bs = []
            for _ in range(NBOOT):
                r = lambda x: np.median(RNG.choice(x, len(x)))
                bs.append((r(ga24) - r(gb24)) - (r(ga18) - r(gb18)))
            e2 = np.std(bs)
            rows.append(dict(calib=label, colour=cname, estimator="yearly_median_difference_2024_minus_2018",
                             value=d2, err=e2, sigma=d2 / e2, n=f"{len(ga18)},{len(gb18)},{len(ga24)},{len(gb24)}"))
            # (3) OLS slope of colour vs r over all paired nights 2018-2024 (bootstrap)
            q = p[(p.y >= 2018) & (p.y <= 2024)]
            x, yv = q.rmag.values, q.c.values
            ols = np.polyfit(x, yv, 1)[0]
            (lo, med, hi), sd = boot_ci(lambda X, Y: np.polyfit(X, Y, 1)[0], x, yv)
            rows.append(dict(calib=label, colour=cname, estimator="OLS_slope_dcolour_dr_paired_2018_2024",
                             value=ols, err=sd, sigma=ols / sd, n=str(len(q)), frac_ism=ols / ISM[cname]))
            # (3b) same OLS slope, but errors from a YEAR-BLOCK bootstrap (nights within a season are correlated)
            yrs = np.unique(q.y.values); bs = []
            for _ in range(NBOOT):
                pick = RNG.choice(yrs, len(yrs))
                sub = pd.concat([q[q.y == yy] for yy in pick])
                if sub.rmag.nunique() > 2 and np.ptp(sub.rmag.values) > 0.3:
                    bs.append(np.polyfit(sub.rmag.values, sub.c.values, 1)[0])
            sdb = np.std(bs)
            rows.append(dict(calib=label, colour=cname, estimator="OLS_slope_dcolour_dr_paired_2018_2024_YEARBLOCK_bootstrap",
                             value=ols, err=sdb, sigma=ols / sdb, n=f"{len(q)} nights in {len(yrs)} seasons", frac_ism=ols / ISM[cname],
                             ci95=f"[{np.percentile(bs, 2.5):.3f},{np.percentile(bs, 97.5):.3f}]"))
            # (4) Theil-Sen slope with its 95% CI
            ts = stats.theilslopes(yv, x, alpha=0.95)
            rows.append(dict(calib=label, colour=cname, estimator="TheilSen_slope_dcolour_dr_paired_2018_2024",
                             value=ts[0], err=(ts[3] - ts[2]) / 3.92, sigma=ts[0] / ((ts[3] - ts[2]) / 3.92),
                             n=str(len(q)), frac_ism=ts[0] / ISM[cname], ci95=f"[{ts[2]:.3f},{ts[3]:.3f}]"))
            # (5) weighted least-squares slope using per-point errors
            w = 1.0 / np.maximum(q.ce.values, 0.01) ** 2
            X = np.column_stack([x, np.ones_like(x)])
            cov = np.linalg.inv(X.T @ (X * w[:, None]))
            beta = cov @ ((X * w[:, None]).T @ yv)
            chi2 = np.sum(w * (yv - X @ beta) ** 2) / max(len(yv) - 2, 1)
            se = math.sqrt(cov[0, 0] * max(chi2, 1.0))
            rows.append(dict(calib=label, colour=cname, estimator="WLS_slope_dcolour_dr_paired_2018_2024_errscaled",
                             value=beta[0], err=se, sigma=beta[0] / se, n=str(len(q)), frac_ism=beta[0] / ISM[cname]))
            # (6) Spearman rank correlation colour vs r
            rho, pv = stats.spearmanr(x, yv)
            rows.append(dict(calib=label, colour=cname, estimator="Spearman_colour_vs_r_paired_2018_2024",
                             value=rho, err=np.nan, sigma=np.nan, n=str(len(q)), p_value=pv))
    # Gaia BP-RP slope (Theil-Sen) for context
    ep = pd.read_csv(os.path.join(DATA, "candidates", "2241990009599974656", "gaia_ep.csv"))
    gcol = [c for c in ep.columns if c.lower() in ("g_mag", "mag_g", "g")][0]
    bcol = [c for c in ep.columns if c.lower() in ("bp_mag", "mag_bp", "bp")][0]
    rcol = [c for c in ep.columns if c.lower() in ("rp_mag", "mag_rp", "rp")][0]
    e = ep[[gcol, bcol, rcol]].dropna()
    ts = stats.theilslopes(e[bcol] - e[rcol], e[gcol], alpha=0.95)
    rows.append(dict(calib="Gaia_DR4_EP", colour="BP-RP", estimator="TheilSen_slope_dBPRP_dG_all_epochs",
                     value=ts[0], err=(ts[3] - ts[2]) / 3.92, sigma=ts[0] / ((ts[3] - ts[2]) / 3.92), n=str(len(e)),
                     frac_ism=ts[0] / ISM["BP-RP"], ci95=f"[{ts[2]:.3f},{ts[3]:.3f}]"))
    ols = np.polyfit(e[gcol], e[bcol] - e[rcol], 1)[0]
    rows.append(dict(calib="Gaia_DR4_EP", colour="BP-RP", estimator="OLS_slope_dBPRP_dG_all_epochs",
                     value=ols, err=np.nan, sigma=np.nan, n=str(len(e)), frac_ism=ols / ISM["BP-RP"]))
    # Infrared-to-optical depth ratio ("greyness")
    nw = pd.read_csv(os.path.join(DATA, "r1_neowise_deblend_2comp_all.csv"))
    rows.append(dict(calib="NEOWISE_debl_vs_ZTF_forced", colour="dW1/dr", estimator="ratio_2024_minus_2014-16_over_r_2024_minus_2018",
                     value=0.419 / 2.24, err=np.nan, sigma=np.nan, n="see report",
                     frac_ism=(0.419 / 2.24) / ISM_W1_over_r))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "r1_colour_estimators.csv"), index=False, float_format="%.4f")
    pd.set_option("display.width", 220)
    print(out.to_string())


if __name__ == "__main__":
    main()
