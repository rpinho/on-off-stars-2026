#!/usr/bin/env python3
"""v3 Rank 4 (5362426995896831104): NEOWISE W1 vs near-simultaneous Gaia G (and ASAS-SN g)
correlation, with robustness/permutation tests, plus Lomb-Scargle periodograms with window
functions for NEOWISE W1, Gaia G and ASAS-SN g (referee R4 fix 5).

Matching: each NEOWISE visit (exposures grouped by round(yr*2)/2, ~1-3 d long) is reduced to its
median MJD and median W1/W2 (bundled neowise_r.csv, qual_frame>0, no other cuts).  Gaia G transits
(bundled gaia_ep.csv, g_obs_time + 55197.0 = MJD(TCB~UTC at this level)) within +/-W days of the
visit median MJD are median-combined.  W in {3, 5, 10, 15, 20, 30, 45} d; a visit needs >= 1 Gaia
transit (also reported with >= 2).
Permutation tests (20000 draws each):
  P1  full shuffle of W1 across matched visits (naive)
  P2  parity-preserving shuffle (W1 permuted only among visits of the same x.0/x.5 parity)
  P3  cyclic shifts of the W1 visit sequence by an even number of visits (keeps parity alternation
      and autocorrelation) -- exhaustive
  Also Spearman of parity-demeaned residuals (removes any pure parity term from both series).
Outputs: data/v3/r4_w1_gaia_correlation.csv (+ _pairs.csv), data/v3/r4_periodograms.csv,
         data/v3/r4_periodogram_peaks.csv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
from astropy.timeseries import LombScargle

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
D = os.path.join(ROOT, "data", "candidates", "5362426995896831104")
OUT = os.path.join(ROOT, "data", "v3")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261211)
NPERM = 20000


def load():
    nw = pd.read_csv(os.path.join(D, "neowise_r.csv"))
    nw = nw[nw.qual_frame > 0].copy()
    nw["yr"] = 2000 + (nw.mjd - 51544.5) / 365.25
    nw["visit"] = np.round(nw.yr * 2) / 2
    v = nw.groupby("visit").agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), w2=("w2mpro", "median"),
                                n=("w1mpro", "size"), w1_sd=("w1mpro", "std")).reset_index()
    v["parity"] = np.where(v.visit % 1 == 0, 0, 1)
    ep = pd.read_csv(os.path.join(D, "gaia_ep.csv")).dropna(subset=["g_mag"])
    ep["mjd"] = ep.g_obs_time + 55197.0
    asn = pd.read_csv(os.path.join(D, "asassn_v3.csv"), comment="#")
    asn = asn[(asn.quality == 0) & np.isfinite(asn.flux) & (asn.band == "g")].copy()  # g only (R6: V and g were mixed)
    asn["mjd"] = asn.bjd - 2400000.5
    return nw, v, ep, asn


def match(v, t, y, W, nmin=1):
    out = []
    for _, r in v.iterrows():
        m = np.abs(t - r.mjd) <= W
        if m.sum() >= nmin:
            out.append((r.visit, r.mjd, r.w1, r.w2, r.parity, float(np.median(y[m])), int(m.sum()),
                        float(np.median(np.abs(t[m] - r.mjd)))))
    return pd.DataFrame(out, columns=["visit", "mjd", "w1", "w2", "parity", "opt", "n_opt", "med_abs_dt"])


def perm_tests(p, col="w1"):
    x, y, par = p[col].values, p.opt.values, p.parity.values
    rho0 = spearmanr(x, y)[0]
    n = len(x)
    # P1
    r1 = np.array([spearmanr(rng.permutation(x), y)[0] for _ in range(NPERM)])
    # P2
    r2 = []
    for _ in range(NPERM):
        xx = x.copy()
        for k in (0, 1):
            idx = np.where(par == k)[0]
            xx[idx] = rng.permutation(x[idx])
        r2.append(spearmanr(xx, y)[0])
    r2 = np.array(r2)
    # P3: cyclic even shifts (exact)
    r3 = np.array([spearmanr(np.roll(x, s), y)[0] for s in range(2, n, 2)]) if n > 3 else np.array([])
    p1 = (np.sum(np.abs(r1) >= abs(rho0)) + 1) / (NPERM + 1)
    p2 = (np.sum(np.abs(r2) >= abs(rho0)) + 1) / (NPERM + 1)
    p3 = (np.sum(np.abs(r3) >= abs(rho0)) + 1) / (len(r3) + 1) if len(r3) else np.nan
    # parity-demeaned residuals
    xr = x - np.array([x[par == k].mean() for k in par])
    yr = y - np.array([y[par == k].mean() for k in par])
    rr = spearmanr(xr, yr) if (par == 0).sum() > 1 and (par == 1).sum() > 1 else (np.nan, np.nan)
    return rho0, p1, p2, p3, rr[0], rr[1]


def main():
    nw, v, ep, asn = load()
    rows, pair_rows = [], []
    for label, t, y, sign in [("Gaia_G_mag", ep.mjd.values, ep.g_mag.values, 1),
                              ("ASASSN_g_fluxmag", asn.mjd.values, None, 1)]:
        if label.startswith("ASASSN"):
            # forced flux -> median flux in window, converted to pseudo-mag  (-2.5log10 f)
            y = asn.flux.values
        for W in [3, 5, 10, 15, 20, 30, 45]:
            for nmin in [1, 2]:
                p = match(v, t, y, W, nmin)
                if label.startswith("ASASSN"):
                    p = p[p.opt > 0].copy()
                    p["opt"] = -2.5 * np.log10(p.opt) + 22.5 - 2.5 * np.log10(1)  # arbitrary ZP; rank-only
                if len(p) < 5:
                    continue
                rho, p1, p2, p3, rres, pres = perm_tests(p)
                pr, pp = pearsonr(p.w1, p.opt)
                sr, sp = spearmanr(p.w1, p.opt)
                rho2 = spearmanr(p.w2, p.opt)
                rows.append(dict(optical=label, window_days=W, min_opt_points=nmin, N_visits=len(p),
                                 visits=";".join(f"{x:.1f}" for x in p.visit),
                                 spearman_rho=sr, spearman_p=sp, pearson_r=pr, pearson_p=pp,
                                 spearman_W2_rho=rho2[0], spearman_W2_p=rho2[1],
                                 perm_p_full_shuffle=p1, perm_p_parity_preserving=p2,
                                 perm_p_cyclic_even_shift=p3,
                                 spearman_parity_demeaned_rho=rres, spearman_parity_demeaned_p=pres,
                                 n_x0=int((p.parity == 0).sum()), n_x5=int((p.parity == 1).sum()),
                                 opt_parity_diff_x5_minus_x0=float(p.opt[p.parity == 1].mean() - p.opt[p.parity == 0].mean()),
                                 w1_parity_diff_x5_minus_x0=float(p.w1[p.parity == 1].mean() - p.w1[p.parity == 0].mean())))
                if nmin == 1:
                    q = p.copy(); q["optical"] = label; q["window_days"] = W
                    pair_rows.append(q)
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(OUT, "r4_w1_gaia_correlation.csv"), index=False)
    pd.concat(pair_rows).to_csv(os.path.join(OUT, "r4_w1_gaia_correlation_pairs.csv"), index=False)
    pd.set_option("display.width", 260)
    print(res[["optical", "window_days", "min_opt_points", "N_visits", "spearman_rho", "spearman_p", "pearson_r",
               "perm_p_full_shuffle", "perm_p_parity_preserving", "perm_p_cyclic_even_shift",
               "spearman_parity_demeaned_rho", "spearman_parity_demeaned_p", "opt_parity_diff_x5_minus_x0",
               "w1_parity_diff_x5_minus_x0"]].round(4).to_string())
    print(pd.concat(pair_rows).query("optical=='Gaia_G_mag' and window_days==10").round(3).to_string())

    # ---------------- periodograms ----------------
    pg_rows, peaks = [], []

    def do_ls(name, t, y, dy, fmin, fmax, nf=40000):
        f = np.linspace(fmin, fmax, nf)
        ls = LombScargle(t, y, dy)
        pw = ls.power(f)
        win = LombScargle(t, np.ones_like(t), fit_mean=False, center_data=False).power(f)
        for ff, a, b in zip(f[::4], pw[::4], win[::4]):
            pg_rows.append((name, ff, 1 / ff, a, b))
        order = np.argsort(pw)[::-1]
        used = []
        for i in order:
            if all(abs(f[i] - u) > 3 * (f[1] - f[0]) * 20 for u in used):
                used.append(f[i])
                fap = ls.false_alarm_probability(pw[i], minimum_frequency=fmin, maximum_frequency=fmax)
                peaks.append(dict(series=name, rank=len(used), freq_per_day=f[i], period_days=1 / f[i],
                                  power=pw[i], window_power_at_f=win[i], FAP_baluev=fap))
            if len(used) >= 5:
                break
        # window function peaks
        wo = np.argsort(win)[::-1][:1]
        return f, pw, win

    # NEOWISE visit medians: f range up to visit Nyquist ~ 1/365 d (and beyond to show aliasing)
    do_ls("NEOWISE_W1_visit_medians", v.mjd.values, v.w1.values, None, 1 / 4000, 1 / 60)
    do_ls("NEOWISE_W2_visit_medians", v.mjd.values, v.w2.values, None, 1 / 4000, 1 / 60)
    # individual exposures (intra-visit ~1.6 h cadence -> up to 10 c/d)
    good = nw.w1sigmpro.notna()
    do_ls("NEOWISE_W1_exposures", nw.mjd.values[good], nw.w1mpro.values[good], nw.w1sigmpro.values[good], 1 / 4000, 10.0, 200000)
    gerr = 1.0857 / ep.g_flux_over_error.values
    do_ls("Gaia_G_epochs", ep.mjd.values, ep.g_mag.values, gerr, 1 / 2000, 12.0, 200000)
    am = asn.flux > -1
    do_ls("ASASSN_g_forced_flux", asn.mjd.values[am], asn.flux.values[am], asn.flux_err.values[am], 1 / 3000, 5.0, 200000)
    pd.DataFrame(pg_rows, columns=["series", "freq_per_day", "period_days", "power", "window_power"]).to_csv(
        os.path.join(OUT, "r4_periodograms.csv"), index=False)
    pk = pd.DataFrame(peaks)
    pk.to_csv(os.path.join(OUT, "r4_periodogram_peaks.csv"), index=False)
    print(pk.round(5).to_string())

    # Parity alternation diagnostics
    dmjd = np.diff(v.mjd.values)
    print(f"NEOWISE visit spacing: median {np.median(dmjd):.2f} d (range {dmjd.min():.1f}-{dmjd.max():.1f}); "
          f"visit Nyquist period = {2 * np.median(dmjd):.1f} d")
    a = v[v.parity == 0].w1; b = v[v.parity == 1].w1
    print(f"W1 x.5 - x.0 = {b.mean() - a.mean():+.3f} (x.0 n={len(a)}, x.5 n={len(b)}); "
          f"visits where x.5 fainter than both neighbours: "
          f"{sum(1 for i in range(1, len(v) - 1) if v.parity[i] == 1 and v.w1[i] > max(v.w1[i - 1], v.w1[i + 1]))}"
          f"/{sum(1 for i in range(1, len(v) - 1) if v.parity[i] == 1)}")
    # does the DR4 2.774 d period alternate in phase at NEOWISE visits?
    for P in [2.774]:
        ph = (v.mjd.values / P) % 1
        print(f"P={P} d phase at visits:", np.round(ph, 2))
    # Gaia G itself: parity-like seasonal structure?
    ep["yr"] = 2000 + (ep.mjd - 51544.5) / 365.25
    ep["fy"] = ep.yr % 1
    print("Gaia G median by half-year of calendar (Oct-Mar vs Apr-Sep):",
          ep[(ep.fy < 0.25) | (ep.fy >= 0.75)].g_mag.median(), ep[(ep.fy >= 0.25) & (ep.fy < 0.75)].g_mag.median())


if __name__ == "__main__":
    main()
