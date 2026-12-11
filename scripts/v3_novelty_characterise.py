#!/usr/bin/env python3
"""v3 characterisation of a single survivor (used for the newly unclaimed strict survivor 5811690505027078400
and the re-examined relaxed survivor 4860968432844716544). Referee R4 fix 1.

Usage: v3_novelty_characterise.py <source_id> <summary_csv_name> <png_path>

Everything is fetched live with fail-closed logging (status per service in the summary); data are saved under
data/candidates/<sid>/. Distance: EDSD (L = 1350 pc) on the DR4 parallax corrected by the DR4
`tentative_parallax_bias` (plx_corr = parallax - tentative_parallax_bias), |Z| = |d sin b + 20.8 pc|, exactly as
scripts/reproduce_all.py.
"""
import io
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import theilslopes  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v3_novelty_common import DATA, V3, gaia_tap, http, simbad_tap, write_log  # noqa: E402

GAIA_T0_JD = 2455197.5  # Gaia g_obs_time = BJD(TCB) - 2455197.5


def edsd_dist(plx_corr, err, L=1350.0):
    dg = np.linspace(5.0, 25000.0, 200000)
    lp = 2.0 * np.log(dg) - dg / L - 0.5 * ((plx_corr - 1000.0 / dg) / err) ** 2
    lp -= lp.max(); p = np.exp(lp); c = np.cumsum(p); c /= c[-1]
    return tuple(float(dg[np.searchsorted(c, q)]) for q in (0.5, 0.16, 0.84))


def mad_std(a):
    a = np.asarray(a, float); a = a[np.isfinite(a)]
    return 1.4826 * np.median(np.abs(a - np.median(a))) if len(a) else np.nan


def irsa_tap(q, service):
    st, r = http(service, "GET", "https://irsa.ipac.caltech.edu/TAP/sync", params={"QUERY": q, "FORMAT": "csv"}, timeout=300)
    if st != "OK":
        return st, None
    if "<VOTABLE" in r.text[:300] or "ERROR" in r.text[:100]:
        return "ERR_TAP_ERROR_DOC", None
    return "OK", pd.read_csv(io.StringIO(r.text))


def main(sid, out_name, png):
    sid = int(sid)
    cdir = os.path.join(DATA, "candidates", str(sid)); os.makedirs(cdir, exist_ok=True)
    S = {"source_id": sid}
    status = {}

    # ---------------- Gaia DR4 gaia_source (all columns)
    st, gs = gaia_tap(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={sid}", service="Gaia_TAP_gaia_source")
    status["gaia_source"] = st
    if st != "OK" or len(gs) != 1:
        raise SystemExit(f"gaia_source UNVERIFIED ({st}) -- cannot characterise")
    gs.to_csv(os.path.join(cdir, "gaia_source_dr4_full.csv"), index=False)
    g = gs.iloc[0]
    ra, dec, b = float(g.ra), float(g.dec), float(g.b)
    for c in ["ra", "dec", "l", "b", "parallax", "parallax_error", "parallax_over_error", "tentative_parallax_bias", "pmra", "pmdec",
              "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
              "phot_bp_rp_excess_factor", "teff_gspphot", "logg_gspphot", "ag_gspphot", "distance_gspphot", "radial_velocity",
              "phot_variable_flag", "phot_variable_best_class", "non_single_star", "classprob_dsc_combmod_star"]:
        if c in gs.columns:
            S[c] = g[c]
    bias = float(g.tentative_parallax_bias) if "tentative_parallax_bias" in gs.columns and pd.notna(g.tentative_parallax_bias) else 0.0
    plx_corr = float(g.parallax) - bias
    d50, d16, d84 = edsd_dist(plx_corr, float(g.parallax_error))
    sb = math.sin(math.radians(b))
    S.update({"plx_corr_mas": round(plx_corr, 4), "d_edsd_pc": round(d50, 1), "d_edsd_16": round(d16, 1), "d_edsd_84": round(d84, 1),
              "abs_z_pc": round(abs(d50 * sb + 20.8), 1), "abs_z_16_84": f"{min(abs(d16*sb+20.8), abs(d84*sb+20.8)):.1f}-{max(abs(d16*sb+20.8), abs(d84*sb+20.8)):.1f}",
              "M_G_noext": round(float(g.phot_g_mean_mag) - 5 * math.log10(d50 / 10), 2),
              "v_tan_kms": round(4.74047 * math.hypot(g.pmra, g.pmdec) / 1000 * d50, 1)})

    # ---------------- Gaia DR4 epoch photometry (live CDN, with flux errors) -- compare to bundled
    ep = None
    try:
        from gaia_cdn import CDN_EP, fetch_cdn_table
        cols = ("source_id", "g_obs_time", "g_flux", "g_flux_error", "g_flux_over_error", "g_mag", "bp_obs_time", "bp_mag", "bp_flux_over_error",
                "rp_obs_time", "rp_mag", "rp_flux_over_error", "phot_ccd_proc_flags", "transit_proc_flags", "variability_flag_g_reject")
        try:
            out = fetch_cdn_table(CDN_EP, [sid], cols, return_dict=True)
        except Exception:
            cols = ("source_id", "g_obs_time", "g_flux", "g_flux_error", "g_flux_over_error", "g_mag", "bp_mag", "rp_mag", "phot_ccd_proc_flags", "transit_proc_flags")
            out = fetch_cdn_table(CDN_EP, [sid], cols, return_dict=True)
        ep = out.get(sid)
        if ep is None or len(ep) < 10:
            status["gaia_ep_live"] = "ERR_EMPTY"; ep = None
        else:
            ep = ep.copy()
            for c in ep.columns:
                if ep[c].dtype == object:
                    ep[c] = ep[c].astype(str)
            ep.to_csv(os.path.join(cdir, "gaia_ep_live_with_errors.csv"), index=False)
            status["gaia_ep_live"] = "OK"
    except Exception as e:
        status["gaia_ep_live"] = f"ERR_{type(e).__name__}: {str(e)[:80]}"
    bfp = os.path.join(cdir, "gaia_ep.csv")
    if ep is None and os.path.exists(bfp):
        ep = pd.read_csv(bfp); status["gaia_ep_source"] = "bundled (no errors)"
    elif ep is not None:
        status["gaia_ep_source"] = "live CDN"
        if os.path.exists(bfp):
            bd = pd.read_csv(bfp).dropna(subset=["g_mag"])
            m = pd.merge(bd, ep[["g_obs_time", "g_mag"]].dropna(), on="g_obs_time", suffixes=("_b", "_l"))
            S["ep_bundled_vs_live_max_abs_dmag"] = float((m.g_mag_b - m.g_mag_l).abs().max()) if len(m) else np.nan
            S["ep_bundled_vs_live_n_matched"] = len(m)
    if ep is None:
        raise SystemExit("no epoch photometry")
    epg = ep.dropna(subset=["g_mag"]).sort_values("g_obs_time").copy()
    epg["year"] = 2010.0 + epg.g_obs_time / 365.25
    gm = epg.g_mag.to_numpy(); med = float(np.median(gm)); mad = mad_std(gm)
    S.update({"ep_n_g": len(epg), "ep_g_median": round(med, 3), "ep_g_mad": round(mad, 3), "ep_g_min": round(gm.min(), 3), "ep_g_max": round(gm.max(), 3),
              "ep_g_range": round(gm.max() - gm.min(), 3), "ep_g_trim_5_95": round(np.quantile(gm, .95) - np.quantile(gm, .05), 3),
              "ep_g_skew": round(float(pd.Series(gm).skew()), 3), "ep_span_yr": round(epg.year.max() - epg.year.min(), 2)})
    # colour slope (Theil-Sen on BP-RP vs G, same transits)
    sub = epg.dropna(subset=["bp_mag", "rp_mag"]).copy(); sub["bprp"] = sub.bp_mag - sub.rp_mag
    if len(sub) >= 8:
        ts = theilslopes(sub.bprp, sub.g_mag)
        rng = np.random.default_rng(42); boots = []
        for _ in range(2000):
            ii = rng.integers(0, len(sub), len(sub))
            if np.ptp(sub.g_mag.values[ii]) > 0:
                boots.append(theilslopes(sub.bprp.values[ii], sub.g_mag.values[ii]).slope)
        S.update({"dBPRP_dG_theilsen": round(ts.slope, 3), "dBPRP_dG_ts_ci95": f"[{ts.low_slope:.3f},{ts.high_slope:.3f}]",
                  "dBPRP_dG_boot_16_84": f"[{np.percentile(boots,16):.3f},{np.percentile(boots,84):.3f}]", "n_colour_transits": len(sub),
                  "bprp_bright_quartile": round(float(sub[sub.g_mag <= sub.g_mag.quantile(.25)].bprp.median()), 3),
                  "bprp_faint_quartile": round(float(sub[sub.g_mag >= sub.g_mag.quantile(.75)].bprp.median()), 3)})
    # dips: baseline = 20th percentile of G (bright state; a median/MAD threshold is biased by the dips themselves);
    # dip transits are >= 0.5 mag fainter than baseline, grouped within 20 d
    base = float(np.quantile(gm, 0.20))
    thr = base + 0.5
    S["g_baseline_p20"] = round(base, 3)
    d = epg[epg.g_mag > thr]
    groups = []
    if len(d):
        cur = [d.iloc[0]]
        for _, row in d.iloc[1:].iterrows():
            if row.g_obs_time - cur[-1].g_obs_time <= 20:
                cur.append(row)
            else:
                groups.append(cur); cur = [row]
        groups.append(cur)
    dips = []
    for gr in groups:
        gg = pd.DataFrame(gr)
        dips.append({"year_start": round(gg.year.min(), 3), "year_end": round(gg.year.max(), 3), "n_transits": len(gg),
                     "peak_depth_mag": round(float(gg.g_mag.max() - base), 3),
                     "bjd_peak": round(float(gg.loc[gg.g_mag.idxmax(), "g_obs_time"] + GAIA_T0_JD), 3)})
    pd.DataFrame(dips).to_csv(os.path.join(cdir, "gaia_dips_v3.csv"), index=False)
    S["dip_threshold_mag"] = round(thr, 3)
    S["n_dip_groups"] = len(dips)
    S["dips"] = "; ".join(f"{x['year_start']:.2f}-{x['year_end']:.2f} ({x['n_transits']} tr, peak +{x['peak_depth_mag']:.2f})" for x in dips)
    # 106.5-min consecutive-transit jitter (pairs with dt < 0.085 d)
    if "g_flux_over_error" in epg.columns:
        dt = epg.g_obs_time.diff(); dg = epg.g_mag.diff().abs()
        e = np.hypot(1.0857 / epg.g_flux_over_error, 1.0857 / epg.g_flux_over_error.shift(1))
        m = dt < 0.085
        z = (dg / e)[m]
        S.update({"fov_pairs_n": int(m.sum()), "fov_pairs_gt5sig": int((z > 5).sum()), "fov_pairs_median_absdG": round(float(dg[m].median()), 4),
                  "fov_pairs_median_z": round(float(z.median()), 2), "fov_comparison_baseline": "comparison stars 4/1064 (0.4%) >5 sigma (referee R4)"})
    else:
        S["fov_pairs_n"] = "UNVERIFIED (no flux errors)"

    # ---------------- Gaia DR4 variability tables (fail closed per table)
    vt = {}
    for tbl in ["vari_summary", "vari_classifier_result", "vari_rotation_modulation", "vari_short_timescale", "vari_flaring_star", "vari_yso",
                "vari_eclipsing_binary", "vari_long_period_variable", "vari_agn", "vari_compact_companion", "vari_unsupervised", "science_alerts",
                "spurious_signal", "nss_two_body_orbit", "nss_acceleration_astro", "nss_non_linear_spectro", "vari_rad_vel_statistics"]:
        st, df = gaia_tap(f"SELECT * FROM gaiadr4.{tbl} WHERE source_id={sid}", service=f"Gaia_TAP_{tbl}")
        if st != "OK":
            vt[tbl] = f"UNVERIFIED ({st})"
            continue
        if len(df):
            df.to_csv(os.path.join(cdir, f"dr4_{tbl}.csv"), index=False)
        if not len(df):
            vt[tbl] = "no row"
        elif tbl == "vari_classifier_result":
            keep = [c for c in df.columns if c in ("classifier_name", "classifier_best_class_name", "classifier_best_class_prob")]
            probs = [c for c in df.columns if c.startswith("prob_")]
            parts = []
            for _, r in df.iterrows():
                top = sorted(((r[c], c) for c in probs if pd.notna(r[c])), reverse=True)[:3]
                parts.append(f"{r.get('classifier_name')}: best={r.get('classifier_best_class_name')} ({r.get('classifier_best_class_prob')}); top: " +
                             ",".join(f"{c}={v:.3f}" for v, c in top))
            vt[tbl] = " || ".join(parts)
        elif tbl == "vari_rotation_modulation":
            r = df.iloc[0]
            vt[tbl] = "; ".join(f"{c}={r[c]}" for c in df.columns if c in ("best_rotation_period", "best_rotation_period_error", "max_fit_amplitude", "best_rotation_period_fap", "num_segments", "max_activity_index"))
        elif tbl == "vari_short_timescale":
            r = df.iloc[0]
            vt[tbl] = "; ".join(f"{c}={r[c]}" for c in df.columns if c in ("amplitude_estimate", "frequency", "number_of_fov_transits", "variogram_num_points", "variogram_char_timescales"))
        elif tbl == "vari_summary":
            r = df.iloc[0]
            vt[tbl] = "; ".join(f"{c}={r[c]}" for c in df.columns if c.startswith("in_") and r[c] in (True, "true", "True", 1))
            vt[tbl] = "row present" + (f"; {vt[tbl]}" if vt[tbl] else "")
        else:
            vt[tbl] = f"{len(df)} row(s): " + "; ".join(f"{c}={df.iloc[0][c]}" for c in list(df.columns)[:8])
    for k, v in vt.items():
        S[f"dr4_{k}"] = str(v)[:400]

    # ---------------- neighbours < 15"
    st, nb = gaia_tap(f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep_as "
                      f"FROM gaiadr4.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{15/3600}))=1", service="Gaia_TAP_neighbours")
    if st == "OK":
        nb = nb[nb.source_id != sid].sort_values("sep_as"); nb.to_csv(os.path.join(cdir, "gaia_dr4_neighbours_15as.csv"), index=False)
        S["n_neighbours_lt15as"] = len(nb)
        S["neighbours_lt15as"] = "; ".join(f"{r.source_id} G={r.phot_g_mean_mag:.2f} @{r.sep_as:.2f}\" (flux ratio {10**(-0.4*(r.phot_g_mean_mag-float(g.phot_g_mean_mag))):.3f})" for r in nb.itertuples())
    else:
        S["n_neighbours_lt15as"] = f"UNVERIFIED ({st})"

    # ---------------- AllWISE + NEOWISE (IRSA TAP)
    st, aw = irsa_tap(f"SELECT designation, ra, dec, w1mpro, w1sigmpro, w1snr, w2mpro, w2sigmpro, w2snr, w3mpro, w3sigmpro, w3snr, w4mpro, w4sigmpro, w4snr, cc_flags, ext_flg, ph_qual, "
                      f"j_m_2mass, h_m_2mass, k_m_2mass FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{5/3600}))=1", "IRSA_AllWISE")
    status["allwise"] = st
    if st == "OK":
        aw.to_csv(os.path.join(cdir, "allwise_5as.csv"), index=False)
        if len(aw):
            a = aw.iloc[0]
            S.update({"allwise": a.designation, "W1": a.w1mpro, "W2": a.w2mpro, "W3": a.w3mpro, "W3snr": a.w3snr, "W4": a.w4mpro, "W4snr": a.w4snr,
                      "W1-W2": round(a.w1mpro - a.w2mpro, 3), "Ks-W3": round(a.k_m_2mass - a.w3mpro, 3) if pd.notna(a.k_m_2mass) else np.nan,
                      "allwise_cc_flags": a.cc_flags, "allwise_ph_qual": a.ph_qual, "J": a.j_m_2mass, "H": a.h_m_2mass, "Ks": a.k_m_2mass})
    st, nw = irsa_tap(f"SELECT mjd, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, cc_flags, saa_sep, moon_masked, nb, na "
                      f"FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{3/3600}))=1", "IRSA_NEOWISE")
    status["neowise"] = st
    if st == "OK" and len(nw):
        nw.to_csv(os.path.join(cdir, "neowise_3as.csv"), index=False)
        q = nw[(nw.qual_frame > 0) & nw.w1mpro.notna()].sort_values("mjd").copy()
        q["visit"] = (q.mjd.diff() > 30).cumsum()
        vis = q.groupby("visit").agg(mjd=("mjd", "median"), w1=("w1mpro", "median"), w2=("w2mpro", "median"), n=("mjd", "size")).reset_index()
        vis.to_csv(os.path.join(cdir, "neowise_visits.csv"), index=False)
        S.update({"neowise_n_visits": len(vis), "neowise_W1_range": round(vis.w1.max() - vis.w1.min(), 3), "neowise_W1_median": round(vis.w1.median(), 3),
                  "neowise_W2_range": round(vis.w2.max() - vis.w2.min(), 3)})
    else:
        S["neowise_n_visits"] = f"{'0' if st == 'OK' else 'UNVERIFIED (' + st + ')'}"

    # ---------------- ASAS-SN Sky Patrol V3
    asn = None
    st, r = http("ASASSN_SkyPatrol_V3_cone", "GET", "https://asassn-v3.ifa.hawaii.edu/v3/stars/cone", params={"ra": ra, "dec": dec, "r": 10, "limit": 5, "format": "json"}, timeout=60)
    status["asassn_cone"] = st
    if st == "OK":
        try:
            rows = r.json().get("rows", [])
            S["asassn_cone_rows"] = json.dumps(rows)[:300]
            if rows:
                asid = rows[0]["star_id"]
                st2, r2 = http("ASASSN_SkyPatrol_V3_lc", "GET", f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{asid}/lc",
                               params={"aperture": "default", "band": "all", "cols": "lean", "coverage": "available", "error_model": "legacy",
                                       "exclude_quality": "0", "fields": "all", "format": "csv", "rows": "all"}, timeout=180)
                status["asassn_lc"] = st2
                if st2 == "OK" and len(r2.text) > 100:
                    open(os.path.join(cdir, "asassn_v3.csv"), "w").write(r2.text)
                    asn = pd.read_csv(io.StringIO(r2.text), comment="#")
        except Exception as e:
            status["asassn_lc"] = f"ERR_{type(e).__name__}"
    if asn is not None and len(asn):
        asn["year"] = 2000 + (asn["jd"] - 2451544.5) / 365.25 if "jd" in asn.columns else np.nan
        cols = list(asn.columns)
        S["asassn_columns"] = ",".join(cols)[:200]
        good = asn.copy()
        if "quality" in good.columns:
            good = good[good.quality.astype(str).isin(["0", "G"])]
        for band in ("g", "V"):
            bb = good[good.band == band] if "band" in good.columns else pd.DataFrame()
            if len(bb):
                fl = pd.to_numeric(bb["flux"], errors="coerce") if "flux" in bb.columns else None
                det = bb[(pd.to_numeric(bb.get("mag_err", pd.Series(dtype=float)), errors="coerce") < 0.25)] if "mag_err" in bb.columns else bb
                yr = bb.assign(f=fl).groupby(bb.year.round(0).astype(int)).f.median() if fl is not None else None
                S[f"asassn_{band}_n"] = len(bb)
                S[f"asassn_{band}_n_det_err<0.25"] = len(det)
                if len(det):
                    S[f"asassn_{band}_det_mag_median"] = round(float(pd.to_numeric(det["mag"], errors="coerce").median()), 3)
                if yr is not None:
                    S[f"asassn_{band}_yearly_median_flux_mJy"] = "; ".join(f"{k}:{v:.3f}" for k, v in yr.items())

    # ---------------- ZTF (SNAD) -- only meaningful for dec > -31
    if dec > -31.5:
        st, r = http("SNAD_ZTF", "GET", "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json", params={"ra": ra, "dec": dec, "radius_arcsec": 2.5}, timeout=60)
        status["ztf_snad"] = st
        if st == "OK":
            open(os.path.join(cdir, "ztf_snad.json"), "w").write(r.text)
            j = r.json()
            S["ztf_n_oids"] = len(j)
            S["ztf_summary"] = "; ".join(f"{k} {v['meta'].get('filter')} n={len(v['lc'])} range={max(p['mag'] for p in v['lc'])-min(p['mag'] for p in v['lc']):.2f}" for k, v in j.items() if v.get("lc"))[:300]
    else:
        status["ztf_snad"] = f"N/A (dec={dec:.1f} below ZTF limit)"

    # ---------------- SIMBAD identity, otypes, bibcodes
    st, sb = simbad_tap(f"SELECT b.oid, b.main_id, b.otype, b.sp_type, b.nbref, DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{ra},{dec}))*3600 AS sep "
                        f"FROM basic AS b WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra},{dec},{15/3600}))=1")
    status["simbad"] = st
    if st == "OK" and len(sb):
        sb = sb.sort_values("sep"); o = sb.iloc[0]
        S.update({"simbad_main_id": o.main_id, "simbad_otype": o.otype, "simbad_sp_type": o.sp_type, "simbad_nbref": o.nbref, "simbad_sep_as": round(o.sep, 2)})
        st2, ids = simbad_tap(f"SELECT id FROM ident WHERE oidref={int(o.oid)}")
        st3, ots = simbad_tap(f"SELECT otype FROM otypes WHERE oidref={int(o.oid)}")
        st4, refs = simbad_tap(f'SELECT r.bibcode, r."year", r.title FROM has_ref AS h JOIN ref AS r ON h.oidbibref=r.oidbib WHERE h.oidref={int(o.oid)}')
        S["simbad_identifiers"] = "; ".join(ids.id.astype(str)) if st2 == "OK" else f"UNVERIFIED ({st2})"
        S["simbad_all_otypes"] = ",".join(sorted(set(ots.otype.astype(str)))) if st3 == "OK" else f"UNVERIFIED ({st3})"
        if st4 == "OK":
            refs.to_csv(os.path.join(cdir, "simbad_references.csv"), index=False)
            S["simbad_bibcodes"] = " | ".join(f"{r.bibcode}: {str(r.title)[:90]}" for r in refs.itertuples())
        else:
            S["simbad_bibcodes"] = f"UNVERIFIED ({st4})"
    elif st == "OK":
        S["simbad_main_id"] = "none <15\""

    for k, v in status.items():
        S[f"status_{k}"] = v
    pd.DataFrame([S]).T.reset_index().rename(columns={"index": "field", 0: "value"}).to_csv(os.path.join(V3, out_name), index=False)
    write_log(os.path.join(cdir, "v3_service_log.csv"))

    # ---------------- figure
    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    a = ax[0, 0]
    a.plot(epg.year, epg.g_mag, "k.", label="G")
    if "bp_mag" in epg.columns:
        a.plot(epg.year, epg.bp_mag, ".", color="tab:blue", ms=3, label="BP")
        a.plot(epg.year, epg.rp_mag, ".", color="tab:red", ms=3, label="RP")
    a.axhline(thr, color="grey", ls=":", lw=1)
    a.invert_yaxis(); a.set_xlabel("year"); a.set_ylabel("mag"); a.legend(fontsize=8)
    a.set_title(f"Gaia DR4 {sid} epoch photometry (N_G={len(epg)})", fontsize=10)
    a = ax[0, 1]
    if len(sub) >= 8:
        a.plot(sub.g_mag, sub.bprp, "k.")
        xx = np.linspace(sub.g_mag.min(), sub.g_mag.max(), 10)
        a.plot(xx, ts.intercept + ts.slope * xx, "r-", label=f"Theil-Sen d(BP-RP)/dG={ts.slope:+.3f}")
        a.legend(fontsize=8)
    a.set_xlabel("G"); a.set_ylabel("BP-RP"); a.set_title("colour vs brightness (same transit)", fontsize=10)
    a = ax[1, 0]
    if asn is not None and len(asn) and "band" in asn.columns:
        for band, c in (("V", "tab:green"), ("g", "tab:cyan")):
            bb = asn[(asn.band == band)]
            if len(bb):
                a.errorbar(bb.year, pd.to_numeric(bb.flux, errors="coerce"), yerr=pd.to_numeric(bb.get("flux_err", 0*bb.year), errors="coerce"), fmt=".", ms=2, alpha=.3, color=c, label=f"ASAS-SN {band}")
        a.set_ylabel("flux (mJy)"); a.legend(fontsize=8)
    a.set_xlabel("year"); a.set_title("ASAS-SN Sky Patrol V3 (aperture flux)", fontsize=10)
    a = ax[1, 1]
    if status.get("neowise") == "OK" and "neowise_n_visits" in S and isinstance(S["neowise_n_visits"], (int, np.integer)) and S["neowise_n_visits"] > 0:
        vis["year"] = 2000 + (vis.mjd + 2400000.5 - 2451544.5) / 365.25
        a.plot(vis.year, vis.w1, "o-", color="tab:orange", label="W1 visit median")
        a.plot(vis.year, vis.w2, "s-", color="tab:purple", label="W2 visit median")
        a.invert_yaxis(); a.legend(fontsize=8)
    a.set_xlabel("year"); a.set_ylabel("mag"); a.set_title("NEOWISE (3\" cone, qual_frame>0)", fontsize=10)
    fig.suptitle(f"Gaia DR4 {sid}: d_EDSD={d50:.1f} pc, |Z|={S['abs_z_pc']} pc, BP-RP={float(g.bp_rp):.2f}, RUWE={float(g.ruwe):.2f}", fontsize=11)
    fig.tight_layout(); fig.savefig(png, dpi=150)
    print(pd.Series(S).to_string()[:6000])


if __name__ == "__main__":
    main(*sys.argv[1:4])
