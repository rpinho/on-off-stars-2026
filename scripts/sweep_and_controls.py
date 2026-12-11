#!/usr/bin/env python3
"""Non-tautological Gaia DR4 footprint-matched & brick-complete negative controls,
unified Stage 1-2 pipeline evaluator, and synthetic dip-injection completeness."""
import io
import os
import struct
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(SCRIPT_DIR)
DATA = os.path.join(ROOT, "data")
sys.path.insert(0, SCRIPT_DIR)
from gaia_cdn import fetch_ep_batch_cdn, TailFile, SparseFile, CDN_VAR_BASE

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
V_COLS = (
    "source_id", "num_selected_g_fov", "median_mag_g_fov", "min_mag_g_fov", "max_mag_g_fov",
    "range_mag_g_fov", "trimmed_range_mag_g_fov", "iqr_mag_g_fov", "skewness_mag_g_fov",
    "abbe_mag_g_fov", "time_duration_g_fov", "range_mag_bp", "range_mag_rp",
    "pearson_mag_g_bp", "pearson_mag_g_rp",
    "in_vari_long_period_variable", "in_vari_yso", "in_vari_eclipsing_binary",
    "in_vari_rrlyrae", "in_vari_cepheid", "in_vari_agn",
)

_tls = threading.local()


def _get_sess():
    s = getattr(_tls, "sess", None)
    if s is None:
        s = requests.Session()
        s.headers["User-Agent"] = "on-off-stars-2026/2.1"
        _tls.sess = s
    return s


def hpix12_b_deg(source_ids):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ipix = np.asarray(source_ids, dtype=np.int64) >> 35
    nside = 4096
    face = ipix // (nside * nside)
    pix = ipix % (nside * nside)
    ix = np.zeros_like(pix)
    iy = np.zeros_like(pix)
    for b in range(13):
        ix |= ((pix >> (2 * b)) & 1) << b
        iy |= ((pix >> (2 * b + 1)) & 1) << b
    jrll = np.array([2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4])
    jpll = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7])
    jr = jrll[face] * nside - ix - iy - 1
    z = np.zeros(len(jr))
    nr = np.zeros(len(jr))
    mn = jr < nside
    ms = jr > 3 * nside
    me = (~mn) & (~ms)
    nr[mn] = jr[mn]
    z[mn] = 1.0 - (nr[mn] ** 2) / (3.0 * nside * nside)
    nr[ms] = 4 * nside - jr[ms]
    z[ms] = -1.0 + (nr[ms] ** 2) / (3.0 * nside * nside)
    nr[me] = nside
    z[me] = (2 * nside - jr[me]) * (2.0 / (3.0 * nside))
    kshift = np.where(me, (jr - nside) & 1, 0)
    jp = (jpll[face] * nr + ix - iy + 1 + kshift) // 2
    jp = np.where(jp > 4 * nside, jp - 4 * nside, jp)
    jp = np.where(jp < 1, jp + 4 * nside, jp)
    phi = np.where(nr > 0, (jp - 0.5 * (1 - kshift)) * (np.pi / (2.0 * nr)), 0.0)
    dec = np.degrees(np.arcsin(np.clip(z, -1.0, 1.0)))
    ra = np.degrees(phi) % 360.0
    return SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs").galactic.b.deg


def tap_query(sess, q, timeout=45):
    for att in range(4):
        try:
            r = sess.post(TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=timeout)
            if r.status_code == 200 and "source_id" in r.text[:400]:
                return pd.read_csv(io.StringIO(r.text))
        except Exception:
            pass
        time.sleep(2 * (att + 1))
    raise RuntimeError("TAP query failed")


def evaluate_unified_pipeline(df):
    """Exact unified Stage 1-2 selection model with ZP-corrected |Z| (+z_sun=20.8 pc)."""
    in_vari = df["num_selected_g_fov"].notna()
    b_val = df["b"].fillna(df["b_hp"]) if "b_hp" in df.columns else df["b"]
    s1_morph = (
        in_vari
        & (df["median_mag_g_fov"] <= 16.5)
        & (df["range_mag_g_fov"] >= 1.5)
        & (df["trimmed_range_mag_g_fov"] >= 0.7)
        & (df["skewness_mag_g_fov"] > 0.8)
        & (df["num_selected_g_fov"] >= 20)
        & (df["time_duration_g_fov"] >= 500.0)
    )
    eb_keep = (~df["in_vari_eclipsing_binary"].fillna(False)) | (df["abbe_mag_g_fov"] < 0.35) | ((b_val.abs() >= 15.0) & (df["range_mag_g_fov"] >= 2.0))
    s1_flags = (
        (~df["in_vari_long_period_variable"].fillna(False))
        & (~df["in_vari_yso"].fillna(False))
        & (~df["in_vari_rrlyrae"].fillna(False))
        & (~df["in_vari_cepheid"].fillna(False))
        & (~df["in_vari_agn"].fillna(False))
        & eb_keep
    )
    pass_s1 = s1_morph & s1_flags
    in_gs = df["ra"].notna()
    has_plx = in_gs & df["parallax"].notna()
    plx_corr = df["parallax"] - df["tentative_parallax_bias"].fillna(0.0)
    d_corr = np.where(has_plx & (plx_corr > 0), 1000.0 / plx_corr, np.nan)
    abs_z = np.abs(d_corr * np.sin(np.radians(df["b"])) + 20.8)
    s2_foot = has_plx & ((df["b"].abs() >= 15.0) | ((df["b"].abs() >= 6.5) & (abs_z >= 350.0)))
    s2_astro = (
        has_plx
        & (df["ruwe"] < 1.35) & (df["ipd_frac_multi_peak"] <= 2) & (df["parallax_over_error"] >= 5.0) & (df["parallax"] > 0)
        & (~df["unreliable_astrometry"].fillna(False)) & (~df["unreliable_g_photometry"].fillna(False))
        & (df["bp_rp_excess"].fillna(99) < 1.8) & (df["classprob_dsc_combmod_star"].fillna(0) >= 0.7) & (~df["in_lmc_smc"].fillna(False))
    )
    pass_s2a = pass_s1 & s2_foot & s2_astro
    bad_cls = {"MIRA", "LPV", "CV", "YSO", "RR", "RRAB", "RRC", "RRD", "CEP", "ACEP", "T2CEP", "DCEP", "AGN", "QSO", "GALAXY", "SN", "EW", "ELL", "SYST"}
    eb_p = np.where(df["eb_freq"].fillna(0) > 0, 1.0 / df["eb_freq"], np.nan)
    s2_cls = (
        (~df["phot_variable_best_class"].fillna("").isin(bad_cls))
        & (~df["classifier_best_class_name"].fillna("").isin(bad_cls))
        & (pd.isna(eb_p) | (eb_p >= 15.0))
        & (~((df["phot_variable_best_class"].fillna("") == "ECL") & (df["abbe_mag_g_fov"] >= 0.60)))
    )
    s2_sync = (
        (df["range_mag_bp"].fillna(0) >= 0.4) & (df["range_mag_rp"].fillna(0) >= 0.4)
        & (df["pearson_mag_g_bp"].fillna(0) > 0.4) & (df["pearson_mag_g_rp"].fillna(0) > 0.4)
    )
    pass_s2 = pass_s2a & s2_cls & s2_sync
    pass_s2_no_label = s1_morph & s2_foot & s2_astro & s2_sync & (pd.isna(eb_p) | (eb_p >= 15.0))
    return pd.DataFrame({
        "in_gaia_source": in_gs,
        "has_parallax": has_plx,
        "in_varisummary": in_vari,
        "pass_s1": pass_s1,
        "pass_s2a_astro": pass_s2a,
        "pass_s2_full_gaia": pass_s2,
        "pass_s2_no_label_veto": pass_s2_no_label,
        "abs_z_corr_pc": abs_z,
        "d_corr_pc": d_corr,
    })


def read_brick_range(item):
    rp, sz = item
    url = f"{CDN_VAR_BASE}/VariSummary/{rp}"
    s = _get_sess()
    for att in range(4):
        try:
            tail_n = min(sz, 131072)
            tb = s.get(url, headers={"Range": f"bytes={sz - tail_n}-{sz - 1}"}, timeout=25).content
            flen = struct.unpack("<I", tb[-8:-4])[0]
            if flen + 8 > tail_n:
                tail_n = flen + 8
                tb = s.get(url, headers={"Range": f"bytes={sz - tail_n}-{sz - 1}"}, timeout=25).content
            meta = pq.read_metadata(TailFile(sz, tb))
            spans = []
            for rgi in range(meta.num_row_groups):
                rg = meta.row_group(rgi)
                for ci in range(rg.num_columns):
                    col = rg.column(ci)
                    if col.path_in_schema in V_COLS:
                        off = col.dictionary_page_offset if (col.dictionary_page_offset and col.dictionary_page_offset < col.data_page_offset) else col.data_page_offset
                        spans.append((off, off + col.total_compressed_size))
            spans.sort()
            merged = []
            for st, en in spans:
                if merged and st - merged[-1][1] <= 262144:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], en))
                else:
                    merged.append((st, en))
            chunks = [(sz - len(tb), tb)]
            for st, en in merged:
                chunks.append((st, s.get(url, headers={"Range": f"bytes={st}-{en - 1}"}, timeout=45).content))
            df = pq.ParquetFile(SparseFile(sz, chunks)).read(columns=list(V_COLS)).to_pandas()
            df["b_hp"] = hpix12_b_deg(df["source_id"].to_numpy())
            hiamp = df[(df["b_hp"].abs() >= 6.5) & (df["median_mag_g_fov"] <= 16.5) & (df["range_mag_g_fov"] >= 1.4)].copy()
            rnd_vs = df[(df["b_hp"].abs() >= 6.5) & (df["median_mag_g_fov"] <= 16.5)].iloc[::500].copy()
            return df, hiamp, rnd_vs, int(df["source_id"].min()), int(df["source_id"].max()), float(np.median(np.abs(df["b_hp"])))
        except Exception:
            if att == 3:
                raise
            time.sleep(1.5 * (att + 1))


def main():
    sess = requests.Session()
    sess.headers["User-Agent"] = "on-off-stars-2026/2.1"

    idx_txt = sess.get(f"{CDN_VAR_BASE}/VariSummary/_data_file_sizes.txt", timeout=20).text.splitlines()
    all_files = [(l.split()[0].lstrip("./"), int(l.split()[1])) for l in idx_txt]
    brick_indices = list(range(20, len(all_files), 58))[:30]

    with ThreadPoolExecutor(max_workers=10) as ex:
        brick_res = list(ex.map(read_brick_range, [all_files[i] for i in brick_indices]))

    df_v_bricks = pd.concat([x[0] for x in brick_res], ignore_index=True)
    df_hiamp = pd.concat([x[1] for x in brick_res], ignore_index=True).drop_duplicates("source_id")
    df_hiamp["ctrl_group"] = "BrickComplete_HighAmp_30Bricks"

    df_rnd_vs = pd.concat([x[2] for x in brick_res], ignore_index=True).drop_duplicates("source_id")
    df_rnd_vs = df_rnd_vs[~df_rnd_vs["source_id"].isin(set(df_hiamp["source_id"]))].copy()
    df_rnd_vs["ctrl_group"] = "Random_VariSummary_30Bricks"

    # Stress-test EB 360391981413604992 (passes Stage 1 high-|b| cut, vetoed at Stage 2B by period/ECL)
    from gaia_cdn import fetch_cdn_table
    df_eb_test = fetch_cdn_table(f"{CDN_VAR_BASE}/VariSummary", [360391981413604992], V_COLS)
    if not df_eb_test.empty:
        df_eb_test["b_hp"] = hpix12_b_deg(df_eb_test["source_id"].to_numpy())
        df_eb_test["ctrl_group"] = "StressTest_KnownEB_360391"

    # Fetch Gaia DR4 metadata for all VariSummary-drawn stars (Zero circular flag filtering!)
    vs_controls = pd.concat([df_hiamp, df_rnd_vs, df_eb_test], ignore_index=True).drop_duplicates("source_id")
    vs_sids = sorted(vs_controls["source_id"].astype("int64").tolist())
    gs_vs = [
        tap_query(sess, f"""SELECT source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error,
            tentative_parallax_bias, ruwe, ipd_frac_multi_peak, unreliable_astrometry, unreliable_g_photometry,
            phot_g_mean_mag, bp_rp, phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux,
            phot_variable_flag, phot_variable_best_class, classprob_dsc_combmod_star
            FROM gaiadr4.gaia_source WHERE source_id IN ({",".join(map(str, vs_sids[i:i + 350]))})""")
        for i in range(0, len(vs_sids), 350)
    ]
    df_gs_vs = pd.concat(gs_vs, ignore_index=True).drop_duplicates("source_id")
    df_vs_merged = vs_controls.merge(df_gs_vs, on="source_id", how="left")

    # Random footprint field sample from gaiadr4.gaia_source (quiet + variable combined)
    hi_bricks = [(lo, hi, bm) for _, _, _, lo, hi, bm in brick_res if bm >= 20.0]
    mid_bricks = [(lo, hi, bm) for _, _, _, lo, hi, bm in brick_res if 6.5 <= bm <= 16.0]
    gs_hi = [
        tap_query(sess, f"""SELECT TOP 55 source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error,
            tentative_parallax_bias, ruwe, ipd_frac_multi_peak, unreliable_astrometry, unreliable_g_photometry,
            phot_g_mean_mag, bp_rp, phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux,
            phot_variable_flag, phot_variable_best_class, classprob_dsc_combmod_star
            FROM gaiadr4.gaia_source WHERE source_id BETWEEN {lo_s} AND {hi_s} AND phot_g_mean_mag <= 16.5 AND ABS(b) >= 15.0""")
        for lo_s, hi_s, _ in hi_bricks[:10]
    ]
    gs_lo = [
        tap_query(sess, f"""SELECT TOP 100 source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error,
            tentative_parallax_bias, ruwe, ipd_frac_multi_peak, unreliable_astrometry, unreliable_g_photometry,
            phot_g_mean_mag, bp_rp, phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux,
            phot_variable_flag, phot_variable_best_class, classprob_dsc_combmod_star
            FROM gaiadr4.gaia_source WHERE source_id BETWEEN {lo_s} AND {hi_s} AND phot_g_mean_mag <= 16.5 AND ABS(b) BETWEEN 6.5 AND 15.0""")
        for lo_s, hi_s, _ in mid_bricks[:10]
    ]
    df_r1 = pd.concat(gs_hi, ignore_index=True).head(500)
    df_r1["ctrl_group"] = "RandomField_HighLat"
    df_r2 = pd.concat(gs_lo, ignore_index=True).head(500)
    df_r2["ctrl_group"] = "RandomField_MidLat"
    df_rand = pd.concat([df_r1, df_r2], ignore_index=True).drop_duplicates("source_id")
    df_rand = df_rand[~df_rand["source_id"].isin(set(df_vs_merged["source_id"]))].copy()
    df_rand = df_rand.merge(df_v_bricks, on="source_id", how="left")

    df_all = pd.concat([df_vs_merged, df_rand], ignore_index=True).drop_duplicates("source_id", keep="first").reset_index(drop=True)
    df_all["bp_rp_excess"] = np.where(df_all["phot_g_mean_flux"] > 0, (df_all["phot_bp_mean_flux"] + df_all["phot_rp_mean_flux"]) / df_all["phot_g_mean_flux"], np.nan)
    var_sids = sorted(set(df_all[df_all["num_selected_g_fov"].notna()]["source_id"].astype("int64")))
    vc_f = [tap_query(sess, f"SELECT source_id, classifier_best_class_name, prob_lpv, prob_yso, prob_rcb FROM gaiadr4.vari_classifier_result WHERE source_id IN ({','.join(map(str, var_sids[i:i + 350]))}) AND classifier_name='Ovr'") for i in range(0, len(var_sids), 350)]
    eb_f = [tap_query(sess, f"SELECT source_id, frequency AS eb_freq FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({','.join(map(str, var_sids[i:i + 350]))})") for i in range(0, len(var_sids), 350)]
    mc_f = [tap_query(sess, f"SELECT source_id FROM gaiadr4.lmc_smc_members WHERE source_id IN ({','.join(map(str, var_sids[i:i + 350]))})") for i in range(0, len(var_sids), 350)]
    df_all = df_all.merge(pd.concat(vc_f).drop_duplicates("source_id"), on="source_id", how="left").merge(pd.concat(eb_f).drop_duplicates("source_id"), on="source_id", how="left")
    mc_set = set(pd.concat(mc_f)["source_id"].astype("int64")) if mc_f else set()
    df_all["in_lmc_smc"] = df_all["source_id"].isin(mc_set)
    df_all = pd.concat([df_all, evaluate_unified_pipeline(df_all)], axis=1)
    df_all.to_csv(os.path.join(DATA, "negative_controls_rigorous.csv"), index=False)

    print("Saved non-tautological negative_controls_rigorous.csv:")
    print(df_all.groupby("ctrl_group")[["source_id", "in_varisummary", "in_gaia_source", "has_parallax", "pass_s1", "pass_s2a_astro", "pass_s2_full_gaia", "pass_s2_no_label_veto"]].agg({"source_id": "count", "in_varisummary": "sum", "in_gaia_source": "sum", "has_parallax": "sum", "pass_s1": "sum", "pass_s2a_astro": "sum", "pass_s2_full_gaia": "sum", "pass_s2_no_label_veto": "sum"}))

    # Injection completeness on 20 randomly sampled quiet astrometry/footprint-passing baselines (G, BP, RP)
    rng_np = np.random.default_rng(42)
    q_cand = df_all[
        df_all["ctrl_group"].str.startswith("RandomField")
        & df_all["phot_g_mean_mag"].between(13.5, 16.2)
        & (df_all["phot_variable_flag"] != "VARIABLE")
        & (df_all["ruwe"] < 1.35) & (df_all["ipd_frac_multi_peak"] <= 2)
        & (df_all["parallax_over_error"] >= 5.0) & (df_all["parallax"] > 0)
        & (~df_all["unreliable_astrometry"].fillna(False)) & (~df_all["unreliable_g_photometry"].fillna(False))
        & (df_all["bp_rp_excess"].fillna(99) < 1.8) & (df_all["classprob_dsc_combmod_star"].fillna(0) >= 0.7)
        & (~df_all["in_lmc_smc"].fillna(False))
        & ((df_all["b"].abs() >= 15.0) | ((df_all["b"].abs() >= 6.5) & (df_all["abs_z_corr_pc"] >= 350.0)))
    ]
    quiet_pool = q_cand.sample(n=min(40, len(q_cand)), random_state=42)
    q_sids = [int(x) for x in quiet_pool["source_id"].tolist()]
    ep_map = fetch_ep_batch_cdn(q_sids)
    baselines = []
    for s in q_sids:
        if s in ep_map:
            epq = ep_map[s].dropna(subset=["g_mag", "bp_mag", "rp_mag"]).sort_values("g_obs_time")
            if len(epq) >= 35 and (epq["g_mag"].max() - epq["g_mag"].min()) < 0.25:
                baselines.append((
                    s,
                    epq["g_obs_time"].to_numpy(),
                    epq["g_mag"].to_numpy(),
                    epq["bp_mag"].to_numpy(),
                    epq["rp_mag"].to_numpy(),
                ))
        if len(baselines) >= 20:
            break
    inj_rows = []
    for amp in [1.0, 1.5, 2.0, 2.5, 3.0]:
        for dur in [15.0, 60.0, 200.0, 600.0, 1200.0]:
            n_tot = n_s1 = n_full_strict = n_full_relax = 0
            for _, t, g0, bp0, rp0 in baselines:
                tspan = t.max() - t.min()
                for _ in range(15):
                    t0 = rng_np.uniform(t.min() + 0.05 * tspan, t.max() - 0.05 * tspan)
                    dg = amp * np.exp(-0.5 * ((t - t0) / (dur / 2.355)) ** 2)
                    gv = g0 + dg
                    bpv = bp0 + 1.25 * dg
                    rpv = rp0 + 0.80 * dg
                    keep_g = gv <= 20.7
                    keep_xp = keep_g & (bpv <= 20.7) & (rpv <= 20.7)
                    gv_k = gv[keep_g]
                    n_tot += 1
                    s1_ok = (
                        len(gv_k) >= 20
                        and float(np.median(gv_k)) <= 16.5
                        and float(np.max(gv_k) - np.min(gv_k)) >= 1.5
                        and float(np.quantile(gv_k, 0.95) - np.quantile(gv_k, 0.05)) >= 0.7
                        and float(pd.Series(gv_k).skew()) > 0.8
                    )
                    if s1_ok:
                        n_s1 += 1
                    if s1_ok and int(keep_xp.sum()) >= 10:
                        gx, bx, rx = gv[keep_xp], bpv[keep_xp], rpv[keep_xp]
                        g_mean_approx = float(-2.5 * np.log10(np.mean(10.0 ** (-0.4 * gv_k))))
                        sync_ok = (
                            (float(np.max(bx) - np.min(bx)) >= 0.4)
                            and (float(np.max(rx) - np.min(rx)) >= 0.4)
                            and (float(np.corrcoef(gx, bx)[0, 1]) > 0.4)
                            and (float(np.corrcoef(gx, rx)[0, 1]) > 0.4)
                        )
                        if sync_ok and g_mean_approx <= 16.5:
                            n_full_strict += 1
                        if sync_ok and g_mean_approx < 16.6:
                            n_full_relax += 1
            inj_rows.append({
                "amp_mag": amp, "dur_days": dur, "n_trials": n_tot,
                "n_s1_strict": n_s1, "rec_s1_strict_pct": round(100.0 * n_s1 / max(n_tot, 1), 1),
                "n_full_strict": n_full_strict, "rec_full_strict_pct": round(100.0 * n_full_strict / max(n_tot, 1), 1),
                "n_full_relaxed": n_full_relax, "rec_full_relaxed_pct": round(100.0 * n_full_relax / max(n_tot, 1), 1),
            })
    pd.DataFrame(inj_rows).to_csv(os.path.join(DATA, "dip_injection_completeness.csv"), index=False)
    print("Completed negative controls & dip injection completeness.")


if __name__ == "__main__":
    main()
