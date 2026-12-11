#!/usr/bin/env python3
# LEGACY (superseded in v3): some novelty paths here can write "CLEAR (0 hits)" for arXiv,
# ALeRCE or Zenodo without a positive control. Do not use those columns; the gated v3 result
# is data/v3/survivor_novelty_v3.csv from v3_novelty_failclosed.py.
"""All-sky Gaia DR4 VariSummary search & candidate enrichment script for 'On/Off' and
high-latitude dusty dippers.

Usage:
  python scripts/sweep_allsky_candidates.py                # fast live TAP verification of selection paths for Ranks 1-7 & PosCtrl 728670
  python scripts/sweep_allsky_candidates.py --all-sky      # full 1,788-shard ESA CDN VariSummary sweep -> data/allsky_sweep_summary.csv & data/allsky_stage2_survivors.csv

Selection Transparency:
  - Primary strict selection model (Unified_Pass): median_mag_g_fov <= 16.5, phot_g_mean_mag <= 16.5,
    range_mag_g_fov >= 1.5, trimmed_range_mag_g_fov >= 0.7, skewness_mag_g_fov > +0.8, N >= 20,
    duration >= 500 d, Tier 1 (|b| >= 15 deg) or Tier 2 (6.5 <= |b| < 15 deg & |Z_corr| >= 350 pc),
    RUWE < 1.35, ipd_frac_multi_peak <= 2, plx/err >= 5, bp_rp_excess < 1.8, star prob >= 0.7,
    outside lmc_smc_members, synced BP/RP ranges >= 0.4 & Pearson > 0.4, P_EB >= 15 d (or non-short ECL),
    and not flagged LPV/MIRA/CV/YSO/RR/CEP/AGN/SYST/RCB. (Strictly produces Rank 2 [prior-confirmed]
    and Rank 4 [primary new], plus PosCtrl 728670102601913728 and Zenodo 684734.)
  - Exploratory boundary relaxations: G_mean < 16.6 with median_mag_g_fov <= 16.5 (admits Ranks 1, 5, 6),
    and automated RCB retention with bp_rp_excess < 1.8 (admits Rank 3; note early pre-final locus
    cut 1.35 + 0.06*(BP-RP)^2 equals 1.539 at Rank 3's BP-RP=1.774). Rank 7 passes only before
    DR4 parallax zero-point (-0.0573 mas) correction."""
import argparse
import io
import json
import math
import os
import struct
import sys
import tarfile
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(SCRIPT_DIR)
DATA = os.path.join(ROOT, "data")
sys.path.insert(0, SCRIPT_DIR)
from gaia_cdn import TailFile, SparseFile, CDN_VAR_BASE, fetch_cdn_table

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"

V_COLS = [
    "source_id", "num_selected_g_fov", "median_mag_g_fov", "min_mag_g_fov", "max_mag_g_fov",
    "range_mag_g_fov", "trimmed_range_mag_g_fov", "iqr_mag_g_fov", "mad_mag_g_fov",
    "skewness_mag_g_fov", "abbe_mag_g_fov", "stetson_mag_g_fov", "time_duration_g_fov",
    "range_mag_bp", "range_mag_rp", "pearson_mag_g_bp", "pearson_mag_g_rp",
    "in_vari_long_period_variable", "in_vari_yso", "in_vari_eclipsing_binary",
    "in_vari_short_timescale", "in_vari_rrlyrae", "in_vari_cepheid", "in_vari_agn",
]

CAND_SIDS = {
    2241990009599974656: "R1_Primary_Discovery",
    6808071240643214976: "R2_Confirm_Patel2026_Zenodo25029512",
    5233906662288464000: "R3_Primary_Discovery",
    5362426995896831104: "R4_Primary_Discovery",
    5830729339150263040: "R5_Supplementary_GaiaOnly",
    5872697663637652864: "R6_Supplementary_GaiaOnly",
    5823009702380708864: "R7_Excluded_Fails_ZPcorr_Z_lt_350pc",
    728670102601913728: "PosCtrl_Recovered_in_Search",
    6847340813826419200: "PosCtrl_Excluded_Zenodo24912343",
}

_tls = threading.local()


def get_sess():
    s = getattr(_tls, "sess", None)
    if s is None:
        s = requests.Session()
        s.headers["User-Agent"] = "on-off-stars-2026/2.2"
        _tls.sess = s
    return s


def hpix12_fast_gal_b(source_ids: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized nested HEALPix-12 pixel center to (ra_deg, dec_deg, b_deg)."""
    ipix = np.asarray(source_ids, dtype=np.int64) >> 35
    nside = 4096
    face = ipix // (nside * nside)
    pix = ipix % (nside * nside)
    ix = np.zeros_like(pix, dtype=np.int64)
    iy = np.zeros_like(pix, dtype=np.int64)
    for b in range(13):
        ix |= ((pix >> (2 * b)) & 1) << b
        iy |= ((pix >> (2 * b + 1)) & 1) << b
    jrll = np.array([2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4])
    jpll = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7])
    jr = jrll[face] * nside - ix - iy - 1
    z = np.zeros_like(jr, dtype=np.float64)
    nr = np.zeros_like(jr, dtype=np.float64)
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
    jp = (jpll[face] * nr + ix - iy + 1 + kshift) / 2.0
    jp = np.where(jp > 4 * nr, jp - 4 * nr, jp)
    jp = np.where(jp < 1, jp + 4 * nr, jp)
    phi = np.mod((jp - 0.5 * np.where(mn | ms, 1.0, kshift + 1.0)) * (np.pi / (2.0 * nr)), 2.0 * np.pi)
    dec_r = np.arcsin(np.clip(z, -1.0, 1.0))
    ra_ngp = math.radians(192.8594812065348)
    dec_ngp = math.radians(27.12825118085622)
    sin_b = np.sin(dec_r) * math.sin(dec_ngp) + np.cos(dec_r) * math.cos(dec_ngp) * np.cos(phi - ra_ngp)
    b_deg = np.degrees(np.arcsin(np.clip(sin_b, -1.0, 1.0)))
    return np.degrees(phi), np.degrees(dec_r), b_deg


def scan_one_varisum_shard(item):
    idx, rel_path, sz = item
    url = f"{CDN_VAR_BASE}/VariSummary/{rel_path.lstrip('./')}"
    sess = get_sess()
    for att in range(4):
        try:
            tail_n = min(sz, 131072)
            tb = sess.get(url, headers={"Range": f"bytes={sz - tail_n}-{sz - 1}"}, timeout=30).content
            flen = struct.unpack("<I", tb[-8:-4])[0]
            if flen + 8 > tail_n:
                tail_n = flen + 8
                tb = sess.get(url, headers={"Range": f"bytes={sz - tail_n}-{sz - 1}"}, timeout=30).content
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
            for s, e in spans:
                if merged and s - merged[-1][1] <= 262144:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], e))
                else:
                    merged.append((s, e))
            chunks = [(sz - len(tb), tb)]
            for s, e in merged:
                chunks.append((s, sess.get(url, headers={"Range": f"bytes={s}-{e - 1}"}, timeout=60).content))
            df = pq.ParquetFile(SparseFile(sz, chunks)).read(columns=V_COLS).to_pandas()
            ra, dec, b_hp = hpix12_fast_gal_b(df["source_id"].to_numpy(dtype=np.int64))
            m_b = np.abs(b_hp) >= 6.5
            n_tot = len(df)
            n_b = int(m_b.sum())
            m_morph = (
                m_b
                & (df["median_mag_g_fov"] <= 16.5)
                & (df["range_mag_g_fov"] >= 1.5)
                & (df["trimmed_range_mag_g_fov"] >= 0.7)
                & (df["skewness_mag_g_fov"] > 0.8)
                & (df["num_selected_g_fov"] >= 20)
                & (df["time_duration_g_fov"] >= 500.0)
            )
            sub = df[m_morph].copy()
            sub["ra_hp"] = ra[m_morph]
            sub["dec_hp"] = dec[m_morph]
            sub["b_hp"] = b_hp[m_morph]
            return idx, n_tot, n_b, sub
        except Exception:
            if att == 3:
                raise
            time.sleep(1.5 * (att + 1))


def tap_batch(sql_tmpl: str, id_list: list, batch_size: int = 300) -> pd.DataFrame:
    if not id_list:
        return pd.DataFrame()
    sess = get_sess()
    frames = []
    for i in range(0, len(id_list), batch_size):
        ids_str = ",".join(map(str, id_list[i:i + batch_size]))
        q = sql_tmpl.format(ids=ids_str)
        for att in range(5):
            try:
                r = sess.post(TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
                if r.status_code == 200 and "source_id" in r.text[:300]:
                    frames.append(pd.read_csv(io.StringIO(r.text)))
                    break
            except Exception:
                pass  # retried below; exhausting the retries raises (fail closed)
            time.sleep(2.0 * (att + 1))
        else:
            raise RuntimeError(f"FAIL-CLOSED: TAP batch {i // batch_size} failed after 5 attempts")
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def enrich_and_classify_selection(df_v: pd.DataFrame) -> pd.DataFrame:
    """Enrich Stage-1 morphology hits from Gaia DR4 TAP & tag strict vs admitted relaxation paths."""
    ids = sorted(df_v["source_id"].astype("int64").unique().tolist())
    df_gs = tap_batch("""
        SELECT source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error,
               tentative_parallax_bias, ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
               unreliable_astrometry, unreliable_g_photometry,
               phot_g_mean_mag, bp_rp, phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux,
               phot_variable_flag, phot_variable_best_class, classprob_dsc_combmod_star
        FROM gaiadr4.gaia_source WHERE source_id IN ({ids})
    """, ids)
    df_vc = tap_batch("""
        SELECT source_id, classifier_best_class_name, prob_lpv, prob_yso, prob_cv, prob_rcb
        FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids}) AND classifier_name = 'Ovr'
    """, ids)
    df_eb = tap_batch("SELECT source_id, frequency AS eb_freq FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids})", ids)
    df_mc = tap_batch("SELECT source_id FROM gaiadr4.lmc_smc_members WHERE source_id IN ({ids})", ids)
    df_al = tap_batch("SELECT source_id, name AS gaia_alert_name FROM gaiadr4.science_alerts WHERE source_id IN ({ids})", ids)

    mc_set = set(df_mc["source_id"].astype("int64")) if not df_mc.empty else set()
    m = df_v.merge(df_gs.drop_duplicates("source_id"), on="source_id", how="left")
    m = m.merge(df_vc.drop_duplicates("source_id"), on="source_id", how="left")
    m = m.merge(df_eb.drop_duplicates("source_id"), on="source_id", how="left")
    m = m.merge(df_al.drop_duplicates("source_id"), on="source_id", how="left")
    m["in_lmc_smc"] = m["source_id"].isin(mc_set)
    m["bp_rp_excess"] = np.where(m["phot_g_mean_flux"] > 0, (m["phot_bp_mean_flux"] + m["phot_rp_mean_flux"]) / m["phot_g_mean_flux"], np.nan)

    plx_corr = m["parallax"] - m["tentative_parallax_bias"].fillna(0.0)
    m["d_corr_pc"] = np.where(plx_corr > 0, 1000.0 / plx_corr, np.nan)
    m["abs_z_corr_pc"] = np.abs(m["d_corr_pc"] * np.sin(np.radians(m["b"])) + 20.8)
    m["d_uncorr_pc"] = np.where(m["parallax"] > 0, 1000.0 / m["parallax"], np.nan)
    m["abs_z_uncorr_pc"] = np.abs(m["d_uncorr_pc"] * np.sin(np.radians(m["b"])))
    m["eb_period_d"] = np.where(m["eb_freq"].fillna(0) > 0, 1.0 / m["eb_freq"], np.nan)

    b_use = m["b"].fillna(m["b_hp"]) if "b_hp" in m.columns else m["b"]
    s1_morph = (
        (b_use.abs() >= 6.5) & (m["median_mag_g_fov"] <= 16.5) & (m["range_mag_g_fov"] >= 1.5)
        & (m["trimmed_range_mag_g_fov"] >= 0.7) & (m["skewness_mag_g_fov"] > 0.8)
        & (m["num_selected_g_fov"] >= 20) & (m["time_duration_g_fov"] >= 500.0)
    )
    s1_flags = (
        (~m["in_vari_long_period_variable"].fillna(False)) & (~m["in_vari_yso"].fillna(False))
        & (~m["in_vari_rrlyrae"].fillna(False)) & (~m["in_vari_cepheid"].fillna(False)) & (~m["in_vari_agn"].fillna(False))
        & ((~m["in_vari_eclipsing_binary"].fillna(False)) | (m["abbe_mag_g_fov"] < 0.35) | ((b_use.abs() >= 15.0) & (m["range_mag_g_fov"] >= 2.0)))
    )
    m["pass_s1_morph_only"] = s1_morph
    m["pass_s1"] = s1_morph & s1_flags

    foot = (m["b"].abs() >= 15.0) | ((m["b"].abs() >= 6.5) & (m["abs_z_corr_pc"] >= 350.0))
    astro = (
        m["ra"].notna()
        & (m["ruwe"] < 1.35) & (m["ipd_frac_multi_peak"] <= 2) & (m["parallax_over_error"] >= 5.0) & (m["parallax"] > 0)
        & (~m["unreliable_astrometry"].fillna(False)) & (~m["unreliable_g_photometry"].fillna(False))
        & (m["bp_rp_excess"].fillna(99) < 1.8) & (m["classprob_dsc_combmod_star"].fillna(0) >= 0.7) & (~m["in_lmc_smc"])
    )
    m["pass_s2a_astro_foot"] = m["pass_s1"] & foot & astro

    bad_cls = {"MIRA", "LPV", "CV", "YSO", "RR", "RRAB", "RRC", "RRD", "CEP", "ACEP", "T2CEP", "DCEP", "AGN", "QSO", "GALAXY", "SN", "EW", "ELL", "SYST"}
    cls_ok = (
        (~m["phot_variable_best_class"].fillna("").isin(bad_cls))
        & (~m["classifier_best_class_name"].fillna("").isin(bad_cls))
        & (m["eb_period_d"].isna() | (m["eb_period_d"] >= 15.0))
        & (~((m["phot_variable_best_class"].fillna("") == "ECL") & (m["abbe_mag_g_fov"] >= 0.60)))
    )
    sync_ok = (
        (m["range_mag_bp"].fillna(0) >= 0.4) & (m["range_mag_rp"].fillna(0) >= 0.4)
        & (m["pearson_mag_g_bp"].fillna(0) > 0.4) & (m["pearson_mag_g_rp"].fillna(0) > 0.4)
    )
    m["pass_strict_G16p5_unified"] = m["pass_s2a_astro_foot"] & cls_ok & sync_ok & (m["phot_g_mean_mag"] <= 16.5) & (m["phot_variable_best_class"].fillna("") != "RCB")
    m["pass_unified_with_admitted_G16p6_RCB"] = m["pass_s2a_astro_foot"] & cls_ok & sync_ok & (m["phot_g_mean_mag"] < 16.6)
    # Sensitivity path without in_vari_* or class-name vetoes (keeps only EB <15d period veto & morphology/astro/sync)
    m["pass_s2_no_label_veto"] = (
        s1_morph & foot & astro & sync_ok
        & (m["eb_period_d"].isna() | (m["eb_period_d"] >= 15.0))
        & (m["phot_g_mean_mag"] <= 16.5)
    )
    return m


def tag_external_novelty(df_surv: pd.DataFrame) -> pd.DataFrame:
    """Cross-check Stage-2 survivors against Skydex full-repo tarball, Zenodo 24912343 (incl. ZIP) & 25029512, SIMBAD, AAVSO VSX, and ASAS-SN II/366."""
    sess = get_sess()
    import re
    id_re = re.compile(r"\b([1-9]\d{15,18})\b")

    # FAIL-CLOSED (v3, referee R4 fix 3): every archive fetch records OK/UNVERIFIED; .zip AND .tar/.tar.gz members
    # are unpacked recursively; a failed fetch makes that archive's column UNVERIFIED, never False/clear.
    # The authoritative v3 novelty table is data/v3/survivor_novelty_v3.csv (scripts/v3_novelty_failclosed.py).
    arch_status = {}

    def _scan_blob(name, blob, out, depth=0):
        low = name.lower()
        if depth > 3:
            raise RuntimeError(f"archive nesting too deep: {name}")
        if low.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(blob)) as zf:
                for nm in zf.namelist():
                    if not nm.endswith("/"):
                        _scan_blob(nm, zf.read(nm), out, depth + 1)
        elif low.endswith((".tar.gz", ".tgz", ".tar")):
            with tarfile.open(fileobj=io.BytesIO(blob), mode="r:*") as tf:
                for mem in tf.getmembers():
                    if mem.isfile():
                        fobj = tf.extractfile(mem)
                        if fobj is None:
                            raise RuntimeError(f"unreadable tar member {mem.name}")
                        _scan_blob(mem.name, fobj.read(), out, depth + 1)
        elif not low.endswith((".pdf", ".png", ".jpg", ".gif", ".mp4", ".parquet")):
            for sid_s in id_re.findall(blob.decode("utf-8", errors="ignore")):
                out.setdefault(int(sid_s), set()).add(name)

    skydex_ids = {}
    try:
        rt = sess.get("https://codeload.github.com/macrogrants/skydex/tar.gz/refs/heads/main", timeout=45)
        rt.raise_for_status()
        _scan_blob("skydex.tar.gz", rt.content, skydex_ids)
        arch_status["skydex"] = "OK"
    except Exception as e:
        arch_status["skydex"] = f"UNVERIFIED ({type(e).__name__})"

    zen = {}
    for rec_id in ("24912343", "25029512"):
        ids = {}
        try:
            rj = sess.get(f"https://zenodo.org/api/records/{rec_id}", timeout=20)
            rj.raise_for_status()
            rj = rj.json()
            _scan_blob("record.json", json.dumps(rj).encode(), ids)
            for f in rj.get("files", []):
                rb = sess.get(f["links"]["self"], timeout=60)
                rb.raise_for_status()
                _scan_blob(f["key"], rb.content, ids)
            arch_status[f"zenodo_{rec_id}"] = "OK"
        except Exception as e:
            arch_status[f"zenodo_{rec_id}"] = f"UNVERIFIED ({type(e).__name__})"
        zen[rec_id] = ids
    print("archive scan status:", arch_status)

    df_out = df_surv.copy()
    def _arch_col(key, ids):
        if arch_status[key] != "OK":
            return lambda s: arch_status[key]
        return lambda s: "; ".join(sorted(ids.get(s, []))) or "CLEAR"
    df_out["in_skydex_tarball"] = df_out["source_id"].astype("int64").map(_arch_col("skydex", skydex_ids))
    df_out["in_zenodo_24912343"] = df_out["source_id"].astype("int64").map(_arch_col("zenodo_24912343", zen["24912343"]))
    df_out["in_zenodo_25029512"] = df_out["source_id"].astype("int64").map(_arch_col("zenodo_25029512", zen["25029512"]))
    df_out["shortlist_role"] = df_out["source_id"].astype("int64").map(CAND_SIDS).fillna("")

    def viz_cone(cat, ra, dec):
        try:
            rv = sess.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={
                "-source": cat, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": "15", "-out.max": "3"
            }, timeout=15)
            if rv.status_code != 200:
                return f"UNVERIFIED_HTTP_{rv.status_code}"
            if "#RESOURCE=" not in rv.text:
                return "UNVERIFIED_NO_RESOURCE"  # conservative: never read a missing RESOURCE block as CLEAR
            after = rv.text.split("#RESOURCE=", 1)[1]
            lines = [ln for ln in after.splitlines() if ln.strip() and not ln.startswith(("#", "-")) and "\t" in ln]
            if len(lines) == 0:
                return "UNVERIFIED_NO_HEADER"
            if len(lines) < 3:
                return "CLEAR"  # header + units row present, zero data rows
            hdr = [h.strip() for h in lines[0].split("\t")]
            vals = [v.strip() for v in lines[2].split("\t")]
            rec = dict(zip(hdr, vals))
            if cat == "B/vsx/vsx":
                return f"{rec.get('Name', '')} ({rec.get('Type', '')})"
            return f"{rec.get('ASASSN-V', rec.get('ID', ''))} ({rec.get('Type', '')})"
        except Exception as e:
            return f"UNVERIFIED_{type(e).__name__}"

    sim_res, vsx_res, as_res, disp = [], [], [], []
    for _, r in df_out.iterrows():
        if pd.isna(r["ra"]) or pd.isna(r["dec"]):
            sim_res.append("UNCHECKED"); vsx_res.append("UNCHECKED"); as_res.append("UNCHECKED"); disp.append("UNCHECKED")
            continue
        q = f"SELECT TOP 1 main_id, otype FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r['ra']:.6f},{r['dec']:.6f},{15.0/3600.0:.6f}))=1"
        s_str = "CLEAR"
        try:
            rs = sess.post(SIMBAD_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=12)
            if rs.status_code == 200 and "main_id" in rs.text[:150]:
                df_s = pd.read_csv(io.StringIO(rs.text))
                s_str = f"{df_s.iloc[0]['main_id']} ({df_s.iloc[0]['otype']})" if not df_s.empty else "CLEAR"
            else:
                s_str = f"UNVERIFIED_HTTP_{rs.status_code}"
        except Exception as e:
            s_str = f"UNVERIFIED_{type(e).__name__}"
        v_str = viz_cone("B/vsx/vsx", r["ra"], r["dec"])
        a_str = viz_cone("II/366/catv2021", r["ra"], r["dec"])
        sim_res.append(s_str); vsx_res.append(v_str); as_res.append(a_str)

        if r["shortlist_role"]:
            disp.append(r["shortlist_role"])
        elif s_str != "CLEAR":
            disp.append(f"Known_SIMBAD: {s_str}")
        elif v_str != "CLEAR":
            disp.append(f"Known_VSX: {v_str}")
        elif a_str != "CLEAR":
            disp.append(f"Known_ASASSN: {a_str}")
        elif r["in_zenodo_24912343"]:
            disp.append("Known_Zenodo_24912343")
        elif r["in_zenodo_25029512"]:
            disp.append("Known_Zenodo_25029512")
        elif r["in_skydex_tarball"]:
            disp.append("Known_Skydex")
        elif pd.notna(r.get("gaia_alert_name")):
            disp.append(f"Known_GaiaAlert: {r['gaia_alert_name']}")
        else:
            disp.append("UNCLAIMED")
        time.sleep(0.15)
    df_out["simbad_15as"] = sim_res
    df_out["vsx_15as"] = vsx_res
    df_out["asassn_ii366_15as"] = as_res
    df_out["disposition"] = disp
    return df_out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-sky", action="store_true", help="Execute full 1,788-shard ESA CDN VariSummary sweep and save summary/survivor CSVs")
    ap.add_argument("--retag-survivors", action="store_true", help="Re-tag existing data/allsky_stage2_survivors.csv against SIMBAD, VSX, ASAS-SN II/366, Zenodo 24912343 ZIP & 25029512, and full Skydex")
    ap.add_argument("--max-shards", type=int, default=0, help="Optional shard cap for quick testing of --all-sky")
    args = ap.parse_args()

    if args.retag_survivors:
        surv_fp = os.path.join(DATA, "allsky_stage2_survivors.csv")
        sum_fp = os.path.join(DATA, "allsky_sweep_summary.csv")
        df_s = pd.read_csv(surv_fp)
        df_t = tag_external_novelty(df_s)
        keep_cols = [
            "source_id", "shortlist_role", "disposition", "ra", "dec", "b", "phot_g_mean_mag", "median_mag_g_fov",
            "range_mag_g_fov", "trimmed_range_mag_g_fov", "skewness_mag_g_fov", "abbe_mag_g_fov",
            "bp_rp", "bp_rp_excess", "abs_z_uncorr_pc", "abs_z_corr_pc",
            "phot_variable_best_class", "classifier_best_class_name", "prob_yso", "prob_rcb",
            "gaia_alert_name", "in_skydex_tarball", "in_zenodo_24912343", "in_zenodo_25029512",
            "simbad_15as", "vsx_15as", "asassn_ii366_15as",
            "pass_s1", "pass_s2a_astro_foot", "pass_strict_G16p5_unified", "pass_unified_with_admitted_G16p6_RCB", "pass_s2_no_label_veto",
        ]
        df_t[[c for c in keep_cols if c in df_t.columns]].to_csv(surv_fp, index=False)
        sm = pd.read_csv(sum_fp)
        n_uncl_strict = int((df_t["pass_strict_G16p5_unified"] & df_t["gaia_alert_name"].isna() & (df_t["in_skydex_tarball"] == "") & (~df_t["in_zenodo_24912343"]) & (~df_t["in_zenodo_25029512"]) & (df_t["simbad_15as"] == "CLEAR") & (df_t["vsx_15as"] == "CLEAR") & (df_t["asassn_ii366_15as"] == "CLEAR")).sum())
        sm["s2_strict_unclaimed_excl_alerts_skydex_zen_simbad"] = int((df_t["pass_strict_G16p5_unified"] & df_t["gaia_alert_name"].isna() & (df_t["in_skydex_tarball"] == "") & (~df_t["in_zenodo_24912343"]) & (~df_t["in_zenodo_25029512"]) & (df_t["simbad_15as"] == "CLEAR")).sum())
        sm["s2_strict_unclaimed_incl_vsx_allcats"] = n_uncl_strict
        sm.to_csv(sum_fp, index=False)
        print(f"Retagged {len(df_t)} rows; s2_strict_unclaimed_incl_vsx_allcats={n_uncl_strict}")
        print(df_t[["source_id", "shortlist_role", "disposition", "pass_strict_G16p5_unified", "pass_unified_with_admitted_G16p6_RCB"]].to_string(index=False))
        return

    if not args.all_sky:
        print("Running fast TAP verification of selection paths for Ranks 1-7 & PosCtrl 728670...")
        df_v = fetch_cdn_table(f"{CDN_VAR_BASE}/VariSummary", list(CAND_SIDS.keys()), V_COLS)
        df_m = enrich_and_classify_selection(df_v)
        cols = ["source_id", "b", "phot_g_mean_mag", "median_mag_g_fov", "bp_rp_excess", "phot_variable_best_class", "abs_z_corr_pc", "pass_strict_G16p5_unified", "pass_unified_with_admitted_G16p6_RCB"]
        print(df_m[cols].to_string(index=False))
        return

    t0 = time.time()
    sess = get_sess()
    r = sess.get(f"{CDN_VAR_BASE}/VariSummary/_data_file_sizes.txt", timeout=25)
    r.raise_for_status()
    items = [(i, l.split()[0], int(l.split()[1])) for i, l in enumerate(r.text.strip().splitlines())]
    n_expected = len(items)
    if args.max_shards > 0:
        items = items[:args.max_shards]

    print(f"Scanning {len(items)}/{n_expected} VariSummary Parquet shards via HTTP Range reads...")
    hits, tot_rows, b_rows, n_ok = [], 0, 0, 0
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(scan_one_varisum_shard, it) for it in items]
        for fut in as_completed(futs):
            _, nr, nb, sub = fut.result()
            n_ok += 1
            tot_rows += nr
            b_rows += nb
            if not sub.empty:
                hits.append(sub)
            if n_ok % 300 == 0 or n_ok == len(items):
                print(f"  [{n_ok}/{len(items)} shards | {time.time()-t0:.1f}s] rows={tot_rows:,}, |b|>=6.5={b_rows:,}, S1_morph={sum(len(h) for h in hits):,}", flush=True)

    df_morph = pd.concat(hits, ignore_index=True).drop_duplicates("source_id") if hits else pd.DataFrame(columns=V_COLS + ["ra_hp", "dec_hp", "b_hp"])
    print(f"Enriching {len(df_morph):,} Stage-1 morphology candidates via Gaia DR4 TAP...", flush=True)
    df_enr = enrich_and_classify_selection(df_morph)

    surv_mask = df_enr["pass_unified_with_admitted_G16p6_RCB"] | df_enr["source_id"].isin(set(CAND_SIDS.keys()))
    df_surv = tag_external_novelty(df_enr[surv_mask].copy()).sort_values(
        ["pass_strict_G16p5_unified", "pass_unified_with_admitted_G16p6_RCB", "abbe_mag_g_fov"],
        ascending=[False, False, True],
    )

    sum_row = {
        "shards_expected": n_expected,
        "shards_read_ok": n_ok,
        "varisum_total_rows": tot_rows,
        "varisum_abs_b_ge_6p5_rows": b_rows,
        "s1_morph_b6p5_no_flag_veto": int(df_enr["pass_s1_morph_only"].sum()),
        "s1_after_vari_flags": int(df_enr["pass_s1"].sum()),
        "s2a_astro_footprint_clean": int(df_enr["pass_s2a_astro_foot"].sum()),
        "s2_strict_G16p5_nonRCB": int(df_enr["pass_strict_G16p5_unified"].sum()),
        "s2_strict_unclaimed_excl_alerts_skydex_zen_simbad": int((df_surv["pass_strict_G16p5_unified"] & df_surv["gaia_alert_name"].isna() & (df_surv["in_skydex_tarball"] == "") & (~df_surv["in_zenodo_24912343"]) & (~df_surv["in_zenodo_25029512"]) & (df_surv["simbad_15as"] == "CLEAR")).sum()),
        "s2_strict_unclaimed_incl_vsx_allcats": int((df_surv["pass_strict_G16p5_unified"] & df_surv["gaia_alert_name"].isna() & (df_surv["in_skydex_tarball"] == "") & (~df_surv["in_zenodo_24912343"]) & (~df_surv["in_zenodo_25029512"]) & (df_surv["simbad_15as"] == "CLEAR") & (df_surv["vsx_15as"] == "CLEAR") & (df_surv["asassn_ii366_15as"] == "CLEAR")).sum()),
        "s2_with_admitted_G16p6_RCB": int(df_enr["pass_unified_with_admitted_G16p6_RCB"].sum()),
        "s2_no_label_veto_sensitivity": int(df_enr["pass_s2_no_label_veto"].sum()),
        "posctrl_728670_recovered_strict": bool(df_enr.loc[df_enr["source_id"] == 728670102601913728, "pass_strict_G16p5_unified"].any()),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    pd.DataFrame([sum_row]).to_csv(os.path.join(DATA, "allsky_sweep_summary.csv"), index=False)
    keep_cols = [
        "source_id", "shortlist_role", "disposition", "ra", "dec", "b", "phot_g_mean_mag", "median_mag_g_fov",
        "range_mag_g_fov", "trimmed_range_mag_g_fov", "skewness_mag_g_fov", "abbe_mag_g_fov",
        "bp_rp", "bp_rp_excess", "abs_z_uncorr_pc", "abs_z_corr_pc",
        "phot_variable_best_class", "classifier_best_class_name", "prob_yso", "prob_rcb",
        "gaia_alert_name", "in_skydex_tarball", "in_zenodo_24912343", "in_zenodo_25029512",
        "simbad_15as", "vsx_15as", "asassn_ii366_15as",
        "pass_s1", "pass_s2a_astro_foot", "pass_strict_G16p5_unified", "pass_unified_with_admitted_G16p6_RCB", "pass_s2_no_label_veto",
    ]
    df_surv[[c for c in keep_cols if c in df_surv.columns]].to_csv(os.path.join(DATA, "allsky_stage2_survivors.csv"), index=False)
    print("\nSaved allsky_sweep_summary.csv & allsky_stage2_survivors.csv:")
    print(pd.DataFrame([sum_row]).T.to_string(header=False))


if __name__ == "__main__":
    main()
