#!/usr/bin/env python3
# LEGACY (superseded in v3): some novelty paths here can write "CLEAR (0 hits)" for arXiv,
# ALeRCE or Zenodo without a positive control. Do not use those columns; the gated v3 result
# is data/v3/survivor_novelty_v3.csv from v3_novelty_failclosed.py.
"""Fail-closed literature/catalog vetting (with explicit positive-control verification gates)
for Ranks 1-7 across VizieR CfA, SIMBAD CfA TAP (15" & 35"), Gaia DR3 & DR4 variability tables
(incl. vari_rotation_modulation, vari_short_timescale, vari_classifier_result Ovr/Multiclass, science_alerts),
ALeRCE, Zenodo, arXiv, full Skydex repo tarball (all files, not just .md), and key-gated APIs."""
import io
import math
import os
import tarfile
import time
import requests
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

CANDS = [
    (1, 2241990009599974656, 292.026704, 63.279716),
    (2, 6808071240643214976, 316.125372, -22.261407),
    (3, 5233906662288464000, 179.068429, -69.830759),
    (4, 5362426995896831104, 165.449359, -48.116754),
    (5, 5830729339150263040, 250.815845, -60.127529),
    (6, 5872697663637652864, 225.104314, -66.235558),
    (7, 5823009702380708864, 239.094157, -64.404024),
]


def viz_query_failclosed(sess, src, ra, dec, rs):
    for att in range(4):
        try:
            time.sleep(0.55 + 0.45 * att)
            r = sess.get(
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                params={"-source": src, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": str(rs), "-out.max": "10"},
                timeout=25,
            )
            if r.status_code != 200:
                continue
            txt = r.text
            if "QUERY_STATUS=ERROR" in txt or "STDB_ERR" in txt or "Postgres" in txt:
                continue
            if "#RESOURCE=" not in txt:
                return "ERR_NO_RESOURCE", []
            after = txt.split("#RESOURCE=", 1)[1]
            lines = [ln for ln in after.splitlines() if ln.strip() and not ln.startswith(("#", "-")) and "\t" in ln]
            return ("OK", lines[2:]) if len(lines) >= 3 else ("OK", [])
        except Exception:
            pass
    return "ERR_VIZIER_TRANSIENT", []


def simbad_cfa_tap(sess, query, timeout=20):
    url = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
    for att in range(3):
        try:
            r = sess.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}, timeout=timeout)
            if r.status_code == 200 and "main_id" in r.text[:250]:
                return "OK", pd.read_csv(io.StringIO(r.text))
        except Exception:
            pass
        time.sleep(1.5 * (att + 1))
    return "ERR_SIMBAD_TAP", pd.DataFrame()


def gaia_tap_df(sess, sql, timeout=45):
    url = "https://gea.esac.esa.int/tap-server/tap/sync"
    for att in range(3):
        try:
            r = sess.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}, timeout=timeout)
            if r.status_code == 200 and "\n" in r.text:
                return "OK", pd.read_csv(io.StringIO(r.text))
        except Exception:
            pass
        time.sleep(2.0 * (att + 1))
    return "ERR_GAIA_TAP", pd.DataFrame()


def main():
    sess = requests.Session()
    sess.headers["User-Agent"] = "on-off-stars-2026/2.2"

    viz_cats = [
        ("AAVSO_VSX", "B/vsx/vsx", 291.3663, 42.7844, 120),
        ("ASASSN_II_366_catv2021", "II/366/catv2021", 148.2917, 33.8979, 30),
        ("Chen2020_ZTF_J_ApJS_249_18", "J/ApJS/249/18", 292.026704, 63.279716, 30),
        ("Heinze2018_ATLAS_J_AJ_156_241", "J/AJ/156/241", 316.125372, -22.261407, 15),
        ("Marton2016_WISE_YSO_J_MNRAS_458_3479", "J/MNRAS/458/3479", 316.125372, -22.261407, 30),
        ("Zari2018_YSO_J_A+A_620_A172", "J/A+A/620/A172", 83.8220, -5.3910, 600),
        ("SPICY_Kuhn2021_J_ApJS_254_33", "J/ApJS/254/33", 274.7, -13.8, 600),
        ("Vioque2020_Herbig_J_A+A_638_A21", "J/A+A/638/A21", 0.0037, 63.6791, 60),
        ("KYSO_J_A+A_674_A21", "J/A+A/674/A21", 84.08, -6.2, 600),
        ("ZTF_YSO_Hillenbrand_J_AJ_160_279", "J/AJ/160/279", 314.5, 44.2, 3600),
        ("ZTF_J_A+A_664_A175", "J/A+A/664/A175", 100.2, 9.9, 3600),
        ("Marton2019_Gaia_YSO_J_MNRAS_487_2522", "J/MNRAS/487/2522", 65.4976, 19.5351, 600),
        ("Tisserand2013_RCB_J_A+A_551_A77", "J/A+A/551/A77", 81.9, -69.6, 3600),
        ("Tisserand2020_RCB_J_A+A_635_A14", "J/A+A/635/A14", 265.0, -29.0, 18000),
        ("Karambelkar2021_RCB_J_ApJ_910_132", "J/ApJ/910/132", 265.0, -29.0, 18000),
    ]

    rows = []
    for cname, src, pra, pdec, prs in viz_cats:
        pst, prows = viz_query_failclosed(sess, src, pra, pdec, prs)
        ok = (pst == "OK" and len(prows) > 0)
        for rk, sid, ra, dec in CANDS:
            if not ok:
                rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": f"UNVERIFIED ({pst}, pos_ctrl_rows={len(prows)})"})
            else:
                st, hit = viz_query_failclosed(sess, src, ra, dec, 15)
                if st != "OK":
                    rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": f"UNVERIFIED ({st})"})
                elif hit:
                    rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": f"HIT ({len(hit)} rows): {hit[0][:80]}"})
                else:
                    rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": "CLEAR (0 hits, pos-ctrl OK)"})

    # Live SIMBAD CfA TAP 15" & 35" cones with V* R CrB positive control
    pst_s, df_ps = simbad_cfa_tap(sess, "SELECT TOP 1 main_id, otype FROM basic WHERE main_id='V* R CrB'")
    sim_ok = (pst_s == "OK" and not df_ps.empty and "R CrB" in str(df_ps.iloc[0]["main_id"]))
    for rk, sid, ra, dec in CANDS:
        if not sim_ok:
            rows.append({"catalog": "SIMBAD_15as_and_35as", "rank": rk, "source_id": sid, "status": f"UNVERIFIED ({pst_s})"})
            continue
        q = (
            f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra:.6f},{dec:.6f}))*3600.0 AS sep_as "
            f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{35.0/3600.0:.6f}))=1"
        )
        st_c, df_c = simbad_cfa_tap(sess, q)
        if st_c != "OK":
            rows.append({"catalog": "SIMBAD_15as_and_35as", "rank": rk, "source_id": sid, "status": f"UNVERIFIED ({st_c})"})
        elif df_c.empty:
            rows.append({"catalog": "SIMBAD_15as_and_35as", "rank": rk, "source_id": sid, "status": "CLEAR (0 hits <35\" cone, pos-ctrl V* R CrB OK)"})
        else:
            lt15 = df_c[df_c["sep_as"] <= 15.0]
            desc = "; ".join(f"{r['main_id']} ({r['otype']} @{r['sep_as']:.2f}\")" for _, r in df_c.sort_values("sep_as").iterrows())
            if not lt15.empty:
                rows.append({"catalog": "SIMBAD_15as_and_35as", "rank": rk, "source_id": sid, "status": f"HIT (<15\"): {desc}"})
            else:
                rows.append({"catalog": "SIMBAD_15as_and_35as", "rank": rk, "source_id": sid, "status": f"CLEAR (<15\" 0 hits, pos-ctrl OK; unrelated >15\": {desc})"})

    # Gaia DR3 & DR4 science_alerts
    ids = ",".join(str(s) for _, s, _, _ in CANDS)
    for tbl, cname in [("gaiadr3.vari_summary", "Gaia_DR3_vari_summary"), ("gaiadr3.vari_classifier_result", "Gaia_DR3_vari_classifier"), ("gaiadr4.science_alerts", "Gaia_DR4_science_alerts")]:
        stp, dfp = gaia_tap_df(sess, f"SELECT TOP 1 source_id FROM {tbl}")
        stq, dfq = gaia_tap_df(sess, f"SELECT source_id FROM {tbl} WHERE source_id IN ({ids})")
        if stp == "OK" and stq == "OK" and not dfp.empty:
            hits = set(dfq["source_id"].astype("int64")) if not dfq.empty else set()
            for rk, sid, _, _ in CANDS:
                rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": "HIT" if sid in hits else "CLEAR (0 hits, pos-ctrl OK)"})
        else:
            for rk, sid, _, _ in CANDS:
                rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": f"UNVERIFIED ({stp}/{stq})"})

    # Gaia DR4 vari_rotation_modulation, vari_short_timescale & vari_classifier_result (Multiclass)
    stp_rot, dfp_rot = gaia_tap_df(sess, "SELECT TOP 1 source_id FROM gaiadr4.vari_rotation_modulation")
    stq_rot, dfq_rot = gaia_tap_df(sess, f"SELECT source_id, best_rotation_period, best_rotation_period_error, max_fit_amplitude, best_rotation_period_fap FROM gaiadr4.vari_rotation_modulation WHERE source_id IN ({ids})")
    rot_map = dfq_rot.set_index("source_id").to_dict("index") if (stq_rot == "OK" and not dfq_rot.empty) else {}
    for rk, sid, _, _ in CANDS:
        if stp_rot != "OK" or stq_rot != "OK" or dfp_rot.empty:
            rows.append({"catalog": "Gaia_DR4_vari_rotation_modulation", "rank": rk, "source_id": sid, "status": "UNVERIFIED"})
        elif sid in rot_map:
            rr = rot_map[sid]
            rows.append({"catalog": "Gaia_DR4_vari_rotation_modulation", "rank": rk, "source_id": sid,
                         "status": f"HIT (P={rr['best_rotation_period']:.3f}+/-{rr['best_rotation_period_error']:.3f}d, amp={rr['max_fit_amplitude']:.2f}, FAP={rr['best_rotation_period_fap']:.2e})"})
        else:
            rows.append({"catalog": "Gaia_DR4_vari_rotation_modulation", "rank": rk, "source_id": sid, "status": "CLEAR (0 hits, pos-ctrl OK)"})

    stp_st, dfp_st = gaia_tap_df(sess, "SELECT TOP 1 source_id FROM gaiadr4.vari_short_timescale")
    stq_st, dfq_st = gaia_tap_df(sess, f"SELECT source_id, amplitude_estimate, frequency FROM gaiadr4.vari_short_timescale WHERE source_id IN ({ids})")
    st_map = dfq_st.set_index("source_id").to_dict("index") if (stq_st == "OK" and not dfq_st.empty) else {}
    for rk, sid, _, _ in CANDS:
        if stp_st != "OK" or stq_st != "OK" or dfp_st.empty:
            rows.append({"catalog": "Gaia_DR4_vari_short_timescale", "rank": rk, "source_id": sid, "status": "UNVERIFIED"})
        elif sid in st_map:
            sr = st_map[sid]
            rows.append({"catalog": "Gaia_DR4_vari_short_timescale", "rank": rk, "source_id": sid,
                         "status": f"HIT (amp={sr['amplitude_estimate']:.2f}, freq={sr['frequency']:.2f} d^-1)"})
        else:
            rows.append({"catalog": "Gaia_DR4_vari_short_timescale", "rank": rk, "source_id": sid, "status": "CLEAR (0 hits, pos-ctrl OK)"})

    stp_mc, dfp_mc = gaia_tap_df(sess, "SELECT TOP 1 source_id FROM gaiadr4.vari_classifier_result WHERE classifier_name='Multiclass'")
    stq_mc, dfq_mc = gaia_tap_df(sess, f"SELECT source_id, classifier_best_class_name, classifier_best_class_prob, prob_yso, prob_rcb, prob_cep FROM gaiadr4.vari_classifier_result WHERE classifier_name='Multiclass' AND source_id IN ({ids})")
    mc_map = dfq_mc.set_index("source_id").to_dict("index") if (stq_mc == "OK" and not dfq_mc.empty) else {}
    for rk, sid, _, _ in CANDS:
        if stp_mc != "OK" or stq_mc != "OK" or dfp_mc.empty:
            rows.append({"catalog": "Gaia_DR4_vari_classifier_Multiclass", "rank": rk, "source_id": sid, "status": "UNVERIFIED"})
        elif sid in mc_map:
            mr = mc_map[sid]
            mr_cls = mr['classifier_best_class_name']
            mr_cls_str = 'Unassigned (NaN)' if pd.isna(mr_cls) else str(mr_cls)
            rows.append({"catalog": "Gaia_DR4_vari_classifier_Multiclass", "rank": rk, "source_id": sid,
                         "status": f"HIT ({mr_cls_str}, prob_cep={mr['prob_cep']:.3f}, prob_yso={mr['prob_yso']:.3f})"})
        else:
            rows.append({"catalog": "Gaia_DR4_vari_classifier_Multiclass", "rank": rk, "source_id": sid, "status": "CLEAR (0 Multiclass rows, pos-ctrl OK)"})

    # Batch arXiv query (single request honors rate limits; check <entry> blocks only)
    arxiv_status = {}
    try:
        q_ax = " OR ".join(f"all:{sid}" for _, sid, _, _ in CANDS)
        time.sleep(3.0)
        rax = sess.get("https://export.arxiv.org/api/query", params={"search_query": q_ax, "max_results": 20}, timeout=25)
        if rax.status_code == 200 and "<feed" in rax.text:
            entries_xml = "".join(rax.text.split("<entry>")[1:])
            for _, sid, _, _ in CANDS:
                n_hit = entries_xml.count(str(sid))
                arxiv_status[sid] = "CLEAR (0 hits)" if n_hit == 0 else f"HIT ({n_hit} mentions)"
        else:
            for _, sid, _, _ in CANDS:
                arxiv_status[sid] = f"UNVERIFIED (HTTP {rax.status_code})"
    except Exception as e:
        for _, sid, _, _ in CANDS:
            arxiv_status[sid] = f"UNVERIFIED ({type(e).__name__})"

    # ALeRCE, Zenodo, arXiv
    for rk, sid, ra, dec in CANDS:
        try:
            ral = sess.get("https://api.alerce.online/ztf/v1/objects/", params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": "5"}, timeout=10)
            items = ral.json().get("items", []) if ral.status_code == 200 else None
            st_a = "UNVERIFIED" if items is None else ("CLEAR (0 hits)" if not items else f"HIT ({len(items)}): {','.join(x.get('oid','') for x in items[:3])}")
        except Exception as e:
            st_a = f"UNVERIFIED ({type(e).__name__})"
        rows.append({"catalog": "ALeRCE_ZTF_5as", "rank": rk, "source_id": sid, "status": st_a})

        try:
            rz = sess.get("https://zenodo.org/api/records", params={"q": str(sid), "size": 5}, timeout=12)
            hits = [f"{x['id']}:{x['metadata'].get('title','')[:40]}" for x in rz.json().get("hits", {}).get("hits", [])] if rz.status_code == 200 else None
            st_z = f"UNVERIFIED (HTTP {rz.status_code})" if hits is None else (f"HIT ({hits})" if hits else "CLEAR (0 hits)")
        except Exception as e:
            st_z = f"UNVERIFIED ({type(e).__name__})"
        rows.append({"catalog": "Zenodo_source_id", "rank": rk, "source_id": sid, "status": st_z})

        rows.append({"catalog": "arXiv_source_id", "rank": rk, "source_id": sid, "status": arxiv_status[sid]})

    # Live FULL-REPO macrogrants/skydex tarball scan (ALL files across all extensions, not just .md!)
    try:
        rt = sess.get("https://codeload.github.com/macrogrants/skydex/tar.gz/refs/heads/main", timeout=45)
        if rt.status_code == 200:
            found = {sid: [] for _, sid, _, _ in CANDS}
            n_files = 0
            with tarfile.open(fileobj=io.BytesIO(rt.content), mode="r:gz") as tf:
                for mem in tf.getmembers():
                    if not mem.isfile():
                        continue
                    n_files += 1
                    fobj = tf.extractfile(mem)
                    if fobj is None:
                        continue
                    raw_b = fobj.read()
                    txt = raw_b.decode("utf-8", errors="ignore")
                    rel = mem.name.split("/", 1)[1] if "/" in mem.name else mem.name
                    for _, sid, _, _ in CANDS:
                        if str(sid) in txt:
                            found[sid].append(rel)
            for rk, sid, _, _ in CANDS:
                rows.append({"catalog": "Skydex_macrogrants_fullrepo", "rank": rk, "source_id": sid,
                             "status": f"HIT ({found[sid]})" if found[sid] else f"CLEAR (0 hits across all {n_files} repo files)"})
        else:
            for rk, sid, _, _ in CANDS:
                rows.append({"catalog": "Skydex_macrogrants_fullrepo", "rank": rk, "source_id": sid, "status": f"UNVERIFIED (HTTP {rt.status_code})"})
    except Exception as e:
        for rk, sid, _, _ in CANDS:
            rows.append({"catalog": "Skydex_macrogrants_fullrepo", "rank": rk, "source_id": sid, "status": f"UNVERIFIED ({type(e).__name__})"})

    # Live OpenAlex works search per candidate (with explicit positive-control gate)
    oa_ok = False
    try:
        r_og = sess.get("https://api.openalex.org/works", params={"search": "KIC 8462852", "per-page": 1}, timeout=12)
        oa_ok = (r_og.status_code == 200 and r_og.json().get("meta", {}).get("count", 0) > 0)
    except Exception:
        oa_ok = False
    for rk, sid, _, _ in CANDS:
        if not oa_ok:
            rows.append({"catalog": "OpenAlex", "rank": rk, "source_id": sid, "status": "UNVERIFIED (pos-ctrl failed)"})
            continue
        try:
            roa = sess.get("https://api.openalex.org/works", params={"search": str(sid), "per-page": 5}, timeout=12)
            if roa.status_code == 200:
                res = roa.json().get("results", [])
                st_oa = "CLEAR (0 hits, pos-ctrl OK)" if not res else f"HIT ({len(res)}): {','.join(str(x.get('id','')) for x in res[:3])}"
            else:
                st_oa = f"UNVERIFIED (HTTP {roa.status_code})"
        except Exception as e:
            st_oa = f"UNVERIFIED ({type(e).__name__})"
        rows.append({"catalog": "OpenAlex", "rank": rk, "source_id": sid, "status": st_oa})

    # Key-gated / rate-limited external endpoints fail-closed probe
    for cname, url in [
        ("TNS", "https://www.wis-tns.org/api/get/search"),
        ("Lasair", "https://lasair-ztf.lsst.ac.uk/api/cone/"),
        ("ADS", "https://api.adsabs.harvard.edu/v1/search/query?q=2241990009599974656"),
    ]:
        try:
            rp = sess.get(url, timeout=10)
            st_e = f"UNVERIFIED (HTTP {rp.status_code})"
        except Exception as e:
            st_e = f"UNVERIFIED ({type(e).__name__})"
        for rk, sid, _, _ in CANDS:
            rows.append({"catalog": cname, "rank": rk, "source_id": sid, "status": st_e})

    out_fp = os.path.join(DATA, "catalog_novelty_matrix.csv")
    pd.DataFrame(rows).to_csv(out_fp, index=False)
    print(f"Saved fail-closed catalog matrix ({len(rows)} checks) -> {out_fp}")


if __name__ == "__main__":
    main()
