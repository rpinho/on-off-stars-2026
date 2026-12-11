#!/usr/bin/env python3
"""v3 deep prior-report search for one source (default: Rank 1, Gaia DR4 2241990009599974656).
Referee R4 fix 1/3 follow-up: is the source genuinely unclaimed as a fading/dimming star?

Fail-closed: every service gets status OK / UNVERIFIED (<reason>) and is logged with its HTTP code. Key-gated services
(TNS, ADS, Lasair, GitHub code search) are probed and logged; a 401/403 is UNVERIFIED, never CLEAR.

Services: SIMBAD 35"/60" (+identifiers, otypes, bibcodes), ALL VizieR catalogues within 3" (astroquery, CfA mirror),
VSX/ASAS-SN/Chen+2020/ATLAS detail rows, Gaia DR4 science_alerts (id + 30" cone), Gaia Science Alerts index (Cambridge
alerts.csv, 30" cone), ALeRCE objects (5") + classifier probabilities, Zenodo search API (id, 'Gaia DR3 <id>',
'Gaia DR4 <id>', ZTF/Chen/WISE names, coordinates), arXiv API (metadata search: ids & names), OpenAlex (id & names),
GitHub repository + issue search (unauthenticated), Skydex + Zenodo archives (from v3_novelty_archives.py).
Outputs: data/v3/deepsearch_<sid>.csv, deepsearch_<sid>_vizier_all.csv, deepsearch_<sid>_service_log.csv
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v3_novelty_common import V3, gaia_tap, http, simbad_tap, vizier_cone, write_log  # noqa: E402


def main(sid=2241990009599974656):
    sid = int(sid)
    R = []

    def add(service, query, status, result):
        R.append({"service": service, "query": str(query)[:200], "status": status, "result": str(result)[:1500]})
        print(f"[{service}] {status} :: {str(result)[:200]}")

    st, gs = gaia_tap(f"SELECT source_id, ra, dec, pmra, pmdec, ref_epoch, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE source_id={sid}")
    if st != "OK" or len(gs) != 1:
        raise SystemExit("gaia_source unavailable")
    g = gs.iloc[0]
    dt = 2000.0 - float(g.ref_epoch)
    ra = float(g.ra + g.pmra * dt / 3.6e6 / np.cos(np.radians(g.dec))); dec = float(g.dec + g.pmdec * dt / 3.6e6)
    ra16, dec16 = float(g.ra), float(g.dec)
    names = [str(sid), f"Gaia DR3 {sid}", f"Gaia DR4 {sid}", f"Gaia DR2 {sid}"]

    # ---------------- SIMBAD
    for rad in (35, 60):
        q = (f"SELECT b.oid, b.main_id, b.otype, b.nbref, DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{ra},{dec}))*3600 AS sep "
             f"FROM basic AS b WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra},{dec},{rad/3600}))=1")
        st, df = simbad_tap(q)
        if st != "OK":
            add(f"SIMBAD_{rad}as", q, f"UNVERIFIED ({st})", ""); continue
        df = df.sort_values("sep")
        add(f"SIMBAD_{rad}as", f"cone {rad}\"", "OK", "; ".join(f"{r.main_id} [{r.otype}] nbref={r.nbref} @{r.sep:.1f}\"" for r in df.itertuples()) or "0 objects")
    st, df = simbad_tap(f"SELECT b.main_id, b.otype FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE i.id='Gaia DR3 {sid}'")
    add("SIMBAD_ident_GaiaDR3", f"Gaia DR3 {sid}", "OK" if st == "OK" else f"UNVERIFIED ({st})", "" if df is None else (df.to_dict("records") or "not in SIMBAD"))

    # ---------------- all VizieR catalogues within 3" (CfA mirror)
    try:
        from astroquery.vizier import Vizier
        import astropy.units as u
        from astropy.coordinates import SkyCoord
        from astroquery.vizier import conf as vconf
        vconf.server = "vizier.cfa.harvard.edu"
        v = Vizier(columns=["*", "_r"], row_limit=20, timeout=300)
        tl = v.query_region(SkyCoord(ra16, dec16, unit="deg"), radius=3 * u.arcsec)
        rows = []
        for key in tl.keys():
            t = tl[key]
            rows.append({"catalogue": key, "n_rows": len(t), "title": t.meta.get("description", "")[:150],
                         "first_row": "; ".join(f"{c}={t[0][c]}" for c in t.colnames[:14])[:600]})
        vz = pd.DataFrame(rows)
        vz.to_csv(os.path.join(V3, f"deepsearch_{sid}_vizier_all.csv"), index=False)
        if len(vz) < 3:
            add("VizieR_all_catalogues_3as", "query_region 3\" (Gaia epoch position)", "UNVERIFIED (suspiciously few tables)", len(vz))
        else:
            varlike = vz[vz.title.str.contains("variab|period|YSO|young|dipper|transient|light curve|flare|eclips|ZTF|ATLAS|ASAS|alert|candidate", case=False, regex=True)]
            add("VizieR_all_catalogues_3as", "query_region 3\"", "OK", f"{len(vz)} tables; variability-related: " +
                " | ".join(f"{r.catalogue}: {r.title}" for r in varlike.itertuples()))
    except Exception as e:
        add("VizieR_all_catalogues_3as", "query_region", f"UNVERIFIED ({type(e).__name__}: {str(e)[:100]})", "")

    # ---------------- specific catalogue rows
    for lab, src, cols, rad in [("VSX", "B/vsx/vsx", ["Name", "Type", "max", "min", "Period"], 60),
                                ("ASASSN_II366", "II/366/catv2021", ["ASASSN-V", "Type", "Vmag", "Amp", "Per"], 30),
                                ("Chen2020_t2_variables", "J/ApJS/249/18/table2", ["ID", "Type", "Per", "gmag", "rmag", "gAmp", "rAmp", "Ng", "Nr", "log(FAP-g)", "log(FAP-r)", "R21"], 15),
                                ("Chen2020_t3_suspected", "J/ApJS/249/18/table3", ["ID", "Per-g", "Per-r", "gmag", "rmag", "gAmp", "rAmp", "Ng", "Nr", "log(FAP-g)", "log(FAP-r)"], 15),
                                ("ATLAS_Heinze2018", "J/AJ/156/241/table4", ["ATOID", "Class", "ls-Pday", "fp-lngfitper"], 15),
                                ("Marton2016_ClassI_II", "J/MNRAS/458/3479/clasi-ii", ["Name", "tau"], 15),
                                ("Marton2016_ClassIII", "J/MNRAS/458/3479/clasiii", ["Name"], 15)]:
        st, df = vizier_cone(src, ra, dec, rad, cols)
        add(f"VizieR_{lab}_{rad}as", src, "OK" if st == "OK" else f"UNVERIFIED ({st})",
            "" if df is None else ("0 rows" if not len(df) else df.map(lambda x: str(x).strip()).to_dict("records")))
        time.sleep(0.5)

    # ---------------- Gaia DR4 science_alerts (id and 30" cone) and Cambridge alerts index
    st, df = gaia_tap(f"SELECT * FROM gaiadr4.science_alerts WHERE source_id={sid}")
    add("Gaia_DR4_science_alerts_id", sid, "OK" if st == "OK" else f"UNVERIFIED ({st})", "" if df is None else (df.to_dict("records") or "0 rows"))
    st, r = http("GSA_alerts_index", "GET", "https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv", timeout=120)
    if st == "OK":
        try:
            import io
            al = pd.read_csv(io.StringIO(r.text))
            al.columns = [c.strip() for c in al.columns]
            rc = next(c for c in al.columns if c.lower().startswith("ra")); dc = next(c for c in al.columns if c.lower().startswith("dec"))
            sep = 3600 * np.degrees(np.arccos(np.clip(np.sin(np.radians(dec)) * np.sin(np.radians(al[dc])) + np.cos(np.radians(dec)) * np.cos(np.radians(al[dc])) * np.cos(np.radians(al[rc] - ra)), -1, 1)))
            hit = al[sep < 30]
            if len(al) < 10000:
                add("GSA_alerts_index_30as", "alerts.csv", f"UNVERIFIED (short index {len(al)} rows)", "")
            else:
                add("GSA_alerts_index_30as", f"alerts.csv ({len(al)} alerts)", "OK", hit.to_dict("records") or "0 alerts within 30\"")
        except Exception as e:
            add("GSA_alerts_index_30as", "alerts.csv", f"UNVERIFIED (parse {type(e).__name__})", "")
    else:
        add("GSA_alerts_index_30as", "alerts.csv", f"UNVERIFIED ({st})", "")

    # ---------------- ALeRCE
    oids = []
    st, r = http("ALeRCE_objects", "GET", "https://api.alerce.online/ztf/v1/objects/", params={"ra": f"{ra16:.6f}", "dec": f"{dec16:.6f}", "radius": "5"}, timeout=60)
    if st == "OK":
        try:
            items = r.json().get("items", [])
            oids = [x["oid"] for x in items]
            add("ALeRCE_objects_5as", "cone 5\"", "OK", [{k: x.get(k) for k in ("oid", "ndet", "firstmjd", "lastmjd", "class", "classifier", "probability", "meanra", "meandec")} for x in items] or "0 objects")
            for oid in oids:
                st2, r2 = http("ALeRCE_probabilities", "GET", f"https://api.alerce.online/ztf/v1/objects/{oid}/probabilities", timeout=60)
                if st2 == "OK":
                    pr = r2.json()
                    top = {}
                    for p in pr:
                        if p.get("ranking") == 1:
                            top[f"{p['classifier_name']}"] = f"{p['class_name']} ({p['probability']:.2f})"
                    add(f"ALeRCE_probabilities_{oid}", oid, "OK", top or "no classifications")
                else:
                    add(f"ALeRCE_probabilities_{oid}", oid, f"UNVERIFIED ({st2})", "")
        except Exception as e:
            add("ALeRCE_objects_5as", "cone", f"UNVERIFIED ({type(e).__name__})", "")
    else:
        add("ALeRCE_objects_5as", "cone", f"UNVERIFIED ({st})", "")

    # names for literature/repository searches
    extra = list(oids)
    for rr in R:
        if rr["service"].startswith("VizieR_Chen2020") and "ZTFJ" in rr["result"]:
            import re
            extra += re.findall(r"ZTFJ[0-9.+\-]+", rr["result"])[:1]
        if rr["service"].startswith("VizieR_Marton2016") and "J" in rr["result"]:
            import re
            extra += [f"J{x}" for x in re.findall(r"J([0-9.+\-]{15,})", rr["result"])][:1]
    h = ra16 / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
    ad = abs(dec16); dd = int(ad); dm = int((ad - dd) * 60); ds = ((ad - dd) * 60 - dm) * 60
    sgn = "+" if dec16 >= 0 else "-"
    coord_q = [f"{ra16:.3f} {dec16:.3f}", f"J{hh:02d}{mm:02d}{int(ss):02d}", f"{hh:02d}:{mm:02d}:{int(ss):02d} {sgn}{dd:02d}:{dm:02d}:{int(ds):02d}"]

    # ---------------- Zenodo search
    for q in names[:3] + extra + coord_q:
        st, r = http("Zenodo_search", "GET", "https://zenodo.org/api/records", params={"q": f'"{q}"', "size": 20}, timeout=60)
        try:
            hits = r.json()["hits"]["hits"] if st == "OK" else None
            add("Zenodo_search", q, "OK" if hits is not None else f"UNVERIFIED ({st})",
                "0 hits" if hits == [] else [f"{x['id']}: {x['metadata'].get('title','')[:100]} ({x['metadata'].get('publication_date')})" for x in (hits or [])])
        except Exception as e:
            add("Zenodo_search", q, f"UNVERIFIED ({type(e).__name__})", "")
        time.sleep(1.0)

    # ---------------- arXiv API (title/abstract/comments metadata search; not full text)
    for q in [str(sid)] + extra:
        time.sleep(3.2)
        st, r = http("arXiv_api", "GET", "https://export.arxiv.org/api/query", params={"search_query": f'all:"{q}"', "max_results": 20}, timeout=60)
        if st == "OK" and "<feed" in r.text:
            n = r.text.count("<entry>")
            titles = [t.split("</title>")[0].strip() for t in r.text.split("<entry>")[1:] for t in [t.split("<title>")[1]]] if n else []
            add("arXiv_api_metadata", q, "OK", titles or "0 entries")
        else:
            add("arXiv_api_metadata", q, f"UNVERIFIED ({st})", "")

    # ---------------- OpenAlex (title/abstract/fulltext index where available)
    st, r = http("OpenAlex_gate", "GET", "https://api.openalex.org/works", params={"search": "Boyajian star dimming", "per-page": 1}, timeout=60)
    oa_ok = st == "OK" and r.json().get("meta", {}).get("count", 0) > 0
    for q in [str(sid)] + extra:
        if not oa_ok:
            add("OpenAlex", q, "UNVERIFIED (gate failed)", ""); continue
        st, r = http("OpenAlex", "GET", "https://api.openalex.org/works", params={"search": q, "per-page": 10}, timeout=60)
        try:
            res = r.json()["results"] if st == "OK" else None
            add("OpenAlex", q, "OK" if res is not None else f"UNVERIFIED ({st})", [f"{x.get('doi')}: {str(x.get('title'))[:100]}" for x in (res or [])] or "0 works")
        except Exception as e:
            add("OpenAlex", q, f"UNVERIFIED ({type(e).__name__})", "")

    # ---------------- GitHub (unauthenticated): code search needs auth -> expect 401 => UNVERIFIED
    st, r = http("GitHub_code_search", "GET", "https://api.github.com/search/code", params={"q": str(sid)}, timeout=60, retries=1)
    add("GitHub_code_search", sid, "OK" if st == "OK" else f"UNVERIFIED ({st})", "" if r is None else r.json().get("total_count"))
    for kind in ("repositories", "issues", "commits"):
        st, r = http(f"GitHub_{kind}_search", "GET", f"https://api.github.com/search/{kind}", params={"q": str(sid)}, timeout=60, retries=1)
        try:
            add(f"GitHub_{kind}_search", sid, "OK" if st == "OK" else f"UNVERIFIED ({st})",
                "" if r is None else f"total_count={r.json().get('total_count')} " + "; ".join(str(x.get("html_url")) for x in r.json().get("items", [])[:10]))
        except Exception as e:
            add(f"GitHub_{kind}_search", sid, f"UNVERIFIED ({type(e).__name__})", "")

    # ---------------- key-gated services
    for lab, url in [("TNS_search", "https://www.wis-tns.org/api/get/search"), ("ADS_search", f"https://api.adsabs.harvard.edu/v1/search/query?q={sid}"),
                     ("Lasair_cone", "https://lasair-ztf.lsst.ac.uk/api/cone/")]:
        st, r = http(lab, "GET", url, timeout=30, retries=1)
        add(lab, url, f"UNVERIFIED ({st})" if st != "OK" else "UNVERIFIED (200 without auth; response not a search result)", "" if r is None else r.text[:120])

    # ---------------- archives (from v3_novelty_archives.py)
    try:
        ast = pd.read_csv(os.path.join(V3, "archive_scan_status.csv"))
        ov = pd.concat([pd.read_csv(os.path.join(V3, "zenodo_archive_overlap.csv")), pd.read_csv(os.path.join(V3, "skydex_overlap.csv"))])
        for a in ast.itertuples():
            h = ov[(ov.archive == a.archive) & (ov.source_id == sid)]
            hn = h[h.kind != "coord_string"]
            add(f"archive_{a.archive}", "id/DR3 id/15\" position/coord strings", "OK" if (a.status == "OK" and a.pos_control_ok) else f"UNVERIFIED ({a.status})",
                (f"{len(hn)} id/position hits: " + "; ".join(hn.file.str.split('::').str[-1] + " [" + hn.hit_role + "]")) if len(hn) else
                f"0 id/position hits ({len(h)} coordinate-substring coincidences, all in unrelated numeric columns - see overlap csv)")
        gh = pd.read_csv(os.path.join(V3, "github_overlap.csv"))
        ghs = pd.read_csv(os.path.join(V3, "github_landscape_scan.csv"))
        h = gh[(gh.source_id == sid) & (gh.kind != "coord_string")]
        nbad = int((~ghs.status.astype(str).str.startswith("OK")).sum())
        add("github_landscape_repo_scan", f"{len(ghs)} public Gaia-DR4 repos (unauthenticated repo search + codeload)",
            "OK" if nbad == 0 else f"PARTIAL ({nbad} repos not fully verified)",
            (f"{h.archive.nunique()} repos / {len(h)} id/position hits: " + "; ".join(sorted(set(h.archive + ':' + h.file.str.split('::').str[-1] + ' [' + h.hit_role + ']'))))[:1400] if len(h) else "0 hits")
    except Exception as e:
        add("archives", "", f"UNVERIFIED ({type(e).__name__})", "")

    pd.DataFrame(R).to_csv(os.path.join(V3, f"deepsearch_{sid}.csv"), index=False)
    write_log(os.path.join(V3, f"deepsearch_{sid}_service_log.csv"))


if __name__ == "__main__":
    main(*(sys.argv[1:2] or []))
