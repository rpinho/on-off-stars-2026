#!/usr/bin/env python3
"""v3 fail-closed novelty classification for ALL 38 rows of allsky_stage2_survivors.csv
(26 strict + 11 relaxed survivors + Rank 7). Implements referee R4 required fixes 1 and 3.

"Known" is decided from VARIABILITY TYPE, never from the mere existence of a SIMBAD match:
  * SIMBAD (CfA TAP) main otype of objects within 15" -> variable / variable-candidate vs non-variable
    (a SIMBAD PM*, *, Em*, X, ClG, IR ... match does NOT make a source known);
  * AAVSO VSX (B/vsx/vsx) type (CST = constant does not count);
  * ASAS-SN variable catalogue (II/366/catv2021) type;
  * Gaia DR4 science_alerts (a public alert is a published brightness-change report);
  * Zenodo 24912343 + 25029512 and the Skydex tarball (from v3_novelty_archives.py outputs; role-aware);
  * informational (reported, not used for the class): Chen+2020 ZTF periodic variables (J/ApJS/249/18),
    ATLAS Heinze+2018 (J/AJ/156/241), Marton+2016 WISE YSO candidates (J/MNRAS/458/3479), Zenodo search API.

FAIL CLOSED: each service has a positive-control gate (a known object must be returned with the expected type);
if the gate fails, or a target query errors/times out/returns a malformed reply, that service is UNVERIFIED for
that target. A survivor is UNCLAIMED only if every class-deciding service is verified and clear. There are no
default-True / default-CLEAR paths.

Match radius / association: the cone is 15" (as in v1-v2); a variable-type entry counts as the SAME star only if
it lies within MATCH_AS (5") of the Gaia DR4 position (or its SIMBAD identifiers include the Gaia DR3 id);
variable-type entries at 5-15" are reported as `nearby_variable_5_15as` (possible blend) and make the source
UNVERIFIED-by-blend rather than CLEAR.

Outputs: data/v3/survivor_novelty_v3.csv, data/v3/novelty_service_status_v3.csv
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v3_novelty_common import V3, gaia_tap, hit_role, http, now_utc, simbad_cone, simbad_tap, survivors, vizier_cone, write_log  # noqa: E402

MATCH_AS = 5.0
CONE_AS = 15.0
ARCHIVES = ("zenodo_24912343", "zenodo_25029512", "zenodo_24943347", "zenodo_extended", "skydex", "github_landscape")
GH_NOTE = [""]
VAR_TITLE_RE = (r"dipper|variab|flare|flaring|eclips|cataclysmic|nova|outburst|dimming|fading|occult|young stellar|YSO|T Tauri|"
                r"R Coronae|UX Ori|accret|light curve|lightcurve|transient|periodic|pulsat|RR Lyr|Cepheid|Mira|dwarf nova|low state")

# SIMBAD otype short labels (SIMBAD 2024+ nomenclature as returned by basic.otype)
SIMBAD_VARIABLE = {
    "V*", "V*?", "Ir*", "Er*", "Ro*", "Ro?", "Pu*", "Pu?", "RR*", "RR?", "Ce*", "Ce?", "cC*", "dS*", "SX*", "gD*", "bC*",
    "sr*", "LP*", "LP?", "Mi*", "Mi?", "RV*", "RV?", "EB*", "EB?", "El*", "El?", "CV*", "CV?", "No*", "No?", "RC*", "RC?",
    "Or*", "TT*", "TT?", "Y*O", "Y*?", "Ae*", "Ae?", "BY*", "BY?", "RS*", "RS?", "Fl*", "Fl?", "SN*", "SN?",
    "AGN", "AG?", "QSO", "Q?", "Sy1", "Sy2", "SyG", "Bla", "Bz?", "BLL", "BL?", "LIN", "XB*", "XB?", "LXB", "LX?",
    "HXB", "HX?", "Sy*", "Sy?", "WD*_var", "ZZ*", "ZZ?", "Be*", "Be?", "Pec?", "s?b", "s?r", "s?y", "pr*", "pr?",
    "Psr", "gam", "grv", "Lev", "LeI", "LensedQ", "a2*", "a2?", "bL*", "BS*", "Cl*",  # Cl* is NOT variable; removed below
}
SIMBAD_VARIABLE.discard("Cl*")
SIMBAD_VARIABLE.discard("BS*")
# HS? / HS* (hot subdwarf) only counts when VSX type is a CV type (NL/VY, UG*, NB, ...)
CV_VSX_PREFIX = ("NL", "VY", "UG", "NA", "NB", "NC", "NR", "N:", "N ", "CV", "AM", "DQ", "IBWD", "ZAND", "SS")


def simbad_is_var(otype, vsx_type=""):
    o = str(otype).strip()
    if o in ("HS?", "HS*"):
        return bool(vsx_type) and str(vsx_type).upper().startswith(CV_VSX_PREFIX)
    return o in SIMBAD_VARIABLE


def vsx_is_var(t):
    t = str(t).strip()
    return t.upper() not in ("CST", "CST:", "NSV?") and True  # empty type in VSX (e.g. NSV entries) = suspected variable


def angsep(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600


SERVICE_STATUS = []


def svc(service, gate_ok, detail):
    SERVICE_STATUS.append({"utc": now_utc(), "service": service, "positive_control_ok": bool(gate_ok), "detail": str(detail)[:300]})
    print(f"[gate] {service}: {'OK' if gate_ok else 'FAILED'} {detail}")
    return bool(gate_ok)


# ----------------------------------------------------------------------------------------------- gates
def gate_simbad():
    # R CrB, 15" cone at its J2000 position: must return main_id 'V* R CrB' with otype RC*
    st, df = simbad_cone(237.1433750, 28.1567500, 15.0)
    ok = st == "OK" and df is not None and any((df.main_id.astype(str).str.contains("R CrB")) & (df.otype == "RC*"))
    return svc("SIMBAD_CfA_TAP_cone", ok, f"{st}; rows={None if df is None else len(df)}")


def gate_vizier(name, src, cols, typecol):
    """Generic non-circular gate: take the catalogue's first row (VizieR computed _RAJ2000/_DEJ2000) and require
    that a 5" cone at that position returns it with a non-empty identifier."""
    st, r = http(f"VizieR_gate:{src}", "GET", "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                 params={"-source": src, "-out.max": "1", "-out": ",".join(cols + ["RAJ2000", "DEJ2000"])})
    if st != "OK":
        return svc(name, False, st), None
    body = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
    try:
        hdr = body[0].split("\t"); row = body[3].split("\t")
        hdr = [h.strip() for h in hdr]
        ra = float(row[hdr.index("RAJ2000")]); de = float(row[hdr.index("DEJ2000")])
    except Exception as e:
        return svc(name, False, f"malformed first-row reply {type(e).__name__}"), None
    st2, df = vizier_cone(src, ra, de, 5, cols, service=f"VizieR_gate_cone:{src}")
    ok = st2 == "OK" and df is not None and len(df) >= 1 and str(df.iloc[0][cols[0]]).strip() != ""
    return svc(name, ok, f"first-row control at {ra:.5f},{de:+.5f}: {st2}, rows={None if df is None else len(df)}, "
               f"{'' if df is None or not len(df) else df.iloc[0][cols[0]].strip()} {'' if df is None or not len(df) or typecol is None else df.iloc[0][typecol].strip()}"), (ra, de)


def gate_gaia_alerts():
    st, df = gaia_tap("SELECT TOP 3 source_id, name FROM gaiadr4.science_alerts WHERE name='Gaia19cyj' OR name='Gaia16aye'",
                      service="Gaia_TAP_science_alerts_gate")
    ok = st == "OK" and df is not None and len(df) >= 1
    return svc("Gaia_DR4_science_alerts", ok, f"{st}; rows={None if df is None else len(df)} {None if df is None else df.to_dict('records')}")


def _load_ii366_recheck():
    """Gated ASAS-SN II/366 recheck rows from today (UTC), keyed by source_id; empty if absent or gate failed."""
    fp = os.path.join(V3, "asassn_ii366_recheck.csv")
    if not os.path.exists(fp):
        return {}
    d = pd.read_csv(fp)
    if "gate_ok" not in d.columns:
        return {}
    today = now_utc()[:10]
    d = d[(d.gate_ok == True) & (d.status == "OK") & d.utc.astype(str).str.startswith(today)]  # noqa: E712
    return {int(r.source_id): {"utc": r.utc, "n_15as": int(r.n_15as), "hits": "" if pd.isna(r.hits) else r.hits} for r in d.itertuples()}


II366_RECHECK = {}


def main():
    II366_RECHECK.update(_load_ii366_recheck())
    surv = survivors()
    ids = ",".join(str(s) for s in surv.source_id)

    g_sim = gate_simbad()
    g_vsx, _ = gate_vizier("VSX_B/vsx/vsx", "B/vsx/vsx", ["Name", "Type"], "Type")
    g_asn, _ = gate_vizier("ASASSN_II/366/catv2021", "II/366/catv2021", ["ASASSN-V", "Type"], "Type")
    g_chen, _ = gate_vizier("Chen2020_J/ApJS/249/18/table3", "J/ApJS/249/18/table3", ["ID", "Per-g", "Per-r"], None)
    g_chen2, _ = gate_vizier("Chen2020_J/ApJS/249/18/table2", "J/ApJS/249/18/table2", ["ID", "Type", "Per"], "Type")
    g_atl, _ = gate_vizier("ATLAS_Heinze2018_J/AJ/156/241/table4", "J/AJ/156/241/table4", ["ATOID", "Class"], "Class")
    g_mar, _ = gate_vizier("Marton2016_J/MNRAS/458/3479/clasi-ii", "J/MNRAS/458/3479/clasi-ii", ["Name", "tau"], None)
    g_mar3, _ = gate_vizier("Marton2016_J/MNRAS/458/3479/clasiii", "J/MNRAS/458/3479/clasiii", ["Name"], None)
    g_al = gate_gaia_alerts()

    # Gaia DR4 science_alerts (single batched query; fail closed)
    al_map = None
    if g_al:
        st, df = gaia_tap(f"SELECT source_id, name FROM gaiadr4.science_alerts WHERE source_id IN ({ids})", service="Gaia_TAP_science_alerts")
        if st == "OK":
            al_map = {int(r.source_id): str(r.name) for r in df.itertuples()}
    # Gaia DR4 positional cross-check for the DR4 position epoch (ref epoch 2017.5 -> J2000 for catalogue matching)
    st, gs = gaia_tap(f"SELECT source_id, ra, dec, pmra, pmdec, ref_epoch FROM gaiadr4.gaia_source WHERE source_id IN ({ids})", service="Gaia_TAP_gaia_source")
    pos2000 = {}
    if st == "OK":
        for r in gs.itertuples():
            dt = 2000.0 - float(r.ref_epoch)
            pmra = 0 if pd.isna(r.pmra) else r.pmra; pmde = 0 if pd.isna(r.pmdec) else r.pmdec
            pos2000[int(r.source_id)] = (r.ra + pmra * dt / 3.6e6 / np.cos(np.radians(r.dec)), r.dec + pmde * dt / 3.6e6, float(r.ref_epoch))

    # Archives (Zenodo/Skydex) from v3_novelty_archives.py (must exist and be OK; else UNVERIFIED)
    arch_status = {}
    arch_hits = pd.DataFrame()
    try:
        ast = pd.read_csv(os.path.join(V3, "archive_scan_status.csv"))
        arch_status = {r.archive: (str(r.status) == "OK" and bool(r.pos_control_ok)) for r in ast.itertuples()}
        arch_hits = pd.concat([pd.read_csv(os.path.join(V3, "zenodo_archive_overlap.csv")),
                               pd.read_csv(os.path.join(V3, "skydex_overlap.csv")),
                               pd.read_csv(os.path.join(V3, "github_overlap.csv"))])
        gh = pd.read_csv(os.path.join(V3, "github_landscape_scan.csv"))
        n_gh_bad = int((~gh.status.astype(str).str.startswith("OK")).sum())
        # GitHub discovery search is inherently non-exhaustive (code search needs auth): hits are positive evidence,
        # absence is never proof. Gate = the scan ran over >10 repos and recovered the Frostbyrne positive control.
        pc_gh = bool(((arch_hits.archive == "github:Frostbyrne/gaia-dr4-fading-stars") & (arch_hits.source_id == 728670102601913728)).any())
        arch_status["github_landscape"] = (len(gh) > 10) and pc_gh
        GH_NOTE[0] = (f"{len(gh)} repos found by unauthenticated repo search; {n_gh_bad} not fully scanned "
                      f"({'; '.join(gh[~gh.status.astype(str).str.startswith('OK')].repo + ' ' + gh[~gh.status.astype(str).str.startswith('OK')].status.astype(str).str[:40])}); "
                      f"pos-ctrl 728670102601913728 in Frostbyrne repo: {pc_gh}. Non-exhaustive: absence is not proof.")
        arch_hits = arch_hits[arch_hits.kind != "coord_string"].copy()
        arch_hits["hit_role"] = [hit_role(f, sid_, k, nl) for f, sid_, k, nl in
                                 zip(arch_hits.file, arch_hits.source_id, arch_hits.kind, arch_hits.get("file_n_lines", pd.Series([None] * len(arch_hits))))]
        arch_hits.to_csv(os.path.join(V3, "archive_hits_with_roles_v3.csv"), index=False)
    except Exception as e:
        print("archive outputs missing/unreadable -> UNVERIFIED", e)
    for a in ARCHIVES:
        svc(f"archive_{a}", arch_status.get(a, False), "from archive_scan_status.csv" if a != "github_landscape" else GH_NOTE[0])

    # Zenodo search API gate
    stz, rz = http("Zenodo_search_gate", "GET", "https://zenodo.org/api/records", params={"q": '"6808071240643214976"', "size": 5})
    try:
        g_zs = stz == "OK" and any(h["id"] == 25029512 for h in rz.json()["hits"]["hits"])
    except Exception:
        g_zs = False
    svc("Zenodo_search_api", g_zs, f"{stz}; control query for Rank 2 must return record 25029512")

    rows = []
    import pickle
    CKPT = os.environ.get("NOVELTY_CKPT", os.path.join(V3, "_survivor_novelty_ckpt.pkl"))  # per-star checkpoint (same UTC day only)
    done = {}
    if os.path.exists(CKPT):
        ck = pickle.load(open(CKPT, "rb"))
        if ck.get("day") == now_utc()[:10]:
            done = ck["rows"]
            print(f"resuming from checkpoint: {len(done)} stars done", flush=True)
    for i_r, r in enumerate(surv.itertuples()):
        sid = int(r.source_id)
        print(f"[star {i_r + 1}/{len(surv)}] {sid}", flush=True)
        if sid in done:
            rows.append(done[sid])
            continue
        ra, dec = pos2000.get(sid, (r.ra, r.dec, None))[:2]
        out = {"source_id": sid, "tier": r.tier, "shortlist_role": r.shortlist_role, "ra_J2000": round(ra, 6), "dec_J2000": round(dec, 6),
               "v2_disposition": r.disposition}
        # --- SIMBAD
        if not g_sim:
            out["simbad_status"] = "UNVERIFIED (gate failed)"
        else:
            st, df = simbad_cone(ra, dec, CONE_AS)
            if st != "OK":
                out["simbad_status"] = f"UNVERIFIED ({st})"
            else:
                out["simbad_n_15as"] = len(df)
                if len(df):
                    df = df.sort_values("sep_as")
                    out["simbad_objects_15as"] = "; ".join(f"{m} [{o}] @{s:.2f}\"" for m, o, s in zip(df.main_id, df.otype, df.sep_as))
                    # identifiers of nearest object (does SIMBAD carry the Gaia DR3 id?)
                    near = df.iloc[0]
                    sti, idf = simbad_tap(f"SELECT i.id FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE b.main_id='{str(near.main_id).replace(chr(39), chr(39)*2)}'")
                    gaia_id_match = sti == "OK" and any(str(x).strip() == f"Gaia DR3 {sid}" for x in idf.id)
                    sto, odf = simbad_tap(f"SELECT o.otype FROM otypes AS o JOIN basic AS b ON o.oidref=b.oid WHERE b.main_id='{str(near.main_id).replace(chr(39), chr(39)*2)}'")
                    sbib, bdf = simbad_tap(f"SELECT b.nbref FROM basic AS b WHERE b.main_id='{str(near.main_id).replace(chr(39), chr(39)*2)}'")
                    out["simbad_nearest"] = f"{near.main_id} [{near.otype}] @{near.sep_as:.2f}\""
                    out["simbad_nearest_has_gaiadr3_id"] = gaia_id_match if sti == "OK" else "UNVERIFIED"
                    out["simbad_nearest_all_otypes"] = ",".join(sorted(set(odf.otype.astype(str)))) if sto == "OK" else "UNVERIFIED"
                    out["simbad_nearest_nbref"] = int(bdf.nbref.iloc[0]) if sbib == "OK" and len(bdf) else None
                    # literature: bibcodes of the nearest object (<=MATCH_AS) whose titles indicate variability work
                    if near.sep_as <= MATCH_AS:
                        mid = str(near.main_id).replace(chr(39), chr(39) * 2)
                        strf, rdf = simbad_tap(f'SELECT r.bibcode, r."year", r.title FROM has_ref AS h JOIN ref AS r ON h.oidbibref=r.oidbib '
                                               f"JOIN basic AS b ON h.oidref=b.oid WHERE b.main_id='{mid}'")
                        if strf != "OK":
                            out["simbad_bib_status"] = f"UNVERIFIED ({strf})"
                        else:
                            out["simbad_bib_status"] = "OK"
                            out["simbad_nearest_bibcodes"] = " | ".join(f"{b}: {str(t)[:80]}" for b, t in zip(rdf.bibcode, rdf.title))[:1500]
                            vb = rdf[rdf.title.astype(str).str.contains(VAR_TITLE_RE, case=False, regex=True)]
                            out["simbad_variability_bibcodes"] = " | ".join(f"{b}: {str(t)[:90]}" for b, t in zip(vb.bibcode, vb.title))[:1200]
                out["simbad_status"] = "OK"
                out["_simbad_df"] = df
            time.sleep(0.3)
        # --- VizieR catalogues
        for key, gate, src, cols, tcol in [
            ("vsx", g_vsx, "B/vsx/vsx", ["Name", "Type"], "Type"),
            ("asassn", g_asn, "II/366/catv2021", ["ASASSN-V", "Type"], "Type"),
            ("chen2020_t3_suspected", g_chen, "J/ApJS/249/18/table3", ["ID", "Per-g", "Per-r"], None),
            ("chen2020", g_chen2, "J/ApJS/249/18/table2", ["ID", "Type", "Per"], "Type"),
            ("atlas_heinze2018", g_atl, "J/AJ/156/241/table4", ["ATOID", "Class"], "Class"),
            ("marton2016_yso", g_mar, "J/MNRAS/458/3479/clasi-ii", ["Name", "tau"], None),
            ("marton2016_clasiii", g_mar3, "J/MNRAS/458/3479/clasiii", ["Name"], None),
        ]:
            if not gate:
                out[f"{key}_status"] = "UNVERIFIED (gate failed)"
                continue
            st, df = vizier_cone(src, ra, dec, CONE_AS, cols)
            if st != "OK":
                out[f"{key}_status"] = f"UNVERIFIED ({st})"
                continue
            out[f"{key}_status"] = "OK"
            if len(df):
                df["_r"] = pd.to_numeric(df["_r"], errors="coerce")
                out[f"{key}_hits"] = "; ".join(f"{str(x[cols[0]]).strip()} [{'' if tcol is None else str(x[tcol]).strip()}] @{x['_r']:.2f}\"" for _, x in df.iterrows())
                out[f"_{key}_df"] = df
        # --- alerts
        out["gaia_dr4_alert"] = "UNVERIFIED" if al_map is None else al_map.get(sid, "")
        # --- archives (role-aware)
        for a in ARCHIVES:
            if not arch_status.get(a, False):
                out[f"{a}_status"] = "UNVERIFIED"
                if a == "github_landscape":  # a partially-unreadable repo leaves hits usable but CLEAR unprovable
                    h = arch_hits[(arch_hits.archive.astype(str).str.startswith("github:")) & (arch_hits.source_id == sid)] if len(arch_hits) else pd.DataFrame()
                    out[f"{a}_roles"] = ",".join(sorted(set(h.archive + "[" + h.hit_role + "]"))) if len(h) else ""
                continue
            if a == "zenodo_extended":  # the 26 further Zenodo records, aggregated
                base = ("zenodo_24912343", "zenodo_25029512", "zenodo_24943347")
                h = arch_hits[(arch_hits.archive.astype(str).str.startswith("zenodo_")) & (~arch_hits.archive.isin(base)) & (arch_hits.source_id == sid)] if len(arch_hits) else pd.DataFrame()
                out[f"{a}_status"] = "OK"
                out[f"{a}_roles"] = ",".join(sorted(set(h.archive + "[" + h.hit_role + "]"))) if len(h) else ""
                out[f"{a}_files"] = "; ".join(sorted(set(h.archive + ":" + h.file.str.split("::").str[-1])))[:600] if len(h) else ""
                continue
            if a == "github_landscape":
                h = arch_hits[(arch_hits.archive.astype(str).str.startswith("github:")) & (arch_hits.source_id == sid)] if len(arch_hits) else pd.DataFrame()
                out[f"{a}_status"] = "OK"
                out[f"{a}_roles"] = ",".join(sorted(set(h.archive + "[" + h.hit_role + "]"))) if len(h) else ""
                out[f"{a}_files"] = "; ".join(sorted(set(h.archive + ":" + h.file.str.split("::").str[-1])))[:600] if len(h) else ""
                continue
            h = arch_hits[(arch_hits.archive == a) & (arch_hits.source_id == sid)] if len(arch_hits) else pd.DataFrame()
            out[f"{a}_status"] = "OK"
            out[f"{a}_roles"] = ",".join(sorted(set(h.hit_role))) if len(h) else ""
            out[f"{a}_files"] = "; ".join(sorted(set(h.file.str.split("::").str[-1])))[:400] if len(h) else ""
        # --- Zenodo search API (informational)
        if g_zs:
            stq, rq = http("Zenodo_search", "GET", "https://zenodo.org/api/records", params={"q": f'"{sid}"', "size": 10})
            try:
                out["zenodo_search"] = "; ".join(f"{x['id']}:{x['metadata'].get('title','')[:60]}" for x in rq.json()["hits"]["hits"]) if stq == "OK" else f"UNVERIFIED ({stq})"
            except Exception as e:
                out["zenodo_search"] = f"UNVERIFIED ({type(e).__name__})"
        else:
            out["zenodo_search"] = "UNVERIFIED (gate failed)"
        rows.append(out)
        done[sid] = out
        pickle.dump({"day": now_utc()[:10], "rows": done}, open(CKPT, "wb"))

    # ----------------------------------------------------------------------------- repair pass
    # A service whose gate passed at the start of this run can still fail on an individual query (HTTP 503, timeout).
    # Re-query those once more here, under the same gate; anything still failing stays UNVERIFIED.
    if al_map is None and g_al:
        for _ in range(3):
            st, df = gaia_tap(f"SELECT source_id, name FROM gaiadr4.science_alerts WHERE source_id IN ({ids})", service="Gaia_TAP_science_alerts_repair")
            if st == "OK":
                al_map = {int(r.source_id): str(r.name) for r in df.itertuples()}
                break
            time.sleep(20)
    role_now = surv.set_index("source_id")["shortlist_role"].to_dict()
    for out in rows:
        out["shortlist_role"] = role_now.get(int(out["source_id"]), out.get("shortlist_role"))  # checkpointed rows: current labels
        if out.get("gaia_dr4_alert") == "UNVERIFIED" and al_map is not None:
            out["gaia_dr4_alert"] = al_map.get(int(out["source_id"]), "")
            out["gaia_dr4_alert_repair_utc"] = now_utc()
        for key, gate, src, cols in (("vsx", g_vsx, "B/vsx/vsx", ["Name", "Type"]), ("asassn", g_asn, "II/366/catv2021", ["ASASSN-V", "Type"]),
                                     ("chen2020_t3_suspected", g_chen, "J/ApJS/249/18/table3", ["ID", "Per-g"]),
                                     ("chen2020", g_chen2, "J/ApJS/249/18/table2", ["ID", "Type"]),
                                     ("atlas_heinze2018", g_atl, "J/AJ/156/241/table4", ["ATOID", "Class"]),
                                     ("marton2016_yso", g_mar, "J/MNRAS/458/3479/clasi-ii", ["Name", "tau"]),
                                     ("marton2016_clasiii", g_mar3, "J/MNRAS/458/3479/clasiii", ["Name"])):
            if not gate or out.get(f"{key}_status") == "OK":
                continue
            st, df = vizier_cone(src, out["ra_J2000"], out["dec_J2000"], CONE_AS, cols)
            if st != "OK":
                continue
            out[f"{key}_status"] = "OK"
            out[f"{key}_repair_utc"] = now_utc()
            if len(df):
                df["_r"] = pd.to_numeric(df["_r"], errors="coerce")
                out[f"{key}_hits"] = "; ".join(f"{str(x[cols[0]]).strip()} [{str(x[cols[-1]]).strip() if len(cols) > 1 else ''}] @{x['_r']:.2f}\"" for _, x in df.iterrows())
                out[f"_{key}_df"] = df
    pickle.dump({"day": now_utc()[:10], "rows": {int(o["source_id"]): o for o in rows}}, open(CKPT, "wb"))  # keep repairs
    print("repair pass done", flush=True)

    # ----------------------------------------------------------------------------- classification
    final = []
    for out in rows:
        sid = out["source_id"]
        reasons, unver, nearby = [], [], []
        vsx_type_same = ""
        vdf = out.pop("_vsx_df", None)
        if out.get("vsx_status") != "OK":
            unver.append("VSX")
        elif vdf is not None:
            for _, x in vdf.iterrows():
                t = str(x["Type"]).strip()
                if vsx_is_var(t):
                    if x["_r"] <= MATCH_AS:
                        reasons.append(f"VSX {str(x['Name']).strip()} ({t or 'no type'})"); vsx_type_same = vsx_type_same or t
                    else:
                        nearby.append(f"VSX {str(x['Name']).strip()} ({t}) @{x['_r']:.1f}\"")
        sdf = out.pop("_simbad_df", None)
        if out.get("simbad_status") != "OK":
            unver.append("SIMBAD")
        elif sdf is not None:
            for _, x in sdf.iterrows():
                if simbad_is_var(x.otype, vsx_type_same):
                    if x.sep_as <= MATCH_AS:
                        reasons.append(f"SIMBAD {x.main_id} [{x.otype}]")
                    else:
                        nearby.append(f"SIMBAD {x.main_id} [{x.otype}] @{x.sep_as:.1f}\"")
        if out.get("simbad_bib_status", "OK") != "OK":
            unver.append("SIMBAD_bibcodes")
        if out.get("simbad_variability_bibcodes"):
            reasons.append(f"SIMBAD literature (variability-titled refs): {out['simbad_variability_bibcodes'][:300]}")
        adf = out.pop("_asassn_df", None)
        if out.get("asassn_status") != "OK" and sid in II366_RECHECK:
            rc = II366_RECHECK[sid]  # gated same-day re-query (scripts/v3_asassn_ii366_recheck.py)
            out["asassn_status"] = f"OK (gated recheck {rc['utc']})"
            if rc["n_15as"] > 0:
                reasons.append(f"ASAS-SN II/366 within 15\" (recheck): {rc['hits']}")
        if not str(out.get("asassn_status")).startswith("OK"):
            unver.append("ASASSN_II366")
        elif adf is not None:
            for _, x in adf.iterrows():
                t = str(x["Type"]).strip()
                if t.upper() not in ("CST",):
                    (reasons if x["_r"] <= MATCH_AS else nearby).append(f"ASAS-SN {str(x['ASASSN-V']).strip()} ({t})" + ("" if x["_r"] <= MATCH_AS else f" @{x['_r']:.1f}\""))
        for k in ("chen2020_t3_suspected", "chen2020", "atlas_heinze2018", "marton2016_yso", "marton2016_clasiii"):
            out.pop(f"_{k}_df", None)
        if out["gaia_dr4_alert"] == "UNVERIFIED":
            unver.append("Gaia_alerts")
        elif out["gaia_dr4_alert"]:
            reasons.append(f"Gaia DR4 alert {out['gaia_dr4_alert']}")
        pub = []
        for a in ARCHIVES:
            roles = str(out.get(f"{a}_roles", ""))
            if any(rr in roles for rr in ("subject", "curated_list")):
                pub.append(f"{a}:{roles}")
            elif out.get(f"{a}_status") != "OK":
                unver.append(a)
        out["variable_type_evidence_le5as"] = " | ".join(reasons)
        out["nearby_variable_5_15as"] = " | ".join(nearby)
        out["published_archive_evidence"] = " | ".join(pub)
        out["unverified_services"] = ",".join(unver)
        info = []
        for k, lab in (("chen2020_t3_suspected_hits", "Chen+2020 table3 (suspected variables)"), ("chen2020_hits", "Chen+2020 table2"), ("atlas_heinze2018_hits", "ATLAS"),
                       ("marton2016_yso_hits", "Marton+2016 ClassI/II YSO cand"), ("marton2016_clasiii_hits", "Marton+2016 ClassIII/evolved cand")):
            if out.get(k):
                info.append(f"{lab}: {out[k]}")
        out["other_catalogue_entries_info"] = " | ".join(info)
        if str(out["shortlist_role"]).startswith("PosCtrl_Recovered"):
            cls = "POS_CONTROL"
        elif reasons:
            cls = "KNOWN_VARIABLE"
        elif pub:
            cls = "PUBLISHED_ZENODO_SKYDEX"
        elif unver or nearby:
            cls = "UNVERIFIED"
        else:
            cls = "UNCLAIMED"
        out["novelty_class"] = cls
        final.append(out)

    res = pd.DataFrame(final)
    lead = ["source_id", "tier", "shortlist_role", "novelty_class", "variable_type_evidence_le5as", "published_archive_evidence",
            "nearby_variable_5_15as", "unverified_services", "other_catalogue_entries_info"]
    res = res[lead + [c for c in res.columns if c not in lead]]
    res.to_csv(os.path.join(V3, "survivor_novelty_v3.csv"), index=False)
    pd.DataFrame(SERVICE_STATUS).to_csv(os.path.join(V3, "novelty_service_gates_v3.csv"), index=False)
    write_log(os.path.join(V3, "novelty_service_status_v3.csv"))
    print(res.groupby(["tier", "novelty_class"]).size())
    print(res[lead[:4]].to_string())


if __name__ == "__main__":
    main()
