#!/usr/bin/env python3
"""Shared fail-closed HTTP helpers for the v3 novelty revision (referee R4 fixes 1-3).

Design rules (enforced in code, not prose):
  * every request is logged (service, url, HTTP code, bytes, outcome) to a service-status log;
  * any exception / timeout / non-200 / malformed or truncated reply returns status != "OK";
  * callers must map status != "OK" to UNVERIFIED -- there are no default-True / default-CLEAR paths;
  * each service is gated by a positive control that must return the expected known object.
"""
import csv
import io
import os
import time
from datetime import datetime, timezone

import pandas as pd
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
V3 = os.path.join(DATA, "v3")
# Scratch/cache space for downloads. Defaults to _work/ inside the bundle; set ONOFF_WORK to reuse another cache.
WORK = os.environ.get("ONOFF_WORK", os.path.join(ROOT, "_work"))
CACHE = os.path.join(WORK, "cache")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(FIGS, exist_ok=True)
os.makedirs(V3, exist_ok=True)
os.makedirs(CACHE, exist_ok=True)

UA = "on-off-stars-2026/v3-novelty (research; contact via GitHub)"
SESS = requests.Session()
SESS.headers["User-Agent"] = UA

LOG_ROWS = []


def now_utc():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log(service, url, code, nbytes, outcome, note=""):
    LOG_ROWS.append({"utc": now_utc(), "service": service, "url": str(url)[:300], "http_code": code,
                     "bytes": nbytes, "outcome": outcome, "note": str(note)[:300]})


def write_log(path):
    keys = ["utc", "service", "url", "http_code", "bytes", "outcome", "note"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in LOG_ROWS:
            w.writerow(r)


def http(service, method, url, retries=2, timeout=(10, 40), ok_codes=(200,), **kw):
    """Return (status, response_or_None). status is 'OK' or 'ERR_<reason>'."""
    last = "ERR_UNKNOWN"
    for att in range(retries):
        try:
            t0 = time.time()
            import signal

            def _wall(signum, frame):
                raise TimeoutError("wall-clock limit 75 s")
            old = signal.signal(signal.SIGALRM, _wall)
            signal.alarm(75)  # hard wall clock: a trickling server can defeat the socket read timeout
            try:
                r = SESS.request(method, url, timeout=timeout, **kw)
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, old)
            print(f"  [http] {service} {r.status_code} {time.time() - t0:.1f}s", flush=True)
            log(service, r.url, r.status_code, len(r.content), "OK" if r.status_code in ok_codes else "HTTP_ERR")
            if r.status_code in ok_codes:
                return "OK", r
            last = f"ERR_HTTP_{r.status_code}"
            if r.status_code in (400, 401, 403, 404):
                break
        except Exception as e:  # timeouts, DNS, TLS ... -> fail closed
            log(service, url, "", 0, "EXC", type(e).__name__ + ": " + str(e)[:150])
            last = f"ERR_{type(e).__name__}"
        time.sleep(1.5 * (att + 1))
    return last, None


# ---------------------------------------------------------------- SIMBAD (CfA mirror TAP)
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def simbad_tap(query, service="SIMBAD_CfA_TAP"):
    st, r = http(service, "POST", SIMBAD_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query})
    if st != "OK":
        return st, None
    txt = r.text
    first = txt.split("\n", 1)[0]
    if "," not in first and len(txt.strip().splitlines()) < 1:
        return "ERR_MALFORMED", None
    try:
        df = pd.read_csv(io.StringIO(txt))
    except Exception as e:
        return f"ERR_PARSE_{type(e).__name__}", None
    return "OK", df


def simbad_cone(ra, dec, rad_as):
    q = (f"SELECT b.main_id, b.otype, b.ra, b.dec, "
         f"DISTANCE(POINT('ICRS',b.ra,b.dec),POINT('ICRS',{ra:.7f},{dec:.7f}))*3600.0 AS sep_as "
         f"FROM basic AS b WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{rad_as/3600.0:.7f}))=1")
    st, df = simbad_tap(q)
    if st == "OK" and not {"main_id", "otype", "sep_as"}.issubset(df.columns):
        return "ERR_MALFORMED_COLUMNS", None
    return st, df


# ---------------------------------------------------------------- VizieR (CfA mirror asu-tsv)
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def vizier_cone(src, ra, dec, rad_as, cols, service=None, maxrows=50):
    """Strictly parsed VizieR cone. Requires the TSV header row listing exactly the requested
    columns (plus _r), then units + dashes rows; anything else => ERR_MALFORMED.
    Returns (status, DataFrame)."""
    service = service or f"VizieR:{src}"
    params = {"-source": src, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": f"{rad_as}", "-out.max": str(maxrows),
              "-out": ",".join(cols), "-out.add": "_r", "-sort": "_r"}
    st, r = http(service, "GET", VIZ, params=params, timeout=(10, 40))
    if st != "OK":
        return st, None
    txt = r.text
    if "QUERY_STATUS=ERROR" in txt or "STDB_ERR" in txt or "Postgres" in txt:
        return "ERR_VIZIER_QUERY_STATUS", None
    if "#RESOURCE=" not in txt and "#Table" not in txt:
        return "ERR_NO_RESOURCE", None
    lines = txt.splitlines()
    body = [ln for ln in lines if ln and not ln.startswith("#")]
    # header row: contains requested columns
    hdr_idx = None
    for i, ln in enumerate(body):
        fields = [f.strip() for f in ln.split("\t")]
        if all(c in fields for c in cols):
            hdr_idx = i
            break
    if hdr_idx is None:
        # VizieR returns column metadata but no header when 0 rows; require the #Column lines as proof of a valid reply
        colmeta = [ln for ln in lines if ln.startswith("#Column")]
        got = [ln.split("\t")[1] for ln in colmeta if len(ln.split("\t")) > 1]
        if all(c in got for c in cols):
            return "OK", pd.DataFrame(columns=["_r"] + list(cols))
        return "ERR_MALFORMED_NO_HEADER", None
    hdr = [f.strip() for f in body[hdr_idx].split("\t")]
    rest = body[hdr_idx + 1:]
    dash_idx = None
    for j, ln in enumerate(rest[:3]):  # units row then dashes row
        s = ln.replace("\t", "").strip()
        if s and set(s) <= set("-"):
            dash_idx = j
            break
    if dash_idx is None:
        return "ERR_MALFORMED_NO_DASHES", None
    data = rest[dash_idx + 1:]
    rows = [d.split("\t") for d in data if d.strip()]
    rows = [rw + [""] * (len(hdr) - len(rw)) for rw in rows]
    df = pd.DataFrame([rw[:len(hdr)] for rw in rows], columns=hdr)
    return "OK", df


# ---------------------------------------------------------------- Gaia TAP
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def gaia_tap(sql, service="Gaia_TAP", timeout=180):
    st, r = http(service, "POST", GAIA_TAP, timeout=timeout,
                 data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql})
    if st != "OK":
        return st, None
    if "<VOTABLE" in r.text[:500] or "ERROR" in r.text[:200]:
        return "ERR_TAP_ERROR_DOC", None
    try:
        return "OK", pd.read_csv(io.StringIO(r.text))
    except Exception as e:
        return f"ERR_PARSE_{type(e).__name__}", None


def survivors():
    d = pd.read_csv(os.path.join(DATA, "allsky_stage2_survivors.csv"))
    d["source_id"] = d["source_id"].astype("int64")
    # v1/v2 role labels superseded in v3 (Rank 1 is Frostbyrne's star; Rank 3 is exploratory)
    d["shortlist_role"] = d["shortlist_role"].replace({"R1_Primary_Discovery": "R1_PriorArt_Frostbyrne_FollowUp",
                                                       "R3_Primary_Discovery": "R3_Exploratory",
                                                       "R4_Primary_Discovery": "R4_Lead_New_Candidate"})
    d["tier"] = d.apply(lambda r: "strict" if r.pass_strict_G16p5_unified else
                        ("relaxed" if r.pass_unified_with_admitted_G16p6_RCB else "rank7_excluded"), axis=1)
    return d


def hit_role(file, source_id, kind, n_lines):
    """Role of an archive/repository hit (shared by v3_novelty_archives.py and v3_novelty_failclosed.py).
    subject        : object has its own folder/file, or is named in a README/markdown/PDF/CITATION write-up
    curated_list   : row of a short curated list (<=100 lines) or a gold/silver/discovery list  -> counts as a published claim
    listed_table   : row of a 100-1000 line candidate/enriched table (informational; NOT a claim)
    bulk_list      : row of a >1000-line machine pre-selection list (informational; NOT a claim)
    control        : control/comparison/neighbour/pair table (NOT a claim)
    alert_table, other, coord_string_needs_context
    """
    f = str(file).lower(); s = str(source_id)
    inner = f.split("::")[-1]
    base = inner.split("/")[-1]
    n = 0 if n_lines is None or n_lines != n_lines else int(n_lines)
    if kind == "coord_string":
        return "coord_string_needs_context"
    if s in inner or base.endswith((".md", ".pdf", "readme.txt", "citation.cff", ".tex", ".html")):
        return "subject"
    if any(k in base for k in ("control", "twin_comparison", "comparison", "nearby_gaia", "field_", "neighbour", "neighbor", "paires", "pair", "binar")):
        return "control_or_comparison"
    if "alerts" in base:
        return "alert_table"
    if any(k in base for k in ("gold", "silver", "discover")) and n <= 1000:
        return "curated_list"
    if any(k in base for k in ("dipper", "shortlist", "candidates", "vetted", "events", "ranking", "catalog", "summary", "vetting",
                                 "status", "watch", "feed", "enriched", "verified", "uncatalog", "crossmatch", "clean")) or base.endswith((".csv", ".txt", ".json", ".parquet")):
        if n <= 100:
            return "curated_list"
        return "listed_table" if n <= 1000 else "bulk_list"
    return "other"
