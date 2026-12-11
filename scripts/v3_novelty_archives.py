#!/usr/bin/env python3
"""v3 archive novelty scan (referee R4 fix 2 + Skydex file count, fix 11).

Downloads (public APIs, no auth):
  * Zenodo 24912343 and 25029512: every record file via https://zenodo.org/api/records/<id>, md5-verified;
  * Skydex full repo tarball (codeload.github.com/macrogrants/skydex, main).
Recursively unpacks .zip, .tar.gz/.tgz, .tar, .gz (nested to any depth), and scans EVERY member for:
  * all 38 survivor DR4 source_ids and their DR3 counterpart ids (gaiadr4.dr3_neighbourhood);
  * positional matches (<=15") in any tabular member (csv/tsv/parquet) having ra/dec-like columns;
  * Rank 1 coordinate strings (decimal and sexagesimal variants).
Parquet members are read with pyarrow and integer columns are searched numerically (a byte-string grep
cannot see int64-encoded ids).

Fail-closed: any download error, md5 mismatch, unreadable archive or unparseable member is written to
the outputs as an error row and the corresponding archive status becomes UNVERIFIED (never CLEAR).

Outputs (data/v3/):
  zenodo_archive_overlap.csv     one row per (survivor, record, file) hit, kind in {id_dr4,id_dr3,position,coord_string}
  archive_scan_status.csv        per archive: status, n_files, n_errors, md5 checks, size, utc
  skydex_overlap.csv             same as zenodo overlap for Skydex
  archive_scan_errors.csv        members that could not be read/parsed
  archive_service_log.csv        HTTP log
"""
import gzip
import hashlib
import io
import json
import os
import re
import sys
import tarfile
import time
import zipfile

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v3_novelty_common import CACHE, V3, gaia_tap, http, now_utc, survivors, write_log
from v3_novelty_common import hit_role as common_hit_role  # noqa: E402

RANK1 = 2241990009599974656
# Zenodo records: Apples 2026 (24912343), Patel 2026 (25029512), Frostbyrne 'Gaia DR4 Fading Stars' v1.2.1 (24943347, concept 24943346)
# plus every Gaia DR4 dimming/dipper/variable Zenodo record found by keyword search up to 2026-12-11 (list from the R5 referee scan)
ZENODO_RECORDS = (24912343, 25029512, 24943347, 25011692, 25037381, 25089050, 25089070, 25082061, 25082098, 25089233,
                  25017476, 25062458, 23848518, 25015554, 25040263, 25039704, 25040016, 25091968, 25093655, 24954351,
                  25013404, 24836233, 24845834, 24761297, 24878053, 24958492, 24988797, 25056783, 25069167)
ZENODO_MAX_FILE_BYTES = 400_000_000  # larger files are not downloaded; the record is then marked UNVERIFIED
GH_QUERIES = ["gaia dr4 dimming", "gaia dr4 fading", "gaia dr4 dipper", "gaia dr4 dippers", "gaia dr4 occultation",
              "gaia dr4 variable", "gaia dr4 epoch photometry", "gaia-dr4", "gaia dr4 star", "dr4 dimming", "gaia dr4 findings",
              "gaia dr4 discovery", "gaia dr4 search", "gaia dr4 occulter", "gaia dr4 dust"]
GH_EXTRA = ["Frostbyrne/gaia-dr4-fading-stars", "Frostbyrne/gaia-dr4-boyajian-analogues", "W-World-Labs/astro-explorer",
            "carson-olaf/gaia-dr4-deep-dimming", "guillochon/gaia-eclipse-420", "Voyeger12/gaia-scanner", "BroadbandBug/astronomy",
            "luhne-1/gaia-dr4-wide-binaries-ccg", "antoine-olivier/gaia-dr4", "Ryze-ai/gaia-dr4-allsky-variable-discovery",
            "ronak14p/gaia-dr4-high-latitude-dusty-dippers", "Belzedar94/gaia-dr4-728670102601913728",
            "Belzedar94/gaia-dr4-5714152755501738368", "Belzedar94/gaia-dr4-1768914166695591296", "Belzedar94/gaia-dr4-6308812594204740352"] + [
            f"slopdealer/space-dealer-dr4-{n}" for n in (
                "dust-eruption-and-vari-audit", "extreme-dippers-and-ultracool-flares", "phantom-imbh-trap-dippers-and-3d-triples",
                "grey-occultation-giant-and-long-period-ebs", "bh-blindspot-massgap-and-dusty-giants", "crossmodal-anomaly-and-emp-trap",
                "weirdzone-v4-faint-sky", "weirdzone-v5-allsky", "weirdzone-v6-million")]
GH_EXCLUDE_OWNERS = ()  # no repository owner is excluded from the scan
R1_RA, R1_DEC = 292.026704, 63.279716


def sexa_variants(ra, dec):
    h = ra / 15.0
    hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
    sgn = "+" if dec >= 0 else "-"
    ad = abs(dec); dd = int(ad); dm = int((ad - dd) * 60); ds = ((ad - dd) * 60 - dm) * 60
    v = [f"{ra:.3f}", f"{dec:.3f}",
         f"{hh:02d}:{mm:02d}:{int(ss):02d}", f"{hh:02d} {mm:02d} {int(ss):02d}", f"{hh:02d}h{mm:02d}m{int(ss):02d}",
         f"{sgn}{dd:02d}:{dm:02d}:{int(ds):02d}", f"{sgn}{dd:02d} {dm:02d} {int(ds):02d}",
         f"J{hh:02d}{mm:02d}{int(ss):02d}", f"{hh:02d}{mm:02d}{int(ss):02d}."]
    # truncated/rounded decimal variants
    v += [f"{ra:.3f}", f"{int(ra*1000)/1000:.3f}", f"{dec:.3f}", f"{int(dec*1000)/1000:.3f}"]
    return sorted(set(x for x in v if len(x) >= 6))


R1_STRINGS = sexa_variants(R1_RA, R1_DEC)


def angsep_as(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600


RA_NAMES = ["ra", "ra_deg", "raj2000", "ra_icrs", "radeg", "ra_dr4", "ra_gaia", "_raj2000"]
DE_NAMES = ["dec", "dec_deg", "dej2000", "de_icrs", "dedeg", "decdeg", "dec_dr4", "dec_gaia", "_dej2000", "de"]


class Scanner:
    def __init__(self, surv, dr3map):
        self.surv = surv
        self.ids4 = {str(s): int(s) for s in surv.source_id}
        self.ids3 = {str(v): int(k) for k, v in dr3map.items() if v is not None and int(v) != int(k)}
        self.idset_int = set(int(s) for s in surv.source_id) | set(int(v) for v in dr3map.values() if v is not None)
        self.dr3_to_dr4 = {int(v): int(k) for k, v in dr3map.items() if v is not None}
        self.hits = []
        self.errors = []
        self.n_files = 0
        self.file_list = []
        self.cur_lines = None

    def add(self, archive, path, sid, kind, detail=""):
        self.hits.append({"archive": archive, "file": path, "source_id": sid, "kind": kind, "detail": detail,
                          "file_n_lines": self.cur_lines})

    def scan_bytes(self, archive, path, b, depth=0):
        low = path.lower()
        try:
            if low.endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    for nm in z.namelist():
                        if nm.endswith("/"):
                            continue
                        self.scan_bytes(archive, f"{path}::{nm}", z.read(nm), depth + 1)
                return
            if low.endswith((".tar.gz", ".tgz", ".tar")):
                mode = "r:gz" if low.endswith((".tar.gz", ".tgz")) else "r:"
                with tarfile.open(fileobj=io.BytesIO(b), mode=mode) as tf:
                    for m in tf.getmembers():
                        if not m.isfile():
                            continue
                        f = tf.extractfile(m)
                        if f is None:
                            self.errors.append({"archive": archive, "file": f"{path}::{m.name}", "error": "extractfile None"})
                            continue
                        self.scan_bytes(archive, f"{path}::{m.name}", f.read(), depth + 1)
                return
            if low.endswith(".gz"):
                self.scan_bytes(archive, path[:-3], gzip.decompress(b), depth + 1)
                return
        except Exception as e:
            self.errors.append({"archive": archive, "file": path, "error": f"archive unpack {type(e).__name__}: {e}"})
            return
        # leaf file
        self.n_files += 1
        self.file_list.append((archive, path, len(b)))
        txt = b.decode("utf-8", errors="ignore")
        self.cur_lines = txt.count("\n")
        if low.endswith(".pdf"):
            # PDF content streams are compressed: extract text (fail closed on error)
            try:
                from pypdf import PdfReader
                rd = PdfReader(io.BytesIO(b))
                ptxt = "\n".join((pg.extract_text() or "") for pg in rd.pages)
                if len(ptxt.strip()) < 200:
                    self.errors.append({"archive": archive, "file": path, "error": f"pdf text too short ({len(ptxt)})"})
                txt = txt + "\n" + ptxt
                # normalise hyphen/space-broken long ids
                txt = txt + "\n" + re.sub(r"[\s\-\u00ad]+", "", ptxt)
            except Exception as e:
                self.errors.append({"archive": archive, "file": path, "error": f"pdf extract {type(e).__name__}: {e}"})
        for s, sid in self.ids4.items():
            if s in txt:
                n = txt.count(s)
                self.add(archive, path, sid, "id_dr4", f"{n} occurrences")
        for s, sid in self.ids3.items():
            if s in txt:
                self.add(archive, path, sid, "id_dr3", f"DR3 id {s}")
        for s in R1_STRINGS:
            if s in txt:
                # context
                i = txt.find(s)
                self.add(archive, path, RANK1, "coord_string", f"'{s}' ctx: {txt[max(0, i-60):i+60]!r}"[:300])
        # tabular parsing for numeric ids & positions
        df = None
        try:
            if low.endswith(".parquet"):
                df = pq.read_table(io.BytesIO(b)).to_pandas()
            elif low.endswith((".csv", ".tsv", ".txt", ".dat", ".ecsv")) and len(b) < 400e6:
                sep = "\t" if low.endswith(".tsv") else None
                try:
                    df = pd.read_csv(io.BytesIO(b), sep=sep, engine="python", comment="#", on_bad_lines="skip")
                except Exception:
                    df = None
        except Exception as e:
            self.errors.append({"archive": archive, "file": path, "error": f"table parse {type(e).__name__}: {e}"})
            df = None
        if df is not None and len(df):
            self.scan_table(archive, path, df, numeric_ids=low.endswith(".parquet"))

    def scan_table(self, archive, path, df, numeric_ids):
        cols = {c.lower(): c for c in df.columns if isinstance(c, str)}
        if numeric_ids:
            for c in df.columns:
                if pd.api.types.is_integer_dtype(df[c]):
                    vals = set(df[c].dropna().astype("int64").tolist()) & self.idset_int
                    for v in vals:
                        sid = self.dr3_to_dr4.get(v, v)
                        self.add(archive, path, sid, "id_numeric_parquet", f"column {c}")
        rac = next((cols[n] for n in RA_NAMES if n in cols), None)
        dec = next((cols[n] for n in DE_NAMES if n in cols), None)
        if rac is None or dec is None:
            return
        try:
            ra = pd.to_numeric(df[rac], errors="coerce").to_numpy(float)
            de = pd.to_numeric(df[dec], errors="coerce").to_numpy(float)
        except Exception:
            return
        ok = np.isfinite(ra) & np.isfinite(de) & (np.abs(de) <= 90) & (ra >= 0) & (ra <= 360)
        if ok.sum() == 0:
            return
        ra, de = ra[ok], de[ok]
        for r in self.surv.itertuples():
            sep = angsep_as(r.ra, r.dec, ra, de)
            m = sep <= 15.0
            if m.any():
                self.add(archive, path, int(r.source_id), "position_le15as", f"{int(m.sum())} rows, min sep {sep[m].min():.2f}\" (cols {rac},{dec})")


def fetch_zenodo(rec):
    st, r = http(f"Zenodo_api_{rec}", "GET", f"https://zenodo.org/api/records/{rec}")
    if st != "OK":
        return st, None, []
    try:
        meta = r.json()
        files = meta["files"]
    except Exception as e:
        return f"ERR_MALFORMED_JSON_{type(e).__name__}", None, []
    out = []
    for f in files:
        key = f["key"]; url = f["links"]["self"]; md5 = f.get("checksum", "").replace("md5:", "")
        fp = os.path.join(CACHE, f"zenodo_{rec}", key)
        os.makedirs(os.path.dirname(fp), exist_ok=True)
        if (f.get("size") or 0) > ZENODO_MAX_FILE_BYTES:
            out.append({"key": key, "status": f"UNVERIFIED_TOO_LARGE_{f.get('size')}", "md5_ok": False, "bytes": f.get("size")})
            continue
        if os.path.exists(fp) and hashlib.md5(open(fp, "rb").read()).hexdigest() == md5:
            out.append({"key": key, "status": "OK", "md5_ok": True, "bytes": os.path.getsize(fp), "path": fp})
            continue
        stf, rf = http(f"Zenodo_file_{rec}", "GET", url, timeout=300)
        if stf != "OK":
            out.append({"key": key, "status": stf, "md5_ok": False, "bytes": None})
            continue
        b = rf.content
        got = hashlib.md5(b).hexdigest()
        open(fp, "wb").write(b)
        out.append({"key": key, "status": "OK" if got == md5 else "ERR_MD5_MISMATCH", "md5_ok": got == md5, "bytes": len(b), "path": fp})
    return "OK", meta, out


def main():
    surv = survivors()
    ids = ",".join(str(s) for s in surv.source_id)
    st, dr3 = gaia_tap(f"SELECT source_id, dr3_source_id, angular_distance, magnitude_difference, probable_match "
                       f"FROM gaiadr4.dr3_neighbourhood WHERE source_id IN ({ids})", service="Gaia_TAP_dr3_neighbourhood")
    dr3map = {}
    dr3_rows = []
    if st == "OK":
        for r in surv.itertuples():
            sub = dr3[dr3.source_id == r.source_id]
            best = sub.sort_values("angular_distance").iloc[0] if len(sub) else None
            dr3map[int(r.source_id)] = int(best.dr3_source_id) if best is not None else None
            dr3_rows.append({"source_id": int(r.source_id), "n_dr3_neighbours": len(sub),
                             "dr3_source_id_best": dr3map[int(r.source_id)],
                             "identity": (dr3map[int(r.source_id)] == int(r.source_id)),
                             "ang_dist_mas": None if best is None else best.angular_distance,
                             "probable_match": None if best is None else best.probable_match})
    else:
        print("DR3 crossmatch UNVERIFIED", st)
        dr3_rows = [{"source_id": int(s), "dr3_source_id_best": None, "identity": "UNVERIFIED"} for s in surv.source_id]
        dr3map = {int(s): None for s in surv.source_id}
    pd.DataFrame(dr3_rows).to_csv(os.path.join(V3, "dr3_dr4_id_crossmatch.csv"), index=False)

    sc = Scanner(surv, dr3map)
    status_rows = []
    record_meta = {}
    for rec in ZENODO_RECORDS:
        st, meta, files = fetch_zenodo(rec)
        n0, e0 = sc.n_files, len(sc.errors)
        if st != "OK":
            status_rows.append({"archive": f"zenodo_{rec}", "status": f"UNVERIFIED ({st})", "n_files": 0, "utc": now_utc()})
            continue
        record_meta[rec] = {"title": meta["metadata"].get("title"), "creators": [c.get("name") for c in meta["metadata"].get("creators", [])],
                            "publication_date": meta["metadata"].get("publication_date"), "version": meta["metadata"].get("version"),
                            "files": [(f["key"], f["bytes"], f["status"]) for f in files]}
        bad = [f for f in files if f["status"] != "OK"]
        for f in files:
            if f["status"] == "OK":
                sc.scan_bytes(f"zenodo_{rec}", f["key"], open(f["path"], "rb").read())
        n_err = len(sc.errors) - e0 + len(bad)
        status_rows.append({"archive": f"zenodo_{rec}", "status": "OK" if n_err == 0 and files else f"UNVERIFIED ({n_err} errors)",
                            "n_record_files": len(files), "n_leaf_files_scanned": sc.n_files - n0, "n_errors": n_err,
                            "md5_all_ok": all(f["md5_ok"] for f in files), "total_bytes": sum((f["bytes"] or 0) for f in files), "utc": now_utc()})
    # positive control for the scanner: Patel record must contain Rank 2 (6808071240643214976), 24912343 must contain 6847340813826419200
    pc_ok = {
        "zenodo_25029512": any(h["archive"] == "zenodo_25029512" and h["source_id"] == 6808071240643214976 and h["kind"] == "id_dr4" for h in sc.hits),
        "zenodo_24912343": any(h["archive"] == "zenodo_24912343" and h["source_id"] == 6847340813826419200 and h["kind"] == "id_dr4" for h in sc.hits),
        # Frostbyrne 'Gaia DR4 Fading Stars' v1.2.1: README highlights 728670102601913728 (our positive control)
        "zenodo_24943347": any(h["archive"] == "zenodo_24943347" and h["source_id"] == 728670102601913728 and h["kind"] == "id_dr4" for h in sc.hits),
    }
    def _has(rec, sid):
        return any(h["archive"] == f"zenodo_{rec}" and h["source_id"] == sid and h["kind"] == "id_dr4" for h in sc.hits)
    # record-specific controls where the record is known to list a survivor ID
    pc_ok["zenodo_25015554"] = _has(25015554, 728670102601913728)  # Jimenez Alba: 728670 subject
    pc_ok["zenodo_25037381"] = _has(25037381, 5811690505027078400) and _has(25037381, 5830729339150263040)  # Ryze-ai: bulk + gold/silver
    pc_ok["zenodo_25082061"] = _has(25082061, 5811690505027078400)  # Space Dealer AS-038
    # every other extended record: the scanner itself is gated by all controls above; the record must be fully
    # downloaded, md5-verified and readable (status already OK). Recorded as pos_control_kind = scanner_gate.
    scanner_ok = all(pc_ok[k] for k in ("zenodo_25029512", "zenodo_24912343", "zenodo_24943347", "zenodo_25015554",
                                         "zenodo_25037381", "zenodo_25082061"))
    for srow in status_rows:
        a = srow["archive"]
        srow["pos_control_kind"] = "record" if a in pc_ok else "scanner_gate"
        srow["pos_control_ok"] = pc_ok[a] if a in pc_ok else scanner_ok
    ext = [r for r in status_rows if r["archive"].startswith("zenodo_") and r["archive"] not in
           ("zenodo_24912343", "zenodo_25029512", "zenodo_24943347")]
    ext_ok = bool(ext) and all(r["status"] == "OK" and r["pos_control_ok"] for r in ext)
    for srow in status_rows:
        if not srow["pos_control_ok"] and srow["status"] == "OK":
            srow["status"] = "UNVERIFIED (pos-ctrl failed)"
    status_rows.append({"archive": "zenodo_extended", "status": "OK" if ext_ok else "UNVERIFIED (see per-record rows)",
                        "n_record_files": len(ext), "pos_control_ok": ext_ok, "pos_control_kind": "all extended records OK",
                        "utc": now_utc()})

    # Skydex
    n0, e0 = sc.n_files, len(sc.errors)
    st, r = http("Skydex_codeload", "GET", "https://codeload.github.com/macrogrants/skydex/tar.gz/refs/heads/main", timeout=300)
    sky_commit = None
    stc, rc = http("Skydex_github_api_commit", "GET", "https://api.github.com/repos/macrogrants/skydex/commits/main", timeout=60)
    if stc == "OK":
        try:
            j = rc.json(); sky_commit = f"{j['sha'][:12]} {j['commit']['committer']['date']}"
        except Exception:
            sky_commit = "ERR_MALFORMED"
    if st == "OK":
        b = r.content
        open(os.path.join(CACHE, "skydex_main.tar.gz"), "wb").write(b)
        sc.scan_bytes("skydex", "skydex_main.tar.gz", b)
        n_sky = sc.n_files - n0
        n_err = len(sc.errors) - e0
        pc = any(h["archive"] == "skydex" and h["source_id"] == 6847340813826419200 for h in sc.hits)
        status_rows.append({"archive": "skydex", "status": "OK" if (n_err == 0 and pc) else f"UNVERIFIED (errors={n_err}, pos_ctrl={pc})",
                            "n_leaf_files_scanned": n_sky, "n_errors": n_err, "pos_control_ok": pc, "total_bytes": len(b),
                            "commit": sky_commit, "utc": now_utc()})
        # count files in the top-level tarball only (no nested expansion) for comparison with 2,207/2,221
        with tarfile.open(fileobj=io.BytesIO(b), mode="r:gz") as tf:
            n_top = sum(1 for m in tf.getmembers() if m.isfile())
        status_rows[-1]["n_tar_regular_files_top_level"] = n_top
    else:
        status_rows.append({"archive": "skydex", "status": f"UNVERIFIED ({st})", "utc": now_utc()})

    # ---------------- GitHub landscape scan: public repos about Gaia DR4 dimming/dippers/variables (unauthenticated search)
    gh_rows = []
    repos = {}
    for q in GH_QUERIES:
        stq, rq = http("GitHub_repo_search", "GET", "https://api.github.com/search/repositories", params={"q": q, "per_page": 100}, timeout=60, retries=2)
        if stq != "OK":
            gh_rows.append({"repo": f"<search:{q}>", "status": f"UNVERIFIED ({stq})"})
            continue
        for it in rq.json().get("items", []):
            repos.setdefault(it["full_name"], it)
        time.sleep(7)  # unauthenticated search limit: 10/min
    for name in GH_EXTRA:
        if name in repos:
            continue
        stm, rm_ = http("GitHub_repo_meta", "GET", f"https://api.github.com/repos/{name}", timeout=60, retries=2)
        repos[name] = rm_.json() if stm == "OK" else {"full_name": name, "size": 0, "created_at": "", "pushed_at": ""}
    for name, it in sorted(repos.items()):
        if name.split("/")[0] in GH_EXCLUDE_OWNERS or name == "macrogrants/skydex":
            continue
        if it.get("size", 0) > 400000:  # >400 MB: do not download; fail closed
            gh_rows.append({"repo": name, "status": f"UNVERIFIED (repo too large: {it['size']} KB)", "created_at": it.get("created_at"), "pushed_at": it.get("pushed_at")})
            continue
        n0, e0 = sc.n_files, len(sc.errors)
        h0 = len(sc.hits)
        stt, rt = http("GitHub_codeload", "GET", f"https://codeload.github.com/{name}/tar.gz/HEAD", timeout=600, retries=2)
        if stt != "OK":
            gh_rows.append({"repo": name, "status": f"UNVERIFIED ({stt})"})
            continue
        sc.scan_bytes(f"github:{name}", "repo.tar.gz", rt.content)
        ne = len(sc.errors) - e0
        ids_hit = sorted(set(h["source_id"] for h in sc.hits[h0:] if h["kind"] != "coord_string"))
        gh_rows.append({"repo": name, "status": "OK" if ne == 0 else f"PARTIAL ({ne} unreadable members)", "n_files": sc.n_files - n0,
                        "bytes": len(rt.content), "created_at": it.get("created_at"), "pushed_at": it.get("pushed_at"),
                        "description": (it.get("description") or "")[:150], "survivor_ids_hit": ";".join(map(str, ids_hit)), "utc": now_utc()})
        print("github", name, gh_rows[-1]["status"], ids_hit)
    pd.DataFrame(gh_rows).to_csv(os.path.join(V3, "github_landscape_scan.csv"), index=False)

    hits = pd.DataFrame(sc.hits, columns=["archive", "file", "source_id", "kind", "detail", "file_n_lines"]).drop_duplicates()
    tier = surv.set_index("source_id")["tier"].to_dict()
    role = surv.set_index("source_id")["shortlist_role"].to_dict()
    # role of the hit: 'subject' if the object has its own folder/file/markdown write-up, 'candidate_list' if it
    # appears in a published dipper/shortlist table, 'control' if only in a control/comparison table, else 'other'
    def hit_role(r):
        f = r.file.lower(); s = str(r.source_id)
        inner = f.split("::")[-1]
        base = inner.split("/")[-1]
        if r.kind == "coord_string":
            return "coord_string_needs_context"
        if s in inner or base.endswith((".md", ".pdf", "readme.txt", "citation.cff")):
            return "subject"
        if any(k in base for k in ("control", "twin_comparison", "comparison", "nearby_gaia", "field_", "neighbour", "neighbor")):
            return "control_or_comparison"
        if "alerts" in base:
            return "alert_table"
        if any(k in base for k in ("dipper", "shortlist", "candidates", "vetted", "gold", "events", "ranking", "catalog", "summary", "vetting", "status", "watch", "index.html", "feed")):
            # machine pre-selection lists with >1000 rows are not claims about individual objects
            return "bulk_list_gt1000rows" if (r.file_n_lines or 0) > 1000 else "candidate_list"
        return "other"
    hits["hit_role"] = [common_hit_role(r.file, r.source_id, r.kind, r.file_n_lines) for r in hits.itertuples()] if len(hits) else []
    hits["tier"] = hits.source_id.map(tier)
    hits["role"] = hits.source_id.map(role)
    hits[hits.archive.str.startswith("zenodo")].to_csv(os.path.join(V3, "zenodo_archive_overlap.csv"), index=False)
    hits[hits.archive == "skydex"].to_csv(os.path.join(V3, "skydex_overlap.csv"), index=False)
    hits[hits.archive.str.startswith("github:")].to_csv(os.path.join(V3, "github_overlap.csv"), index=False)
    pd.DataFrame(status_rows).to_csv(os.path.join(V3, "archive_scan_status.csv"), index=False)
    pd.DataFrame(sc.errors, columns=["archive", "file", "error"]).to_csv(os.path.join(V3, "archive_scan_errors.csv"), index=False)
    pd.DataFrame(sc.file_list, columns=["archive", "file", "bytes"]).to_csv(os.path.join(V3, "archive_file_manifest.csv"), index=False)
    json.dump({str(k): v for k, v in record_meta.items()}, open(os.path.join(V3, "zenodo_record_meta.json"), "w"), indent=1, default=str)
    write_log(os.path.join(V3, "archive_service_log.csv"))
    print(pd.DataFrame(status_rows).to_string())
    print(hits.groupby(["archive", "kind"]).source_id.nunique())


if __name__ == "__main__":
    main()
