#!/usr/bin/env python3
"""Parallel HTTP-Range binary-search reader for source_id-sorted Gaia DR4 Parquet tables on ESA CDN."""
import os
import struct
import threading
import time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import pyarrow.parquet as pq
import requests

CDN_EP = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry"
CDN_VAR_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability"

_tls = threading.local()


def _get_sess():
    s = getattr(_tls, "sess", None)
    if s is None:
        s = requests.Session()
        s.headers["User-Agent"] = "on-off-stars-2026/2.0"
        _tls.sess = s
    return s


class TailFile:
    closed = False

    def __init__(self, sz, b):
        self.sz = sz
        self.b = b
        self.st = sz - len(b)
        self.pos = 0

    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.sz + o)
        return self.pos

    def tell(self):
        return self.pos

    def read(self, n=-1):
        if n < 0:
            n = self.sz - self.pos
        rel = self.pos - self.st
        self.pos += n
        return self.b[rel:rel + n]

    def readable(self):
        return True

    def seekable(self):
        return True


class SparseFile:
    closed = False

    def __init__(self, sz, chunks):
        self.sz = sz
        self.chunks = chunks
        self.pos = 0

    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.sz + o)
        return self.pos

    def tell(self):
        return self.pos

    def read(self, n=-1):
        if n < 0:
            n = self.sz - self.pos
        for st, b in self.chunks:
            if st <= self.pos and self.pos + n <= st + len(b):
                rel = self.pos - st
                self.pos += n
                return b[rel:rel + n]
        raise RuntimeError(f"Missing byte range {self.pos}..{self.pos + n}")

    def readable(self):
        return True

    def seekable(self):
        return True


def fetch_cdn_table(cdn_base, target_sids, cols, return_dict=False, max_workers=8):
    s0 = _get_sess()
    idx_txt = s0.get(f"{cdn_base}/_data_file_sizes.txt", timeout=25).text.splitlines()
    files = [(l.split()[0].lstrip("./"), int(l.split()[1])) for l in idx_txt]
    meta_cache = {}
    cache_lock = threading.Lock()
    file_locks = [threading.Lock() for _ in range(len(files))]

    def get_meta(idx):
        with cache_lock:
            if idx in meta_cache:
                return meta_cache[idx]
        with file_locks[idx]:
            with cache_lock:
                if idx in meta_cache:
                    return meta_cache[idx]
            s = _get_sess()
            rp, sz = files[idx]
            url = f"{cdn_base}/{rp}"
            for att in range(3):
                try:
                    tail_n = min(sz, 131072)
                    tb = s.get(url, headers={"Range": f"bytes={sz - tail_n}-{sz - 1}"}, timeout=25).content
                    flen = struct.unpack("<I", tb[-8:-4])[0]
                    if flen + 8 > tail_n:
                        tail_n = flen + 8
                        tb = s.get(url, headers={"Range": f"bytes={sz - tail_n}-{sz - 1}"}, timeout=25).content
                    m = pq.read_metadata(TailFile(sz, tb))
                    sid_col = next(
                        j for j in range(m.row_group(0).num_columns)
                        if m.row_group(0).column(j).path_in_schema == "source_id"
                    )
                    mn = m.row_group(0).column(sid_col).statistics.min
                    mx = m.row_group(m.num_row_groups - 1).column(sid_col).statistics.max
                    res = (url, sz, tb, m, sid_col, mn, mx)
                    with cache_lock:
                        meta_cache[idx] = res
                    return res
                except Exception:
                    time.sleep(0.6 * (att + 1))
            raise RuntimeError(f"Failed metadata idx={idx} in {cdn_base}")

    def find_one(target):
        lo, hi = 0, len(files) - 1
        found_idx = None
        while lo <= hi:
            mid = (lo + hi) // 2
            url, sz, tb, m, sid_col, mn, mx = get_meta(mid)
            if target < mn:
                hi = mid - 1
            elif target > mx:
                lo = mid + 1
            else:
                found_idx = mid
                break
        if found_idx is None:
            return []
        url, sz, tb, m, sid_col, mn, mx = get_meta(found_idx)
        hits = []
        for rgi in range(m.num_row_groups):
            st_s = m.row_group(rgi).column(sid_col).statistics
            if st_s.min <= target <= st_s.max:
                hits.append((found_idx, rgi, target))
        return hits

    rg_targets = {}
    targets = sorted(set(int(x) for x in target_sids))
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(find_one, targets):
            for fidx, rgi, t in res:
                rg_targets.setdefault((fidx, rgi), set()).add(t)

    def read_rg(item):
        (fidx, rgi), sids_set = item
        s = _get_sess()
        url, sz, tb, m, sid_col, _, _ = get_meta(fidx)
        rg = m.row_group(rgi)
        spans = []
        for j in range(rg.num_columns):
            col = rg.column(j)
            p0 = col.path_in_schema.split(".")[0]
            if p0 in cols:
                off = (
                    col.dictionary_page_offset
                    if (col.dictionary_page_offset and col.dictionary_page_offset < col.data_page_offset)
                    else col.data_page_offset
                )
                spans.append((off, off + col.total_compressed_size))
        spans.sort()
        merged = []
        for st, en in spans:
            if merged and st - merged[-1][1] <= 131072:
                merged[-1] = (merged[-1][0], max(merged[-1][1], en))
            else:
                merged.append((st, en))
        chunks = [(sz - len(tb), tb)]
        for st, en in merged:
            for att in range(3):
                try:
                    rr = s.get(url, headers={"Range": f"bytes={st}-{en - 1}"}, timeout=45).content
                    chunks.append((st, rr))
                    break
                except Exception:
                    time.sleep(0.6 * (att + 1))
        df = pq.ParquetFile(SparseFile(sz, chunks)).read_row_group(rgi, columns=list(cols)).to_pandas()
        return df[df["source_id"].isin(sids_set)]

    out_frames = {}
    dfs = []
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        for sub in ex.map(read_rg, list(rg_targets.items())):
            if not sub.empty:
                dfs.append(sub)
                if return_dict:
                    for sid_v, grp in sub.groupby("source_id"):
                        out_frames[int(sid_v)] = grp.reset_index(drop=True)
    if return_dict:
        return out_frames
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame(columns=list(cols))


def fetch_ep_batch_cdn(target_sids, cols=("source_id", "g_obs_time", "g_mag", "bp_mag", "rp_mag", "phot_ccd_proc_flags")):
    return fetch_cdn_table(CDN_EP, target_sids, cols, return_dict=True)
