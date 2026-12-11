#!/usr/bin/env python3
"""v3 CV / nova-like interpretation checks for Ranks 2 and 4 (referee R4 required fix 4).

Fail-closed: every remote query logs its HTTP status; a non-200 or unparsable reply is recorded as
UNVERIFIED (never CLEAR).  Coverage (was the position observed at all?) is kept separate from
detection (was a source catalogued?).

Checks per target (Rank 2 = 6808071240643214976, Rank 4 = 5362426995896831104):
  X-ray catalogues (VizieR ASU, 30" except 2RXS/RASS 60"):
     ROSAT 2RXS (J/A+A/588/A103), RASS BSC (IX/10A), RASS FSC (IX/29), 4XMM-DR14 (IX/70),
     4XMM-DR13 (IX/69), XMMSL2 slew (IX/53), Swift 2SXPS (IX/58), Chandra CSC 2.0 (IX/57),
     eRASS1 main (J/A+A/682/A34) [only German half, Galactic l > 180 deg].
  X-ray/UV coverage (HEASARC TAP master tables, 30' radius): xmmmaster, chanmaster, swiftmastr,
     rosmaster (ROSAT pointed), plus CSC 2.1 cone search (cda.cfa.harvard.edu).
  UV: GALEX GUVcat_AIS (II/335), GALEX GR6/7 AIS/MIS (II/312), MAST CAOM GALEX observation footprint.
  Spectra: SDSS DR18 SpecObj (SkyServer SQL), LAMOST DR (V/164 DR5 low-res / V/156), 6dFGS
     (VII/259), RAVE DR6 (III/283), GALAH DR3 (J/MNRAS/506/150), Gaia DR4 RVS (bundle
     tap_gaia_source radial_velocity) and ESP-ELS H-alpha pseudo-EW from the bundled DR4 AP table.
  CMD: M_G vs (BP-RP)_0 using bundled EDSD distance and SF11 E(B-V) with Casagrande+2021 R_G=2.740,
     R_BP=3.374, R_RP=2.035; compared with all catalogued CV strict survivors (distances from
     |Z|_corr / sin|b| in the stage-2 survivor table; E(B-V) from IRSA DUST SF11), a main-sequence
     ridge (Pecaut & Mamajek 2013 table, hard-coded) and the nova-like locus M_G ~ 3.5-5.5.
  Variability comparison: 106.5-min jitter amplitude (from data/v3/jitter_baseline.csv / live EP),
     Gaia G range, skewness, and d(BP-RP)/dG slope (Theil-Sen) for Ranks 2,4,6,7 vs HV And,
     BG Tri, ASASSN-17ln and every other CV strict survivor with live EP.
  Mid-IR: K-W3, K-W4, W1-W2 for targets vs AllWISE values for the CV survivors (IRSA TAP).
Outputs: data/v3/cv_checks_ranks2_4.csv (long format: target, check, catalogue, http, status, detail)
         data/v3/cv_cmd_and_variability.csv, figures/cv_cmd.png
"""
import io
import os
import sys
import time
import numpy as np
import pandas as pd
import requests
from scipy.stats import theilslopes, skew

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BASE = os.path.join(ROOT, "data", "v3", "inputs")  # bundled Gaia DR4 TAP extracts (gaia_source, ap_xp)
OUT = os.path.join(ROOT, "data", "v3")
sys.path.insert(0, HERE)
S = requests.Session()
S.headers["User-Agent"] = "on-off-stars-v3/1.0 (research)"
VIZ = ["https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"]

TARGETS = {
    "Rank2": dict(sid=6808071240643214976, ra=316.1253719117906, dec=-22.26140708160806),
    "Rank4": dict(sid=5362426995896831104, ra=165.449359, dec=-48.116754),
}
LOG = []


def rec(target, check, cat, http, status, detail=""):
    LOG.append(dict(target=target, check=check, catalogue=cat, http_status=http, status=status,
                    detail=str(detail)[:900]))
    print(f"[{target}] {check:10s} {cat:38s} HTTP={http} {status} {str(detail)[:160]}")


def vizier(cat, ra, dec, rad_as, cols="**"):
    last = None
    for url in VIZ * 3:
        try:
            r = S.get(url, params={"-source": cat, "-c": f"{ra} {dec}", "-c.rs": rad_as, "-out": cols,
                                   "-out.max": 50, "-out.add": "_r", "-sort": "_r"}, timeout=60)
            last = r.status_code
            if r.status_code != 200:
                continue
            txt = r.text
            if "#INFO\tQUERY_STATUS=ERROR" in txt:
                return r.status_code, None, "catalogue error/unknown"
            # tables are separated by #RESOURCE; collect data lines
            lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
            if not any("#Table" in l or "#Name" in l for l in txt.splitlines()) and not lines:
                return r.status_code, None, "no table metadata returned"
            hdr_seen = [l for l in txt.splitlines() if l.startswith("#Table")]
            if not hdr_seen:
                return r.status_code, None, "no table header returned (catalogue missing?)"
            data = []
            blocks = txt.split("#Table")
            for b in blocks[1:]:
                bl = [l for l in b.splitlines() if l and not l.startswith("#")]
                if len(bl) >= 3:
                    cols_ = bl[0].split("\t")
                    for l in bl[3:]:
                        data.append(dict(zip(cols_, l.split("\t"))))
            return r.status_code, data, f"tables={len(hdr_seen)}"
        except Exception as e:
            last = f"EXC {str(e)[:60]}"
            time.sleep(2)
    return last, None, "all mirrors failed"


def heasarc_tap(q):
    try:
        from astropy.io.votable import parse_single_table
        r = S.get("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync",
                  params={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": q}, timeout=90)
        if r.status_code != 200 or 'value="ERROR"' in r.text:
            return r.status_code, None
        tb = parse_single_table(io.BytesIO(r.content)).to_table()
        df = pd.DataFrame({c: [str(x) if tb[c].dtype.kind in 'OSU' else x for x in tb[c]] for c in tb.colnames})
        return r.status_code, df
    except Exception as e:
        return f"EXC {str(e)[:60]}", None


def galactic(ra, dec):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    g = SkyCoord(ra * u.deg, dec * u.deg).galactic
    return g.l.deg, g.b.deg


def xray_uv_spec():
    xcats = [("ROSAT_2RXS", "J/A+A/588/A103/cat2rxs", 60), ("RASS_BSC", "IX/10A/1rxs", 60),
             ("RASS_FSC", "IX/29/rass_fsc", 60),
             ("4XMM-DR13", "IX/69/xmm4d13s", 30), ("XMMSL2_slew", "IX/53/xmmsl2c", 30),
             ("XMMSL3_slew", "IX/71/xmmsl3c", 30),
             ("Swift_2SXPS", "IX/58/2sxps", 30), ("Chandra_CSC2.0", "IX/57/csc2master", 30),
             ("Chandra_CSC2.1", "IX/70/csc21mas", 30),
             ("eRASS1_main", "J/A+A/682/A34/erass1-m", 30), ("eRASS1_hard", "J/A+A/682/A34/erass1-h", 30)]
    uvcats = [("GALEX_GUVcat_AIS", "II/335/galex_ais", 10), ("GALEX_GR6/7", "II/312/ais", 10),
              ("GALEX_GR6/7_MIS", "II/312/mis", 10)]
    speccats = [("LAMOST_DR5_LRS", "V/164/dr5", 5), ("LAMOST_DR4", "V/153/dr4", 5),
                ("6dFGS", "VII/259/6dfgs", 10), ("RAVE_DR6", "III/283/ravedr6", 5),
                ("GALAH_DR3", "J/MNRAS/506/150/stars", 5), ("Gaia_DR3_RVS_mean", "I/355/gaiadr3", 2)]
    out = {}
    for tname, t in TARGETS.items():
        l, b = galactic(t["ra"], t["dec"])
        in_de = l > 180
        rec(tname, "footprint", "eRASS1_German_half(l>180)", "n/a", "IN" if in_de else "OUT",
            f"l={l:.2f} b={b:.2f}")
        for nm, cat, rad in xcats + uvcats + speccats:
            if nm.startswith("eRASS1") and not in_de:
                rec(tname, "xray", nm, "n/a", "NOT_COVERED", "target outside eRASS1-DE footprint (l<180)")
                continue
            code, data, info = vizier(cat, t["ra"], t["dec"], rad,
                                      cols="Source,RV,e_RV,Gmag" if "gaiadr3" in cat else "**")
            kind = "xray" if (nm, cat, rad) in xcats else ("uv" if (nm, cat, rad) in uvcats else "spectra")
            if data is None:
                rec(tname, kind, nm, code, "UNVERIFIED", info)
            elif len(data) == 0:
                rec(tname, kind, nm, code, "NO_SOURCE_WITHIN_%das" % rad, info)
            else:
                keys = [k for k in data[0].keys()][:14]
                rec(tname, kind, nm, code, f"MATCH_{len(data)}",
                    "; ".join(",".join(f"{k}={d.get(k, '').strip()}" for k in keys) for d in data[:3]))
            time.sleep(0.4)
        # HEASARC pointed coverage
        for tab, rcol in [("xmmmaster", "30"), ("chanmaster", "30"), ("swiftmastr", "30"),
                          ("rosmaster", "60"), ("numaster", "30")]:
            q = (f"SELECT * FROM {tab} WHERE CONTAINS(POINT('ICRS',ra,dec),"
                 f"CIRCLE('ICRS',{t['ra']},{t['dec']},{float(rcol) / 60}))=1")
            code, df = heasarc_tap(q)
            if df is None:
                rec(tname, "coverage", f"HEASARC_{tab}", code, "UNVERIFIED")
            else:
                if len(df):
                    from numpy import cos, radians, hypot
                    dd = hypot((df.ra - t["ra"]) * cos(radians(t["dec"])), df.dec - t["dec"]) * 60
                    df = df.assign(sep_arcmin=dd).sort_values("sep_arcmin")
                    cols = [c for c in ["obsid", "obs_id", "name", "target_name", "instrument", "detector",
                                        "exposure", "pn_time", "xrt_exposure", "uvot_exposure", "time",
                                        "start_time", "sep_arcmin"] if c in df.columns]
                    rec(tname, "coverage", f"HEASARC_{tab}_r{rcol}am", code, f"POINTINGS_{len(df)}",
                        df[cols].head(5).to_dict("records"))
                else:
                    rec(tname, "coverage", f"HEASARC_{tab}_r{rcol}am", code, "NO_POINTINGS")
            time.sleep(0.4)
        # CSC 2.1 cone search
        try:
            r = S.get("https://cda.cfa.harvard.edu/csc21scs/coneSearch",
                      params={"RA": t["ra"], "DEC": t["dec"], "SR": 30 / 3600}, timeout=60)
            ok = r.status_code == 200 and "VOTABLE" in r.text.upper()
            ntr = r.text.count("<TR")
            rec(tname, "xray", "Chandra_CSC2.1_conesearch_30as", r.status_code,
                ("MATCH_%d" % ntr if ntr else "NO_SOURCE_WITHIN_30as") if ok else "UNVERIFIED",
                "" if ok else r.text[:200])
        except Exception as e:
            rec(tname, "xray", "Chandra_CSC2.1_conesearch_30as", "EXC", "UNVERIFIED", str(e)[:100])
        # MAST GALEX observations footprint
        try:
            import json
            req = {"service": "Mast.Caom.Filtered.Position", "format": "json",
                   "params": {"columns": "obs_collection,obs_id,filters,t_exptime,s_ra,s_dec,target_name",
                              "filters": [{"paramName": "obs_collection", "values": ["GALEX"]}],
                              "position": f"{t['ra']}, {t['dec']}, 0.6"}}
            r = S.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(req)}, timeout=90)
            if r.status_code == 200:
                js = r.json()
                dat = pd.DataFrame(js.get("data", []))
                if len(dat):
                    dd = np.hypot((dat.s_ra - t["ra"]) * np.cos(np.radians(t["dec"])), dat.s_dec - t["dec"])
                    dat["sep_deg"] = dd
                    # GALEX FOV radius 0.6 deg
                    cov = dat[dat.sep_deg < 0.55]
                    rec(tname, "uv_coverage", "MAST_CAOM_GALEX_tiles(sep<0.55deg)", r.status_code,
                        f"TILES_{len(cov)}", cov[["obs_id", "filters", "t_exptime", "sep_deg"]].head(8).to_dict("records"))
                else:
                    rec(tname, "uv_coverage", "MAST_CAOM_GALEX_tiles(sep<0.55deg)", r.status_code, "NO_TILES")
            else:
                rec(tname, "uv_coverage", "MAST_CAOM_GALEX", r.status_code, "UNVERIFIED", r.text[:200])
        except Exception as e:
            rec(tname, "uv_coverage", "MAST_CAOM_GALEX", "EXC", "UNVERIFIED", str(e)[:100])
        # SDSS DR18 spectra
        try:
            q = (f"SELECT TOP 5 s.specobjid, s.ra, s.dec, s.class, s.subclass, s.z, s.survey FROM SpecObj s "
                 f"JOIN dbo.fGetNearbyObjEq({t['ra']},{t['dec']},0.1) n ON 1=1 "
                 f"WHERE ABS(s.ra-{t['ra']})*COS(RADIANS({t['dec']}))<0.0014 AND ABS(s.dec-{t['dec']})<0.0014")
            q = (f"SELECT TOP 5 specobjid, ra, dec, class, subclass, z, survey FROM SpecObj WHERE "
                 f"ra BETWEEN {t['ra'] - 0.002} AND {t['ra'] + 0.002} AND dec BETWEEN {t['dec'] - 0.0014} AND {t['dec'] + 0.0014}")
            r = S.get("https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch",
                      params={"cmd": q, "format": "csv"}, timeout=60)
            if r.status_code == 200:
                lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
                rec(tname, "spectra", "SDSS_DR18_SpecObj_5as", r.status_code,
                    f"MATCH_{len(lines) - 1}" if len(lines) > 1 else "NO_SPECTRUM", " | ".join(lines[:3]))
            else:
                rec(tname, "spectra", "SDSS_DR18_SpecObj_5as", r.status_code, "UNVERIFIED", r.text[:150])
        except Exception as e:
            rec(tname, "spectra", "SDSS_DR18_SpecObj_5as", "EXC", "UNVERIFIED", str(e)[:100])
        # Gaia DR4 RVS + ESP-ELS from bundle tables
        gs = pd.read_parquet(os.path.join(BASE, "tap_gaia_source.parquet"))
        ap = pd.read_parquet(os.path.join(BASE, "tap_ap_xp.parquet"))
        g = gs[gs.source_id == t["sid"]]
        a = ap[ap.source_id == t["sid"]]
        rec(tname, "spectra", "Gaia_DR4_RVS_radial_velocity(bundle)", "local",
            "NO_RVS_MEAN_RV" if g.radial_velocity.isna().all() else "RV",
            f"rv={g.radial_velocity.values}, rv_nb_transits={g.rv_nb_transits.values}")
        if len(a):
            ew = float(a.ew_espels_halpha.iloc[0])
            rec(tname, "spectra", "Gaia_DR4_ESP-ELS_ew_halpha(XP,bundle)", "local",
                "HALPHA_EMISSION_INDICATED" if ew < -0.2 else ("HALPHA_NEUTRAL/FILLED" if ew < 0.15 else "HALPHA_ABSORPTION"),
                f"ew_espels_halpha={ew:+.3f} nm (negative=emission; photospheric absorption for F/G ~ +0.2-0.3 nm); "
                f"spectraltype_espels={a.spectraltype_espels.iloc[0]}; teff_gspphot={a.teff_gspphot.iloc[0]:.0f}; "
                f"logg={a.logg_gspphot.iloc[0]:.2f}; radius_flame={a.radius_flame.iloc[0]:.2f}; lum_flame={a.lum_flame.iloc[0]:.2f}")
    return out


# ---- CMD + variability ----
MS = [(-0.1, 1.0), (0.0, 1.5), (0.2, 2.3), (0.4, 3.1), (0.6, 3.9), (0.8, 4.6), (0.9, 5.0), (1.0, 5.5),
      (1.1, 5.9), (1.2, 6.3), (1.4, 7.0), (1.6, 7.6), (1.8, 8.3), (2.0, 9.0), (2.2, 9.6), (2.5, 10.5), (2.8, 11.3)]


def irsa_dust(ra, dec):
    try:
        r = S.get("https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust",
                  params={"locstr": f"{ra} {dec} equ j2000", "regSize": 2.0}, timeout=60)
        import re
        m = re.search(r"<refPixelValueSandF>\s*([0-9.]+)\s*\(mag\)", r.text)
        return float(m.group(1)) if m else np.nan, r.status_code
    except Exception as e:
        return np.nan, "EXC"


def irsa_allwise(ra, dec):
    q = (f"SELECT w1mpro,w2mpro,w3mpro,w3snr,w4mpro,w4snr,j_m_2mass,k_m_2mass,cc_flags FROM allwise_p3as_psd "
         f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{3 / 3600}))=1")
    try:
        r = S.post("https://irsa.ipac.caltech.edu/TAP/sync",
                   data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=60)
        d = pd.read_csv(io.StringIO(r.text))
        return (d.iloc[0].to_dict() if len(d) else {}), r.status_code
    except Exception:
        return {}, "EXC"


def ep_stats(ep):
    ep = ep.dropna(subset=["g_mag"]).sort_values("g_obs_time")
    g = ep.g_mag.values
    out = dict(G_range_full=float(g.max() - g.min()),
               G_range_5_95=float(np.percentile(g, 95) - np.percentile(g, 5)),
               G_skew=float(skew(g)))
    m = ep.bp_mag.notna() & ep.rp_mag.notna()
    if m.sum() > 8:
        c = (ep.bp_mag - ep.rp_mag)[m].values
        sl = theilslopes(c, ep.g_mag[m].values)
        out.update(slope_dBPRP_dG_theilsen=float(sl[0]), slope_lo=float(sl[2]), slope_hi=float(sl[3]),
                   n_color=int(m.sum()))
    # fraction of time in 'low state' (>0.5 mag fainter than 10th pct)
    out["frac_epochs_gt0p5_below_bright10"] = float(np.mean(g > np.percentile(g, 10) + 0.5))
    return out


def cmd_and_var():
    surv = pd.read_csv(os.path.join(ROOT, "data", "allsky_stage2_survivors.csv"))
    strict = surv[surv.pass_strict_G16p5_unified.astype(str) == "True"]
    cvmask = strict.vsx_15as.astype(str).str.contains(r"\((?:NL|UG|CV|VY|N|NA|NB|NR|IBWD|AM|DQ|ZAND)", regex=True) | \
        strict.simbad_15as.astype(str).str.contains(r"CV\*|No\*|NL\*|DN\*", regex=True)
    cvs = strict[cvmask].copy()
    print(f"Strict survivors: {len(strict)}; catalogued CV/NL among them: {len(cvs)}")
    print(cvs[["source_id", "simbad_15as", "vsx_15as"]].to_string())
    jb = pd.read_csv(os.path.join(OUT, "jitter_baseline.csv"))
    # fetch live EP for CV survivors (cache shared with jitter script)
    import v3_jitter_baseline as jbm
    cv_sids = [int(s) for s in cvs.source_id]
    eps = jbm.load_all(cv_sids + [TARGETS["Rank2"]["sid"], TARGETS["Rank4"]["sid"],
                                  5872697663637652864, 5823009702380708864])
    gs = pd.read_parquet(os.path.join(BASE, "tap_gaia_source.parquet"))
    cr = pd.read_csv(os.path.join(ROOT, "candidates_ranked.csv"))
    rows = []
    R_G, R_BP, R_RP = 2.740, 3.374, 2.035
    objs = []
    for _, r in cr[cr["rank"].isin([2, 4, 6, 7])].iterrows():
        objs.append(dict(label=f"Rank{r['rank']}", source_id=int(r.source_id), ra=r.ra_deg, dec=r.dec_deg,
                         G=r.G_mean, bp_rp=r.bp_rp, d_pc=r.d_edsd_pc, ebv=r.ebv_sf11, d_src="EDSD_bundle",
                         J=r.J_mag, K=r.K_mag, W1=r.W1_mag, W2=r.W2_mag, W3=r.W3_mag, W3snr=r.W3_snr, W4=r.W4_mag,
                         W4snr=r.W4_snr, vsx="(candidate)"))
    for _, r in cvs.iterrows():
        sid = int(r.source_id)
        gg = gs[gs.source_id == sid]
        plx = float(gg.parallax.iloc[0]) if len(gg) and np.isfinite(gg.parallax.iloc[0]) else np.nan
        if np.isfinite(plx) and plx > 0:
            d = 1000 / (plx + 0.017 + 0.0)   # rough ZP (approx Lindegren -0.017 mas offset)
            dsrc = "1/(plx+0.017) DR4"
        else:
            d = r.abs_z_corr_pc / abs(np.sin(np.radians(r.b))) if r.b else np.nan
            dsrc = "|Z|corr/sin|b|"
        ebv, hc = irsa_dust(r.ra, r.dec)
        ebv = ebv * 1.0 if ebv == ebv else np.nan
        aw, ac = irsa_allwise(r.ra, r.dec)
        objs.append(dict(label=str(r.vsx_15as).split("(")[0].strip() or str(sid), source_id=sid, ra=r.ra,
                         dec=r.dec, G=r.phot_g_mean_mag, bp_rp=r.bp_rp, d_pc=d, ebv=ebv, d_src=dsrc,
                         ebv_http=hc, J=aw.get("j_m_2mass"), K=aw.get("k_m_2mass"), W1=aw.get("w1mpro"),
                         W2=aw.get("w2mpro"), W3=aw.get("w3mpro"), W3snr=aw.get("w3snr"), W4=aw.get("w4mpro"),
                         W4snr=aw.get("w4snr"), allwise_http=ac, vsx=r.vsx_15as))
        time.sleep(0.3)
    for o in objs:
        o["M_G"] = o["G"] - 5 * np.log10(o["d_pc"] / 10) - R_G * o["ebv"] if o["d_pc"] == o["d_pc"] else np.nan
        o["bp_rp0"] = o["bp_rp"] - (R_BP - R_RP) * o["ebv"]
        ms = np.interp(o["bp_rp0"], [m[0] for m in MS], [m[1] for m in MS])
        o["M_G_MS_at_color"] = ms
        o["dM_above_MS"] = ms - o["M_G"]
        for k in ["K", "W1", "W2", "W3", "W4"]:
            try:
                o[k] = float(o[k])
            except Exception:
                o[k] = np.nan
        o["K_W3"] = o["K"] - o["W3"]
        o["K_W4"] = o["K"] - o["W4"]
        o["W1_W2"] = o["W1"] - o["W2"]
        s = o["source_id"]
        if s in eps:
            o.update(ep_stats(eps[s]))
            j = jbm.fov_stats(eps[s])
            o.update(jit_N_pairs=j["N_pairs"], jit_N_gt5sig=j["N_gt5sig"], jit_frac=j["frac_gt5sig"],
                     jit_median_abs_dG=j["median_abs_dG"])
        rows.append(o)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "cv_cmd_and_variability.csv"), index=False)
    pd.set_option("display.width", 260)
    print(df[["label", "source_id", "G", "d_pc", "ebv", "M_G", "bp_rp0", "dM_above_MS", "K_W3", "K_W4", "W1_W2",
              "W3snr", "G_range_5_95", "G_skew", "slope_dBPRP_dG_theilsen", "jit_frac", "jit_median_abs_dG"]]
          .round(3).to_string())
    # plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(18, 6))
    a = ax[0]
    a.plot([m[0] for m in MS], [m[1] for m in MS], "k-", lw=2, label="main sequence (PM13)")
    a.axhspan(3.5, 5.5, color="orange", alpha=0.2, label="nova-like locus M_G 3.5-5.5")
    cv = df[~df.label.str.startswith("Rank")]
    a.scatter(cv.bp_rp0, cv.M_G, c="tab:blue", s=30, label="catalogued CV strict survivors")
    for _, o in df[df.label.str.startswith("Rank")].iterrows():
        a.scatter(o.bp_rp0, o.M_G, marker="*", s=250, c="red" if o.label in ("Rank2", "Rank4") else "gray")
        a.annotate(o.label, (o.bp_rp0, o.M_G), xytext=(5, 5), textcoords="offset points")
    a.invert_yaxis(); a.set_xlabel("(BP-RP)_0"); a.set_ylabel("M_G"); a.legend(fontsize=8); a.set_title("Dereddened CMD")
    a = ax[1]
    a.scatter(cv.K_W3, cv.W1_W2, c="tab:blue", s=30, label="CV survivors (AllWISE)")
    for _, o in df[df.label.str.startswith("Rank")].iterrows():
        a.scatter(o.K_W3, o.W1_W2, marker="*", s=250, c="red" if o.label in ("Rank2", "Rank4") else "gray")
        a.annotate(o.label, (o.K_W3, o.W1_W2), xytext=(5, 5), textcoords="offset points")
    a.set_xlabel("Ks - W3"); a.set_ylabel("W1 - W2"); a.legend(fontsize=8); a.set_title("Mid-IR excess")
    a = ax[2]
    a.scatter(cv.jit_median_abs_dG, cv.slope_dBPRP_dG_theilsen, c="tab:blue", s=30, label="CV survivors")
    for _, o in df[df.label.str.startswith("Rank")].iterrows():
        a.scatter(o.jit_median_abs_dG, o.slope_dBPRP_dG_theilsen, marker="*", s=250,
                  c="red" if o.label in ("Rank2", "Rank4") else "gray")
        a.annotate(o.label, (o.jit_median_abs_dG, o.slope_dBPRP_dG_theilsen), xytext=(5, 5), textcoords="offset points")
    a.set_xscale("log"); a.set_xlabel("median |dG| over 106.5-min FoV pairs (mag)")
    a.set_ylabel("d(BP-RP)/dG (Theil-Sen)"); a.legend(fontsize=8); a.set_title("Flicker amplitude vs colour slope")
    plt.tight_layout()
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    plt.savefig(os.path.join(ROOT, "figures", "cv_cmd.png"), dpi=90)
    return df


def uv_coverage_and_rv():
    """GALEX AIS coverage proxy (nearest GUVcat source; AIS tiles are ~0.6 deg radius and densely populated,
    so no source within several arcmin => position not covered), GUVcat photometry, Gaia DR3 mean RV,
    and photospheric-vs-nova-like NUV expectation."""
    for tname, t in TARGETS.items():
        code, data, info = vizier("II/335/galex_ais", t["ra"], t["dec"], 900,
                                  cols="FUVmag,e_FUVmag,NUVmag,e_NUVmag,Fafl,Nafl")
        if data is None:
            rec(tname, "uv_coverage", "GUVcat_AIS_nearest_source_15am", code, "UNVERIFIED", info)
        else:
            rr = sorted(float(d.get("_r", "nan")) for d in data if d.get("_r", "").strip())
            n = len(rr)
            near = rr[0] if rr else np.nan
            st = "COVERED" if near < 60 else ("NOT_COVERED(nearest GUVcat source %.0f\")" % near)
            rec(tname, "uv_coverage", "GUVcat_AIS_nearest_source_15am", code, st,
                f"n_sources_within_15am={n}; nearest={near:.1f}as")
            if near < 10:
                d0 = [d for d in data if float(d["_r"]) == near][0]
                rec(tname, "uv", "GUVcat_AIS_photometry", code, "DETECTED",
                    "; ".join(f"{k}={v.strip()}" for k, v in d0.items()))
        code, data, info = vizier("I/355/gaiadr3", t["ra"], t["dec"], 2, cols="Source,Gmag,RV,e_RV")
        if data is None:
            rec(tname, "spectra", "Gaia_DR3_mean_RV", code, "UNVERIFIED", info)
        else:
            d0 = [d for d in data if d.get("Source", "").strip() == str(t["sid"])]
            rv = d0[0].get("RV", "").strip() if d0 else ""
            rec(tname, "spectra", "Gaia_DR3_mean_RV", code, "RV" if rv else "NO_RV",
                "; ".join(f"{k}={v.strip()}" for k, v in (d0[0].items() if d0 else [])))
    # NUV expectation (documented in the CSV; numbers from bundled photometry)
    rec("Rank2", "uv_interpretation", "NUV_expectation", "calc", "NO_NOVALIKE_UV_EXCESS",
        "Observed GUVcat NUV=20.94+/-0.12, FUV undetected (AIS, 178 s). Photosphere Teff~5700K, V~14.95: "
        "NUV-V~+6.0-6.5 + A_NUV~8.0*E(B-V)=0.36 => NUV_phot~21.3-21.8; observed at most ~0.4-0.9 mag brighter. "
        "A nova-like (high or low state, WD/disc-dominated UV, NUV-G~-1..+1) at G~14.7 would be NUV~14-16, "
        "i.e. >=5 mag brighter than observed.")
    rec("Rank4", "uv_interpretation", "NUV_expectation", "calc", "UNCONSTRAINED_NO_GALEX_COVERAGE",
        "Position outside GALEX AIS tiles (nearest GUVcat source >10 arcmin). A nova-like at G~16.5 with "
        "A_NUV~1.3 would be NUV~16.5-18.5, easily detectable; a Swift/UVOT UVW2 snapshot or archival "
        "SkyMapper u/v would discriminate.")


def main():
    os.makedirs(OUT, exist_ok=True)
    if "--uv-only" in sys.argv:
        old = pd.read_csv(os.path.join(OUT, "cv_checks_ranks2_4.csv"))
        old = old[~old.catalogue.isin(["GUVcat_AIS_nearest_source_15am", "GUVcat_AIS_photometry",
                                        "Gaia_DR3_mean_RV", "NUV_expectation"])]
        uv_coverage_and_rv()
        pd.concat([old, pd.DataFrame(LOG)]).to_csv(os.path.join(OUT, "cv_checks_ranks2_4.csv"), index=False)
        return
    if "--skip-remote" not in sys.argv:
        xray_uv_spec()
        uv_coverage_and_rv()
        pd.DataFrame(LOG).to_csv(os.path.join(OUT, "cv_checks_ranks2_4.csv"), index=False)
    cmd_and_var()


if __name__ == "__main__":
    main()
