#!/usr/bin/env python3
"""v3 hour-scale jitter baseline (referee R4 required fix 8).

For every comparison star (data/comparison_stars_input.csv), Ranks 1-7 and three catalogued
nova-like strict survivors, fetch live Gaia DR4 EPOCH_PHOTOMETRY (with g_flux_over_error) from the
ESA CDN (scripts/gaia_cdn.py), cache it under data/v3/ep_live/, and compute the fraction of
consecutive Gaia transits separated by < 0.085 d (the 106.5-min preceding/following FoV pair) whose
|dG| exceeds 5 sigma.

Error model (stated explicitly):
  sigma_single = 1.0857 / g_flux_over_error   (DR4 per-transit G flux error converted to mag)
  sigma_pair   = sqrt(sigma_i^2 + sigma_j^2)     (primary, identical to referee R4)
  Sensitivity: the same with a 3 mmag per-transit floor added in quadrature (sigma_floor).
Transits with null g_mag or rejected (g_flux_over_error <= 0) are dropped. No other filtering.

Outputs: data/v3/jitter_baseline.csv
"""
import os
import sys
import pickle
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
OUT = os.path.join(ROOT, "data", "v3")
CACHE = os.path.join(OUT, "ep_live")
os.makedirs(CACHE, exist_ok=True)

RANKS = {1: 2241990009599974656, 2: 6808071240643214976, 3: 5233906662288464000,
         4: 5362426995896831104, 5: 5830729339150263040, 6: 5872697663637652864,
         7: 5823009702380708864}
CV_REF = {"HV_And": 387544008745199360, "BG_Tri": 305417430816953344,
          "ASASSN-17ln": 6499632802846015104}
COLS = ("source_id", "g_obs_time", "g_flux", "g_flux_error", "g_flux_over_error", "g_mag",
        "bp_obs_time", "bp_mag", "bp_flux_over_error", "rp_obs_time", "rp_mag",
        "rp_flux_over_error", "phot_ccd_proc_flags", "transit_proc_flags")
FLOOR = 0.003


def load_all(sids):
    need = [s for s in sids if not os.path.exists(os.path.join(CACHE, f"{s}.csv"))]
    if need:
        from gaia_cdn import fetch_cdn_table, CDN_EP
        out = fetch_cdn_table(CDN_EP, need, COLS, return_dict=True)
        for s in need:
            df = out.get(s)
            if df is None or len(df) == 0:
                print("FAIL-CLOSED: no live EP for", s)
                continue
            df.to_csv(os.path.join(CACHE, f"{s}.csv"), index=False)
    res = {}
    for s in sids:
        fp = os.path.join(CACHE, f"{s}.csv")
        if os.path.exists(fp):
            res[s] = pd.read_csv(fp)
    return res


def fov_stats(ep):
    ep = ep.dropna(subset=["g_mag", "g_flux_over_error"])
    ep = ep[ep.g_flux_over_error > 0].sort_values("g_obs_time").reset_index(drop=True)
    sig = 1.0857 / ep.g_flux_over_error
    dt = ep.g_obs_time.diff()
    dg = ep.g_mag.diff().abs()
    m = dt < 0.085
    e = np.hypot(sig, sig.shift(1))
    ef = np.sqrt(e ** 2 + 2 * FLOOR ** 2)
    z = (dg / e)[m]
    zf = (dg / ef)[m]
    n = int(m.sum())
    return dict(n_transits=len(ep), N_pairs=n, N_gt5sig=int((z > 5).sum()),
                frac_gt5sig=(z > 5).sum() / n if n else np.nan,
                N_gt5sig_floor3mmag=int((zf > 5).sum()),
                frac_gt5sig_floor3mmag=(zf > 5).sum() / n if n else np.nan,
                median_abs_dG=float(dg[m].median()) if n else np.nan,
                median_z=float(z.median()) if n else np.nan,
                median_sigma_single=float(sig.median()),
                G_median=float(ep.g_mag.median()),
                pair_dt_min_median=float(dt[m].median() * 1440) if n else np.nan)


def main():
    cin = pd.read_csv(os.path.join(ROOT, "data", "comparison_stars_input.csv"))
    comps = [int(x) for x in cin.comp_sid]
    sids = comps + list(RANKS.values()) + list(CV_REF.values())
    ep = load_all(sids)
    rows = []
    for r, s in RANKS.items():
        if s in ep:
            rows.append(dict(group="candidate", label=f"Rank{r}", source_id=s, **fov_stats(ep[s])))
        else:
            rows.append(dict(group="candidate", label=f"Rank{r}", source_id=s, status="UNVERIFIED_no_live_EP"))
    for nm, s in CV_REF.items():
        if s in ep:
            rows.append(dict(group="catalogued_novalike_strict_survivor", label=nm, source_id=s, **fov_stats(ep[s])))
    for _, r in cin.iterrows():
        s = int(r.comp_sid)
        if s in ep:
            rows.append(dict(group="comparison", label=f"Rank{r['rank']}_comp", source_id=s, **fov_stats(ep[s])))
        else:
            rows.append(dict(group="comparison", label=f"Rank{r['rank']}_comp", source_id=s, status="UNVERIFIED_no_live_EP"))
    df = pd.DataFrame(rows)
    c = df[(df.group == "comparison") & df.N_pairs.notna()]
    agg = dict(group="comparison_aggregate", label=f"all_{len(c)}_comparisons", source_id=np.nan,
               N_pairs=c.N_pairs.sum(), N_gt5sig=c.N_gt5sig.sum(),
               frac_gt5sig=c.N_gt5sig.sum() / c.N_pairs.sum(),
               N_gt5sig_floor3mmag=c.N_gt5sig_floor3mmag.sum(),
               frac_gt5sig_floor3mmag=c.N_gt5sig_floor3mmag.sum() / c.N_pairs.sum(),
               median_abs_dG=c.median_abs_dG.median(), median_z=c.median_z.median(),
               median_sigma_single=c.median_sigma_single.median())
    df = pd.concat([df, pd.DataFrame([agg])], ignore_index=True)
    # Binomial tail of each candidate against comparison rate
    from scipy.stats import binom
    p0 = agg["frac_gt5sig"]
    df["binom_p_vs_comp_rate"] = [
        float(binom.sf(k - 1, int(n), p0)) if g != "comparison_aggregate" and n == n and n > 0 else np.nan
        for g, k, n in zip(df.group, df.N_gt5sig.fillna(0), df.N_pairs)]
    df["error_model"] = "sigma=1.0857/g_flux_over_error per transit, pair=quadrature; floor col adds 3 mmag/transit"
    df.to_csv(os.path.join(OUT, "jitter_baseline.csv"), index=False)
    pd.set_option("display.width", 250)
    print(df[df.group != "comparison"][["label", "source_id", "N_pairs", "N_gt5sig", "frac_gt5sig",
                                         "N_gt5sig_floor3mmag", "median_abs_dG", "median_sigma_single",
                                         "G_median", "binom_p_vs_comp_rate"]].to_string())


if __name__ == "__main__":
    main()
