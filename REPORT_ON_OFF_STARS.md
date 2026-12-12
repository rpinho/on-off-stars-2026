# Gaia DR4 'On/Off' and High-Latitude Dusty Dippers: an all-sky search, one new lead candidate, and credit to earlier work

Revision v3.2.1 (2026-12-11; v3.2.1 adds credit to Joshua Wolk and Rhys Sullivan for two positive controls). It answers referee rounds R4–R6 and adds the prior art posted on 2026-12-11. R6 was the final blind round; its remaining points are stated as limitations (README, §7). Earlier wording is kept only where it still holds.

## Executive Summary

We swept all `1,788 / 1,788` Gaia DR4 `VariSummary` shards on the ESA CDN (`403,061,676` sources, `141,718,274` at $|b_{\rm hp}| \ge 6.5^\circ$) for deep, asymmetric, long-lived dimming. We then vetted a short list with ZTF, ASAS-SN, NEOWISE, Gaia epoch photometry and Harvard DASCH plates, and compared it with every public list of Gaia DR4 dimming stars we could find (§2).

**What is new, what is not, and who gets credit:**

| Object (Gaia DR4) | Status in v3 | Credit |
|---|---|---|
| **`5362426995896831104` (Rank 4)** | **Lead new candidate.** Strict-path survivor. Beyond Gaia DR4's own automated entries (`vari_rotation_modulation`, `vari_short_timescale`, `spurious_signal`, `vari_unsupervised`, `ap_emission` model fit; §2.1), we found no variability report, listing or repository (§2). Gaia dips reach ~1.3 mag below the median (1.68 mag peak-to-peak); ASAS-SN dips in 2021–22 against steady comparison stars; image-verified NEOWISE W1/W2 variability, moderately anticorrelated with the optical; a strong W3 excess. **Nature undetermined:** the signatures are dust-like, but a low-state nova-like CV is **not excluded** (§5.2.5). | None found |
| `5811690505027078400` | Strict survivor, wrongly marked "known" in v2 for its SIMBAD `PM*` type. M dwarf at 119 pc, listed as a **candidate member of the ~40-Myr Tucana–Horologium association** by Popinchalk et al. (2023; no rotation period measured there), with recurrent chromatic 0.5–1.3 mag Gaia dips. **Not unlisted:** Gaia DR4 places it in `vari_flaring_star`, `vari_short_timescale` and `vari_rotation_modulation` (P = 2.71 d). The rotation period is low-confidence (§5.3). It also appears in two community tables and two control tables. We found no characterisation of its dips (§5.3). | **Popinchalk et al. (2023), ApJ 945, 114** (Tuc–Hor candidate member, class `CM`); Gaia DPAC pipeline; S. Russell / Space Dealer AS-038 (`slopdealer/space-dealer-dr4-extreme-dippers-and-ultracool-flares`, Zenodo 25082061); R. Xu / Ryze-ai bulk catalogue (Zenodo 25037381); `luhne-1/gaia-dr4-wide-binaries-ccg` and `antoine-olivier/gaia-dr4` (control tables) |
| `2241990009599974656` (Rank 1) | **Prior art.** Published as a highlight by Frostbyrne on 2026-12-07 (~2.5 mag, ~8-yr dimming, dusty M dwarf). Our contribution is follow-up characterisation only: forced-PSF ZTF colours, NEOWISE deblending and the 2025 partial recovery (§4). | **Frostbyrne (2026), Gaia DR4 Fading Stars, Zenodo 24943347**; also listed in R. Xu / Ryze-ai `allsky_stage3_forensic_verified.csv` (Zenodo 25037381); Chen+2020 (ZTF periodic-variable entry) |
| `6808071240643214976` (Rank 2) | **Prior art.** Independent confirmation. | **Patel (2026), Zenodo 25029512** (repo `ronak14p/gaia-dr4-high-latitude-dusty-dippers`); ATLAS (Heinze+2018, `IRR`); Marton+2016 (YSO candidate) |
| `5233906662288464000` (Rank 3) | Exploratory. Boundary-relaxed path (Gaia `RCB` label kept). Its Tier-2 height is model-dependent (§3). Listed, but not characterised, in Frostbyrne's pathway-B candidate list. | Frostbyrne (bulk list); Marton+2016 (YSO candidate) |
| `5830729339150263040`, `5872697663637652864` (Ranks 5, 6) | Supplementary, Gaia-only, unconfirmed (blended). Rank 5 is in R. Xu / Ryze-ai's curated `allsky_gold_and_silver_discoveries.csv` (prior art). Both appear in Frostbyrne's bulk lists. | R. Xu / Ryze-ai (`gaia-dr4-allsky-variable-discovery`, Zenodo 25037381, Rank 5); Frostbyrne (bulk lists) |
| `5823009702380708864` (Rank 7) | Excluded: median $\|Z\|$ < 350 pc. | Skydex `twin_comparison.csv`; Frostbyrne bulk list |
| `728670102601913728` | Our positive control (recovered 1/1), **not ours**. | Frostbyrne (2026); David J. Alba (@noemascope; Jiménez Alba 2026, Zenodo 25015554) and community repo `Belzedar94/gaia-dr4-728670102601913728` (DASCH plates show dimming already in 1935); Mathur (2026, Zenodo 25104243), which credits C. Buccellato, J. Wolk and D. Manastireanu and predicts the next dips near 2027 February 23 or March 12 (±16 d); Patel (2026) list. A 108.6-d dust-cloud model by @vibecadding, with a test on 2026-12-28 ± 6 d, is from X posts and not in the repository. |
| `420785642573832576`, `5714152755501738368`, `6847340813826419200`, KIC 8462852, TYC 2505-672-1, VVV-WIT-08 | Additional positive controls (Fig. 2, `positive_controls_gaia.csv`), **not ours**. | `420785…`: first reported by Joshua Wolk on Skydex (`gaia-blackout-420`, 2026-12-02); also Frostbyrne README highlight (2026-12-07) and `guillochon/gaia-eclipse-420`. `571415…`: David Jiménez Alba (Skydex, Zenodo 25040263). `684734…`: Rhys Sullivan on Skydex (2026-12-03); J. Apples, Zenodo 24912343. KIC 8462852: Boyajian et al. (2016). TYC 2505-672-1: Rodriguez et al. (2016). VVV-WIT-08: Smith et al. (2021) |
| `2536139400439072384` (Olof Lindh, @lindh, 2026-12-11) | **Not in our sweep.** It is absent from our 12,914 raw hits and from every later stage, so there is no overlap. It is already in Frostbyrne's catalogue and Ryze-ai's bulk list. | Olof Lindh; Frostbyrne; Jewiss (per Lindh) |

**Contemporaneous work.** V. Mathur posted an independent census of all 403M `VariSummary` rows (Zenodo 25104247) and a study of `728670…` (Zenodo 25104243) at 20:01Z on 2026-12-11, after our archive scan. Neither mentions Rank 4, `5811…` or any of Ranks 1–7.

We claim **one** new candidate: Rank 4. We do not claim that any object here is confirmed as a new class, or explained, until spectroscopy is in hand.

All 4 root CSVs and both main figures regenerate offline with `python scripts/reproduce_all.py`. The three supporting figures are in `figures/`. Section 7 lists the scripts for every derived table.

---

## 1. Selection, all-sky accounting and tiers

### 1.1 The all-sky sweep (`1,788 / 1,788` shards)

[scripts/sweep_allsky_candidates.py](./scripts/sweep_allsky_candidates.py) reads every ESA CDN `VariSummary` Parquet shard over HTTP range requests ([scripts/gaia_cdn.py](./scripts/gaia_cdn.py)) and applies three stages:

1. **Stage 1 (morphology and coarse flag veto).**
   - Cuts: $|b_{\rm hp}| \ge 6.5^\circ$, `num_selected_g_fov >= 20`, `time_duration_g_fov >= 500 d`, `median_mag_g_fov <= 16.5`, `range_mag_g_fov >= 1.5`, `trimmed_range_mag_g_fov >= 0.7`, `skewness_mag_g_fov > +0.8`.
   - Rejects `in_vari_long_period_variable`, `in_vari_yso`, `in_vari_rrlyrae`, `in_vari_cepheid` and `in_vari_agn`. Keeps `in_vari_eclipsing_binary` only if `abbe < 0.35`, or if $|b| \ge 15^\circ$ and range ≥ 2.0.
   - `in_vari_flaring_star` and `in_vari_short_timescale` are **not** vetoes. This is why `5811690505027078400` survives.
2. **Stage 2A (astrometry and footprint).**
   - Cuts: `ruwe < 1.35`, `ipd_frac_multi_peak <= 2`, $\varpi/\sigma_\varpi \ge 5$, reliable-astrometry and photometry flags, `bp_rp_excess < 1.8`, `classprob_dsc_combmod_star >= 0.7`, not an LMC/SMC member.
   - **Tier 1** is $|b| \ge 15^\circ$, with *no height cut*. **Tier 2** is $6.5^\circ \le |b| < 15^\circ$ with $|Z_{\rm corr}| \ge 350$ pc.
3. **Stage 2B (BP/RP synchronisation, period and class vetoes).**
   - BP and RP ranges ≥ 0.4, with Pearson correlation against G > 0.4.
   - Rejects EBs with P < 15 d and the MIRA/LPV/CV/YSO/RR/CEP/AGN/… labels.
   - **Strict** paths require `phot_g_mean_mag <= 16.5` and a label other than `RCB`. **Relaxed** paths admit G < 16.6 and keep `RCB`.

| Stage | Count |
|---|---:|
| Shards read | `1,788 / 1,788` |
| `VariSummary` rows / at $\|b\| \ge 6.5^\circ$ | `403,061,676` / `141,718,274` |
| Stage 1 morphology (before flag vetoes) / after | `3,033` / `826` |
| Stage 2A | `177` |
| **Strict survivors** | **`26`** |
| Relaxed additions | `+11` (`37`) |
| Sensitivity run without label vetoes | `143` |

### 1.2 What the 37 survivors are (v3 re-disposition, `data/v3/survivor_novelty_v3.csv`)

In v2, any SIMBAD object within 15″ made a star "known", whatever its type. That was wrong. v3 decides "known" from **variability type**:
- SIMBAD `otype` within a whitelist of variable classes
- VSX type
- ASAS-SN `II/366` type
- Gaia science alerts
- role-aware hits in archives and repositories (§2.2)

Every service is gated by a positive control and fails closed ([scripts/v3_novelty_failclosed.py](./scripts/v3_novelty_failclosed.py)).

**Run used here: 2026-12-11, 18:18–19:16Z**, right after the archive scan (§2.2), with repair passes at 19:35–20:37Z that re-queried, under their gates, services that had failed after the gate passed (Gaia DR4 `science_alerts` returned HTTP 503 once and was repaired; VSX was repaired for 6 rows). Every gate passed at the start of the main run (`data/v3/novelty_service_gates_v3_run1818Z.csv`; `novelty_service_gates_v3.csv` holds the last repair pass, when most VizieR gates failed). VizieR went down during the run (Strasbourg, the CfA mirror and TAPVizieR timing out from ~19:00Z and only partly back by 20:40Z), so **ASAS-SN `II/366` is UNVERIFIED for 15 of the 38 rows, and VSX for 9 of them** (`unverified_services` column), and the informational Chen+2020, ATLAS and Marton+2016 tables are UNVERIFIED for 15–16 rows (Rank 1's Chen+2020 entry is from the v2 query, see §2.1). Rank 4 and `5811690505027078400` are not among them: every service is verified for both.

For those 15 rows we bundle the gated run from earlier the same day as a cross-check (`data/v3/survivor_novelty_v3_run1618Z.csv`, 16:18–17:00Z, VSX gate passed for all 38 rows; ASAS-SN `II/366` re-queried under its gate at 17:03Z, `data/v3/asassn_ii366_recheck_1703Z.csv`). In that run R3, R6 and R7 have no VSX or `II/366` entry within 15″, and the other 12 rows are known variables or credited objects either way. One row changes label between runs: `5806700234062962560` is a VSX YSO (`ASASSN-V J161545.32-720121.7`) in the 16:18Z run and appears in Acri's curated verdict list (Zenodo 23848518, as a large-amplitude YSO, not a dipper) in this one. It is not ours in either case.

| Tier | Known variable (type evidence ≤ 5″) | Published / curated claim | Positive control | No claim found |
|---|---:|---:|---:|---|
| Strict (26) | 20 | 3: `6847340813826419200` (Zenodo 24912343, Skydex); Rank 2 (Patel); `5806700234062962560` (Acri, Zenodo 23848518; also VSX YSO) | 1 (`728670…`) | **2: Rank 4; `5811690505027078400`** (Gaia DR4 pipeline-catalogued and community-listed, §5.3) |
| Relaxed (11) | 6 (incl. `4860968432844716544`, a published TESS dipper: Capistrant+2022, ApJS 263, 14) | 3: Rank 1 (Frostbyrne); Rank 5 (Ryze-ai "gold and silver discoveries", Zenodo 25037381); `6728764699590514176` (Zenodo 24912343) | – | 2: Ranks 3 and 6 (both in Frostbyrne bulk lists) |
| Rank 7 (excluded) | – | – | – | 1 (Skydex control table; Frostbyrne bulk list) |

In `survivor_novelty_v3.csv`, Rank 4 and `5811…` carry the class `UNCLAIMED` (every service verified). Ranks 3, 6 and 7 carry `UNVERIFIED` only because of the VizieR dropout; the 16:18Z run finds no VSX or `II/366` entry for them.

The v2 claim of "19 known SIMBAD variables, sole unclaimed Rank 4" is retracted. Bulk lists, listed tables and control or comparison tables are reported but are not counted as claims; a curated or subject-level entry is.

**Empirical purity of the strict path.** The strict survivors are dominated by catalogued cataclysmic variables (10 of 26 by our VSX/SIMBAD type match, 5 of them nova-likes with low states) and YSOs. That is the real contamination rate of the selection. It is also why the CV hypothesis must be tested for every new candidate (§5.2).

**Overlap with Patel (2026).** Patel's tarball (`data/step2_highlat_z250_clean_dippers.csv` and companion tables in Zenodo 25029512) contains 14 of our 38 survivor rows (12 in its candidate and IR tables, 2 only in its auxiliary `gaia_science_alerts.parquet` reference table), including Rank 2 and the positive control. v2 failed to unpack `.tar.gz` members, so it reported none of these. Our search is therefore *not independent* of Patel's list for those stars. Rank 4 and `5811690505027078400` are **not** in Patel's lists.

---

## 2. Novelty audit and prior art

### 2.1 Catalogue services (fail-closed)

Each service has a positive-control gate (a known object must come back with the expected type). Otherwise the result is `UNVERIFIED`, never `CLEAR`.

| Service | R1 | R2 | R3 | **R4** | R5 | R6 | R7 | 5811… |
|---|---|---|---|---|---|---|---|---|
| SIMBAD (15″/35″) variable types | – | – | – | **–** | – | – (`RR*` at 32″) | – | `PM*` (not a variable type); Popinchalk+2023 Tuc–Hor `CM` |
| VSX / ASAS-SN `II/366` | –¹ | – | –¹ | **–** | –¹ | –¹ | –¹ | – (companion at 18.5″ is VSX `ROT`) |
| Chen+2020 ZTF | **hit**² | – | – | **–** | – | – | – | – |
| ATLAS Heinze+2018 | – | **IRR** | – | **–** | – | – | – | see `survivor_novelty_v3.csv` |
| Marton+2016 WISE YSO cand. | – | **hit** | **hit** | **–** | – | – | – | see `survivor_novelty_v3.csv` |
| ALeRCE | **hit** | **hit** | – | **–** | – | – | – | – |
| Gaia DR4 `science_alerts` | – | – | – | **–** | – | – | – | – |
| Gaia DR4 `vari_rotation_modulation` | 31.66 d (alias) | – | – | **2.774 d (not seen in ASAS-SN)** | – | – | 3.81 d | 2.71 d |
| Gaia DR4 `vari_short_timescale` | – | hit | – | **hit** | – | hit | hit | hit |
| Gaia DR4 `vari_flaring_star` | – | – | – | **–** | – | – | – | **hit** |
| `gaia_source.phot_variable_best_class` | SOLARLIKE | S | RCB | **SOLARLIKE** | – | S | SOLARLIKE | SOLARLIKE |
| Gaia DR4 `spurious_signal` | – | – | – | **0.462 d⁻¹, SDE 14.1** | – | – | – | 0.00125 d⁻¹, SDE 24.7 |
| Zenodo search / arXiv | – | **Zenodo 25029512** | – | **–** | – | – | – | – |
| TNS, Lasair, ADS, GitHub code search | UNVERIFIED (HTTP 401) in every column | | | | | | | |

For Rank 4, the DR4 `vari_classifier_result` Ovr row is populated (its `best_class_name` is null): `prob_yso` = 0.183, `prob_cv` = 2.3×10⁻⁴; the Multiclass row gives `prob_cep` = 0.416 (`data/v3/r4_dr4_entries.csv`, [scripts/v3_r4_dr4_entries.py](./scripts/v3_r4_dr4_entries.py)). DR4 also has `vari_yso` and `vari_flaring_star` rows for neither star. Two further DR4 entries exist for Rank 4: a `vari_unsupervised` row (model VADE_FAINT, latent coordinates only) and an `ap_emission` row that holds only an ESP-CS magnetospheric-accretion fit (log Ṁ = −7.69, filling factor 0.055) with no ESP-ELS emission class. That table covers tens of millions of sources, so the row is **not an emission detection**. The `spurious_signal` entry for Rank 4 (0.462 d⁻¹, SDE 14.1, scan-angle significance 1.8) means part of its Gaia variability could be scan-related; the ASAS-SN dips (§5.2.1) are independent of Gaia scanning.

¹ From the 16:18Z run and the 17:03Z `II/366` recheck (VizieR was down for these rows in the 18:18Z run; §1.2).
² `ZTFJ192806.41+631647.0` (P = 1.0010 d, probably a daily alias), 0.15″ from Rank 1, returned by the v2 query of `J/ApJS/249/18` (`data/catalog_novelty_matrix.csv`). The v3 cone on table 2 did not return it; we keep the entry as credit, not as a classification.

**Rank 4 deep search** (`data/v3/deepsearch_5362426995896831104*.csv`, 2026-12-11 ~19:20Z): SIMBAD 0 objects within 60″ and no entry for its DR3 ID; Gaia DR4 `science_alerts` 0; ALeRCE 0 within 5″; Zenodo full-text search 0 hits for its DR4/DR3 IDs, coordinates and J-name; arXiv 0; GitHub repository, issue and commit search 0; 0 hits in all 29 Zenodo records, Skydex and 141 repositories. UNVERIFIED: the VizieR all-catalogue cone and VizieR detail queries (outage), the Gaia Science Alerts index (timeout), OpenAlex, and the key-gated GitHub code search, TNS, ADS and Lasair (HTTP 401).

The DR4 rotation periods are disclosed, not hidden:
- **Rank 4's 2.774 d** has LS power 1.6×10⁻⁴ (0.0002) in out-of-dip ASAS-SN g (N = 5,118). Our own Gaia LS peaks at 3.06 d instead.
- **Rank 1's 31.66 d** is absent in detrended SNAD ZTF r (power 0.0007). It is close to half the 63-d Gaia precession period.

### 2.2 Archives and repositories (role-aware, `data/v3/archive_hits_with_roles_v3.csv`)

[scripts/v3_novelty_archives.py](./scripts/v3_novelty_archives.py) downloads and md5-verifies every file and recursively unpacks `.zip`, `.tar` and `.tar.gz` members. Each ID or position hit is tagged with the role of the file it sits in: subject, curated list, bulk list, control/comparison, alert table or other. **Scan run on 2026-12-11, 18:10–18:18Z** (`data/v3/archive_scan_status.csv`, `github_landscape_scan.csv`):
- **29 Zenodo records** of Gaia DR4 dimming, dipper and variable work: 24912343, 25029512 (Patel), 24943347 (Frostbyrne), 25011692 (Frostbyrne, Boyajian analogues), 25037381 (Ryze-ai), 25089050, 25089070, 25082061, 25082098, 25089233 (Space Dealer), 25017476, 25062458, 23848518, 25015554, 25040263 (Jiménez Alba), 25039704, 25040016, 25091968, 25093655, 24954351, 25013404, 24836233, 24845834, 24761297, 24878053, 24958492, 24988797, 25056783, 25069167. All files downloaded and md5-verified, none unreadable. Six records have record-level controls (a survivor ID they are known to list, e.g. 728670 in 25015554, `5811…` in 25037381 and 25082061); the other 23 rely on the same scanner, which passed all six.
- the full `macrogrants/skydex` tarball: **4,498 files** (commit `8b2220c3fa01`, 2026-12-11T18:04Z), up from 2,207 in v2
- **141 GitHub repositories**: those found by searching for Gaia DR4 work, plus 24 named ones (Frostbyrne, Ryze-ai, Patel, the Belzedar94 repos, 9 Space Dealer repos, `W-World-Labs/astro-explorer`, `carson-olaf/gaia-dr4-deep-dimming`, `guillochon/gaia-eclipse-420`, `Voyeger12/gaia-scanner`, `BroadbandBug/astronomy`, `luhne-1/gaia-dr4-wide-binaries-ccg`, `antoine-olivier/gaia-dr4`). 132 were scanned completely; 4 were too large to download and 5 had unreadable members, so absence there is not proof. **No repository owner is excluded** (v3.0 excluded the authors' own repositories; that exclusion is removed). Records posted after the scan (Mathur, Zenodo 25104243 and 25104247, 20:01Z) were checked by hand: neither mentions any of our objects except the control `728670…`. The scan therefore also covers two public repositories from the authors' other Gaia DR4 projects; they mention `728670…`, `6847340813826419200` and `4860968432844716544` in comparison tables, and none of Ranks 1–7 or `5811…`.

| Object | Hits (role) |
|---|---|
| **Rank 4 `5362426995896831104`** | **none in any archive or repository** |
| `5811690505027078400` | `slopdealer/space-dealer-dr4-extreme-dippers-and-ultracool-flares` and Zenodo 25082061 (`as038_extreme_vari_enriched_240.csv`, a 240-row enriched table of extreme variables, in its `flaring_star` subslice; it is not among their 24 vetted targets); Ryze-ai `allsky_clean_unclassified_catalog.csv` (bulk, 1,825 rows; also Zenodo 25037381); `luhne-1/gaia-dr4-wide-binaries-ccg` (control file `gaia_dr4_ctrl_2k7k_08.csv`; our role tagger missed the `ctrl` name); `antoine-olivier/gaia-dr4` wide-binary pair tables (control role, with companion `5811690505026748928` at 18.5″) |
| Rank 1 | Frostbyrne: README highlight, `all_candidates.csv`, `gold_new_dimming_events.csv`, OUTREACH (subject) |
| Rank 2 | Patel/AvonLabs discovery note (subject) |
| Ranks 3, 5, 6, 7 | Frostbyrne pathway-A/B candidate lists (bulk, 6,144 and 12,269 rows); Rank 5 also in Ryze-ai's curated `allsky_gold_and_silver_discoveries.csv` (counts as prior art); Rank 7 also Skydex (`twin_comparison.csv`, control role) |
| `728670102601913728` | Frostbyrne (highlight); Belzedar94 repo (subject); Jiménez Alba, Zenodo 25015554 (subject); Patel lists; Skydex follow-ups |

### 2.3 Prior art posted on 2026-12-11

- **David J. Alba (@noemascope), x.com/noemascope/status/2131321623819219453.** This is community work on Gaia DR4 `728670102601913728` (repo `github.com/Belzedar94/gaia-dr4-728670102601913728`). Harvard DASCH plates show the star already dimming in 1935. On X, @vibecadding proposed a dust cloud co-orbiting a 0.1–0.8 Jupiter-mass planet with a 108.6-d period, with a test predicted for 2026-12-28 ± 6 d. These details come from social media and are not in the repository. Mathur (2026, Zenodo 25104243) credits the 1930s plate fades also to C. Buccellato and the recurrence analysis to J. Wolk and D. Manastireanu, and predicts the next dips near 2027 February 23 or March 12 (±16 d).
  - This star is our **positive control**, recovered on the strict path. It is not part of our results.
  - We adopted their DASCH method for our new candidates (§5.2.5 and §5.3).
- **Olof Lindh (@lindh), x.com/lindh/status/2131372698718589146.** The star is Gaia DR4 `2536139400439072384`, an M3.5 dwarf at 91 pc: a deep 2019 fade, an IR brightening for about three years, and dips of up to 60% every ~31 h.
  - It is in **none** of our sweep stages (12,914 raw hits, 1,693 enriched, 38 survivors).
  - It is already in Frostbyrne's catalogue (`all_candidates.csv`, `gold_new_dimming_events.csv`), as Lindh notes.
  - No overlap with our list.

---

## 3. Distances, height tiers, blending and IR quality

### 3.1 EDSD distances

Unchanged from v2 and reproduced by the referee to 0.1 pc. Inputs: EDSD prior with L = 1.35 kpc, the DR4 `tentative_parallax_bias` correction, and $z_\odot = +20.8$ pc (`data/distances_and_dust_7cands.csv`).
- Rank 4: $d = 3679.2^{+438.8}_{-355.6}$ pc, $|Z| = 712.4$ pc
- Rank 2: 1141.2 pc, 691.9 pc
- Rank 3: 3042.0 pc, 374.7 pc
- Rank 1: 142.7 pc, 69.8 pc
- `5811690505027078400`: 118.9 pc, $|Z| = 13.4$ pc (Tier 1, so no height cut applies)

### 3.2 Height-tier sensitivity with the Lindegren+2021 DR3 zero point (`data/tier_sensitivity_7cands.csv`, [scripts/derive_tier_sensitivity.py](./scripts/derive_tier_sensitivity.py))

$|Z|$ in pc. The last column uses DR3 parallaxes corrected with the Lindegren+2021 recipe (`gaiadr3-zeropoint`).

| Rank | $b$ | DR4 ZP | DR4 no ZP | bias −0.01 | bias +0.01 | DR3 no ZP | **DR3 L21** [p16, p84] |
|---|---:|---:|---:|---:|---:|---:|---|
| 1 | 20.09 | 69.8 | 70.2 | 69.8 | 69.9 | 70.2 | 69.9 (Tier 1) |
| 2 | −38.65 | 691.9 | 740.0 | 683.9 | 700.2 | 707.5 | 672.0 [649.1, 696.4] |
| 3 | −7.47 | 374.7 [350.3, 402.5] | 463.8 | 363.0 | 387.1 | 377.3 | **344.2 [314.5, 379.7], below 350** |
| **4** | 10.84 | **712.4** | 893.0 | 688.3 | 738.3 | 914.3 | **808.8 [695.1, 964.9]** |
| 5 | −9.22 | 625.1 | 785.1 | 601.2 | 650.6 | 713.7 | 629.9 [526.9, 775.8] |
| 6 | −6.55 | 504.8 | 665.7 | 482.7 | 528.6 | 574.2 | 500.6 [422.1, 609.4] |
| 7 | −8.35 | 291.4 [273.0, 312.3] | 335.4 [311.7, **362.8**] | 284.9 | 298.3 | 298.1 | 276.5 [253.6, 303.5] |

- Rank 4 passes Tier 2 under every model.
- Rank 3 is borderline: it fails under DR3 L21.
- Rank 7's *median* fails under every model, but its DR4-no-ZP 84th percentile reaches 362.8 pc.

### 3.3 Neighbours and IR flags (unchanged numbers, corrected wording)

- **Rank 4.** Neighbours are 9.38″ (G = 20.45, 0.026×) and 10.60″ (G = 19.28, 0.077×). AllWISE `cc_flags = d000`: a W1 diffraction-spike flag from W1 = 8.75 and 7.25 stars at 79″ and 153″. It is tested at image level in §5.2.3. W3 is detected at 18.1σ; W4 is marginal (4.1σ).
- **Rank 3.** AllWISE `cc_flags = 00P0` is a **W3 persistence flag**, so the 56.7σ W3 detection carries that caveat.
- **Rank 7.** The neighbours within 6″ are 5.16″ (G = 20.08, 0.027×) **and** 5.28″ (G = 18.74, 0.093×). v2 quoted only one of each.
- **Ranks 1, 5, 6.** As in v2: Rank 1 has a 7.75″ G = 15.58 star (2.4×) inside the WISE, ASAS-SN and TESS beams; Rank 5 has an 8.91″ G = 12.44 star (44.5×); Rank 6 has a 7.16″ G = 16.21 star (1.35×).

---

## 4. Rank 1 (`2241990009599974656`): follow-up of a published star

Frostbyrne (2026-12-07, Zenodo 24943347) reported this star first, as a dusty M dwarf at ~144 pc dimmed by ~2.5 mag for most of a decade. We add the following, and claim no discovery.

- **Forced 3-component ZTF PSF photometry** (43 g / 62 r / 20 i frames; `data/r1_ztf_forced_2comp.csv`):
  - fade of +2.78 g, +2.24 r and +2.13 i mag from 2018 to 2024
  - partial **2025 recovery** of −1.25 g and −1.19 r
  - live ZTF DR gives r 17.18 → 19.22 → 18.34
- **Colour change depends on the estimator** (`data/v3/r1_colour_estimators.csv`, with and without ZTF colour terms):

| Colour | Yearly-median difference 2024−2018 | Paired nights (N = 3–5 per year) | Slope vs r (year-block bootstrap) |
|---|---|---|---|
| g−r | +0.50 to +0.54 ± 0.26–0.28 (1.8–2.1σ) | +0.66 to +0.72 ± 0.14–0.15 | OLS +0.23 to +0.26; Theil–Sen +0.18 to +0.21; WLS +0.15 to +0.18 (**40–69% of the M-dwarf ISM ratio** across estimators and calibrations) |
| r−i | +0.11 to +0.13 ± 0.26 (0.4–0.5σ) | +0.21 ± 0.07 (N = 3) | +0.10 to +0.12 (38–45% of ISM; 2.7–6.7σ from zero depending on estimator and bootstrap seed: the low end is a year-block bootstrap over ~7 seasons, 3.5σ at the original seed and 2.7–3.5σ at three others) |
| Gaia BP−RP | – | – | d(BP−RP)/dG = +0.397, 95% CI [0.295, 0.538] (Theil–Sen) |

  **Gaia reference.** For a cool dwarf the ISM ratio is E(BP−RP)/A_G = 0.51–0.53 (Fitzpatrick 1999, R_V = 3.1, Kurucz SED at T_eff = 3,500–3,700 K, A_0 = 0.5–3, via `dustapprox`; `data/v3/r1_gaia_ism_ratio.csv`, [scripts/v3_r1_gaia_ism_ratio.py](./scripts/v3_r1_gaia_ism_ratio.py)). Rank 1's slope is 75–78% of that, with a 95% interval of 56–105% (the `frac_ism` column of `r1_colour_estimators.csv` gives 0.79 because it divides by a generic 0.50), so **the Gaia BP−RP slope is consistent with ISM dust at 95%**.

  **Conclusion:** the dimming is **chromatic. In the ZTF colours it is shallower than ISM dust (g−r 40–69%, r−i 38–45%); in Gaia BP−RP it is consistent with ISM at 95%.** Deblended NEOWISE gives ΔW1/Δr ≈ 0.19, about 2.7 times the ISM ratio. The v2 phrase "refutes grey dust" is withdrawn, and the Fig. 2(b) title has been changed.
- **Deblended NEOWISE:** W1 12.437 → 12.856 (ΔW1 = +0.419 ± 0.019) between 2014–16 and 2024.4, lagging the optical in 2019–20. The 7.75″ neighbour sits in the W3/W4 beam, so the warm-dust inference from W3 is not secure.
- **Bit 7 of `phot_ccd_proc_flags`** marks transits rejected as outliers during source accumulation. Any genuinely variable star is expected to collect it, so **it is not evidence of reality and we no longer use it as such**.
  - The corrected aggregate is **1 / 3,462** comparison transits, not 0 (star `5823009152624919168`, t = 1704.45 d, 7 AF CCDs).
  - The 3,462 transits come from 31 stars (28 matched comparisons plus 3 quiet faint stars).
  - Rank 3, which fades by ≥ 3 mag, has 0 of 23 faint transits flagged.
  - The v2 parser compared string pieces to `"128"` and could never count a flag (`data/gaia_bit128_summary.csv`, [scripts/derive_gaia_bit128_summary.py](./scripts/derive_gaia_bit128_summary.py)).
- **TESS** is unusable without difference imaging: a T = 15.12 star at 7.66″ shares the pixel.

---

## 5. Multi-survey vetting

### 5.1 Rank 3 (`5233906662288464000`), exploratory

- **ASAS-SN light curve.** V dip in 2017 (+0.228 mJy) → g recovery in 2018.5–2020.0 (+0.615 mJy) → decline through 2020–22 (0.383 → 0.235 → 0.174 mJy) → floor in 2023–26 (0/3,607 detections, median −0.011 mJy). The 4 comparison stars stay at 0.952–0.995×.
- **The floor is defined only to about ±0.1 mJy**, roughly 15% of the ON flux. In 2026.0–2026.25 the target goes negative (−0.105 mJy) while the comparisons sag 5–10%. The 5.63″ and 12.88″ neighbours lie inside the aperture. Treat the depth as a lower limit.
- **NEOWISE.** W1 stays flat (visit medians 11.24–11.62) while W1−W2 rises to 0.92–1.00, so the mid-IR is dust-dominated.
- **Absolute magnitude.** $M_G$ = **+1.2 to +3.3**, depending on brightness state (bright-state p05 or catalogue mean), distance percentile and extinction (SFD or GSP-Phot) (`data/v3/small_fixes.csv`). This excludes a classical R CrB supergiant. GSP-Phot $A_G$ is unreliable for a dusty variable.
- **Overall.** An obscured UXOr/YSO and a dusty evolved star carry equal weight. The Tier-2 height is borderline (§3.2).

### 5.2 Rank 4 (`5362426995896831104`): the lead candidate

**5.2.1 Optical dips.**
- Gaia (N = 120, `data/v3/r4_depth_and_jitter_split.csv`, [scripts/v3_r4_depth_and_jitter_split.py](./scripts/v3_r4_depth_and_jitter_split.py)): median G = 16.283; recurrent **dips up to 1.32 mag below the median** (deepest at 2019.04); the full range is 1.68 mag peak-to-peak, because the star also rises 0.35 mag above the median. d(BP−RP)/dG = +0.294 (Theil–Sen) / +0.298 (OLS).
- ASAS-SN g forced flux: the baseline is 0.667 mJy (N = 5,118). The 2021.0 quarter falls to 0.174 mJy and the 2022.0 quarter to 0.236 mJy.
- 2021.0 is the **minimum of 26 quarters**, chosen after looking at the light curve. The four comparison stars stay within 0.916–1.075× across all 26 quarters, while the target also wanders 0.61–1.35× in baseline quarters.
- So the dips are real, on a strongly variable baseline.

**5.2.2 Hour-scale jitter is real but not distinctive** (`data/v3/jitter_baseline.csv`). Consecutive 106.5-min field-of-view pairs above 5σ:

| Object | Pairs above 5σ / total |
|---|---|
| 29 comparison stars | 4 / 1,064 (0.4%) |
| Rank 4 | 17 / 36 (47%) |
| Rank 2 | 13 / 17 |
| Rank 6 | 14 / 45 |
| Rank 7 | 27 / 47 |
| Nova-likes HV And, BG Tri, ASASSN-17ln | 66–78% |

- The error model is adequate (comparisons 0.4%), and the jitter belongs to these objects.
- For Rank 4 it is present both in dips (5 of 9 pairs above 5σ with a transit > 0.5 mag below the median) and out of dips (12 of 27; `data/v3/r4_depth_and_jitter_split.csv`).
- It is **shared by Ranks 2, 4, 6 and 7 and by every nova-like tested**, so it does not favour YSO accretion over a CV. The v2 sentence saying it did is withdrawn.
- The DR4 variogram timescales are 0.074 d for Rank 2 (the field-of-view separation) and 0.25 d (6 h) for Rank 4.

**5.2.3 NEOWISE: image-level check** (`data/v3/r4_neowise_image_*.csv`, [`figures/r4_neowise_images.png`](./figures/r4_neowise_images.png), [scripts/v3_r4_neowise_images.py](./scripts/v3_r4_neowise_images.py)).
- **Data.** 764 L1b W1+W2 frames from 22 visits (2014.0–2024.5), with forced aperture photometry differential against 6 field controls. Two controls sit 80″ and 141″ from the W1 = 8.75 star, matched to the spike geometry.
- **Spike geometry.** The scan flips by exactly 180° between x.0 and x.5 visits. The spikes of both bright stars land on the same sky position angles in both parities, and the target lies off them.
- **Difference image (x.5 − x.0).** The target leaves a centred point-like residual in W1 and W2; every field star leaves a zero-mean quadrupole.
- **Size of the parity offset (x.5 − x.0).** The estimator matters, so we give both:
  - W1, difference of the parity **means**: +0.33 mag (aperture zero point), +0.30 (ensemble-differential); W2: +0.35 / +0.26.
  - W1, difference of the parity **medians**: +0.565 (aperture zero point); W2 +0.535. v2's +0.553 was this median statistic from the NEOWISE catalogue, and it was not wrong.
  - Paired within a year, x.5 is fainter than x.0 in 8 of 11 W1 pairs (median +0.30).
  - The controls show −0.02 to +0.06, and the two spike-matched controls +0.008. Background (≈ 2 DN against a 200–250 DN swing) and centroid shifts (< 0.1″) are excluded.
- **Parity-locked and non-parity parts.** A persistent offset locked to scan parity is the usual signature of a scan-direction systematic. The difference image and the spike-matched controls argue against that here, but we cannot rule it out from these data. Separately, the visit medians also vary **within** a parity: W1 spans 12.49–13.67 across visits, and the x.0 visit of 2023.0 is faint (13.53).
- **Verdict:** the IR variability is intrinsic. The non-parity variability is secure; the parity-locked component is probably intrinsic but could include a residual scan systematic.
- **Correction to v2:**
  - v2's four "field controls within 74–119″" actually lie **236–430″** away. Their separations were measured from the wrong position (`data/r4_neowise_field_controls.csv` now shows the correct values). They cannot rule out a local artefact; the image-level test replaces them.
- **No periodicity is claimed.** The visits are spaced ~176 d apart, so an x.0/x.5 alternation sits at the visit Nyquist frequency and aliases with ~1 yr, 117 d, 70 d and irregular variability. The best visit-level LS peak (92.5 d) has FAP 0.14. The v2 claim of a "~1 yr beat" is withdrawn.

**5.2.4 Moderate anticorrelation between IR and optical** (`data/v3/r4_w1_gaia_correlation*.csv`). We report three tests.
- **ASAS-SN g at each NEOWISE visit** (g band only, N = 12–14 visits, windows of 3–45 d). v3.1 mixed V (2014–17) and g fluxes here; R6 caught it, and the g-only numbers below replace the mixed ones:
  - raw Spearman ρ = −0.83 to −0.94 (p ≤ 6×10⁻⁴); parity-preserving permutation p ≤ 4×10⁻⁴ (≤ 2×10⁻⁴ at the original seed, up to 3.5×10⁻⁴ at other seeds);
  - **parity-demeaned** ρ = −0.80 to −0.85 (p ≤ 0.002);
  - **cyclic-shift** test p = 0.14–0.17, which is the floor of that test for 6–7 shifts.
  - The optical also differs by parity in the matched windows (x.5 − x.0 = −0.28 to −0.97 mag), mostly because the January 2021 and 2022 dips fall on x.0 visits.
- **Gaia G** (N = 5–11): raw ρ = −0.51 to −0.90 (p = 0.01–0.18); parity-demeaned ρ = −0.64 to −1.0 (p ≤ 0.16); cyclic-shift p = 0.17–0.67.
- **Reading.** The anticorrelation survives removing the parity offset. With 12–14 g-band visits and a cyclic-shift test that cannot go below p ≈ 0.14, we still call it moderate, not decisive. IR-bright visits tend to be optically faint. This fits dust that blocks the optical while re-emitting in W1/W2 (a variable inner rim). In CVs, disc and donor IR usually brighten *with* the optical.

**5.2.5 CV / nova-like alternative** (`data/v3/cv_checks_ranks2_4.csv`, `data/v3/cv_cmd_and_variability.csv`, [`figures/cv_cmd.png`](./figures/cv_cmd.png)).

We compare Rank 4 with the 10 catalogued CVs among our own strict survivors. Two of them look like Rank 4, so most single arguments do not separate the classes.

| | Rank 4 | ASASSN-V J124159.89+460044.1 (VSX UG:) | Gaia20cdd (VSX NL/VY:) | other 8 CVs |
|---|---|---|---|---|
| $(BP-RP)_0$ | 0.83 | 0.93 | 1.07 | 0.00–0.32 |
| Ks−W3 (W3 S/N) | 3.57 (18.1σ) | 3.49 (31.7σ) | 1.73 (4.8σ) | W3 below 3σ in 7 of 8 (BG Tri 9.3σ, Ks−W3 0.57) |
| W1−W2 | 0.454 | 0.444 | 0.227 | −0.12 to +0.24 |
| d(BP−RP)/dG (Theil–Sen) | +0.294 | +0.187 | **+0.473** [0.345, 0.652] | +0.085 to +0.212 |

- **Colour, W3 excess and colour slope** are shared with one or other catalogued CV, so on their own they do not favour a dipper.
- **Hα.** The DR4 XP pseudo-EW is +0.008 ± 0.349 nm against Gaia's own photospheric model value of 0.076 nm. The measurement is **uninformative**: it neither shows nor excludes emission. (v3.1 called the absorption "filled in"; that claim is withdrawn.)
- **Gaia classifier.** The DR4 Ovr classifier gives `prob_cv` = 2.3×10⁻⁴ against `prob_yso` = 0.18 (§2.1). This weakly favours a dusty object over a CV. It does not imply youth: DR4 GSP-Phot gives log g = 3.71, and the star sits ~0.7 kpc off the plane.
- **IR/optical anticorrelation** (§5.2.4) fits dust that blocks the optical and re-emits in W1/W2; it is moderate.
- **X-ray.** No eRASS1 source within 30″.

Not constraining:
- The eRASS1 limit gives L_X ≲ 8×10³¹ erg/s at 3.7 kpc, which excludes only X-ray-bright nova-likes.
- **No GALEX coverage.** The nearest GUVcat source is 633″ away.
- Hour-scale flicker, irregular deep dips and $M_G = 3.2$ are compatible with a low-state nova-like with a subgiant donor.

**Wording we adopt:** *Rank 4 shows dust-like signatures, but its nature is undetermined: it is either a dust-dimmed star (a disc-bearing dipper, probably not a young star given log g ≈ 3.7 and |Z| ≈ 0.7 kpc) or a low-state CV with a G-type subgiant donor, and existing data do not decide between them.*

Decisive next steps:
1. Optical spectroscopy (Balmer and He II 4686 emission against narrow Hα, [O I], Li I 6708).
2. Multi-epoch radial velocities.
3. One Swift snapshot: a nova-like would have UVW2 ≲ 18.5; a G photosphere at $A_V \approx 0.5$ would have UVW2 > 22.

**5.2.6 Harvard DASCH plates (1898–1949)** (`data/v3/dasch_rank4_*.csv`, [scripts/v3_dasch_plates.py](./scripts/v3_dasch_plates.py)).

We followed the method of the `728670102601913728` community work (Belzedar94 repo, `analysis/deep_forensics_2026/scripts/12_red_team_attack1_dasch.py`):
- query DASCH DR7 against **both** the APASS and ATLAS-refcat2 catalogues
- confirm which catalogue row is the target (their audit found the ATLAS row on a neighbour 80″ away)
- count only plates whose local limiting magnitude is ≥ 0.5 mag deeper than the star
- compare against 4 brightness-matched, isolated field controls on the same plates

Results:
- **The target rows are correct.** APASS (0.19″, B ≈ 16.66) and ATLAS (0.14″, 16.62) both match the target.
- **Few deep plates, all at the detection limit.** The star is near the plate limit, so only 12 (APASS) and 16 (ATLAS) of ~2,200 plates are deep enough, with limits of 17.1–18.0.
- **APASS calibration:** the target is detected on 2/12 deep plates, against 56% of control–plate pairs (one-sided binomial p = 0.006). One of the four APASS controls is detected on 0 of 12 plates, so the control rate mixes a never-detected control with three detected ones. It is undetected on all six Harvard `mf` plates of 1926 June 1–15, where 2–3 of 4 controls are detected each night.
- **ATLAS calibration:** the target is detected on 4/16 against 36% for controls (p = 0.26). On the ATLAS calibration one of those 1926 plates (`mf` 10303, June 2) does detect it, at 17.34 mag.
- **Verdict: inconclusive.** The two calibrations disagree, the plates are at their limit, and plates from the same nights are not independent. A faint state in June 1926 is possible, but we do not claim it. Visual and forced photometry on the 1926 `mf` plate cutouts is the next step.

### 5.3 `5811690505027078400`: strict survivor, listed but not characterised

Profile (`data/v3/new_strict_5811690505027078400*.csv`, [`figures/lc_5811690505027078400.png`](./figures/lc_5811690505027078400.png)):
- M dwarf with BP−RP = 2.72, Teff ~3,380 K and $M_G = 10.98$, at 118.9 pc
- RUWE 0.97; Gaia RV −11.2 km/s
- wide companion `5811690505026748928` at 18.5″ (≈ 2,200 au; VSX `ROT`, P = 8.78 d, G = 12.96)

Gaia DR4 epoch photometry (199 transits, 2014.7–2020.0):
- **nine dip groups reaching 0.5–1.33 mag** below a G ≈ 16.1 baseline, e.g. 2016.52–16.57 (7 transits, peak +0.93) and 2018.38–18.42 (12 transits, +1.33)
- skewness +1.17 in magnitudes, i.e. towards fainter
- reddening when faint: d(BP−RP)/dG = +0.252 [0.214, 0.287]
- 47 of 76 field-of-view pairs above 5σ

Checks:
- **The companion is steady during the target's dips** (median deviation 0.0004 mag over 32 dip transits; correlation +0.02), so the dips are not leaked companion light.
- **Gaia's own classification.** DR4 lists the star in `vari_flaring_star` (1 flare), `vari_short_timescale`, `vari_rotation_modulation` (P = 2.71 d, amplitude 0.26) and `vari_spurious_signal`. The rotation period is **low-confidence**: its segment periods scatter from 0.75 to 34 d, and DR4 also reports a 798-d `cycle_period`. The last carries a frequency of 0.00125 d⁻¹ (~800 d) with SDE 24.7, so a scan-related component cannot be excluded.
- **Coverage.** ASAS-SN cannot separate it from the companion, and ZTF does not reach Dec −68°.
- **DASCH:** the counterpart is B ≈ 18.3–18.5, and **no plate is deep enough** (0 deep plates in either catalogue). There is no constraint.

**Possible youth.** Popinchalk et al. (2023, ApJ 945, 114; VizieR J/ApJ/945/114) list it as a candidate member (`CM`) of the ~40-Myr Tucana–Horologium association, with 3 TESS sectors and no measured rotation period. v3.1 missed this: our SIMBAD reference filter looked for variability words in titles and did not match "Rotation Period". If the star is a Tuc–Hor member, its dips belong with young M-dwarf dippers and complex periodic variables, not with old dusty M dwarfs. Membership is a candidate listing, not confirmed.

Interpretation: a flaring, possibly young M dwarf with deep chromatic dips and a listed (low-confidence) DR4 rotation period. We call it a **characterisation of a Gaia-catalogued variable**, not a discovery. Credit goes to Popinchalk et al. (2023), Gaia DPAC, and for listing it to S. Russell / Space Dealer (AS-038; Zenodo 25082061), R. Xu / Ryze-ai (Zenodo 25037381), and `luhne-1/gaia-dr4-wide-binaries-ccg` and `antoine-olivier/gaia-dr4` (control tables). The ASAS-SN panel of `figures/lc_5811690505027078400.png` is empty because ASAS-SN cannot separate the star from its companion; ASAS-SN is not used for it.

### 5.4 Ranks 5 and 6

Both stay **unconfirmed, Gaia-only**.
- **Rank 5.** Its XP photometry is destroyed by the 8.91″ G = 12.44 star (epoch BP−RP from −2.8 to +3.2; `sig24` = 4.57). The DOY-matched pairs (8 listed, about 6 independent epochs) are consistent with a 2017.75–2019.25 dip, but we no longer call it "physical dimming".
- **Rank 6.** Blended by the 7.16″ star. It shows FoV jitter (14/45 pairs above 5σ). The UXOr label stays retracted.

---

## 6. Controls, completeness and comparison stability

### 6.1 Negative controls (`N = 2,105`)

Unchanged and reproduced exactly by the referee.
- 712 high-amplitude stars from 30 bricks → 81 pass Stage 1 → 33 pass Stage 2A → **0** pass Stage 2.
- Without label vetoes, 12 pass (11 Orion YSOs and 1 Cepheid).
- The random cohorts never reach range ≥ 1.5 mag, so they do not test specificity.
- The 0% pass rate depends on Gaia's own labels and is **not** a false-positive rate.
- The informative purity measure is the survivor list itself (§1.2).

### 6.2 Positive controls

`728670102601913728` is recovered on the strict path (1/1, 95% lower bound 2.5%). It is prior work by Frostbyrne, Jiménez Alba (Zenodo 25015554) and the Belzedar94 community, and by Patel, and is listed here only as a control. The other positive controls in `positive_controls_gaia.csv` and Fig. 2 are also others' work: `420785642573832576` (first reported by Joshua Wolk on Skydex, `gaia-blackout-420`, 2026-12-02; Frostbyrne README highlight, 2026-12-07; `guillochon/gaia-eclipse-420`) and `5714152755501738368` (Jiménez Alba, Zenodo 25040263), `6847340813826419200` (Rhys Sullivan on Skydex, 2026-12-03; J. Apples, Zenodo 24912343), KIC 8462852 (Boyajian et al. 2016, MNRAS 457, 3988), TYC 2505-672-1 (Rodriguez et al. 2016, AJ 151, 123) and VVV-WIT-08 (Smith et al. 2021, MNRAS 505, 1992).

### 6.3 Morphology + BP/RP-sync completeness (renamed from "full-pipeline injection")

This test injects single Gaussian dips into 20 quiet Gaia baselines (G 13.5–16.2; `data/dip_injection_completeness.csv`). It simulates **only** the Stage-1 morphology cuts, BP/RP synchronisation and the G-mean cut.

It does **not** simulate:
- the `in_vari_*` flags
- the classifier-label and RCB vetoes, which removed 100% of control Stage-2A survivors
- the `time_duration` and astrometric cuts on the injected star

The numbers are therefore **upper limits** on completeness for the real strict path. Peak sensitivity (98–99%) is reached for 2–3 mag dips lasting ~200 d. Symmetric dips lasting 1,200 d are recovered at ≤ 1.3% (injected dips are placed at random, with t₀ uniform over 5–95% of the baseline, not centred). **Single 1.0-mag dips are recovered at 0% for every duration** (`range_mag_g_fov` ≥ 1.5 cannot be met). The search is therefore blind to stars like Rank 4 whose dips are only ~1.3 mag deep, unless, as for Rank 4, repeated dips and brightenings push the full range past 1.5 mag.

### 6.4 Comparison-star stability

28 brightness-matched comparison stars have Gaia MAD 0.0019–0.0055 mag. Their ASAS-SN ratios stay at 0.993–1.007× (Rank 2), 0.952–0.995× (Rank 3) and 0.916–1.075× in all 26 quarters (Rank 4).

---

## 7. Reproducibility and provenance

```bash
python scripts/reproduce_all.py          # 4 root CSVs + 2 main figures, offline, from ./data
```

`reproduce_all.py` now fails closed: missing inputs raise, and it has no default-True or default-CLEAR paths. The `novelty_summary` column of `candidates_ranked.csv` is built from `data/v3/survivor_novelty_v3.csv`. The v2 `data/catalog_novelty_matrix.csv` is kept only for the record and is **superseded**: its `CLEAR` rows for ASAS-SN `II/366`, arXiv and OpenAlex did not survive the v3 positive-control gates. The `physical_interpretation` and `caveats` strings are hand-written summaries of the tables cited in this report; the Rank 4 LS value and the Gaia ISM ratio are read from data.

Fetch scripts write downloads and scratch files to `_work/` inside the bundle (override with the `ONOFF_WORK` environment variable); figures go to `figures/`.

Derived tables and their scripts. All run offline by default; `--fetch` re-queries where offered.

| Table | Script |
|---|---|
| `data/periodogram_summary.csv` | `scripts/derive_periodogram_summary.py` (byte-identical) |
| `data/rank5_doy_pairs.csv` | `scripts/derive_rank5_doy_pairs.py` (byte-identical) |
| `data/gaia_bit128_summary.csv` | `scripts/derive_gaia_bit128_summary.py` (aggregate corrected to 1/3,462) |
| `data/r4_neowise_field_controls.csv` (+ raw inputs `data/r4_field_controls/`) | `scripts/derive_r4_neowise_field_controls.py` (separations corrected) |
| `data/tier_sensitivity_7cands.csv` | `scripts/derive_tier_sensitivity.py` (Lindegren+2021) |
| `data/v3/jitter_baseline.csv` | `scripts/v3_jitter_baseline.py` |
| `data/v3/cv_*`, `figures/cv_cmd.png` | `scripts/v3_cv_xray_uv.py`, reading the bundled Gaia DR4 TAP extracts in `data/v3/inputs/` (`tap_gaia_source.parquet`, `tap_ap_xp.parquet`). `cv_checks_ranks2_4.csv` is a dated live-query snapshot (2026-12-11); a re-run during the VizieR outage returned UNVERIFIED for some services, so the snapshot is kept |
| `data/v3/r4_neowise_image_*`, `figures/r4_neowise_images.png` | `scripts/v3_r4_neowise_images.py` |
| `data/v3/r4_w1_gaia_correlation*`, `r4_periodogram*` | `scripts/v3_r4_w1_gaia_correlation.py` |
| `data/v3/r1_colour_estimators.csv` | `scripts/v3_r1_colour_estimators.py` |
| `data/v3/archive_*`, `zenodo_archive_overlap.csv`, `skydex_overlap.csv`, `github_*` | `scripts/v3_novelty_archives.py` |
| `data/v3/survivor_novelty_v3.csv`, `novelty_service_gates_v3.csv`, `novelty_service_status_v3.csv` | `scripts/v3_novelty_failclosed.py` (per-request 75-s wall clock) |
| `data/v3/asassn_ii366_recheck.csv` (18:59Z, gate recorded), `asassn_ii366_recheck_1703Z.csv` | `scripts/v3_asassn_ii366_recheck.py` (merged into the fail-closed table when a row's `II/366` query failed) |
| `data/v3/survivor_novelty_v3_run1618Z.csv`, `novelty_service_gates_v3_run1618Z.csv`, `novelty_service_gates_v3_run1818Z.csv` (gates of the main run, from its log) | `scripts/v3_novelty_failclosed.py`, earlier gated run of the same day (cross-check, §1.2) |
| `data/v3/new_strict_5811…`, `figures/lc_5811690505027078400.png` | `scripts/v3_novelty_characterise.py`, `v3_novelty_5811_companion.py` |
| `data/v3/deepsearch_<sid>.csv`, `deepsearch_<sid>_service_log.csv`, `deepsearch_<sid>_vizier_all.csv` (the last only when the VizieR all-catalogue query succeeds; a failure is logged as UNVERIFIED) | `scripts/v3_novelty_deepsearch.py` |
| `data/v3/r4_dr4_entries.csv` | `scripts/v3_r4_dr4_entries.py` |
| `data/v3/r4_depth_and_jitter_split.csv` | `scripts/v3_r4_depth_and_jitter_split.py` |
| `data/v3/r1_gaia_ism_ratio.csv` | `scripts/v3_r1_gaia_ism_ratio.py` (needs `dustapprox`) |
| `data/v3/dasch_*` | `scripts/v3_dasch_plates.py` (needs `daschlab`, DOI 10.5281/zenodo.23574176) |
| `data/v3/small_fixes.csv` | `scripts/v3_small_fixes.py` |

**Tables without a generating script (stated limitation).** These v1–v2 tables came from interactive Gaia, IRSA and TESS queries that were not saved as scripts: `allwise_full_7cands`, `allwise_pos_7ctrls`, `cands_and_pos_unified_check`, `catwise_all_neighbors_15as`, `distances_and_dust_7cands`, `gaia_dr4_7cands`, `gaia_spurious_signal_7cands`, `neighbors_lt15_detailed`, `neighbors_lt15_summary`, `tess_sectors_7cands`, `comparison_stars_input`, `gaia_dr3_astrometry_8`, `vari_classifier_all`, and `data/v3/reexam_4860968432844716544.csv` (a hand-run re-examination). Every number they feed was re-derived live by the R6 referee, but they cannot be regenerated from the bundle.

Two v2 tables with no generating script (`allwise_cutout_stats.csv`, `twomass_neighbors_15as.csv`) were not used by any v3 result and have been removed from the bundle.

`scripts/sweep_allsky_candidates.py` now records `OK` or `UNVERIFIED` for every archive fetch, unpacks `.tar.gz`, never turns a malformed VizieR reply into `CLEAR`, and raises when a TAP batch fails. Its survivor-table novelty columns are superseded by `data/v3/survivor_novelty_v3.csv`. Two legacy scripts, `vet_catalogs_failclosed.py` and the `viz_cone`/SIMBAD path in `sweep_allsky_candidates.py`, can still write `CLEAR (0 hits)` for arXiv, ALeRCE and Zenodo without a positive control; both carry a header saying so, and nothing in v3 uses those outputs.

**Acknowledgements.** We thank and credit:
- Frostbyrne (Gaia DR4 Fading Stars, Zenodo 24943347), for Rank 1, the positive control and the bulk lists
- R. Patel / AvonLabs (Zenodo 25029512), for Rank 2 and the high-latitude dipper list
- Popinchalk et al. (2023), for the Tuc–Hor listing of `5811…`
- V. Mathur (Zenodo 25104243, 25104247), C. Buccellato, J. Wolk and D. Manastireanu, for contemporaneous 728670 work and the census
- J. Apples (Zenodo 24912343), for `684734…`
- David J. Alba (@noemascope), @vibecadding and the contributors to `Belzedar94/gaia-dr4-728670102601913728`, for the DASCH method and the 728670 work
- Olof Lindh (@lindh)
- Jiménez Alba (Zenodo 25015554, 25040263), for the 728670 and 571415 work used as positive controls
- Joshua Wolk (Skydex `gaia-blackout-420`) and guillochon (`gaia-eclipse-420`), for the 420785 control
- Rhys Sullivan (Skydex), for `684734…`
- S. Russell / Space Dealer (AS-038, Zenodo 25082061), R. Xu / Ryze-ai (Zenodo 25037381; lists Rank 5 as a discovery, Rank 1 in its stage-3 table), `luhne-1` and `antoine-olivier`, for public tables
- the Skydex maintainers

This work uses Gaia DR4 (ESA/DPAC), ZTF, ASAS-SN Sky Patrol V3, NEOWISE/AllWISE (IRSA), DASCH (Harvard College Observatory) via `daschlab`, eROSITA DR1, GALEX/GUVcat, SIMBAD, VizieR and VSX.
