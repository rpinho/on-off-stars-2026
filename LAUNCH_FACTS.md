# Launch facts: On/Off Stars v3.2

Source of truth for launch posts. Every number below is in the bundle; check here before writing anything.

## The finding, in one sentence

In an all-sky search of 403 million Gaia DR4 variability summaries, we found one new candidate star, Gaia DR4 `5362426995896831104`, about 3.7 kpc away and ~0.7 kpc above the Galactic plane. It dims by up to 1.3 mag in repeated dips, and its nature is still open: it is either a dust-dimmed star or a quiet (low-state) cataclysmic variable.

## Numbers and where they come from

| Fact | Value | Source in bundle |
|---|---|---|
| Sources searched | 403,061,676 Gaia DR4 `VariSummary` rows, 1,788/1,788 shards | REPORT §1.1, `allsky_sweep_summary.csv` |
| Funnel | 3,033 → 826 → 177 → 26 strict survivors (+11 relaxed) | REPORT §1.1 |
| What the 37 survivors are | Mostly known variables (20 of 26 strict), many of them catalogued CVs; 2 strict rows with no prior claim | REPORT §1.2 |
| Position | RA 165.449359°, Dec −48.116754° (l = 284.70°, b = +10.84°) | `candidates_ranked.csv` |
| Distance, height | ~3.7 kpc; \|Z\| = 712 pc (−67/+83) | REPORT §3, `candidates_ranked.csv` |
| Gaia dips | Up to 1.32 mag below median G = 16.28 (deepest 2019.04); 1.68 mag peak-to-peak | REPORT §5.2.1, `data/v3/r4_depth_and_jitter_split.csv` |
| Ground-based dips | ASAS-SN g flux 0.667 → 0.174 mJy (2021 Q1) and 0.236 mJy (2022 Q1); comparison stars steady (0.92–1.08×) | REPORT §5.2.1 |
| Infrared | NEOWISE W1/W2 variability checked at image level; strong W3 excess (Ks−W3 = 3.57, 18σ) | REPORT §5.2.3, §5.2.5 |
| IR vs optical | Moderate anticorrelation: Spearman ρ = −0.83 to −0.94 (ASAS-SN g, 12–14 visits); cyclic-shift p ≥ 0.14 | REPORT §5.2.4, `data/v3/r4_w1_gaia_correlation.csv` |
| Prior claims found | None. Checked: 29 Zenodo records, Skydex (4,498 files), 141 GitHub repos, SIMBAD, VSX, ASAS-SN, ALeRCE, arXiv, Gaia alerts. The blind referee independently checked 52 Zenodo records and 175 repos and found none. | REPORT §2, R6 referee |
| Gaia's own pipeline | Lists it automatically in `vari_rotation_modulation`, `vari_short_timescale`, `spurious_signal`, `vari_unsupervised` and an `ap_emission` model fit | REPORT §2.1 |
| Historic plates | Harvard DASCH 1898–1949: inconclusive (the star is at the plate limit) | REPORT §5.2.6 |
| Review | Six rounds of blind AI referee review; the last (R6) confirmed the novelty and reproduced the Rank 4 numbers from live data. Not peer-reviewed. | REPORT header |

## Caveats (say at least the first two)

- It is a **candidate**. Only a spectrum can tell a dust-dimmed star from a low-state CV. Two catalogued CVs in our own sample look like it in colour and infrared.
- Part of its Gaia variability could be scan-related (`spurious_signal` entry); the ASAS-SN dips are independent of Gaia.
- The search can't see single dips shallower than ~1.5 mag.
- VizieR was down during the final catalogue run; Rank 4 was fully checked before that.

## Credit (name these people)

- **Rank 1 `2241990009599974656` is Frostbyrne's** (Gaia DR4 Fading Stars, Zenodo 24943347, 2026-12-07). We only added follow-up colours and NEOWISE.
- **Rank 2 `6808071240643214976` is Patel's** (Zenodo 25029512). Ours is an independent confirmation.
- **Rank 5** is in R. Xu / Ryze-ai's curated list (Zenodo 25037381).
- **`5811690505027078400`**: listed by Popinchalk et al. 2023 (ApJ 945, 114) as a candidate Tucana–Horologium member, by Gaia DPAC, and by S. Russell / Space Dealer (Zenodo 25082061) and R. Xu / Ryze-ai.
- **Positive control `728670102601913728`**: Frostbyrne; David J. Alba (@noemascope; Zenodo 25015554) and the `Belzedar94` community repo, whose DASCH plate method we adopted; David Jiménez Alba's Skydex entry; V. Mathur (Zenodo 25104243) with C. Buccellato, J. Wolk and D. Manastireanu.
- **Other controls**: `420785…` (Joshua Wolk on Skydex first, 2026-12-02; Frostbyrne; `guillochon`), `571415…` (Jiménez Alba, Zenodo 25040263), `684734…` (Rhys Sullivan on Skydex; J. Apples, Zenodo 24912343), KIC 8462852 (Boyajian et al. 2016), TYC 2505-672-1 (Rodriguez et al. 2016), VVV-WIT-08 (Smith et al. 2021).
- **Same-day independent census**: V. Mathur, Zenodo 25104247 (it does not include our star).
- Olof Lindh (@lindh) posted `2536139400439072384` the same day; it is not in our sweep.

## Do not say

- "discovered" or "new" about Rank 1 (Frostbyrne's), Rank 2 (Patel's), Rank 5 (Ryze-ai's list), `5811…` or `728670…`.
- "discovery" or "confirmed" about Rank 4. Say "new candidate".
- "dust cloud", "planet", "alien", "megastructure" or "Dyson" about Rank 4. Its nature is open.
- That it is a young star or a YSO (log g ≈ 3.7, far from the plane).
- That it is "unknown to Gaia" (Gaia's pipeline lists it automatically) or "unlisted anywhere". Say "no prior report or claim we could find".
- That Hα shows emission (the measurement is uninformative).
- "peer-reviewed" or "published in a journal". Say "refereed by a blind AI referee, not peer-reviewed".
- That we predicted or tested the 728670 dip dates; those are other people's work.
- Anything about the Vinge OnOff star being real or explained. Rank 4 is not an OnOff star (see below).

## Links

- Repo: https://github.com/rpinho/on-off-stars-2026
- DOI: https://doi.org/10.5281/zenodo.25106970 (v3.2.1; v3.2 was 10.5281/zenodo.25106902; concept DOI, always latest: 10.5281/zenodo.25106901)
- Skydex PR: https://github.com/macrogrants/skydex/pull/513 (preview https://skydex.org/pr/513; after merge https://skydex.org/gaia-dr4-5362426995896831104)
- Prior art: zenodo.org/records/24943347 (Frostbyrne), zenodo.org/records/25029512 (Patel)

## Media

| File | What it is | Lead Post 1? |
|---|---|---|
| `media/rank4_field_dss2_color_6arcmin.jpg` | Real sky: DSS2 colour, 6′ field centred on Rank 4 (G = 16.3, the faint star at centre). Credit: DSS2 (STScI/AURA, via CDS hips2fits). | **Yes**, the only non-chart image. It is static and the star doesn't stand out, so add a centre marker in the edit. |
| `fig1_on_off_lightcurves.png` | Light curves (matplotlib) | No, use later in the thread |
| `fig2_color_and_controls.png` | Controls and colours (matplotlib) | No |
| `figures/r4_neowise_images.png` | NEOWISE difference images (matplotlib) | No; a good receipts image |
| `figures/cv_cmd.png`, `figures/lc_5811690505027078400.png` | Charts (matplotlib) | No |

**No cinematic loop exists**, and **no sci-fi illustration of our own exists**. Nothing in the bundle is made for the Vinge angle; it needs a new illustration (no book covers).

### Sci-fi vs reality (for the Vinge angle; check the novel before quoting)

- *A Deepness in the Sky* (Vernor Vinge, 1999) centres on the "OnOff" star, which shines for a few decades and then goes almost dark for about two centuries.
- Reality: Rank 4 doesn't switch off. It dims by up to ~1.3 mag (to roughly a third of its light) in dips lasting weeks to months, then recovers, on a variable baseline.
- Our project name "On/Off" is a nod to the novel, not a claim that we found one.
