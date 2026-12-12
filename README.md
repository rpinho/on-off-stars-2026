# Gaia DR4 'On/Off' and High-Latitude Dusty Dippers (2026), v3

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25106970.svg)](https://doi.org/10.5281/zenodo.25106970)

An all-sky search of Gaia DR4 `VariSummary` (`1,788 / 1,788` shards, `403,061,676` sources) for stars with deep, long-lived dimming, followed by multi-survey vetting and a prior-art audit.

## Result

- **Lead new candidate: Gaia DR4 `5362426995896831104` (Rank 4).** It survives the strict path. Gaia DR4's automated pipeline lists it (`vari_rotation_modulation`, `vari_short_timescale`, `spurious_signal`, `vari_unsupervised`, and an `ap_emission` accretion-model fit that is not an emission detection), but we found no variability report, community listing or repository for it. The fail-closed check covers all 37 survivors (`data/v3/survivor_novelty_v3.csv`).
  - Distance 3.7 kpc, height |Z| ≈ 712 pc. It passes the height tier under every astrometric model.
  - Recurrent Gaia dips up to 1.3 mag below the median (1.68 mag peak-to-peak), and ASAS-SN dips in 2021–22 while comparison stars stay steady.
  - NEOWISE W1/W2 variability, verified at image level and moderately anticorrelated with the optical.
  - A strong W3 excess.
  - Its nature is undetermined. The signatures are dust-like, but two catalogued CVs in our own sample share its colour, W3 excess or colour slope. So it is either a dust-dimmed star or a quiet (low-state) cataclysmic variable, and we leave that open. The CV case is not excluded: there is no UV coverage and the X-ray limit is weak. Spectroscopy, or a Swift snapshot, will decide.
  - Harvard DASCH plates from 1898–1949 reach only the star's brightness, so the result is inconclusive.
- **`5811690505027078400`**, a strict survivor that v2 wrongly called "known". It is an M dwarf at 119 pc with deep chromatic Gaia dips. **Popinchalk et al. (2023, ApJ 945, 114)** list it as a candidate member of the ~40-Myr Tucana–Horologium association, so it may be young. Gaia DR4 already lists it as a flaring and short-timescale variable with a low-confidence 2.71-d rotation period, and two community tables list it (S. Russell / Space Dealer AS-038, Zenodo 25082061; R. Xu / Ryze-ai, Zenodo 25037381), plus control tables in `luhne-1/gaia-dr4-wide-binaries-ccg` and `antoine-olivier/gaia-dr4`. We characterise its dips; we do not claim it as a discovery.

## Prior art, credited

- **Rank 1, `2241990009599974656`:** first reported by **Frostbyrne (2026-12-07), Gaia DR4 Fading Stars, Zenodo 24943347**. R. Xu / Ryze-ai also lists it (Zenodo 25037381, stage-3 table). We add forced-PSF ZTF colours (chromatic: shallower than ISM in ZTF, consistent with ISM in Gaia BP−RP at 95%), deblended NEOWISE and a partial recovery in 2025.
- **Rank 2, `6808071240643214976`:** **Patel (2026), Zenodo 25029512**. Ours is an independent confirmation. Patel's tables contain 14 of our 38 survivor rows (12 in the candidate and IR tables, 2 in an alert reference table).
- **`728670102601913728`:** our positive control. Credit goes to Frostbyrne, **David J. Alba (@noemascope; Jiménez Alba 2026, Zenodo 25015554)** and the community repo `Belzedar94/gaia-dr4-728670102601913728`, whose DASCH plate method we adopted. They found dimming already in 1935. Mathur (2026, Zenodo 25104243) credits C. Buccellato, J. Wolk and D. Manastireanu and predicts the next dips near 2027 February–March. A 108.6-d model by @vibecadding with a test around 2026-12-28 is from X posts, not the repository.
- **Other positive controls:** `420785642573832576` (first reported by Joshua Wolk on Skydex, 2026-12-02; Frostbyrne's README highlight; `guillochon/gaia-eclipse-420`), `5714152755501738368` (Jiménez Alba 2026, Zenodo 25040263), `6847340813826419200` (Rhys Sullivan on Skydex; J. Apples, Zenodo 24912343), KIC 8462852 (Boyajian et al. 2016), TYC 2505-672-1 (Rodriguez et al. 2016) and VVV-WIT-08 (Smith et al. 2021).
- **Contemporaneous:** V. Mathur's census of all 403M Gaia DR4 variability summaries (Zenodo 25104247), posted after our scan. It does not mention any of our objects.
- **`2536139400439072384`** (Olof Lindh, @lindh): not in our sweep, so there is no overlap. Frostbyrne already lists it.
- **Rank 5, `5830729339150263040`:** already in R. Xu / Ryze-ai's curated gold/silver discovery list (Zenodo 25037381). It is unconfirmed (Gaia-only, blended).
- **Ranks 3, 6, 7:** in Frostbyrne's bulk candidate lists, but not characterised there. Rank 3 is exploratory, Rank 6 is unconfirmed Gaia-only, and Rank 7 is excluded.

## Limitations

- Rank 4 is a candidate. Without a spectrum we cannot tell a dust-dimmed star from a low-state CV.
- The search cannot find single dips shallower than ~1.5 mag: 1.0-mag dips are recovered at 0% (REPORT §6.3).
- VizieR went down during the final novelty run, so ASAS-SN `II/366` is unverified for 15 of 38 rows and VSX for 9. Rank 4 and `5811…` were fully verified; an earlier gated run from the same day is bundled as a cross-check (REPORT §1.2).
- Thirteen v1–v2 tables come from interactive queries with no saved script (REPORT §7). Their numbers were re-derived independently by the referee, but they cannot be regenerated from the bundle.
- Two legacy scripts can still write ungated `CLEAR` results; v3 does not use them.
- TNS, ADS, Lasair and GitHub code search need keys we did not have, so they are unverified for every object.
- This report was checked by six rounds of blind referee review (the last on 2026-12-11) but is not peer-reviewed.

## Seed sensitivity

A self-audit of our releases for random numbers reported as data ([agent-science-rng-self-audit](https://github.com/rpinho/agent-science-rng-self-audit)) re-ran the random steps here with three new seeds. The candidate involves no random step, and the dip-injection completeness stays at 0% for 1.0-mag dips and 97–100% at the peak when the injections are re-seeded. Two quoted statistics depend on the seed and are now given as ranges over the four seeds tested (2026-12-12): the r−i colour-change significance is 2.7–6.7σ, not 3.5–6.7σ, and the parity-preserving permutation p is ≤ 4×10⁻⁴, not ≤ 2×10⁻⁴.

## Contents

- [`REPORT_ON_OFF_STARS.md`](./REPORT_ON_OFF_STARS.md): the full report, including the novelty audit (§2) and the Rank 4 tests (§5.2).
- [`candidates_ranked.csv`](./candidates_ranked.csv): Ranks 1–7, with tiers `Lead_New_Candidate`, `PriorArt_Frostbyrne_2026_Characterisation`, `Independent_Confirmation_Zenodo_25029512`, `Exploratory_Characterisation`, `Supplementary_GaiaOnly` and `Excluded_Fails_Z_Tier`.
- `positive_controls_gaia.csv`, `negative_controls_gaia.csv`, `comparison_stars_summary.csv`, `fig1_on_off_lightcurves.png`, `fig2_color_and_controls.png`.
- `figures/`: NEOWISE difference images for Rank 4, the CV comparison plot, and the `5811690505027078400` light curve.
- `data/`: bundled light curves and tables. `data/v3/` holds the v3 checks (fail-closed novelty, archive scans, CV test, NEOWISE images, DASCH, jitter baseline, colour estimators).
- `scripts/`: [`reproduce_all.py`](./scripts/reproduce_all.py) (offline) plus every fetch and derivation script (REPORT §7). Fetch scripts write downloads to `_work/` inside the bundle (or to `$ONOFF_WORK`).

## Reproduce

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install numpy pandas scipy astropy pyarrow requests matplotlib  # fetch scripts also use astroquery, daschlab, dustapprox
python scripts/reproduce_all.py
```

## AI assistance

The search, analysis, code and text were produced by AI agents (Anthropic Claude models) working under the author's direction. The numbers were reproduced by the bundled scripts (`scripts/reproduce_all.py` regenerates the main tables and figures offline) and by six rounds of independent blind AI referee review, the last of which re-derived the Rank 4 results from live public data. The work has not been peer-reviewed.

## License and citation

Code and tables: MIT (`LICENSE`). Text and figures: CC-BY-4.0 (`LICENSE-docs`). Survey data keep their providers' terms. How to cite: `CITATION.cff` (DOI [10.5281/zenodo.25106970](https://doi.org/10.5281/zenodo.25106970)). Repository: https://github.com/rpinho/on-off-stars-2026
