# TOI-5013 Dynamical Eclipse Precession & TIC 13344668 b TESS Sector 98 Transit and Ephemeris

**Author:** Wayde Lyle, Independent (Isle of Man) - ORCID [`0009-0002-3379-4540`](https://orcid.org/0009-0002-3379-4540)  
**Date (UTC):** 2026-12-30  
**Data Boundary:** All flagship TESS photometry strictly `<= Sector 98` (zero Sectors 104-111 photometry anywhere in this repository; broader initial archive screening stopped at `<= Sector 103`).

---

## Summary of Verified Results

### 1. TOI-5013 (`TIC 287494667` / `Gaia DR4 5221224688997865344`): 1.54x Eclipse Depth Growth & Dynamical Precession in a Hierarchical Triple
- **Headline finding:** Fixed `1.5-px` TESS Target Pixel File (TPF) photometry across Years 5, 7, and 8 (Sectors 62-98) reveals monotonic **`1.54x` raw eclipse depth growth** (`5,570 +/- 241 ppm` -> `7,845 +/- 258 ppm` -> `8,590 +/- 295 ppm`, `7.63 sigma` significance; dilution-corrected fixed `1.5-px` depths `7,540 +/- 472 ppm` -> `10,591 +/- 310 ppm` -> `11,853 +/- 433 ppm`, `1.369x` neighbor RP factor) and eclipse duration broadening (`T14 = 2.39 -> 2.62 h` raw; `2.47 -> 2.76 h` dil-corr), driven by nodal precession of an `8.989 d` grazing eclipsing binary (`Ba + Bb`) perturbed by a `1,383 d` Gaia DR4 outer companion (`Star A`).
- **Precession & dynamics:** Grazing limb-darkened fits yield `db/dt = -0.0287 +/- 0.0032 yr^-1` (joint MCMC `-0.0279 +0.0049/-0.0070 yr^-1`; 274-bin light-curve `chi2 = 253.4` vs `769.7` constant geometry). 20,000-yr REBOUND 3-body integrations survive on both prograde inclination solutions: `i_mut ~ 23-24 deg` (dynamically quiescent, `e_in,max = 0.0015-0.002`) and `i_mut ~ 67-69 deg` (gravitationally bound, but excites Newtonian von Zeipel-Lidov-Kozai eccentricity cycles to `e_in,max ~ 0.85` unless quenched by GR/tides).
- **7-year light-travel-time (LTTE) timing & prior art:** Across 52 canonical TESS epochs (S6-S98), fixed-Gaia-orbit timing gives `chi2 = 38.2` (Star B) vs `126.4` (Linear) and `429.6` (Star A, published node), with a 10,000-trial wrong-orbit null yielding `p = 0.0064` vs linear (`p = 0.0230` vs quadratic). Joint astrometry + Gaia epoch RV (Student-t3) + timing MCMC yields `Delta BIC = 92.0` (`Delta ln Z = 45.2`) vs Linear and `Delta BIC = 133.6` (`Delta ln Z = 69.3`) vs published-node Star A (where Star A incurs timing `chi2 = 74.5` plus astrometry `chi2 = 94.2`, vs Star B timing `33.9` and astrometry `0.07`). Star-B attribution remains conditional on Gaia RV outlier treatment (`-146.78 +/- 9.57 km/s` outlier weakens Gaussian+jitter node separation) and spectral blending (`8.989 d` RV term `K = 13.1 km/s`); ground spectroscopy resolving `Ba` (`K_Ba ~ 35 km/s`) is decisive.
- **Prior-art credits:** Gaia DR4 NSS/RVS outer orbit (`1,382.8 d`), Zenodo `10.5281/zenodo.25640079` and Skydex PR `#3765`, Bayesian Exoplanets EB flag (`2026-11-19`, `P_binary = 0.981`), `munimtechnologies/gaia-orbit-transits` unverified 8.99-d RV fit, and Diogo Semedo (`2026-12-28`, DOI `10.5281/zenodo.25730884`) unpromoted timing fit (`16` chunks, `5` seasons, `obs_s = -1.2076 +/- 0.2497`, `dchi2_lin = 1301.0`, `dchi2_quad = 103.2`, `is_true_det_quad = false`, `p = 0.08262`).

![TOI-5013 Synthesis Figure](figures/fig1_toi5013_triple_synthesis.png)

### 2. TIC 13344668 b (`Gaia DR4 2954369296952014976` / `Gaia-BDASOI-00953`): Unreported TESS S98 Transit, Unique `N = 18` Period & 2027-01-10 Geocentric Prediction
- **Headline finding:** Recovery and pixel-level validation of an **unreported TESS Sector 98 second transit** (`2.372 +/- 0.100%` joint depth, `2.406%` Sky-PCA; `T14 = 3.385 +/- 0.100 h`; S5 vs S98 agreement `0.32 sigma` depth, `0.00 sigma` T14; difference-image peak at exact pixel `(13, 13)`, `0.061 px` / `1.29"` from Gaia WCS; `10/10` comparison stars flat), missed by QLP solely due to high-background bitmask `0x60000000` on `129/129` in-transit cadences while raw FFI `QUALITY == 0`. Nonparametric moving-block sector-maximum bootstraps across three block lengths (`93, 187, 373 min`) yield **`0/40,000` exceedances (`p < 7.49e-5`, 95% upper bound; `Z_rms = 9.42 sigma`)**.
- **Unique `N = 18` orbital period:** Combining S5 (`BJD_TDB 2458445.04560 +/- 0.00134`) and S98 (`BJD_TDB 2460991.26843 +/- 0.00269`) uniquely locks **`N = 18`**, **`P = 141.45682 +/- 0.00017 d`** (`~1,260x` period uncertainty collapse vs Gaia DR4 `141.671 +/- 0.200 d`; `4,252x` vs Subjak et al. arXiv v1 `141.77 +0.72/-0.63 d`). `N = 17` (`149.778 d`) is triple-ruled out by flat Sector 32 raw FFI photometry (`-0.111 +/- 0.065%`, killing a `2.4%` transit at `38.8 sigma`), Gaia DR4 (`+40.5 sigma`), and Subjak v1 FEROS (`+11.1 sigma`); `N = 19` (`134.012 d`) is ruled out at `-38.3` / `-12.3 sigma`.
- **Immediate falsifiable next transit (corrected geocentric LTT UTC):** **`BJD_TDB 2461415.638905 +/- 0.003152`** -> **`2027-01-10 03:14:51 UTC +/- 4.54 min`** (geocentric, removing barycentric light-travel time `+241.61 s` and `TDB - UTC = +69.184 s`; ingress `T1 = 01:33:17 UTC`, egress `T4 = 04:56:24 UTC`). All six 2027-2028 epochs (`k = 21..26`) with exact barycentric-to-geocentric LTT conversions are provided in [`data/transit_predictions_2027_2028.csv`](data/transit_predictions_2027_2028.csv).
- **Consistent dynamical mass check & prior art:** Independent joint Gaia DR4 (`102` FoV AL transits + `51` RVS) + dual-transit modeling yields `m2 = 76.50 +5.24/-4.95 M_Jup` to `78.28 +5.26/-5.53 M_Jup` (`76.93 M_Jup` at Gaia `M1 = 0.676 M_sun`), straddling the `[Fe/H] = -0.20` hydrogen-burning minimum mass (`~77-79 M_Jup`, BD-VLMS transition companion). This mass is presented strictly as a consistent independent check, not a headline gain: Subjak et al. (`A&A 709, A130`, DOI `10.1051/0004-6361/202558244`; `arXiv:2602.02836v1`) discovered the S5 transit and FEROS orbit (note: Tables A.1-A.2 of the refereed A&A version returned HTTP 403 and were unread); Hewitt & Carmichael (`arXiv:2612.27380`) cite `75.70 +5.40/-5.00 M_Jup` to Subjak et al.; `derek/transit-trials` PR `#832` (`TTS-0229`, `TTS-0320`, 2026-12-19) previously matched S5 to the Gaia DR4 orbit; and Skydex PR `#3515` listed a `70.9 M_Jup` DR4 mass row.

![TIC 13344668 b Synthesis Figure](figures/fig2_tic13344668_bd_synthesis.png)

---

## Corrected Geocentric Transit Ephemeris for `TIC 13344668 b` (`k = 21..26`)

| Epoch `k` | `BJD_TDB` Mid-Transit | `+/- 1-sigma` (min) | Bary-to-Geo LTT (s) | Corrected Geocentric UTC Mid-Transit | Ingress (`T1`) UTC | Egress (`T4`) UTC |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **21** | `2461415.638905` | `4.54` | `+241.61` | **`2027-01-10 03:14:51 UTC`** | `2027-01-10 01:33:17 UTC` | `2027-01-10 04:56:24 UTC` |
| 22 | `2461557.095729` | `4.76` | `-308.19` | `2027-05-31 14:21:50 UTC` | `2027-05-31 12:40:17 UTC` | `2027-05-31 16:03:23 UTC` |
| 23 | `2461698.552553` | `4.99` | `+202.24` | `2027-10-20 01:11:09 UTC` | `2027-10-19 23:29:36 UTC` | `2027-10-20 02:52:42 UTC` |
| 24 | `2461840.009377` | `5.21` | `-28.50` | `2028-03-09 12:12:49 UTC` | `2028-03-09 10:31:16 UTC` | `2028-03-09 13:54:23 UTC` |
| 25 | `2461981.466200` | `5.44` | `-189.46` | `2028-07-28 23:13:20 UTC` | `2028-07-28 21:31:47 UTC` | `2028-07-29 00:54:53 UTC` |
| 26 | `2462122.923024` | `5.67` | `+292.06` | `2028-12-17 10:03:08 UTC` | `2028-12-17 08:21:35 UTC` | `2028-12-17 11:44:41 UTC` |

---

## Repository Structure & Verification

```text
paper/MANUSCRIPT.md                         Full technical manuscript and prior-art accounting
data/toi5013_synthesis.json                 Reconciled TOI-5013 timing, depth, precession, and prior-art JSON
data/toi5013_timing_canonical.csv           52 canonical TESS eclipse epochs (S6-S98, max_sector = 98)
data/toi5013_depth_duration.csv             Raw and dilution-corrected fixed-aperture + QLP + PRF depths
data/toi5013_ephemeris_2027.csv             40 future 2027 TOI-5013 ground-based eclipse predictions
data/tic13344668_synthesis.json             Reconciled TIC 13344668 b transit, ephemeris, and mass-check JSON
data/transit_predictions_2027_2028.csv      Corrected geocentric LTT UTC ephemeris for k = 21..26
data/tic13344668_s32_cycle_check.csv        Cycle-count alias elimination table (N = 16..20)
figures/fig1_toi5013_triple_synthesis.png   Publication synthesis figure for TOI-5013 (<= 150 KB)
figures/fig2_tic13344668_bd_synthesis.png   Publication synthesis figure for TIC 13344668 b (<= 150 KB)
figures/generate_figures.py                 Figure regeneration & optimization script
verification/verify_all.py                  Pure Python stdlib end-to-end verification & hostile-control suite
SHA256SUMS                                  Cryptographic checksums for all tracked artifacts
```

Run the standalone pure-stdlib verifier (requires only Python 3.9+, zero third-party packages):

```bash
python3 verification/verify_all.py
```

Verify file integrity:

```bash
shasum -a 256 -c SHA256SUMS
```
