# Dynamical Eclipse Precession in the Hierarchical Triple TOI-5013 and an Unreported TESS Sector 98 Transit and Ephemeris for TIC 13344668 b

**Author:** Wayde Lyle  
**Affiliation:** Independent (Isle of Man)  
**ORCID:** `0009-0002-3379-4540`  
**Date (UTC):** 2026-12-30

---

## Abstract

We report two verified time-domain discoveries obtained by combining ESA Gaia Data Release 4 (DR4) non-single-star astrometric and spectroscopic solutions with public TESS photometry restricted strictly to Sectors `<= 98` (zero Sectors 104-111 photometry). First, we identify monotonic **`1.54x` fixed `1.5-px` raw eclipse depth growth** (`5,570 +/- 241 ppm` in Year 5 to `8,590 +/- 295 ppm` in Year 8, `7.63 sigma`; dilution-corrected `7,540 +/- 472` to `11,853 +/- 433 ppm`) and duration broadening in the `8.989 d` eclipsing binary **TOI-5013** (`TIC 287494667` / `Gaia DR4 5221224688997865344`), caused by nodal precession (`db/dt = -0.0287 +/- 0.0032 yr^-1`) within its `1,383 d` Gaia DR4 hierarchical triple orbit. Across 52 TESS eclipse epochs (2018-2026), light-travel-time delays match the outer orbit (`chi2 = 38.2` vs `126.4` linear and `429.6` published-node Star A; wrong-orbit null `p = 0.0064` vs linear, `p = 0.0230` vs quadratic), with host attribution to Star B remaining conditional on Gaia epoch radial-velocity outlier treatment and spectral blending pending ground spectroscopy. Second, we recover an **unreported TESS Sector 98 second transit** of the eccentric (`e ~ 0.73-0.76`) hydrogen-burning-boundary companion **TIC 13344668 b** (`Gaia DR4 2954369296952014976` / `Gaia-BDASOI-00953`, originally discovered from a single Sector 5 transit by Subjak et al. 2026). Missed by QLP solely because `129/129` in-transit cadences carry high-background bitmask `0x60000000` while raw FFI `QUALITY == 0`, the Sector 98 transit matches Sector 5 to `0.32 sigma` in depth (`2.372 +/- 0.100%` joint) and `0.00 sigma` in duration (`3.385 +/- 0.100 h`), localizes to `(13, 13)` (`0.061 px` from Gaia WCS), and yields `0/40,000` exceedances across three moving-block sector-maximum bootstraps (`p < 7.49e-5`, 95% upper bound; `Z_rms = 9.42 sigma`). Combining Sector 5 and Sector 98 uniquely locks `N = 18` orbital cycles, collapsing the orbital period to **`P = 141.45682 +/- 0.00017 d`** (`~1,260x` tighter than Gaia DR4; `4,252x` tighter than Subjak et al. arXiv v1), ruling out `N = 17` at `38.8 sigma` via flat Sector 32 FFI photometry, and forecasting the next geocentric transit at **`2027-01-10 03:14:51 UTC +/- 4.54 min`** (`BJD_TDB 2461415.638905 +/- 0.003152`). Independent joint Gaia DR4 + dual-transit modeling yields `m2 = 76.5-78.3 M_Jup`, consistent with the `75.70 +5.40/-5.00 M_Jup` mass cited in Hewitt & Carmichael (`arXiv:2612.27380`).

---

## 1. Survey Scope, Selection Limits & Archive Compliance

This investigation screened public ESA Gaia DR4 astrometric/spectroscopic binaries (`175,962` orbits with `significance >= 12` narrowed to `35,704` dark substellar solutions and `879` edge-on geometries, of which `672` unique sources across `2,267` TESS light-curve files and `51,585` live days were searched) alongside `575` eclipse/transit-timing evaluations across `475` unique TESS Input Catalog (TIC) targets and `13` Kepler short-cadence (`1-min`) + TESS 15-year hot-Jupiter baselines.

- **Data embargo compliance:** Both flagship discoveries and all stored TESS FITS/pixel datasets strictly satisfy **`max_sector_photometry = 98`** (last observed timestamp `BJD_TDB 2461045.24` for `TOI-5013` and `BJD_TDB 2461045.87` for `TIC 13344668`). Initial screening of non-flagship targets evaluated public TESS sectors up to `Sector 103`. **Zero TESS Sectors 104-111 photometry** was downloaded, inspected, or used anywhere in this study.
- **Selection limits for the edge-on substellar transit null:** The edge-on dark-companion search achieved `75-79%` injection-recovery completeness at `1%` transit depth (expecting `~1.9` transiting companions and recovering `1`, `TIC 13344668 b`). This null statement applies strictly within our selection domain: **Gaia DR4 orbital `significance >= 15` (entry pull `>= 12`), `G <= 13.5 mag`, and `P <= 1,200 d`**. Notably, Espinoza-Retamal et al. (2026-12-22, `arXiv:2612.37751`) reported two Gaia DR4 transiting brown dwarfs (`TIC 155947147 b` at `85.6 d`, `TIC 393229954 b` at `108.3 d`) outside this target list (`TIC 155947147` has DR4 `significance = 6.9`, below our `>= 12` pull floor).
- **Short-cadence hot-Jupiter timing null:** `0/13` confirmed single hot Jupiters spanning `13.9-15.2 yr` (`Kepler` 1-min short cadence + `TESS`) exhibit statistically significant orbital decay or TTVs after eliminating `29.4-min` Kepler long-cadence ingress/egress undersampling artifacts (`Kepler-6 b`, `Kepler-8 b`, `Kepler-43 b` all collapsed from `dBIC = 76-186` to `dBIC < 7` at 1-min cadence).
- **Rejected candidates & watchlist:** Across the full screening campaign, `28` named candidate objects were rejected (prior-art overlaps, Gaia DR4 `nss_masses` duplicates without new data, eclipsing/non-periodic dips, catalog duration mismatches, or Kepler long-cadence artifacts), and `TOI-4614.01` (`TIC 408809625`) was left unpromoted on a watchlist because its `1.0-px` fixed-aperture depth drop reached only `4.4 sigma` (below our `5 sigma` threshold) and timing `FAP = 0.104`.

---

## 2. Flagship 1: `TOI-5013` (`TIC 287494667` / `Gaia DR4 5221224688997865344`)

### 2.1 System Overview & Prior-Art Disclosures

`TOI-5013` (`RA = 123.632840 deg`, `Dec = -72.245003 deg`, `G = 13.09`, `parallax = 0.7814 +/- 0.0068 mas`) is listed on ExoFOP-TESS as a planet candidate (`TOI 5013.01`, `P = 8.989 d`). We classify the system strictly as a **dynamically precessing hierarchical triple star `A + (Ba + Bb)`** with zero planet claim. Prior public components are explicitly credited:
1. **Gaia DR4 outer orbit:** `nss_two_body_orbit` (`P = 1382.79 +/- 19.72 d`, `e = 0.0839 +/- 0.0316`, `i = 95.39 +/- 0.77 deg`, `omega_A = 304.85 +/- 17.20 deg`, `a0 = 0.7400 +/- 0.0122 mas`, `significance = 60.7`), `rvs_two_body_orbit` (`P = 1387.94 +/- 24.57 d`, `omega_A = 300.72 +/- 12.24 deg`, `K1 = 11.67 +/- 2.65 km/s`), and two-body `nss_masses` (`m1 = 1.198 M_sun`, `m2 = 1.048 M_sun`, `fluxratio = 0.236`).
2. **Catalog & community records:** Bayesian Exoplanets (`tess_ebs.csv`, 2026-11-19, `P_binary = 0.981`, `P = 8.989395 d`) flagged the `8.99 d` signal as an eclipsing binary; `munimtechnologies/gaia-orbit-transits` (2026-12-15) tabulated an unverified `8.99 d` Gaia RV fit (`K = 19.7 +/- 5.9 km/s`); and Zenodo `10.5281/zenodo.25640079` / Skydex PR `#3765` (2026-12-25) listed the Gaia DR4 `1,382.8 d` stellar outer orbit in a catalog table.
3. **Unpromoted timing fit (Semedo 2026-12-28, DOI `10.5281/zenodo.25730884`):** Although the text of Zenodo `25730884` discusses `TOI-182` and `TOI-2030` and does not name `TOI-5013`, its reproducibility archive (`results/gate_g1_full.json`) contains a computed, unpromoted timing fit for `5013.01` over `16` time chunks across `5` seasons with scale `obs_s = -1.2076 +/- 0.2497` (matching our Star-B sign), `dchi2 = 1301.0` vs linear, `dchi2 = 103.2` vs quadratic, `is_true_det_quad = false`, and wrong-orbit null `p = 0.08262` (`350` trials).

No prior publication or archive record reports the `1.54x` fixed-aperture eclipse depth growth, eclipse duration broadening, impact-parameter drift `db/dt`, nodal precession, or promoted joint dynamical architecture presented below.

### 2.2 Fixed 1.5-px Eclipse Depth Growth & Nodal Precession

To rule out TESS pipeline aperture changes or variable crowding (`CROWDSAP` actually decreased from `0.78-0.80` in Year 5 to `0.71-0.73` in Year 8, which would dilute rather than deepen an unprecessing eclipse), we extracted fixed `1.5-px` circular apertures centered on the proper-motion-propagated Gaia WCS position across all 13 SPOC 120-s Target Pixel Files (Sectors 62-98) and separately evaluated the neighbor RP dilution factor (`1.369x`, dominated by `Gaia DR4 5221224688997866496` at `11.34"`). Both raw and dilution-corrected depths are reported separately in Table 1.

| Season | Sectors | Raw Fixed `1.5-px` Depth (ppm) | Dil-Corr Fixed `1.5-px` Depth (ppm) | PDCSAP Depth (ppm) | PRF Diff Depth (ppm) | Raw `T14` (h) | Dil-Corr `T14` (h) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Y1 (QLP) | S2-S13 | -- | `1,700 +/- 677` (QLP) | -- | -- | -- | `2.11 +/- 0.74` |
| Y3 (QLP) | S29-S39 | -- | `5,036 +/- 520` (QLP) | -- | -- | -- | `2.11 +/- 0.31` |
| **Y5** | S62-S69 | **`5,570 +/- 241`** | **`7,540 +/- 472`** | `7,272` | `7,818 +/- 310` | `2.39 +/- 0.10` | `2.47 +/- 0.13` |
| **Y7** | S87-S93 | **`7,845 +/- 258`** | **`10,591 +/- 310`** | `10,183` | `10,875 +/- 369` | `2.55 +/- 0.11` | `2.62 +/- 0.06` |
| **Y8** | S97-S98 | **`8,590 +/- 295`** | **`11,853 +/- 433`** | `12,089` | `11,758 +/- 367` | `2.62 +/- 0.13` | `2.76 +/- 0.08` |

The raw fixed `1.5-px` depth grows by **`1.54x`** (`5,570 -> 8,590 ppm`; independent extraction `5,617 -> 8,285 -> 8,739 ppm`, `1.556x` at **`7.63 sigma`**) over 2.6 yr, mirrored in dilution-corrected `1.5-px` (`1.57x`), PDCSAP (`1.66x`), and PRF difference-image (`1.50x`) reductions, and extending to `~6.5x` over 7 yr including QLP Y1-Y3. Fitting the 274 binned light-curve points rules out constant geometry (`chi2 = 769.7`, `BIC = 792.1`) in favor of linear impact-parameter drift (`chi2 = 253.4`, `BIC = 281.4`, beating a free-depth-per-season model `chi2 = 262.5`, `BIC = 307.4` by `Delta BIC = 26.0`), yielding:
- **Grazing LD fit to raw fixed `1.5-px` folds:** **`db/dt = -0.0287 +/- 0.0032 yr^-1`**
- **Joint MCMC (orbit + RV + timing + light curves):** **`db/dt = -0.0279 (+0.0049, -0.0070) yr^-1`**, `m_A = 1.17 +/- 0.09 M_sun`, `m_B = 1.42 (+0.36, -0.30) M_sun`, `R_Ba = 0.93 +/- 0.14 R_sun`, `K_Ba = 35 (+12, -13) km/s`.

Analytical quadrupole precession (`k_quad = 0.003773 rad/yr`, required `|di_in/dt| = 0.0730 deg/yr`, hierarchical pericenter ratio `r_p,out / a_in = 32.3 >> 3.77` Mardling-Aarseth stability floor) and 20,000-yr REBOUND 3-body N-body integrations reproduce `db/dt` on two prograde mutual-inclination branches (plus retrograde mirrors):
- **Low-inclination branch (`i_mut ~ 23-24 deg`):** Dynamically quiescent over 20,000 yr (`e_in,max = 0.0015-0.002`, `dE/E = 1.1e-7`), representing the physically simplest configuration.
- **High-inclination branch (`i_mut ~ 67-69 deg`):** Remains gravitationally bound over 20,000 yr (`db/dt = -0.029 yr^-1`), but enters the Newtonian von Zeipel-Lidov-Kozai (ZLK) regime, exciting inner eccentricity to `e_in,max ~ 0.85` (`q_min ~ 3.1-3.2 R_sun`) unless quenched by general-relativistic precession or tides.

### 2.3 Light-Travel-Time Timing, Reconciled `chi2`, Wrong-Orbit Null & RV Outlier Caveat

To eliminate any confusion between fixed-orbit timing fits and joint-MCMC fits, Table 2 separates both model classes across the `52` canonical TESS epochs (`36` SPOC + `16` QLP, S6-S98):

| Model Class | Model | Timing `chi2` (`n = 52`) | Astrometry `chi2` | `Delta BIC` (Star B over alt.) | `Delta ln Z` (IS) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Fixed Gaia DR4 NSS orbit** (`k = 2`) | Linear ephemeris | `126.4` | fixed | -- | -- |
| **Fixed Gaia DR4 NSS orbit** (`k = 2`) | Star A (published node) | `429.6` | fixed | -- | -- |
| **Fixed Gaia DR4 NSS orbit** (`k = 2`) | **Star B (published node)** | **`38.2`** | fixed | -- | -- |
| **Fixed Gaia DR4 NSS orbit** (`k = 3`) | Free signed amplitude (`-11.52 +/- 1.20 min`) | `33.7` | fixed | -- | -- |
| **Joint MCMC** (Astrom. + 37 RVs + 52 times) | Linear ephemeris | `126.4` | `0.04` | `+92.0` | `+45.2` |
| **Joint MCMC** (Astrom. + 37 RVs + 52 times) | Star A (published node) | `74.5` | **`94.2`** | `+133.6` | `+69.3` |
| **Joint MCMC** (Astrom. + 37 RVs + 52 times) | Star A (node flipped `180 deg`) | `34.0` | `0.08` | `+21.1` | `+11.7` |
| **Joint MCMC** (Astrom. + 37 RVs + 52 times) | **Star B (published node)** | **`33.9`** | **`0.07`** | `0.0` (ref) | `0.0` (ref) |

- **Addressing Semedo's `p = 0.08262` wrong-orbit null:** Semedo (2026-12-28) tested `16` sector-averaged chunks across `5` seasons with `350` random wrong orbits and obtained `p = 0.08262`. On our full `52` individual eclipse epochs spanning `7.0 yr` (`~1.86` outer orbits), a `10,000`-trial wrong-orbit null drawing random periods `P in [400, 3000] d`, `e in [0, 0.5]`, random `omega`, and random phase yields **`p = 0.0064` vs linear** (`63/10,000` exceedances) and **`p = 0.0230` vs quadratic** (`229/10,000`) for free amplitude, and **`p = 0.0065` vs linear** / **`p = 0.0240` vs quadratic** for the fixed Gaia DR4 Star-B predicted amplitude (`tau_B = -14.05 min`). Combined with the independent `7.63 sigma` fixed-aperture eclipse deepening, the hierarchical triple nature is secure.
- **Conditional Star-B host attribution:** Timing alone cannot distinguish Star B (published node) from Star A with the node flipped `180 deg`. Under Student-t (`nu = 3`) likelihood on the `37` valid Gaia epoch RVs, Star B is favored by `Delta BIC = 21.1` (`Delta ln Z = 11.7`, `Delta(-2 ln L) = 15.03` for `K_outer > 0`). However, the `37` valid epochs include a single extreme outlier at `-146.78 +/- 9.57 km/s`; under an unclipped Gaussian+jitter likelihood, `20.7-23.4%` of resamples have `K_outer <= 0` and the flipped-node preference vanishes (`Delta BIC = -4.15`). Furthermore, an `8.989 d` RV term (`K = 13.1 km/s`, `dchi2 = 15.7`) is present in the Gaia spectra. Therefore, Star-B attribution remains **explicitly conditional** pending ground-based spectroscopy at inner quadratures (predicting `Ba` line motion `K_Ba = 35 (+12, -13) km/s` while Star A stays constant on the `8.99 d` period). Because `TOI-5013` misses TESS cameras throughout 2026-2027 (nearest approach `24 deg`), `40` future 2027 ground-based eclipse predictions starting `2027-01-08 07:14 UTC` are provided in `data/toi5013_ephemeris_2027.csv`.

---

## 3. Flagship 2: `TIC 13344668 b` (`Gaia DR4 2954369296952014976` / `Gaia-BDASOI-00953`)

### 3.1 Prior-Art Credit & Scope of Contribution

`TIC 13344668 b` (`RA = 78.719797 deg`, `Dec = -29.729624 deg`, `Tmag = 12.67`) was discovered as a single-transit (`TESS S5`) high-eccentricity companion with `19` FEROS radial velocities by **Subjak et al. (2026, `A&A 709, A130`, DOI `10.1051/0004-6361/202558244`; `arXiv:2602.02836v1`)**. In `arXiv:2602.02836v1`, Subjak et al. reported `P = 141.77 +0.72/-0.63 d`, `e = 0.747 +0.062/-0.13`, and `m2 = 68 +28/-20 M_Jup`. **Disclosure:** Automated access to the refereed A&A article (`Tables A.1-A.2`) returned `HTTP 403` and was not read directly; however, **Hewitt & Carmichael (2026-12-16, `arXiv:2612.27380`)** list `m2 = 75.70 +5.40/-5.00 M_Jup`, `e = 0.73 +/- 0.01`, and `R = 0.896 +0.054/-0.059 R_Jup` credited to Subjak et al., indicating a revised solution in the refereed version. In addition:
- **`derek/transit-trials` PR `#832` (`TTS-0229` & `TTS-0320`, 2026-12-19)** previously matched the Sector 5 transit to the Gaia DR4 `102`-epoch astrometric orbit (`P = 141.55 d`, `e = 0.71`, `~76 M_Jup`), noting that no second dip was found in Gaia photometry and that a new TESS sector would test the orbit.
- **Skydex PR `#3515` (2026-12-24)** listed `TIC 13344668` in `all_orbits_1.csv` with a `70.9 M_Jup` Gaia DR4 mass and RVS amplitude check.
- **Espinoza-Retamal et al. (2026-12-22, `arXiv:2612.37751`)** applied the TESS + Gaia DR4 method to two other transiting brown dwarfs and cited `TIC 13344668 b` as known.

Accordingly, our **headline contribution** is strictly: (1) recovery and pixel-level validation of the **unreported TESS Sector 98 second transit**, (2) the **unique `N = 18` orbital period `P = 141.45682 +/- 0.00017 d`**, and (3) the **corrected geocentric transit ephemeris for `2027-01-10 03:14:51 UTC +/- 4.54 min`** (and all 2027-2028 epochs `k = 21..26`). Our joint Gaia DR4 + dual-transit mass (`76.5-78.3 M_Jup`) is presented purely as a consistent, independent cross-check.

### 3.2 Unreported TESS Sector 98 Transit Recovery & Moving-Block Bootstrap Significance

In TESS Sector 98 (`Camera 2, CCD 1`, `200 s` cadence), the official QLP light curve missed the transit solely because `129/129` in-transit cadences carry high-background quality bitmask `0x60000000` (`1,150 e-/s/px` scattered light vs `74 e-/s/px` quiet sky), leaving `0` `QUALITY == 0` QLP points even though raw TESS FFIs have `QUALITY == 0` on `129/129` in-transit frames.

Extracting raw `25x25` (and independent unmasked `15x15`) TESScut FFI cubes with off-target sky-pixel PCA (`429` sky pixels, `k = 15`), plus non-PCA local annulus verification (`2.413 +/- 0.190%`, `dBIC = 201.4`), recovers the transit cleanly:
- **Transit geometry:** Joint S5 + S98 quadratic limb-darkened fit yields **`depth = 2.372 +/- 0.100%`** (`2.406 +/- 0.122%` Sky-PCA shared LD), **`T14 = 3.385 +/- 0.100 h`** (`3.266 +/- 0.152 h` Sky-PCA), `Rp/R* = 0.1452 +/- 0.0029`, and `Delta BIC = 235.56` (`Delta ln Z = 114.73`). Independent S5 vs S98 fits agree to **`0.32 sigma` in depth** and **`0.00 sigma` in `T14`**.
- **Spatial localization & comparison stars:** The out-minus-in `25x25` difference image peaks at exact target pixel **`(13, 13)`** (`SNR = 12.37`), with flux centroid offset **`0.061 px` (`1.29"`)** from Gaia DR4 WCS (`0.145-0.168 px` in independent reductions). All `10` neighboring comparison stars are flat at `Tc(S98)` (max positive SNR `+0.91`).
- **Nonparametric significance:** Across the full gap-free Sector 98 matched-filter scan, the transit is the #1 global peak at **`Z_rms = 9.42 sigma`** (`Z_mad = 10.98`, `8.90 sigma` unmasked). Moving-block sector-maximum bootstraps across three block lengths (`93, 187, 373 min`) yield **`0 / 40,000` exceedances per test** (one-sided 95% upper bound **`p < 7.49e-5`**).

### 3.3 Unique `N = 18` Orbital Period & Sector 32 Alias Elimination

From `Tc(S5) = BJD_TDB 2458445.045605 +/- 0.001338` and `Tc(S98) = BJD_TDB 2460991.268434 +/- 0.002694` (`Delta T = 2546.222829 +/- 0.003008 d`):
- **`N = 18` (unique survivor):** **`P = 141.456824 +/- 0.000167 d`** (`141.456798 +/- 0.000159 d` in joint MCMC), representing a **`~1,260x`** period precision collapse over Gaia DR4 (`141.671 +/- 0.200 d`) and **`4,252x`** over Subjak et al. arXiv v1 (`141.77 +0.72/-0.63 d`; `~4,040x` using the `0.000167 d` uncertainty).
- **`N = 17` (`149.778 d`, triple-ruled out):** Predicts a transit inside TESS Sector 32 at `BJD 2459193.936`, where raw Sector 32 FFI photometry measures **`-0.111 +/- 0.065%`** (`-0.125 +/- 0.073%` independent extraction), ruling out a `2.4%` transit at **`38.8 sigma`**, alongside Gaia DR4 (`+40.5 sigma`) and Subjak v1 FEROS (`+11.1 sigma`).
- **`N = 19` (`134.012 d`):** Ruled out by Gaia DR4 (`-38.3 sigma`) and Subjak v1 FEROS (`-12.3 sigma`).

### 3.4 Corrected Geocentric LTT UTC Ephemeris (`k = 21..26`)

Converting barycentric `BJD_TDB` predictions to geocentric observer UTC requires iteratively subtracting the barycentric light-travel time `LTT(t_geo) = r_Earth . n_hat / c` (which ranges from **`-308.19 s` to `+292.06 s`**, i.e., up to `5.14 min`, exceeding `1 sigma`!) and subtracting `TDB - UTC = +69.184 s`. At `k = 21` (`2027-01-10`), `LTT = +241.61 s` (Earth lies closer to `TIC 13344668` than the Solar System Barycenter), placing mid-transit at **`2027-01-10 03:14:51 UTC +/- 4.54 min`** (`T1 = 01:33:17 UTC`, `T4 = 04:56:24 UTC`, observable from southern-hemisphere facilities at `Dec = -29.73 deg`, `Tmag = 12.67`, `2.4%` depth). All six 2027-2028 epochs are tabulated in `data/transit_predictions_2027_2028.csv`.

### 3.5 Consistent Joint Dynamical Mass Check

Combining the `102` Gaia DR4 along-scan FoV astrometric visits (`Delta BIC = 192.55`, `Delta ln Z = 84.28` over a 5-parameter single-star model), `51` valid Gaia DR4 epoch RVs (uniquely breaking the `180 deg` node degeneracy to lock `Omega = 82.1 +/- 2.8 deg`), and both transits without external FEROS priors yields **`m2 = 76.50 +5.24/-4.95 M_Jup`** (`78.28 +5.26/-5.53 M_Jup` in full MCMC with `M1 = 0.70 +/- 0.03 M_sun`; `76.93 +5.44/-5.37 M_Jup` at Gaia `M1 = 0.676 M_sun`), `e = 0.730-0.750`, `R2 = 0.978 +/- 0.044 R_Jup`, and `rho2 = 103.5 +16.8/-14.3 g/cm^3`. This agrees well within `0.4 sigma` with the `75.70 +5.40/-5.00 M_Jup` value cited to Subjak et al. in Hewitt & Carmichael (`arXiv:2612.27380`). Because all posteriors straddle the model-dependent `[Fe/H] = -0.20` hydrogen-burning minimum mass (`~77-79 M_Jup`), we retain a **BD-VLMS transition companion** classification.

---

## 4. References

- Bayesian Exoplanets (2026-11-19), `tess_ebs.csv` eclipsing binary classification for `TOI-5013.01`.
- Espinoza-Retamal, J. I., et al. (2026-12-22), `arXiv:2612.37751`.
- Gaia Collaboration (2026), ESA Gaia Data Release 4 (`nss_two_body_orbit`, `rvs_two_body_orbit`, `nss_masses`, `epoch_astrometry`, `rvs_epoch_parameters_single`).
- Hewitt, D., & Carmichael, T. (2026-12-16), `arXiv:2612.27380`.
- Semedo, D. (2026-12-28), Zenodo `10.5281/zenodo.25730884`.
- Subjak, J., et al. (2026), `A&A 709, A130`, DOI `10.1051/0004-6361/202558244` (`arXiv:2602.02836v1`).
- Community archive records: Zenodo `10.5281/zenodo.25640079`, Skydex PR `#3765`, Skydex PR `#3515`, `derek/transit-trials` PR `#832` (`TTS-0229`, `TTS-0320`), `munimtechnologies/gaia-orbit-transits` (`transit_wide_rvfit.csv`).
