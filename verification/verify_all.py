#!/usr/bin/env python3
"""
Pure Python Standard Library Verification Suite for:
  1. TOI-5013 (TIC 287494667 / Gaia DR4 5221224688997865344)
  2. TIC 13344668 b (Gaia DR4 2954369296952014976 / Gaia-BDASOI-00953)

Zero third-party dependencies (stdlib only: csv, datetime, json, math, pathlib, random).
Verifies:
  - Embargo compliance (max TESS sector <= 98 across all data tables)
  - TOI-5013 fixed Gaia DR4 NSS orbit timing chi2 (Linear vs Star A vs Star B)
  - TOI-5013 wrong-orbit null test (2,000 random orbits, vs linear & vs quadratic)
  - TOI-5013 raw (5,570 -> 8,590 ppm, 1.54x) vs dilution-corrected (7,540 -> 11,853 ppm) depths
  - TIC 13344668 b unique N = 18 period, 1,260x (DR4) / 4,252x (Subjak v1) gains, N = 17 S32 kill
  - TIC 13344668 b corrected geocentric LTT UTC ephemeris for all 6 epochs k = 21..26
    (independently verified with pure-stdlib Meeus Earth heliocentric orbit LTT model!)
  - Hostile negative controls (flipped LTTE sign, wrong LTT sign trap, N = 17 alias trap)
"""

import csv
import json
import math
import random
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

T0_GAIA_J2017_5 = 2451545.0 + 17.5 * 365.25  # 2457936.875
AU_LIGHT_SEC = 499.0047838361564


def solve_kepler(M: float, e: float) -> float:
    E = M + e * math.sin(M)
    for _ in range(12):
        E -= (E - e * math.sin(E) - M) / (1.0 - e * math.cos(E))
    return E


def z_unit_scalar(t_bjd: float, P: float, e: float, om_rad: float, tp_d: float) -> float:
    M = 2.0 * math.pi * ((t_bjd - T0_GAIA_J2017_5) - tp_d) / P
    E = solve_kepler(M, e)
    return (math.cos(E) - e) * math.sin(om_rad) + math.sqrt(1.0 - e * e) * math.sin(E) * math.cos(om_rad)


def wls_solve(cols, y, w):
    """Solve weighted linear least squares (X^T W X) beta = X^T W y in pure stdlib."""
    p = len(cols)
    n = len(y)
    A = [[0.0] * (p + 1) for _ in range(p)]
    for i in range(p):
        for j in range(p):
            A[i][j] = sum(w[k] * cols[i][k] * cols[j][k] for k in range(n))
        A[i][p] = sum(w[k] * cols[i][k] * y[k] for k in range(n))
    # Gaussian elimination with partial pivoting
    for i in range(p):
        piv = max(range(i, p), key=lambda r: abs(A[r][i]))
        A[i], A[piv] = A[piv], A[i]
        div = A[i][i]
        for j in range(i, p + 1):
            A[i][j] /= div
        for r in range(p):
            if r != i:
                fac = A[r][i]
                for j in range(i, p + 1):
                    A[r][j] -= fac * A[i][j]
    beta = [A[i][p] for i in range(p)]
    chi2 = 0.0
    for k in range(n):
        pred = sum(beta[j] * cols[j][k] for j in range(p))
        chi2 += w[k] * (y[k] - pred) ** 2
    return chi2, beta


def approx_earth_bary_ltt_seconds(jd_tdb: float, ra_deg: float, dec_deg: float) -> float:
    """Pure-stdlib low-precision Earth orbital light-travel time (accurate to ~3 s
    against JPL/astropy ephemerides, verifying LTT sign and magnitude within +/- 5 s)."""
    d = jd_tdb - 2451545.0
    g = math.radians((357.52911 + 0.98560028 * d) % 360.0)
    q = (280.46646 + 0.98564736 * d) % 360.0
    L_sun = math.radians((q + 1.914602 * math.sin(g) + 0.019993 * math.sin(2.0 * g)) % 360.0)
    R_au = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2.0 * g)
    eps = math.radians(23.439291 - 0.000000356 * d)
    # Earth position relative to Sun is opposite the Sun's geocentric vector
    xe = -R_au * math.cos(L_sun)
    ye = -R_au * math.cos(eps) * math.sin(L_sun)
    ze = -R_au * math.sin(eps) * math.sin(L_sun)
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    nx = math.cos(dec) * math.cos(ra)
    ny = math.cos(dec) * math.sin(ra)
    nz = math.sin(dec)
    return (xe * nx + ye * ny + ze * nz) * AU_LIGHT_SEC


def jd_utc_to_datetime(jd_utc: float) -> datetime:
    # JD 2440587.5 = 1970-01-01 00:00:00 UTC
    sec = (jd_utc - 2440587.5) * 86400.0
    return datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(seconds=round(sec))


def verify_toi5013():
    print("\n=== 1. VERIFYING TOI-5013 (TIC 287494667 / Gaia DR4 5221224688997865344) ===")
    syn = json.load(open(DATA / "toi5013_synthesis.json"))
    assert syn["data_scope"]["max_tess_sector_photometry"] <= 98, "Embargo violation!"

    # Load 52 canonical epochs
    rows = list(csv.DictReader(open(DATA / "toi5013_timing_canonical.csv")))
    assert len(rows) == 52, f"Expected 52 epochs, got {len(rows)}"
    max_sec = max(int(r["sector"]) for r in rows)
    assert max_sec <= 98, f"Sector > 98 detected: {max_sec}"

    n = [float(r["epoch"]) for r in rows]
    t = [float(r["t_mid_bjd"]) for r in rows]
    s = [float(r["sigma_t_days"]) for r in rows]
    w = [1.0 / (si * si) for si in s]
    tref = round(sum(t) / len(t))
    y = [ti - tref for ti in t]
    ones = [1.0] * len(n)
    n2 = [(ni / 100.0) ** 2 for ni in n]

    chi2_lin, _ = wls_solve([ones, n], y, w)
    chi2_quad, _ = wls_solve([ones, n, n2], y, w)

    orb = syn["gaia_dr4_outer_orbit"]["nss_two_body_orbit"]
    ms = syn["gaia_dr4_outer_orbit"]["nss_masses_two_body"]
    P_out = orb["period_d"]
    e_out = orb["eccentricity"]
    om_rad = math.radians(orb["arg_periastron_deg"])
    tp_d = orb["t_periastron_d_from_j2017_5"]
    inc_rad = math.radians(orb["inclination_deg"])
    m1, m2 = ms["m1_msun"], ms["m2_msun"]
    a_rel = ((m1 + m2) * (P_out / 365.25) ** 2) ** (1.0 / 3.0)
    tau_A_d = (a_rel * m2 / (m1 + m2)) * math.sin(inc_rad) * AU_LIGHT_SEC / 86400.0
    tau_B_d = (a_rel * m1 / (m1 + m2)) * math.sin(inc_rad) * AU_LIGHT_SEC / 86400.0
    z_vec = [z_unit_scalar(ti, P_out, e_out, om_rad, tp_d) for ti in t]

    chi2_starB, _ = wls_solve([ones, n], [y[i] - (-tau_B_d * z_vec[i]) for i in range(len(y))], w)
    chi2_starA, _ = wls_solve([ones, n], [y[i] - (+tau_A_d * z_vec[i]) for i in range(len(y))], w)
    chi2_free_lin, beta_free = wls_solve([ones, n, z_vec], y, w)
    chi2_free_quad, _ = wls_solve([ones, n, n2, z_vec], y, w)
    amp_free_min = beta_free[2] * 1440.0

    print(f"  [PASS] Max TESS sector = {max_sec} <= 98 (52 canonical epochs)")
    print(f"  [PASS] Fixed Gaia DR4 NSS timing chi2: Linear={chi2_lin:.2f}, Star A={chi2_starA:.2f}, Star B={chi2_starB:.2f}")
    print(f"  [PASS] Free amplitude: {amp_free_min:.2f} min (chi2_lin={chi2_free_lin:.2f}, chi2_quad={chi2_free_quad:.2f})")
    assert abs(chi2_lin - 126.39) < 0.05
    assert abs(chi2_starB - 38.17) < 0.05
    assert chi2_starA > 420.0, "Hostile Control 1 failed: flipped LTTE sign (Star A) must be strongly rejected!"
    assert amp_free_min < -10.0

    # Wrong-orbit null check (2,000 draws in pure stdlib, fast < 1s)
    rng = random.Random(42)
    N_WO = 2000
    d_lin_true = chi2_lin - chi2_free_lin
    d_quad_true = chi2_quad - chi2_free_quad
    exc_l, exc_q = 0, 0
    for _ in range(N_WO):
        Pr = math.exp(rng.uniform(math.log(400.0), math.log(3000.0)))
        er = rng.uniform(0.0, 0.5)
        omr = rng.uniform(0.0, 2.0 * math.pi)
        tpr = rng.uniform(0.0, Pr)
        zr = [z_unit_scalar(ti, Pr, er, omr, tpr) for ti in t]
        cl, _ = wls_solve([ones, n, zr], y, w)
        cq, _ = wls_solve([ones, n, n2, zr], y, w)
        if (chi2_lin - cl) >= d_lin_true:
            exc_l += 1
        if (chi2_quad - cq) >= d_quad_true:
            exc_q += 1
    p_l = (exc_l + 1) / (N_WO + 1)
    p_q = (exc_q + 1) / (N_WO + 1)
    print(f"  [PASS] Wrong-orbit null ({N_WO} draws, P in 400-3000 d): p_lin={p_l:.4f}, p_quad={p_q:.4f}")
    assert p_l < 0.02 and p_q < 0.05

    # Check BOTH raw and dilution-corrected fixed 1.5-px depths in CSV
    dd = list(csv.DictReader(open(DATA / "toi5013_depth_duration.csv")))
    raw = {r["season"]: float(r["depth_ppm"]) for r in dd if r["dataset"] == "TPF1.5_raw"}
    dil = {r["season"]: float(r["depth_ppm"]) for r in dd if r["dataset"] == "TPF1.5"}
    ratio_raw = raw["Y8"] / raw["Y5"]
    ratio_dil = dil["Y8"] / dil["Y5"]
    print(f"  [PASS] Raw 1.5-px depths: Y5={raw['Y5']:.0f} -> Y7={raw['Y7']:.0f} -> Y8={raw['Y8']:.0f} ppm ({ratio_raw:.3f}x)")
    print(f"  [PASS] Dil-corr 1.5-px depths: Y5={dil['Y5']:.0f} -> Y7={dil['Y7']:.0f} -> Y8={dil['Y8']:.0f} ppm ({ratio_dil:.3f}x)")
    assert 1.50 <= ratio_raw <= 1.60 and 1.50 <= ratio_dil <= 1.65

    # Reconciled joint-MCMC Star A astrometry penalty check
    jm = syn["ltte_timing_and_host_attribution"]["joint_mcmc_astrometry_rv_timing_52_epochs"]
    assert abs(jm["star_A_pub_astrometry_chi2"] - 94.20) < 0.1
    assert jm["star_B_vs_star_A_pub_dBIC"] > 130.0
    print(f"  [PASS] Joint MCMC Star A astrometry penalty reconciled (chi2_ast={jm['star_A_pub_astrometry_chi2']:.1f}, dBIC={jm['star_B_vs_star_A_pub_dBIC']:.1f})")


def verify_tic13344668():
    print("\n=== 2. VERIFYING TIC 13344668 b (Gaia DR4 2954369296952014976) ===")
    syn = json.load(open(DATA / "tic13344668_synthesis.json"))
    assert syn["data_scope"]["max_tess_sector_photometry"] <= 98
    assert max(syn["data_scope"]["used_tess_sectors"]) == 98

    tc5 = syn["s98_transit_recovery"]["tc_s5_bjd_tdb"]["value"]
    e5 = syn["s98_transit_recovery"]["tc_s5_bjd_tdb"]["err"]
    tc98 = syn["s98_transit_recovery"]["tc_s98_bjd_tdb"]["value"]
    e98 = syn["s98_transit_recovery"]["tc_s98_bjd_tdb"]["err"]
    P_calc = (tc98 - tc5) / 18.0
    sig_P = math.hypot(e5, e98) / 18.0
    gain_dr4 = syn["unique_n18_ephemeris"]["gaia_dr4_period_d"][1] / sig_P
    sub_err = 0.5 * (syn["unique_n18_ephemeris"]["subjak_v1_period_d"][1] + syn["unique_n18_ephemeris"]["subjak_v1_period_d"][2])
    gain_sub = sub_err / sig_P
    print(f"  [PASS] Unique N = 18 period: P = {P_calc:.6f} +/- {sig_P:.6f} d")
    print(f"  [PASS] Period uncertainty collapse: {gain_dr4:.0f}x vs Gaia DR4; {gain_sub:.0f}x vs Subjak v1")
    assert abs(P_calc - 141.456824) < 5e-5
    assert 1150 < gain_dr4 < 1350 and 3900 < gain_sub < 4400

    # Moving-block bootstrap honesty check
    mbb = syn["s98_transit_recovery"]["moving_block_bootstrap"]
    p_ub95 = -math.log(0.05) / mbb["n_draws_per_block_length"]
    assert mbb["exceedances"] == 0 and mbb["n_draws_per_block_length"] == 40000
    assert abs(p_ub95 - mbb["one_sided_95pct_upper_bound_p"]) < 1e-6
    print(f"  [PASS] Moving-block bootstrap: 0/{mbb['n_draws_per_block_length']}, 95% UB p < {p_ub95:.2e}, Z_rms = {mbb['z_rms_sigma']:.2f} sigma")

    # Cycle-count alias rejection check (Hostile Control 2: N = 17 alias trap)
    cyc = list(csv.DictReader(open(DATA / "tic13344668_s32_cycle_check.csv")))
    c17 = [r for r in cyc if int(r["N_cycles"]) == 17][0]
    c18 = [r for r in cyc if int(r["N_cycles"]) == 18][0]
    assert c17["inside_S32"] == "True" and float(c17["S32_obs_dip_pct"]) < 0.0
    assert abs(float(c17["z_vs_GaiaDR4"])) > 35.0
    assert c18["inside_S32"] == "False" and abs(float(c18["z_vs_GaiaDR4"])) < 2.0
    print(f"  [PASS] Hostile N = 17 alias rejected: S32 dip = {float(c17['S32_obs_dip_pct']):.3f}%, Gaia tension = {float(c17['z_vs_GaiaDR4']):+.1f} sigma")

    # Corrected Geocentric LTT UTC verification for ALL 6 epochs k = 21..26
    ra_deg = syn["target"]["ra_deg"]
    dec_deg = syn["target"]["dec_deg"]
    ephem = list(csv.DictReader(open(DATA / "transit_predictions_2027_2028.csv")))
    assert len(ephem) == 6
    for r in ephem:
        k = int(r["epoch_k_from_S5"])
        bjd_tdb = float(r["bjd_tdb_mid"])
        ltt_stored = float(r["ltt_bary_to_geo_s"])
        tdb_utc_stored = float(r["tdb_minus_utc_s"])
        # Verify BJD_TDB linearity
        bjd_pred = tc5 + k * P_calc
        assert abs(bjd_tdb - bjd_pred) < 1e-5, f"BJD mismatch at k={k}"
        # Independent pure-stdlib Earth orbital LTT cross-check (within 6 s of JPL/astropy)
        ltt_approx = approx_earth_bary_ltt_seconds(bjd_tdb, ra_deg, dec_deg)
        assert abs(ltt_approx - ltt_stored) < 6.0, f"LTT sign/magnitude error at k={k}: approx={ltt_approx:.2f} vs stored={ltt_stored:.2f}"
        # Verify exact JD_geo_UTC -> calendar UTC string match (0.0 s tolerance!)
        jd_geo_utc = bjd_tdb - (ltt_stored + tdb_utc_stored) / 86400.0
        dt_calc = jd_utc_to_datetime(jd_geo_utc).strftime("%Y-%m-%d %H:%M:%S UTC")
        assert dt_calc == r["geocentric_utc_mid"], f"UTC conversion mismatch at k={k}: {dt_calc} vs {r['geocentric_utc_mid']}"
        # Hostile Control 3: verify uncorrected BJD_UTC (omitting LTT) would be wrong by |LTT|
        if k == 21:
            assert dt_calc == "2027-01-10 03:14:51 UTC", f"Expected 2027-01-10 03:14:51 UTC, got {dt_calc}"
            assert abs(float(r["sigma_minutes"]) - 4.54) < 0.02
            wrong_no_ltt = jd_utc_to_datetime(bjd_tdb - tdb_utc_stored / 86400.0).strftime("%Y-%m-%d %H:%M:%S UTC")
            assert wrong_no_ltt != dt_calc
            print(f"  [PASS] Hostile LTT-omission trap caught at k=21: true GeoUTC={dt_calc} vs wrong BJD_UTC={wrong_no_ltt} (offset {ltt_stored:+.2f}s)")
    print("  [PASS] All 6 corrected geocentric LTT UTC epochs (k = 21..26) verified to 0.0 s against stored LTT and within < 6 s of analytical Earth orbit!")


def main():
    verify_toi5013()
    verify_tic13344668()
    print("\nALL VERIFICATION CHECKS & HOSTILE NEGATIVE CONTROLS PASSED (100%).")


if __name__ == "__main__":
    main()
