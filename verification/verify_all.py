#!/usr/bin/env python3
"""
Pure Python Standard Library Verification Suite for:
  1. TOI-5013 (TIC 287494667 / Gaia DR4 5221224688997865344)
  2. TIC 13344668 b (Gaia DR4 2954369296952014976 / Gaia-BDASOI-00953)

Zero third-party dependencies.
Verifies:
  - Full zero-exclusion release integrity, .git directory, SHA256SUMS,
    pinned SHA-256 digests (including canonical PNGs), .zenodo.json, and W3C PNG 3rd ed.
  - Embargo compliance (max TESS sector <= 98 across all data tables)
  - TOI-5013 fixed Gaia DR4 NSS orbit timing chi2 (Linear vs Star A vs Star B)
  - TOI-5013 wrong-orbit null test (2,000 random orbits, vs linear & vs quadratic)
  - TOI-5013 raw (5,570 -> 8,590 ppm, 1.54x) vs dilution-corrected (7,540 -> 11,853 ppm) depths
  - TOI-5013 2027 ground-based ephemeris table integrity
  - TIC 13344668 b unique N = 18 period, 1,260x (DR4) / 4,252x (Subjak v1) gains, N = 17 S32 kill
  - TIC 13344668 b corrected geocentric LTT UTC ephemeris for all 6 epochs k = 21..26
    (independently verified with pure-stdlib Meeus Earth heliocentric orbit LTT ephemeris)
  - Hostile negative controls (flipped LTTE sign, wrong LTT sign trap, N = 17 alias trap)
"""

import sys

sys.dont_write_bytecode = True

import argparse
import math
import os
import random
import re
import struct
import tempfile
import zlib
from datetime import datetime, timedelta, timezone
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

import release_guard as rg  # noqa: E402

ROOT = _SCRIPT_DIR.parent

T0_GAIA_J2017_5 = 2451545.0 + 17.5 * 365.25  # 2457936.875
AU_LIGHT_SEC = 499.0047838361564

TOI5013_TIMING_HEADER = (
    "epoch",
    "sector",
    "source",
    "exptime_s",
    "t_mid_bjd",
    "sigma_t_days",
    "depth",
    "sigma_depth",
    "beta",
    "dchi",
    "alias_gap",
    "oc_linear_min",
)

TOI5013_DEPTH_HEADER = (
    "dataset",
    "season",
    "sectors",
    "mean_bjd",
    "year",
    "depth_ppm",
    "depth_err_ppm",
    "T14_h",
    "T14_err_h",
    "n_events",
    "chi2",
    "n_sectors",
    "depth_scale",
)

TOI5013_EPHEM_2027_HEADER = (
    "epoch",
    "mid_bjd_tdb",
    "sigma_min",
    "ut_date_geocentric",
    "ltte_oc_vs_linear_min",
    "depth_dil_corr_ppm",
    "depth_lo68_ppm",
    "depth_hi68_ppm",
    "T14_h",
    "T14_err_h",
    "tess_observable",
    "ground_sites",
)

TIC_S32_CYCLE_HEADER = (
    "N_cycles",
    "P_days",
    "P_err_days",
    "z_vs_Subjak2026",
    "z_vs_GaiaDR4",
    "nearest_S32_epoch_k",
    "nearest_S32_bjd",
    "inside_S32",
    "dist_outside_S32_d",
    "S32_n_in_transit_pts",
    "S32_obs_dip_pct",
)

TIC_PRED_HEADER = (
    "epoch_k_from_S5",
    "bjd_tdb_mid",
    "sigma_days",
    "sigma_minutes",
    "ltt_bary_to_geo_s",
    "tdb_minus_utc_s",
    "geocentric_utc_mid",
    "geocentric_utc_ingress_T1",
    "geocentric_utc_egress_T4",
    "utc_date",
    "gaia_dr4_propagated_1sigma_days",
    "subjak_v1_propagated_1sigma_days",
    "is_immediate_2027_jan_test",
)

_RE_UT_MINUTE = re.compile(r"\A[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}\Z")
_RE_UT_SECOND_UTC = re.compile(
    r"\A[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2} UTC\Z"
)
_RE_UTC_DATE = re.compile(r"\A[0-9]{4}-[0-9]{2}-[0-9]{2}\Z")


def _require_condition(cond: object, message: str) -> None:
    rg.require_str(message, "message", non_empty=True)
    if rg.require_bool(cond, "cond") is not True:
        raise ValueError(message)


def solve_kepler(mean_anom: float, ecc: float) -> float:
    """Solve Kepler's equation E - e sin(E) = M with strict finite real validation."""
    m_val = rg.require_real(mean_anom, "mean_anom")
    e_val = rg.require_real(ecc, "ecc", min_value=0.0, max_value=0.999999)
    ecc_anom = m_val + e_val * math.sin(m_val)
    for _ in range(12):
        denom = 1.0 - e_val * math.cos(ecc_anom)
        if denom <= 0.0 or not math.isfinite(denom):
            raise ValueError("Singular Kepler derivative")
        ecc_anom -= (ecc_anom - e_val * math.sin(ecc_anom) - m_val) / denom
    return rg.require_real(ecc_anom, "ecc_anom")


def z_unit_scalar(
    t_bjd: float,
    period_d: float,
    ecc: float,
    om_rad: float,
    tp_d: float,
) -> float:
    """Compute dimensionless line-of-sight orbital displacement z(t)."""
    t_val = rg.require_real(t_bjd, "t_bjd")
    p_val = rg.require_real(period_d, "period_d", min_value=1e-9)
    e_val = rg.require_real(ecc, "ecc", min_value=0.0, max_value=0.999999)
    om_val = rg.require_real(om_rad, "om_rad")
    tp_val = rg.require_real(tp_d, "tp_d")
    mean_anom = 2.0 * math.pi * ((t_val - T0_GAIA_J2017_5) - tp_val) / p_val
    ecc_anom = solve_kepler(mean_anom, e_val)
    z_val = (math.cos(ecc_anom) - e_val) * math.sin(om_val) + math.sqrt(
        1.0 - e_val * e_val
    ) * math.sin(ecc_anom) * math.cos(om_val)
    return rg.require_real(z_val, "z_val")


def wls_solve(
    cols: list[list[float]],
    y: list[float],
    weights: list[float],
) -> tuple[float, list[float]]:
    """Solve weighted linear least squares (X^T W X) beta = X^T W y in pure stdlib."""
    rg.require_exact_sequence(cols, "cols", container_types=(list, tuple), min_len=1)
    rg.require_exact_sequence(y, "y", container_types=(list, tuple), min_len=1)
    rg.require_exact_sequence(weights, "weights", container_types=(list, tuple), min_len=1)
    p = len(cols)
    n = len(y)
    if len(weights) != n:
        raise ValueError("weights length must match y length")
    if n < p:
        raise ValueError("Underdetermined weighted least squares system")

    y_vals = [rg.require_real(v, f"y[{k}]") for k, v in enumerate(y)]
    w_vals = [
        rg.require_real(v, f"weights[{k}]", min_value=0.0) for k, v in enumerate(weights)
    ]
    col_vals: list[list[float]] = []
    for i, col in enumerate(cols):
        rg.require_exact_sequence(col, f"cols[{i}]", container_types=(list, tuple), min_len=n, max_len=n)
        col_vals.append([rg.require_real(v, f"cols[{i}][{k}]") for k, v in enumerate(col)])

    mat = [[0.0] * (p + 1) for _ in range(p)]
    for i in range(p):
        for j in range(p):
            mat[i][j] = sum(w_vals[k] * col_vals[i][k] * col_vals[j][k] for k in range(n))
        mat[i][p] = sum(w_vals[k] * col_vals[i][k] * y_vals[k] for k in range(n))

    for i in range(p):
        piv = max(range(i, p), key=lambda r: abs(mat[r][i]))
        mat[i], mat[piv] = mat[piv], mat[i]
        div = mat[i][i]
        if abs(div) < 1e-30 or not math.isfinite(div):
            raise ValueError("Singular normal matrix in wls_solve")
        for j in range(i, p + 1):
            mat[i][j] /= div
        for r in range(p):
            if r != i:
                fac = mat[r][i]
                for j in range(i, p + 1):
                    mat[r][j] -= fac * mat[i][j]

    beta = [rg.require_real(mat[i][p], f"beta[{i}]") for i in range(p)]
    chi2 = 0.0
    for k in range(n):
        pred = sum(beta[j] * col_vals[j][k] for j in range(p))
        chi2 += w_vals[k] * (y_vals[k] - pred) ** 2
    return rg.require_real(chi2, "chi2", min_value=0.0), beta


def approx_earth_bary_ltt_seconds(jd_tdb: float, ra_deg: float, dec_deg: float) -> float:
    """Pure-stdlib low-precision Earth orbital light-travel time (accurate to ~3 s
    against JPL/astropy ephemerides, verifying LTT sign and magnitude within +/- 6 s)."""
    jd_val = rg.require_real(jd_tdb, "jd_tdb")
    ra_val = rg.require_real(ra_deg, "ra_deg", min_value=0.0, max_value=360.0)
    dec_val = rg.require_real(dec_deg, "dec_deg", min_value=-90.0, max_value=90.0)
    d = jd_val - 2451545.0
    g = math.radians((357.52911 + 0.98560028 * d) % 360.0)
    q = (280.46646 + 0.98564736 * d) % 360.0
    lon_sun = math.radians((q + 1.914602 * math.sin(g) + 0.019993 * math.sin(2.0 * g)) % 360.0)
    r_au = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2.0 * g)
    eps = math.radians(23.439291 - 0.000000356 * d)
    xe = -r_au * math.cos(lon_sun)
    ye = -r_au * math.cos(eps) * math.sin(lon_sun)
    ze = -r_au * math.sin(eps) * math.sin(lon_sun)
    ra = math.radians(ra_val)
    dec = math.radians(dec_val)
    nx = math.cos(dec) * math.cos(ra)
    ny = math.cos(dec) * math.sin(ra)
    nz = math.sin(dec)
    return rg.require_real((xe * nx + ye * ny + ze * nz) * AU_LIGHT_SEC, "ltt_sec")


def jd_utc_to_datetime(jd_utc: float) -> datetime:
    """Convert Julian Date (UTC) to timezone-aware UTC datetime."""
    jd_val = rg.require_real(jd_utc, "jd_utc", min_value=2400000.0, max_value=2600000.0)
    sec = (jd_val - 2440587.5) * 86400.0
    return datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(seconds=round(sec))


def verify_toi5013(bytes_cache: dict[str, bytes]) -> dict[str, float]:
    """Verify TOI-5013 embargo, LTTE timing chi2, wrong-orbit null, depths, and 2027 ephemeris."""
    rg.require_exact_dict(bytes_cache, "bytes_cache")
    print("\n=== 1. VERIFYING TOI-5013 (TIC 287494667 / Gaia DR4 5221224688997865344) ===")

    syn = rg.parse_strict_json(
        bytes_cache["data/toi5013_synthesis.json"],
        name="data/toi5013_synthesis.json",
    )
    syn = rg.require_exact_dict(syn, "toi5013_synthesis")
    data_scope = rg.require_exact_dict(syn.get("data_scope"), "data_scope")
    max_tess_syn = rg.require_int(
        data_scope.get("max_tess_sector_photometry"),
        "max_tess_sector_photometry",
        min_value=1,
        max_value=98,
    )
    _require_condition(max_tess_syn <= 98, "Embargo violation in toi5013_synthesis.json")

    rows = rg.parse_strict_csv(
        bytes_cache["data/toi5013_timing_canonical.csv"],
        name="data/toi5013_timing_canonical.csv",
        expected_header=TOI5013_TIMING_HEADER,
        line_ending="lf",
    )
    _require_condition(len(rows) == 52, f"Expected 52 canonical epochs, got {len(rows)}")

    sectors = [
        rg.parse_strict_int(r["sector"], f"timing[{i}].sector", min_value=1, max_value=98)
        for i, r in enumerate(rows)
    ]
    max_sec = max(sectors)
    _require_condition(max_sec <= 98, f"Sector > 98 detected: {max_sec}")

    n_vec = [
        float(rg.parse_strict_int(r["epoch"], f"timing[{i}].epoch"))
        for i, r in enumerate(rows)
    ]
    t_vec = [
        rg.parse_strict_float(r["t_mid_bjd"], f"timing[{i}].t_mid_bjd", min_value=2450000.0)
        for i, r in enumerate(rows)
    ]
    s_vec = [
        rg.parse_strict_float(r["sigma_t_days"], f"timing[{i}].sigma_t_days", min_value=1e-9)
        for i, r in enumerate(rows)
    ]
    w_vec = [1.0 / (si * si) for si in s_vec]
    tref = float(round(sum(t_vec) / len(t_vec)))
    y_vec = [ti - tref for ti in t_vec]
    ones = [1.0] * len(n_vec)
    n2_vec = [(ni / 100.0) ** 2 for ni in n_vec]

    chi2_lin, _ = wls_solve([ones, n_vec], y_vec, w_vec)
    chi2_quad, _ = wls_solve([ones, n_vec, n2_vec], y_vec, w_vec)

    outer = rg.require_exact_dict(syn.get("gaia_dr4_outer_orbit"), "gaia_dr4_outer_orbit")
    orb = rg.require_exact_dict(outer.get("nss_two_body_orbit"), "nss_two_body_orbit")
    ms = rg.require_exact_dict(outer.get("nss_masses_two_body"), "nss_masses_two_body")

    p_out = rg.require_real(orb.get("period_d"), "period_d", min_value=1.0)
    e_out = rg.require_real(orb.get("eccentricity"), "eccentricity", min_value=0.0, max_value=0.99)
    om_rad = math.radians(rg.require_real(orb.get("arg_periastron_deg"), "arg_periastron_deg"))
    tp_d = rg.require_real(orb.get("t_periastron_d_from_j2017_5"), "t_periastron_d_from_j2017_5")
    inc_rad = math.radians(rg.require_real(orb.get("inclination_deg"), "inclination_deg"))
    m1 = rg.require_real(ms.get("m1_msun"), "m1_msun", min_value=0.01)
    m2 = rg.require_real(ms.get("m2_msun"), "m2_msun", min_value=0.01)

    a_rel = ((m1 + m2) * (p_out / 365.25) ** 2) ** (1.0 / 3.0)
    tau_a_d = (a_rel * m2 / (m1 + m2)) * math.sin(inc_rad) * AU_LIGHT_SEC / 86400.0
    tau_b_d = (a_rel * m1 / (m1 + m2)) * math.sin(inc_rad) * AU_LIGHT_SEC / 86400.0
    z_vec = [z_unit_scalar(ti, p_out, e_out, om_rad, tp_d) for ti in t_vec]

    chi2_star_b, _ = wls_solve(
        [ones, n_vec],
        [y_vec[i] - (-tau_b_d * z_vec[i]) for i in range(len(y_vec))],
        w_vec,
    )
    chi2_star_a, _ = wls_solve(
        [ones, n_vec],
        [y_vec[i] - (+tau_a_d * z_vec[i]) for i in range(len(y_vec))],
        w_vec,
    )
    chi2_free_lin, beta_free = wls_solve([ones, n_vec, z_vec], y_vec, w_vec)
    chi2_free_quad, _ = wls_solve([ones, n_vec, n2_vec, z_vec], y_vec, w_vec)
    amp_free_min = beta_free[2] * 1440.0

    print(f"  [PASS] Max TESS sector = {max_sec} <= 98 (52 canonical epochs)")
    print(
        f"  [PASS] Fixed Gaia DR4 NSS timing chi2: "
        f"Linear={chi2_lin:.2f}, Star A={chi2_star_a:.2f}, Star B={chi2_star_b:.2f}"
    )
    print(
        f"  [PASS] Free amplitude: {amp_free_min:.2f} min "
        f"(chi2_lin={chi2_free_lin:.2f}, chi2_quad={chi2_free_quad:.2f})"
    )
    _require_condition(abs(chi2_lin - 126.39) < 0.05, f"Unexpected chi2_lin={chi2_lin}")
    _require_condition(abs(chi2_star_b - 38.17) < 0.05, f"Unexpected chi2_star_b={chi2_star_b}")
    _require_condition(
        chi2_star_a > 420.0,
        "Hostile Control 1 failed: flipped LTTE sign (Star A) must be strongly rejected",
    )
    _require_condition(amp_free_min < -10.0, f"Unexpected amp_free_min={amp_free_min}")

    rng = random.Random(42)
    n_wo = 2000
    d_lin_true = chi2_lin - chi2_free_lin
    d_quad_true = chi2_quad - chi2_free_quad
    exc_l = 0
    exc_q = 0
    for _ in range(n_wo):
        p_rand = math.exp(rng.uniform(math.log(400.0), math.log(3000.0)))
        e_rand = rng.uniform(0.0, 0.5)
        om_rand = rng.uniform(0.0, 2.0 * math.pi)
        tp_rand = rng.uniform(0.0, p_rand)
        z_rand = [z_unit_scalar(ti, p_rand, e_rand, om_rand, tp_rand) for ti in t_vec]
        cl, _ = wls_solve([ones, n_vec, z_rand], y_vec, w_vec)
        cq, _ = wls_solve([ones, n_vec, n2_vec, z_rand], y_vec, w_vec)
        if (chi2_lin - cl) >= d_lin_true:
            exc_l += 1
        if (chi2_quad - cq) >= d_quad_true:
            exc_q += 1
    p_l = (exc_l + 1) / (n_wo + 1)
    p_q = (exc_q + 1) / (n_wo + 1)
    print(
        f"  [PASS] Wrong-orbit null ({n_wo} draws, P in 400-3000 d): "
        f"p_lin={p_l:.4f}, p_quad={p_q:.4f}"
    )
    _require_condition(p_l < 0.02 and p_q < 0.05, f"Wrong-orbit null failed: p_l={p_l}, p_q={p_q}")

    dd_rows = rg.parse_strict_csv(
        bytes_cache["data/toi5013_depth_duration.csv"],
        name="data/toi5013_depth_duration.csv",
        expected_header=TOI5013_DEPTH_HEADER,
        line_ending="crlf",
    )
    _require_condition(len(dd_rows) == 23, f"Expected 23 depth/duration rows, got {len(dd_rows)}")
    raw_depths: dict[str, float] = {}
    dil_depths: dict[str, float] = {}
    for i, r in enumerate(dd_rows):
        depth_val = rg.parse_strict_float(
            r["depth_ppm"], f"depth_duration[{i}].depth_ppm", min_value=1.0
        )
        rg.parse_strict_float(
            r["depth_err_ppm"], f"depth_duration[{i}].depth_err_ppm", min_value=1e-6
        )
        if r["dataset"] == "TPF1.5_raw":
            raw_depths[r["season"]] = depth_val
        elif r["dataset"] == "TPF1.5":
            dil_depths[r["season"]] = depth_val

    _require_condition(set(raw_depths.keys()) == {"Y5", "Y7", "Y8"}, "Missing raw TPF1.5 seasons")
    _require_condition(set(dil_depths.keys()) == {"Y5", "Y7", "Y8"}, "Missing dil TPF1.5 seasons")
    ratio_raw = raw_depths["Y8"] / raw_depths["Y5"]
    ratio_dil = dil_depths["Y8"] / dil_depths["Y5"]
    print(
        f"  [PASS] Raw 1.5-px depths: Y5={raw_depths['Y5']:.0f} -> "
        f"Y7={raw_depths['Y7']:.0f} -> Y8={raw_depths['Y8']:.0f} ppm ({ratio_raw:.3f}x)"
    )
    print(
        f"  [PASS] Dil-corr 1.5-px depths: Y5={dil_depths['Y5']:.0f} -> "
        f"Y7={dil_depths['Y7']:.0f} -> Y8={dil_depths['Y8']:.0f} ppm ({ratio_dil:.3f}x)"
    )
    _require_condition(
        1.50 <= ratio_raw <= 1.60 and 1.50 <= ratio_dil <= 1.65,
        f"Unexpected depth growth ratios: raw={ratio_raw}, dil={ratio_dil}",
    )

    ephem27 = rg.parse_strict_csv(
        bytes_cache["data/toi5013_ephemeris_2027.csv"],
        name="data/toi5013_ephemeris_2027.csv",
        expected_header=TOI5013_EPHEM_2027_HEADER,
        line_ending="crlf",
    )
    _require_condition(len(ephem27) == 40, f"Expected 40 rows in toi5013_ephemeris_2027.csv, got {len(ephem27)}")
    prev_ep: int | None = None
    for i, r in enumerate(ephem27):
        ep = rg.parse_strict_int(r["epoch"], f"ephem27[{i}].epoch", min_value=157, max_value=196)
        if prev_ep is not None:
            _require_condition(ep == prev_ep + 1, f"Non-contiguous epoch in ephem27 at row {i}")
        prev_ep = ep
        rg.parse_strict_float(r["mid_bjd_tdb"], f"ephem27[{i}].mid_bjd_tdb", min_value=2461400.0)
        rg.parse_strict_float(r["sigma_min"], f"ephem27[{i}].sigma_min", min_value=0.1)
        rg.parse_strict_float(r["ltte_oc_vs_linear_min"], f"ephem27[{i}].ltte_oc_vs_linear_min")
        rg.parse_strict_int(r["depth_dil_corr_ppm"], f"ephem27[{i}].depth_dil_corr_ppm", min_value=1000)
        rg.parse_strict_float(r["T14_h"], f"ephem27[{i}].T14_h", min_value=1.0, max_value=10.0)
        _require_condition(
            _RE_UT_MINUTE.fullmatch(r["ut_date_geocentric"]) is not None,
            f"Bad ut_date_geocentric in ephem27 row {i}",
        )
        _require_condition(
            r["tess_observable"] == "False",
            f"Unexpected tess_observable value at ephem27 row {i}",
        )
    print("  [PASS] TOI-5013 2027 ground-based ephemeris table validated (40 epochs, 157..196)")

    ltte_blk = rg.require_exact_dict(
        syn.get("ltte_timing_and_host_attribution"),
        "ltte_timing_and_host_attribution",
    )
    jm = rg.require_exact_dict(
        ltte_blk.get("joint_mcmc_astrometry_rv_timing_52_epochs"),
        "joint_mcmc_astrometry_rv_timing_52_epochs",
    )
    star_a_ast = rg.require_real(jm.get("star_A_pub_astrometry_chi2"), "star_A_pub_astrometry_chi2")
    dbic = rg.require_real(jm.get("star_B_vs_star_A_pub_dBIC"), "star_B_vs_star_A_pub_dBIC")
    _require_condition(abs(star_a_ast - 94.20) < 0.1, f"Unexpected star_A_pub_astrometry_chi2={star_a_ast}")
    _require_condition(dbic > 130.0, f"Unexpected star_B_vs_star_A_pub_dBIC={dbic}")
    print(
        f"  [PASS] Joint MCMC Star A astrometry penalty reconciled "
        f"(chi2_ast={star_a_ast:.1f}, dBIC={dbic:.1f})"
    )

    return {
        "chi2_lin": chi2_lin,
        "chi2_star_b": chi2_star_b,
        "chi2_star_a": chi2_star_a,
        "ratio_raw": ratio_raw,
        "ratio_dil": ratio_dil,
    }


def verify_tic13344668(bytes_cache: dict[str, bytes]) -> dict[str, float]:
    """Verify TIC 13344668 b embargo, N=18 ephemeris, MBB, N=17 alias kill, and geocentric UTC."""
    rg.require_exact_dict(bytes_cache, "bytes_cache")
    print("\n=== 2. VERIFYING TIC 13344668 b (Gaia DR4 2954369296952014976) ===")

    syn = rg.parse_strict_json(
        bytes_cache["data/tic13344668_synthesis.json"],
        name="data/tic13344668_synthesis.json",
    )
    syn = rg.require_exact_dict(syn, "tic13344668_synthesis")
    scope = rg.require_exact_dict(syn.get("data_scope"), "data_scope")
    max_sec_syn = rg.require_int(
        scope.get("max_tess_sector_photometry"),
        "max_tess_sector_photometry",
        min_value=1,
        max_value=98,
    )
    used_sectors = rg.require_exact_sequence(
        scope.get("used_tess_sectors"), "used_tess_sectors", container_types=(list,), min_len=1
    )
    used_sec_ints = [
        rg.require_int(s, f"used_tess_sectors[{i}]", min_value=1, max_value=98)
        for i, s in enumerate(used_sectors)
    ]
    _require_condition(max_sec_syn <= 98 and max(used_sec_ints) == 98, "TIC 13344668 sector boundary error")

    s98 = rg.require_exact_dict(syn.get("s98_transit_recovery"), "s98_transit_recovery")
    tc5_blk = rg.require_exact_dict(s98.get("tc_s5_bjd_tdb"), "tc_s5_bjd_tdb")
    tc98_blk = rg.require_exact_dict(s98.get("tc_s98_bjd_tdb"), "tc_s98_bjd_tdb")
    tc5 = rg.require_real(tc5_blk.get("value"), "tc5")
    e5 = rg.require_real(tc5_blk.get("err"), "e5", min_value=1e-9)
    tc98 = rg.require_real(tc98_blk.get("value"), "tc98")
    e98 = rg.require_real(tc98_blk.get("err"), "e98", min_value=1e-9)

    p_calc = (tc98 - tc5) / 18.0
    sig_p = math.hypot(e5, e98) / 18.0

    un18 = rg.require_exact_dict(syn.get("unique_n18_ephemeris"), "unique_n18_ephemeris")
    gaia_p = rg.require_exact_sequence(
        un18.get("gaia_dr4_period_d"), "gaia_dr4_period_d", container_types=(list,), min_len=2, max_len=2
    )
    sub_p = rg.require_exact_sequence(
        un18.get("subjak_v1_period_d"), "subjak_v1_period_d", container_types=(list,), min_len=3, max_len=3
    )
    gain_dr4 = rg.require_real(gaia_p[1], "gaia_dr4_period_err", min_value=1e-9) / sig_p
    sub_err = 0.5 * (
        rg.require_real(sub_p[1], "subjak_err_lo", min_value=1e-9)
        + rg.require_real(sub_p[2], "subjak_err_hi", min_value=1e-9)
    )
    gain_sub = sub_err / sig_p

    print(f"  [PASS] Unique N = 18 period: P = {p_calc:.6f} +/- {sig_p:.6f} d")
    print(f"  [PASS] Period uncertainty collapse: {gain_dr4:.0f}x vs Gaia DR4; {gain_sub:.0f}x vs Subjak v1")
    _require_condition(abs(p_calc - 141.456824) < 5e-5, f"Period mismatch: {p_calc}")
    _require_condition(
        1150.0 < gain_dr4 < 1350.0 and 3900.0 < gain_sub < 4400.0,
        f"Unexpected period gain: dr4={gain_dr4}, subjak={gain_sub}",
    )

    mbb = rg.require_exact_dict(s98.get("moving_block_bootstrap"), "moving_block_bootstrap")
    n_draws = rg.require_int(mbb.get("n_draws_per_block_length"), "n_draws_per_block_length", min_value=1)
    exceedances = rg.require_int(mbb.get("exceedances"), "exceedances", min_value=0)
    ub95_stored = rg.require_real(mbb.get("one_sided_95pct_upper_bound_p"), "one_sided_95pct_upper_bound_p")
    z_rms = rg.require_real(mbb.get("z_rms_sigma"), "z_rms_sigma", min_value=1.0)
    p_ub95 = -math.log(0.05) / n_draws
    _require_condition(exceedances == 0 and n_draws == 40000, "Moving-block bootstrap count mismatch")
    _require_condition(abs(p_ub95 - ub95_stored) < 1e-6, "Moving-block bootstrap 95% UB mismatch")
    print(
        f"  [PASS] Moving-block bootstrap: 0/{n_draws}, "
        f"95% UB p < {p_ub95:.2e}, Z_rms = {z_rms:.2f} sigma"
    )

    cyc_rows = rg.parse_strict_csv(
        bytes_cache["data/tic13344668_s32_cycle_check.csv"],
        name="data/tic13344668_s32_cycle_check.csv",
        expected_header=TIC_S32_CYCLE_HEADER,
        line_ending="lf",
    )
    _require_condition(len(cyc_rows) == 5, f"Expected 5 cycle rows, got {len(cyc_rows)}")
    cyc_by_n: dict[int, dict[str, str]] = {}
    for i, r in enumerate(cyc_rows):
        nc = rg.parse_strict_int(r["N_cycles"], f"cyc[{i}].N_cycles", min_value=16, max_value=20)
        cyc_by_n[nc] = r
    _require_condition(set(cyc_by_n.keys()) == {16, 17, 18, 19, 20}, "Cycle check N set mismatch")

    c17 = cyc_by_n[17]
    c18 = cyc_by_n[18]
    c17_dip = rg.parse_strict_float(c17["S32_obs_dip_pct"], "c17.S32_obs_dip_pct")
    c17_z = rg.parse_strict_float(c17["z_vs_GaiaDR4"], "c17.z_vs_GaiaDR4")
    c18_z = rg.parse_strict_float(c18["z_vs_GaiaDR4"], "c18.z_vs_GaiaDR4")
    _require_condition(c17["inside_S32"] == "True" and c17_dip < 0.0, "Hostile Control 2 failed: N=17 S32 dip")
    _require_condition(abs(c17_z) > 35.0, "Hostile Control 2 failed: N=17 Gaia tension")
    _require_condition(c18["inside_S32"] == "False" and abs(c18_z) < 2.0, "N=18 cycle check failed")
    print(
        f"  [PASS] Hostile N = 17 alias rejected: "
        f"S32 dip = {c17_dip:.3f}%, Gaia tension = {c17_z:+.1f} sigma"
    )

    target = rg.require_exact_dict(syn.get("target"), "target")
    ra_deg = rg.require_real(target.get("ra_deg"), "ra_deg", min_value=0.0, max_value=360.0)
    dec_deg = rg.require_real(target.get("dec_deg"), "dec_deg", min_value=-90.0, max_value=90.0)

    ephem_rows = rg.parse_strict_csv(
        bytes_cache["data/transit_predictions_2027_2028.csv"],
        name="data/transit_predictions_2027_2028.csv",
        expected_header=TIC_PRED_HEADER,
        line_ending="crlf",
    )
    _require_condition(len(ephem_rows) == 6, f"Expected 6 prediction rows, got {len(ephem_rows)}")

    syn_ephem = rg.require_exact_sequence(
        syn.get("corrected_geocentric_ephemeris_2027_2028"),
        "corrected_geocentric_ephemeris_2027_2028",
        container_types=(list,),
        min_len=6,
        max_len=6,
    )

    for idx, (r, syn_r) in enumerate(zip(ephem_rows, syn_ephem)):
        syn_r_d = rg.require_exact_dict(syn_r, f"syn_ephem[{idx}]")
        k = rg.parse_strict_int(r["epoch_k_from_S5"], f"ephem[{idx}].k", min_value=21, max_value=26)
        _require_condition(k == 21 + idx, f"Unexpected epoch k={k} at index {idx}")
        _require_condition(
            rg.require_int(syn_r_d.get("epoch_k_from_S5"), "syn_k") == k,
            f"JSON/CSV epoch mismatch at k={k}",
        )
        bjd_tdb = rg.parse_strict_float(r["bjd_tdb_mid"], f"ephem[{idx}].bjd_tdb_mid")
        ltt_stored = rg.parse_strict_float(r["ltt_bary_to_geo_s"], f"ephem[{idx}].ltt_bary_to_geo_s")
        tdb_utc_stored = rg.parse_strict_float(r["tdb_minus_utc_s"], f"ephem[{idx}].tdb_minus_utc_s")
        sigma_min = rg.parse_strict_float(r["sigma_minutes"], f"ephem[{idx}].sigma_minutes", min_value=0.1)

        _require_condition(
            _RE_UT_SECOND_UTC.fullmatch(r["geocentric_utc_mid"]) is not None,
            f"Bad geocentric_utc_mid format at k={k}",
        )
        _require_condition(
            _RE_UT_SECOND_UTC.fullmatch(r["geocentric_utc_ingress_T1"]) is not None,
            f"Bad geocentric_utc_ingress_T1 format at k={k}",
        )
        _require_condition(
            _RE_UT_SECOND_UTC.fullmatch(r["geocentric_utc_egress_T4"]) is not None,
            f"Bad geocentric_utc_egress_T4 format at k={k}",
        )
        _require_condition(
            _RE_UTC_DATE.fullmatch(r["utc_date"]) is not None,
            f"Bad utc_date format at k={k}",
        )
        _require_condition(
            syn_r_d.get("geocentric_utc_mid") == r["geocentric_utc_mid"],
            f"JSON/CSV geocentric UTC mismatch at k={k}",
        )

        bjd_pred = tc5 + k * p_calc
        _require_condition(abs(bjd_tdb - bjd_pred) < 1e-5, f"BJD mismatch at k={k}")

        ltt_approx = approx_earth_bary_ltt_seconds(bjd_tdb, ra_deg, dec_deg)
        _require_condition(
            abs(ltt_approx - ltt_stored) < 6.0,
            f"LTT sign/magnitude error at k={k}: approx={ltt_approx:.2f} vs stored={ltt_stored:.2f}",
        )

        jd_geo_utc = bjd_tdb - (ltt_stored + tdb_utc_stored) / 86400.0
        dt_calc = jd_utc_to_datetime(jd_geo_utc).strftime("%Y-%m-%d %H:%M:%S UTC")
        _require_condition(
            dt_calc == r["geocentric_utc_mid"],
            f"UTC conversion mismatch at k={k}: {dt_calc} vs {r['geocentric_utc_mid']}",
        )

        if k == 21:
            _require_condition(
                dt_calc == "2027-01-10 03:14:51 UTC",
                f"Expected 2027-01-10 03:14:51 UTC, got {dt_calc}",
            )
            _require_condition(abs(sigma_min - 4.54) < 0.02, f"Unexpected k=21 sigma_min={sigma_min}")
            wrong_no_ltt = jd_utc_to_datetime(
                bjd_tdb - tdb_utc_stored / 86400.0
            ).strftime("%Y-%m-%d %H:%M:%S UTC")
            _require_condition(wrong_no_ltt != dt_calc, "Hostile Control 3 failed: LTT trap not triggered")
            print(
                f"  [PASS] Hostile LTT-omission trap caught at k=21: "
                f"true GeoUTC={dt_calc} vs wrong BJD_UTC={wrong_no_ltt} (offset {ltt_stored:+.2f}s)"
            )

    print(
        "  [PASS] All 6 corrected geocentric LTT UTC epochs (k = 21..26) "
        "verified to 0.0 s against stored LTT and within < 6 s of analytical Earth orbit!"
    )
    return {
        "period_d": p_calc,
        "sigma_period_d": sig_p,
        "gain_dr4": gain_dr4,
        "gain_subjak": gain_sub,
    }


def verify_all(repo_root: object = ROOT) -> dict[str, object]:
    """Run full release integrity verification followed by TOI-5013 and TIC 13344668 b checks."""
    bytes_cache: dict[str, bytes] = {}
    integrity = rg.verify_release_integrity(repo_root, bytes_cache=bytes_cache)
    print(
        f"=== 0. RELEASE INTEGRITY VERIFIED ({integrity['file_count']} tracked files, "
        f"{integrity['pinned_count']} pinned inputs, Zenodo {integrity['zenodo_version']}, "
        f"W3C PNG 3rd ed. OK) ==="
    )
    toi_res = verify_toi5013(bytes_cache)
    tic_res = verify_tic13344668(bytes_cache)
    print("\nALL VERIFICATION CHECKS & HOSTILE NEGATIVE CONTROLS PASSED (100%).")
    return {
        "integrity": integrity,
        "toi5013": toi_res,
        "tic13344668": tic_res,
    }


def _build_chunk(chunk_type: bytes, data: bytes) -> bytes:
    rg.require_bytes(chunk_type, "chunk_type", min_len=4, max_len=4)
    rg.require_bytes(data, "data")
    crc = zlib.crc32(chunk_type + data) & 0xFFFFFFFF
    return struct.pack(">I", len(data)) + chunk_type + data + struct.pack(">I", crc)


def _build_test_png(
    width: int,
    height: int,
    bit_depth: int,
    color_type: int,
    scanlines: bytes,
    *,
    interlace: int = 0,
    plte: bytes | None = None,
    extra_before_plte: tuple[tuple[bytes, bytes], ...] = (),
    extra_after_plte: tuple[tuple[bytes, bytes], ...] = (),
    extra_after_idat: tuple[tuple[bytes, bytes], ...] = (),
) -> bytes:
    rg.require_int(width, "width", min_value=1, max_value=4096)
    rg.require_int(height, "height", min_value=1, max_value=4096)
    rg.require_int(bit_depth, "bit_depth", min_value=1, max_value=16)
    rg.require_int(color_type, "color_type", min_value=0, max_value=6)
    rg.require_bytes(scanlines, "scanlines", min_len=1)
    rg.require_int(interlace, "interlace", min_value=0, max_value=1)
    if plte is not None:
        rg.require_bytes(plte, "plte", min_len=1)
    for label, seq in (
        ("extra_before_plte", extra_before_plte),
        ("extra_after_plte", extra_after_plte),
        ("extra_after_idat", extra_after_idat),
    ):
        rg.require_exact_sequence(seq, label, container_types=(tuple,))
        for idx, item in enumerate(seq):
            rg.require_exact_sequence(item, f"{label}[{idx}]", container_types=(tuple,), min_len=2, max_len=2)
            rg.require_bytes(item[0], f"{label}[{idx}][0]", min_len=4, max_len=4)
            rg.require_bytes(item[1], f"{label}[{idx}][1]")

    ihdr = struct.pack(">IIBBBBB", width, height, bit_depth, color_type, 0, 0, interlace)
    parts = [rg.PNG_SIGNATURE, _build_chunk(b"IHDR", ihdr)]
    for ct, cd in extra_before_plte:
        parts.append(_build_chunk(ct, cd))
    if plte is not None:
        parts.append(_build_chunk(b"PLTE", plte))
    for ct, cd in extra_after_plte:
        parts.append(_build_chunk(ct, cd))
    parts.append(_build_chunk(b"IDAT", zlib.compress(scanlines)))
    for ct, cd in extra_after_idat:
        parts.append(_build_chunk(ct, cd))
    parts.append(_build_chunk(b"IEND", b""))
    return b"".join(parts)


def run_selftest() -> None:
    """Comprehensive pure-stdlib self-test for release_guard and verify_all."""
    class _SubInt(int):
        pass

    class _SubStr(str):
        pass

    class _SubBytes(bytes):
        pass

    # 1. Strict exact types and kwarg validation before branching
    rg.expect_error(TypeError, rg.require_int, True, "flag")
    rg.expect_error(TypeError, rg.require_int, _SubInt(5), "sub")
    rg.expect_error(ValueError, rg.require_int, 1000, "x", max_digits=3)
    rg.expect_error(ValueError, rg.require_int, -1000, "x", max_digits=3)
    _require_condition(rg.require_int(999, "x", max_digits=3) == 999, "max_digits 999 failed")
    rg.expect_error(TypeError, rg.require_real, True, "b")
    rg.expect_error(TypeError, rg.require_real, "bad", "x", max_digits=True)
    rg.expect_error(ValueError, rg.require_real, "bad", "x", min_value=5.0, max_value=1.0)
    rg.expect_error(ValueError, rg.require_real, float("nan"), "nan")
    rg.expect_error(ValueError, rg.require_real, float("inf"), "inf")
    rg.expect_error(TypeError, rg.require_str, _SubStr("abc"), "sub")
    rg.expect_error(TypeError, rg.require_bytes, bytearray(b"abc"), "ba")
    rg.expect_error(TypeError, rg.require_bytes, _SubBytes(b"abc"), "sb")
    rg.expect_error(TypeError, rg.expect_error, "not_exc", lambda: None)
    rg.expect_error(TypeError, rg.expect_error, ValueError, "not_callable")

    # 2. Base-10 digit bounds before conversion
    rg.expect_error(ValueError, rg.parse_strict_int, "10000", "n", max_digits=4)
    rg.expect_error(ValueError, rg.parse_strict_int, "-10000", "n", max_digits=4)
    rg.expect_error(ValueError, rg.parse_strict_int, "+5", "n", max_digits=4)
    rg.expect_error(ValueError, rg.parse_strict_float, "1.23456", "f", max_digits=5)
    rg.expect_error(ValueError, rg.parse_strict_float, "1e400", "f", max_digits=10)
    rg.expect_error(ValueError, rg.parse_strict_fraction, "12345/2", "fr", max_digits=4)
    _require_condition(rg.parse_strict_fraction("-12/34", "fr", max_digits=4) == (-12, 34), "fraction parse failed")

    # 3. Strict UTF-8 LF decoder & strict JSON
    rg.expect_error(ValueError, rg.decode_strict_utf8_lf, b"\xef\xbb\xbfok", name="bom")
    rg.expect_error(ValueError, rg.decode_strict_utf8_lf, b"a\r\nb\n", name="crlf")
    rg.expect_error(ValueError, rg.decode_strict_utf8_lf, b"a\x00b", name="nul")
    rg.expect_error(ValueError, rg.decode_strict_utf8_lf, "a\u2028b".encode("utf-8"), name="u2028")
    rg.expect_error(ValueError, rg.parse_strict_json, b'{"a": 1, "a": 2}', name="dup")
    rg.expect_error(ValueError, rg.parse_strict_json, b'{"a": NaN}', name="nan")
    rg.expect_error(ValueError, rg.parse_strict_json, b'{"a": 1e400}', name="inf_overflow")
    rg.expect_error(ValueError, rg.parse_strict_json, b'{"a": 1} trailing', name="trail")
    rg.expect_error(ValueError, rg.parse_strict_json, b"[[[[1]]]]", name="depth", max_depth=3)
    rg.expect_error(ValueError, rg.dump_strict_json, {"x": float("nan")})

    # 4. Strict RFC 4180 CSV parser
    rg.expect_error(
        ValueError,
        rg.parse_strict_csv,
        b'a,b\n1,2"3\n',
        name="bare_quote",
        expected_header=("a", "b"),
    )
    rg.expect_error(
        ValueError,
        rg.parse_strict_csv,
        b'a,b\n1,"line1\nline2"\n',
        name="multiline",
        expected_header=("a", "b"),
    )
    rg.expect_error(
        ValueError,
        rg.parse_strict_csv,
        b"a,b\n1,\x07\n",
        name="ctrl_bel",
        expected_header=("a", "b"),
    )
    rg.expect_error(
        ValueError,
        rg.parse_strict_csv,
        "a,b\n1,\u0080\n".encode("utf-8"),
        name="ctrl_c1",
        expected_header=("a", "b"),
    )
    rg.expect_error(
        ValueError,
        rg.parse_strict_csv,
        b"a,b\n1,2\n1,2\n",
        name="dup_row",
        expected_header=("a", "b"),
    )
    rg.expect_error(
        ValueError,
        rg.parse_strict_csv,
        b"a,b\r\n1,2\n",
        name="mixed_crlf",
        expected_header=("a", "b"),
        line_ending="crlf",
    )

    # 5. Non-blocking regular-file I/O, FIFO rejection, path safety, bytes_cache single read
    with tempfile.TemporaryDirectory() as td:
        real_td = str(rg.resolve_safe_posix_path(td))
        reg_file = os.path.join(real_td, "sample.txt")
        with open(reg_file, "wb") as fh:
            fh.write(b"hello\n")
        sym_file = os.path.join(real_td, "sym.txt")
        os.symlink(reg_file, sym_file)
        fifo_file = os.path.join(real_td, "pipe.fifo")
        os.mkfifo(fifo_file)
        sub_dir = os.path.join(real_td, "sub")
        os.mkdir(sub_dir)
        sym_dir = os.path.join(real_td, "symdir")
        os.symlink(sub_dir, sym_dir)

        rg.expect_error(ValueError, rg.resolve_safe_posix_path, real_td + "/")
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, real_td + "/.")
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, real_td + "//sample.txt")
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, reg_file + "/../sample.txt")
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, sym_dir + "/../sample.txt")
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, sym_file)
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, real_td + "/.git/HEAD", allow_nonexistent_leaf=True)
        rg.expect_error(ValueError, rg.resolve_safe_posix_path, real_td + "/.GIT/HEAD", allow_nonexistent_leaf=True)
        rg.expect_error(ValueError, rg.read_regular_file_bytes, fifo_file)
        rg.expect_error(ValueError, rg.read_regular_file_bytes, sym_file)

        cache: dict[str, bytes] = {}
        data1 = rg.read_regular_file_bytes(reg_file, bytes_cache=cache, cache_key="sample")
        with open(reg_file, "wb") as fh:
            fh.write(b"mutated_after_first_read\n")
        data2 = rg.read_regular_file_bytes(reg_file, bytes_cache=cache, cache_key="sample")
        _require_condition(data1 == b"hello\n" and data2 == b"hello\n", "bytes_cache single-read check failed")

        # Exact concrete Path enforcement on private git/inventory helpers
        class _SubPath(type(Path("/"))):
            pass

        rg.expect_error(TypeError, rg._validate_git_dir, _SubPath(td) / ".git")
        rg.expect_error(TypeError, rg._validate_git_dir, True)
        rg.expect_error(TypeError, rg._validate_git_dir, 1.0)
        rg.expect_error(TypeError, rg._validate_git_dir, td)
        rg.expect_error(TypeError, rg._collect_repo_inventory, _SubPath(td))
        rg.expect_error(TypeError, rg._collect_repo_inventory, True)
        rg.expect_error(TypeError, rg._collect_repo_inventory, 1.0)
        rg.expect_error(TypeError, rg._collect_repo_inventory, td)

    # 6. W3C PNG 3rd ed. quick smoke tests (exhaustive tests live in generate_figures --selftest)
    plte_2 = bytes([0, 0, 0, 255, 255, 255])
    good_idx = _build_test_png(2, 1, 8, 3, b"\x00\x00\x01", plte=plte_2)
    info = rg.validate_png_bytes(good_idx, name="good_idx")
    _require_condition(info["width"] == 2 and info["palette_entries"] == 2, "valid indexed PNG failed")
    bad_idx = _build_test_png(2, 1, 8, 3, b"\x00\x00\x02", plte=plte_2)
    rg.expect_error(ValueError, rg.validate_png_bytes, bad_idx, name="bad_idx")

    # 7. Math & ephemeris helpers strict validation
    rg.expect_error(TypeError, solve_kepler, True, 0.1)
    rg.expect_error(ValueError, solve_kepler, 0.5, 1.0)
    rg.expect_error(TypeError, wls_solve, [[1.0, 1.0]], [True, 1.0], [1.0, 1.0])
    rg.expect_error(ValueError, approx_earth_bary_ltt_seconds, 2460000.0, 400.0, 0.0)
    _require_condition(
        jd_utc_to_datetime(2440587.5).strftime("%Y-%m-%d %H:%M:%S UTC") == "1970-01-01 00:00:00 UTC",
        "jd_utc_to_datetime epoch failed",
    )

    print("SELFTEST PASSED: verification/verify_all.py & verification/release_guard.py (100%).")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Pure-stdlib verification suite for TOI-5013 and TIC 13344668 b."
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Run self-tests for release_guard and verify_all.",
    )
    args = parser.parse_args(argv)
    if args.selftest:
        run_selftest()
        return 0
    verify_all(ROOT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
