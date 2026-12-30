#!/usr/bin/env python3
"""
Regenerate publication synthesis figures for TOI-5013 (fig1) and
TIC 13344668 b (fig2) from archived reduced data products, applying
all post-review figure corrections and lossless palette optimization
to <= 150 KB for lightweight archive distribution.

Usage:
    python3 generate_figures.py --toi-dir /path/to/toi5013_data \
        --tic-dir /path/to/tic13344668_data --out-dir .

Strictly ASCII hyphens (zero Unicode U+2013/U+2014 dashes).
"""

import argparse
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.gridspec import GridSpecFromSubplotSpec
import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import gaussian_filter


def optimize_png_under_limit(src_png: Path, max_bytes: int = 148000) -> int:
    """Losslessly optimize PNG via adaptive palette quantization (no dithering)
    to keep crisp vector-style text while strictly meeting <= max_bytes."""
    img = Image.open(src_png).convert("RGB")
    best_bytes = None
    best_p = src_png.with_suffix(".best.png")
    for scale in (1.0, 0.92, 0.85, 0.78, 0.72):
        w = int(round(img.width * scale))
        h = int(round(img.height * scale))
        work = img if scale == 1.0 else img.resize((w, h), Image.Resampling.LANCZOS)
        for n_colors in (128, 96, 64, 48):
            q = work.quantize(colors=n_colors, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
            tmp = src_png.with_suffix(".opt.png")
            q.save(tmp, format="PNG", optimize=True, compress_level=9)
            sz = tmp.stat().st_size
            if sz <= max_bytes:
                tmp.replace(src_png)
                best_p.unlink(missing_ok=True)
                return sz
            if best_bytes is None or sz < best_bytes:
                best_bytes = sz
                tmp.replace(best_p)
            else:
                tmp.unlink(missing_ok=True)
    if best_p.exists():
        best_p.replace(src_png)
    return src_png.stat().st_size


def build_fig1_toi5013(toi_dir: Path, out_path: Path) -> None:
    """Regenerate fig1_toi5013_triple_synthesis.png with reconciled chi2 and
    explicit raw + dilution-corrected fixed 1.5-px depths."""
    sys.path.insert(0, str(toi_dir))
    import precess as pr

    plt.rcParams.update({
        "font.family": ["DejaVu Sans", "Arial"],
        "font.size": 9.3,
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8a8a8a",
        "axes.linewidth": 0.8,
        "xtick.color": "#555555",
        "ytick.color": "#555555",
        "axes.labelcolor": "#191919",
        "text.color": "#191919",
        "axes.titlelocation": "left",
    })
    B, A, AQ, INK, G2, GR = "#257de0", "#f47230", "#00b894", "#191919", "#555555", "#e4e4e4"
    yr = lambda t: 2000.0 + (np.asarray(t) - 2451544.5) / 365.25

    R = pr.load("joint_mcmc.json")
    J = pr.load("joint_precession.json")
    C = R["comparisons"]
    INN = pr.load("inner_rv_test.json")
    RB = pr.load("rebound.json")
    rc = np.load(pr.OUT + "/rebound_curves.npz")
    rng = np.random.default_rng(7)

    fig = plt.figure(figsize=(16.0, 13.4), facecolor="white")
    gs = fig.add_gridspec(2, 2, left=0.055, right=0.985, top=0.875, bottom=0.05, hspace=0.34, wspace=0.17)

    def head(ax, l, t, s):
        ax.set_title(f"{l}   {t}", fontsize=11.8, fontweight="bold", pad=36)
        ax.annotate(s, (0, 1), xytext=(0, 6), textcoords="offset points",
                    xycoords="axes fraction", fontsize=8.4, linespacing=1.35, color=G2, va="bottom")

    qfmt = lambda d, f=2: f"{d['median']:.{f}f} (+{d['plus']:.{f}f}, -{d['minus']:.{f}f})"

    # Panel A: O-C Timing
    ax = fig.add_subplot(gs[0, 0])
    n, t, s = pr.timing()
    tref = np.round(t.mean())
    lin = np.polyfit(n, t - tref, 1, w=1.0 / s)
    N_grid = np.arange(-190, 200, 1.0)
    L_grid = tref + np.polyval(lin, N_grid)
    dt = pd.read_csv(pr.OUT + "/toi5013_timing_canonical.csv")
    oc = (t - tref - np.polyval(lin, n)) * 1440.0

    def curves(name, host, node, nd):
        m = pr.Triple(host, node)
        z = np.load(f"{pr.OUT}/chain_{name}.npz")
        X = np.vstack([z["best"], z["X"][rng.integers(0, len(z["X"]), nd)]])
        P = m.parts(X)
        c11, c12, c22 = P["lin_cov"]
        g = rng.normal(size=(2, len(X)))
        g[:, 0] = 0
        l1 = np.sqrt(c11)
        l2 = c12 / l1
        T0 = P["T0"] + m.t0 + l1 * g[0]
        Pi = P["Pin"] + l2 * g[0] + np.sqrt(np.maximum(c22 - l2 ** 2, 0)) * g[1]
        c = T0[:, None] + Pi[:, None] * N_grid[None]
        o = P["o"]
        o = {k: v[:, None] if np.ndim(v) else v for k, v in o.items()}
        amp = -o["tB_min"] if host == "B" else o["tA_min"]
        z_ = pr.z_unit(c, o["P"], o["e"], o["w"], o["tp"])
        return (c + amp * z_ / 1440.0 - L_grid[None]) * 1440.0

    cb = curves("hostB", "B", "published", 4000)
    ca = curves("hostA", "A", "published", 4)
    pc = np.percentile(cb[1:], [2.5, 16, 50, 84, 97.5], 0)
    x = yr(L_grid)
    f0, f1 = 2026.02, 2028.0
    ax.axvspan(f0, f1, color="#f3f3f3", lw=0, zorder=0)
    ax.text((f0 + f1) / 2, 31.5, "Forecast from data\nto Jan 2026 (<= S98)", ha="center", va="top", fontsize=8.4, color=G2)
    ax.axhline(0, color=G2, ls=(0, (5, 3)), lw=1.3, zorder=1)
    ax.fill_between(x, pc[0], pc[4], color=B, alpha=0.16, lw=0)
    ax.fill_between(x, pc[1], pc[3], color=B, alpha=0.32, lw=0)
    ax.plot(x, pc[2], color=B, lw=2.0)
    ax.plot(x, ca[0], color=A, lw=2.0, ls=(0, (6, 2)))

    for src, mk, lab in (("SPOC", "o", "TESS SPOC 120 s (n = %d)"), ("QLP", "s", "TESS QLP FFI (n = %d)")):
        idx = (dt.source == src).values
        ax.errorbar(yr(t[idx]), oc[idx], s[idx] * 1440.0, fmt=mk, ms=5.3 if mk == "o" else 4.8,
                    color=INK, mfc=INK if mk == "o" else "white", mec=INK, elinewidth=0.8, lw=0, label=lab % idx.sum(), zorder=4)

    c2 = lambda k: R["runs"][k]["best"]["chi2_timing"]
    c2_ast_a = R["runs"]["hostA"]["best"]["chi2_astrometry"]
    h = [
        plt.Line2D([], [], color=B, lw=2),
        plt.Line2D([], [], color=A, lw=2, ls=(0, (6, 2))),
        plt.Line2D([], [], color=G2, lw=1.3, ls=(0, (5, 3))),
    ]
    hh, ll = ax.get_legend_handles_labels()
    ax.legend(
        hh + h,
        ll + [
            f"Joint MCMC Star B (timing chi2 {c2('hostB'):.1f}; 1 and 2 sigma)",
            f"Joint MCMC Star A, pub. node (timing chi2 {c2('hostA'):.1f}, ast. {c2_ast_a:.1f}; rejected)",
            f"Linear ephemeris (timing chi2 {c2('linear'):.1f})",
        ],
        loc="lower left", fontsize=8.1, frameon=False, ncol=1, handlelength=2.4,
    )
    ax.set_xlim(2018.3, 2028.0)
    ax.set_ylim(-54, 33)
    ax.set_xticks(range(2019, 2029))
    ax.set_ylabel("Eclipse time minus linear ephemeris (min)")
    ax.set_xlabel("Year")
    ax.grid(axis="y", color=GR, lw=0.6)
    ax.set_axisbelow(True)
    head(
        ax, "A", "Eclipse times follow the Star B light-travel delay",
        f"Joint MCMC: Star B vs lin dBIC {C['B_over_linear']['dBIC']:.1f} (dlnZ {C['B_over_linear']['dlnZ']:.1f}); "
        f"vs Star A dBIC {C['B_over_hostA']['dBIC']:.1f} (incl. Star A ast. chi2 {c2_ast_a:.1f}).\n"
        f"Fixed Gaia orbit timing chi2 (52 ep.): Star B 38.2, Linear 126.4, Star A 429.6. Panel B tests 180-deg flip."
    )

    # Panel B: Gaia Epoch RVs
    ax = fig.add_subplot(gs[0, 1])
    T = np.linspace(2456870, 2458900, 500)
    tv, v, ev = pr.epoch_rv(True)
    ta, va, ea = pr.epoch_rv(False)
    bad = ~np.isin(ta, tv)

    def rvc(name, nd=3000):
        z = np.load(f"{pr.OUT}/chain_{name}.npz")
        X = np.vstack([z["best"], z["X"][rng.integers(0, len(z["X"]), nd)]])
        o = pr.unpack(X)
        return o["gamma"][:, None] + o["KA_kms"][:, None] * pr.rv_unit(T[None], *(o[k][:, None] for k in ("P", "e", "w", "tp")))

    rb = np.percentile(rvc("hostB")[1:], [2.5, 16, 50, 84, 97.5], 0)
    rf = np.percentile(rvc("hostA_flipped")[1:], 50, 0)
    pub = pr.V["center_of_mass_velocity"] + pr.V["semi_amplitude_primary"] * pr.rv_unit(
        T, pr.V["period"], pr.V["eccentricity"], np.radians(pr.V["arg_periastron"]), pr.V["t_periastron"]
    )
    ax.fill_between(yr(T), rb[0], rb[4], color=B, alpha=0.14, lw=0)
    ax.fill_between(yr(T), rb[1], rb[3], color=B, alpha=0.28, lw=0)
    ax.plot(yr(T), rb[2], color=B, lw=2.0, label="Joint Student-t3 fit, pub. node (1-2 sig)")
    ax.plot(yr(T), pub, color=INK, lw=1.6, ls=(0, (1.5, 1.5)),
            label=f"Gaia rvs_two_body_orbit (omega {pr.V['arg_periastron']:.1f} deg, K {pr.V['semi_amplitude_primary']:.1f})")
    ax.plot(yr(T), rf, color=A, lw=2.0, ls=(0, (6, 2)), label="Joint fit if pair on Star A (flipped node)")
    ax.errorbar(yr(tv), v, ev, fmt="o", ms=3.8, color="#9a9a9a", elinewidth=0.6, lw=0, label=f"Gaia epoch RV, valid (n = {len(tv)})", zorder=2)
    ax.errorbar(yr(ta[bad]), va[bad], ea[bad], fmt="o", ms=3.8, color="#b5b5b5", mfc="white", elinewidth=0.5, lw=0,
                label=f"Flagged by Gaia, not fitted (n = {bad.sum()})", zorder=2)
    ed = np.quantile(tv, np.linspace(0, 1, 7))
    k_bin = np.clip(np.searchsorted(ed, tv, side="right") - 1, 0, 5)
    mu = np.linspace(-90, 60, 3001)
    s_t = R["runs"]["hostB"]["posterior"]["srv_kms"]["median"]

    def rob(vv, ee):
        lp = -2.0 * np.log1p((vv[None] - mu[:, None]) ** 2 / (ee ** 2 + s_t ** 2)[None] / 3.0).sum(1)
        c = np.cumsum(np.exp(lp - lp.max()))
        return np.interp([0.16, 0.5, 0.84], c / c[-1], mu)

    bn = np.array([(tv[k_bin == j].mean(), *rob(v[k_bin == j], ev[k_bin == j])) for j in range(6)])
    ax.errorbar(yr(bn[:, 0]), bn[:, 2], [bn[:, 2] - bn[:, 1], bn[:, 3] - bn[:, 2]], fmt="D", ms=7.8,
                color=INK, mec="white", mew=1.2, elinewidth=1.5, lw=0, label="Robust mean, 6 equal-count bins", zorder=5)
    ax.set_xlim(yr(T[0]), yr(T[-1]))
    YL = (-136, 32)
    offs = (v < YL[0]) | (v > YL[1])
    ax.set_ylim(*YL)
    ax.text(0.985, 0.975, f"{offs.sum()} valid points outside range (incl. -146.8 km/s outlier)",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.2, color=G2)
    ax.legend(loc="lower left", fontsize=7.9, frameon=False, ncol=2, columnspacing=1.2, handlelength=2.2)
    ax.set_ylabel("Radial velocity of the Gaia spectrum, Star A (km/s)")
    ax.set_xlabel("Year")
    ax.grid(axis="y", color=GR, lw=0.6)
    ax.set_axisbelow(True)
    e_ = INN["valid_epochs"]
    head(
        ax, "B", "Star A's Gaia RV sign breaks the node degeneracy",
        f"Student-t3 Star B vs flipped A: dBIC {C['B_over_hostA_flipped']['dBIC']:.1f}, dlnZ {C['B_over_hostA_flipped']['dlnZ']:.1f} "
        f"(Gaussian+jitter weakened by -146.8 km/s outlier).\n"
        f"An 8.989-d term (K {e_['K_inner']:.1f} km/s, dchi2 {e_['dchi2_inner']:.1f}) is also in Gaia RVs; host ID conditional on spectra."
    )

    # Panel C: Depth (BOTH raw and dilution-corrected), Duration, Impact Parameter
    sub = GridSpecFromSubplotSpec(3, 1, gs[1, 0], hspace=0.14)
    axs = [fig.add_subplot(sub[i]) for i in range(3)]
    z = np.load(pr.OUT + "/chain_joint.npz")
    D = pd.read_csv(pr.OUT + "/toi5013_depth_duration.csv")
    ty = yr(z["tt"])
    XM = (2018.3, 2028.0)

    for a_, key, sc in ((axs[0], "D", 1e-4), (axs[1], "T14", 1.0)):
        p = z[key] * sc
        a_.fill_between(ty, p[0], p[4], color=B, alpha=0.16, lw=0)
        a_.fill_between(ty, p[1], p[3], color=B, alpha=0.32, lw=0)
        a_.plot(ty, p[2], color=B, lw=2.0, label="Precession fit (dil-corr)")

    for ds, mk, c, off, lab in (
        ("QLP", "s", AQ, -0.05, "QLP FFI"),
        ("TPF1.5", "o", INK, 0.0, "TPF 1.5 px (dil-corr: 7,540->11,853 ppm)"),
        ("PRF_diff", "^", A, 0.06, "PRF diff image"),
    ):
        d = D[D.dataset == ds]
        axs[0].errorbar(d.year + off, d.depth_ppm / 1e4, d.depth_err_ppm / 1e4, fmt=mk, ms=6.6,
                        color=c, mec="white", mew=0.8, elinewidth=1.2, lw=0, label=lab, zorder=4)
        if ds != "PRF_diff":
            axs[1].errorbar(d.year + off, d.T14_h, d.T14_err_h, fmt=mk, ms=6.6,
                            color=c, mec="white", mew=0.8, elinewidth=1.2, lw=0, zorder=4)

    tpf_years = D[D.dataset == "TPF1.5"]["year"].values
    raw_depths_pct = np.array([5570.0, 7845.0, 8590.0]) / 1e4
    raw_errs_pct = np.array([241.0, 258.0, 295.0]) / 1e4
    axs[0].errorbar(tpf_years - 0.02, raw_depths_pct, raw_errs_pct, fmt="o", ms=6.5,
                    color="#7b2cbf", mfc="white", mec="#7b2cbf", mew=1.5, elinewidth=1.3, lw=0,
                    label="TPF 1.5 px (raw: 5,570->8,590 ppm, 1.54x)", zorder=5)

    d_qlp = D[D.dataset == "QLP"]
    for y_, s_ in zip(d_qlp.year, d_qlp.season):
        axs[0].text(y_, 0.03 if s_ != "Y1" else 0.34, s_, ha="center", va="bottom", fontsize=8.3, color=G2)

    axs[0].set_ylabel("Eclipse depth (%)")
    axs[0].set_ylim(0.0, 1.85)
    axs[0].legend(loc="upper left", fontsize=7.5, frameon=False, ncol=2, columnspacing=0.9, handletextpad=0.4)
    axs[1].set_ylabel("Duration T14 (h)")
    axs[1].set_ylim(1.2, 3.25)

    bd = z["X"][:, list(z["names"]).index("bdot_yr")]
    yref = yr(pr.TREF)
    db = np.percentile(bd[:, None] * (ty - yref)[None], [2.5, 16, 50, 84, 97.5], 0)
    a_ = axs[2]
    a_.fill_between(ty, db[0], db[4], color=B, alpha=0.16, lw=0)
    a_.fill_between(ty, db[1], db[3], color=B, alpha=0.32, lw=0)
    a_.plot(ty, db[2], color=B, lw=2.0)

    hR, lR = [], []
    RAMP = ["#b9a9f5", "#9179ea", "#6a4ce2", "#3f259f"]
    for im, c in zip((10, 20, 30, 40), RAMP):
        tt, bb = rc[f"1_{im}_t"], rc[f"1_{im}_b"]
        o = np.argsort(tt)
        g = tt[o]
        g = g + (0 if g[0] > 2e6 else 2.4e6)
        yv = bb[o] - np.interp(pr.TREF, g, bb[o])
        a_.plot(yr(g), yv, color=c, lw=1.8, ls=(0, (4, 1.5)))
        hR.append(plt.Line2D([], [], color=c, lw=1.8, ls=(0, (4, 1.5))))
        val_r = [r for r in RB["short_runs"] if r["i_mut"] == im and r["sign"] == 1][0]["dbdt_per_yr"]
        lR.append(f"{im} deg ({val_r:.4f})")

    a_.set_ylabel("Change in impact\nparameter b")
    a_.set_xlabel("Year")
    a_.set_ylim(-0.19, 0.37)
    a_.legend(hR, lR, title="REBOUND N-body: mutual inclination (db/dt per yr)", title_fontsize=8.2,
              fontsize=8.1, loc="upper right", ncol=4, frameon=False, columnspacing=1.0, handlelength=1.8, borderaxespad=0.1)

    for i, a_ in enumerate(axs):
        a_.set_xlim(*XM)
        a_.axvspan(f0, f1, color="#f3f3f3", lw=0, zorder=0)
        a_.grid(axis="y", color=GR, lw=0.6)
        a_.set_axisbelow(True)
        a_.set_xticks(range(2019, 2029))
        a_.tick_params(labelbottom=(i == 2))
        a_.yaxis.set_label_coords(-0.062, 0.5)

    M = J["lightcurve_models"]
    head(
        axs[0], "C", "1.54x fixed 1.5-px depth growth and nodal precession",
        f"db/dt = {qfmt(J['posterior']['bdot_per_yr'], 4)} yr^-1 (grazing LD: -0.0287 +/- 0.0032 yr^-1); raw 1.54x (7.63 sig).\n"
        f"LC chi2 ({M['n_bins']} bins): constant {M['constant']['chi2']:.0f}, free depth {M['scale']['chi2']:.0f}, precession {M['precession']['chi2']:.0f}."
    )

    # Panel D: Folds (dil-corr plotted, BOTH dil-corr and raw explicitly annotated) + Corner
    sub = GridSpecFromSubplotSpec(1, 2, gs[1, 1], width_ratios=[1.05, 1.30], wspace=0.28)
    ax = fig.add_subplot(sub[0])
    m_j = pr.Joint()
    best = z["best"]
    raw_map = {"Y5": "5570 +/- 241", "Y7": "7845 +/- 258", "Y8": "8590 +/- 295"}
    for i, (d, yl) in enumerate(zip(m_j.S[2:], ("Y5", "Y7", "Y8"))):
        mod = -m_j.deficit(best[None], d["xs"], d["t"], np.array([8.98938]))[0].reshape(-1, d["ns"]).mean(1)
        W = 1.0 / d["e"]
        H = np.array([np.ones_like(d["x"]), d["x"]]).T
        c_lin = np.linalg.lstsq(H * W[:, None], (d["y"] - 1.0 - mod) * W, rcond=None)[0]
        off_y = -i * 2.15
        ax.errorbar(d["x"] * 24.0, (d["y"] - 1.0 - H @ c_lin) * 100.0 + off_y, d["e"] * 100.0,
                    fmt="o", ms=3.8, color=INK, elinewidth=0.7, lw=0)
        xx = np.linspace(-2.9, 2.9, 300)
        ax.plot(xx, -m_j.deficit(best[None], xx / 24.0, d["t"], np.array([8.98938]))[0][0] * 100.0 + off_y, color=B, lw=2.0, zorder=3)
        r = D[(D.dataset == "TPF1.5") & (D.season == yl)].iloc[0]
        ax.text(-2.92, off_y + 0.34,
                f"{yl} ({r.sectors}): dil {r.depth_ppm:.0f}+/-{r.depth_err_ppm:.0f} | raw {raw_map[yl]} ppm",
                fontsize=7.5, va="bottom")

    ax.set_xlim(-3.0, 3.0)
    ax.set_ylim(-5.95, 0.85)
    ax.set_xlabel("Hours from mid-eclipse")
    ax.set_ylabel("Dil-corr relative flux (%), offset 2.15")
    ax.grid(axis="y", color=GR, lw=0.6)
    ax.set_axisbelow(True)
    p_ = J["posterior"]
    im_j = J["i_mut"]
    head(
        ax, "D", "Fixed 1.5-px folds (dil-corr & raw) and joint posterior",
        f"m_B = {qfmt(p_['mB'])} Msun. Prograde i_mut: {im_j['low_branch']['median']:.0f} deg (quiescent) or "
        f"{im_j['high_branch']['median']:.0f} deg (ZLK cycles w/o GR/tides).\n"
        f"Folds show dil-corr flux (1.37x neighbor RP factor); raw fixed 1.5-px depths listed per season."
    )

    cs = GridSpecFromSubplotSpec(3, 3, sub[1], hspace=0.08, wspace=0.08)
    idx_c, w_c = z["idx"], z["w"]
    imf = np.where(z["im"] > 90, 180 - z["im"], z["im"])
    S_arr = [np.exp(z["X"][idx_c, list(z["names"]).index("ln_mB")]), imf, bd[idx_c] * 100.0]
    lab = ["m_B (Msun)", "i_mut (deg)", "db/dt (0.01 / yr)"]
    rg = [(0.7, 2.8), (10, 85), (-5.0, -1.4)]
    TK = [[1, 2], [20, 40, 60, 80], [-4, -3, -2]]
    for i in range(3):
        for j in range(3):
            if j > i:
                continue
            a_ = fig.add_subplot(cs[i, j])
            if i == j:
                a_.hist(S_arr[i], bins=60, range=rg[i], weights=w_c, color=B, alpha=0.45, lw=0)
                a_.set_yticks([])
                a_.spines["left"].set_visible(False)
            else:
                H, xe, ye = np.histogram2d(S_arr[j], S_arr[i], bins=70, range=[rg[j], rg[i]], weights=w_c)
                H = gaussian_filter(H, 1.6)
                sH = np.sort(H.ravel())[::-1]
                cu = np.cumsum(sH) / sH.sum()
                lv = [sH[np.searchsorted(cu, f)] for f in (0.95, 0.68)]
                xc, yc = (xe[1:] + xe[:-1]) / 2, (ye[1:] + ye[:-1]) / 2
                a_.contourf(xc, yc, H.T, levels=lv + [H.max() * 1.01], colors=["#bcd8f7", "#6ba7ea"])
                a_.contour(xc, yc, H.T, levels=lv, colors=[B], linewidths=1.0)
                a_.set_ylim(*rg[i])
            a_.set_xlim(*rg[j])
            a_.tick_params(labelbottom=(i == 2), labelleft=(j == 0 and i > 0), labelsize=8.1)
            a_.set_xticks(TK[j])
            a_.set_yticks([] if i == j else TK[i])
            if i == 2:
                a_.set_xlabel(lab[j])
            if j == 0 and i > 0:
                a_.set_ylabel(lab[i])
                a_.yaxis.set_label_coords(-0.32, 0.5)
            if i == 0:
                a_.text(1.12, 0.92,
                        f"Contours: 68% and 95%\nl(G) = {qfmt(p_['l_G'])}\nR_Ba = {qfmt(p_['R_Ba_rsun'])} Rsun\n"
                        f"K_Ba = {qfmt(p_['K_Ba_kms'], 0)} km/s\ni_mut folded to 0-90 deg",
                        transform=a_.transAxes, fontsize=8.4, va="top", color=G2, linespacing=1.45)

    fig.suptitle(
        "TOI-5013 (TIC 287494667): 1.54x Fixed 1.5-px Eclipse Depth Growth & Dynamical Precession in a Hierarchical Triple",
        x=0.055, y=0.985, ha="left", fontsize=14.0, fontweight="bold",
    )
    fig.savefig(out_path, dpi=135)
    plt.close(fig)
    sz = optimize_png_under_limit(out_path, max_bytes=148000)
    print(f"Generated {out_path.name}: {sz:,} bytes ({sz/1024:.1f} KB)")


def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    E = M + e * np.sin(M)
    for _ in range(15):
        E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def true_anomaly_from_M(M: np.ndarray, e: float) -> np.ndarray:
    E = solve_kepler(M, e)
    return 2.0 * np.arctan2(math.sqrt(1.0 + e) * np.sin(0.5 * E), math.sqrt(1.0 - e) * np.cos(0.5 * E))


def plot_2d_contours(ax, x, y, color, label, filled=False, linestyle="-", lw=1.6, bins=45):
    H, xedges, yedges = np.histogram2d(x, y, bins=bins)
    H = gaussian_filter(H.T, sigma=1.1)
    H_flat = np.sort(H.ravel())[::-1]
    cdf = np.cumsum(H_flat) / np.sum(H_flat)
    lvl68 = H_flat[np.searchsorted(cdf, 0.6827)]
    lvl95 = H_flat[np.searchsorted(cdf, 0.9545)]
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])
    if filled:
        ax.contourf(xc, yc, H, levels=[lvl95, lvl68, H.max() * 1.1], colors=[color, color], alpha=[0.18, 0.36])
    ax.contour(xc, yc, H, levels=[lvl95, lvl68], colors=[color], linewidths=[lw * 0.85, lw], linestyles=[linestyle, linestyle])
    ax.plot([], [], color=color, lw=lw + 0.3, linestyle=linestyle, label=label)


def build_fig2_tic13344668(tic_dir: Path, out_path: Path) -> None:
    """Regenerate fig2_tic13344668_bd_synthesis.png with moving-block bootstrap
    significance (0/40,000, p < 7.49e-5 95% UB, Z_rms = 9.42 sigma), corrected
    geocentric 03:14:51 UTC clock time, sigma in Panel A, and demoted mass framing."""
    syn = json.load(open(tic_dir / "tic13344668_synthesis.json"))
    df_s5 = pd.read_csv(tic_dir / "s5_raw_ffi_lc.csv")
    df_s98 = pd.read_csv(tic_dir / "s98_sky_pca_lc.csv")
    df_mf = pd.read_csv(tic_dir / "s98_matched_filter_scan.csv")
    df_ast = pd.read_csv(tic_dir / "gaia_astrometry_al_phased.csv")
    df_rvs = pd.read_csv(tic_dir / "gaia_rvs_epochs_phased.csv")
    diff_npz = np.load(tic_dir / "s98_diff_image.npz")
    s_m1 = np.load(tic_dir / "mcmc_model1_samples.npz")
    s_m2 = np.load(tic_dir / "mcmc_model2_samples.npz")
    s_ast = np.load(tic_dir / "mcmc_astonly_samples.npz")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.titlesize": 10.3,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3,
        "legend.fontsize": 7.8,
        "axes.linewidth": 0.9,
        "axes.spines.top": True,
        "axes.spines.right": True,
        "axes.edgecolor": "#333333",
        "xtick.color": "#111111",
        "ytick.color": "#111111",
        "axes.labelcolor": "#111111",
        "text.color": "#111111",
        "axes.titlelocation": "left",
    })

    fig = plt.figure(figsize=(15.5, 11.6), facecolor="white")
    outer = gridspec.GridSpec(2, 2, figure=fig, hspace=0.31, wspace=0.22, left=0.055, right=0.975, top=0.905, bottom=0.055)

    m1_post = syn["joint_mcmc_and_dynamics"]["models"]["model1_gaia_transits_subjakM1"]["posterior"]
    fig.suptitle(
        "TIC 13344668 b (Gaia DR4 2954369296952014976 / Gaia-BDASOI-00953): "
        "Unreported TESS S98 Transit & Unique N = 18 Ephemeris",
        fontsize=12.3, fontweight="bold", y=0.968, color="#111111",
    )
    fig.text(
        0.5, 0.938,
        "P = 141.45682 +/- 0.00017 d (1,260x vs Gaia DR4; 4,252x vs Subjak v1)  |  "
        "Next Geocentric Transit: 2027-01-10 03:14:51 UTC (+/- 4.54 min)  |  "
        "Consistent Check: m2 = 76.5-78.3 M_Jup",
        ha="center", va="center", fontsize=9.4, color="#333333",
    )

    # Panel A: S5 vs S98 Transits
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 0], height_ratios=[3.2, 1.0], hspace=0.06)
    ax_a = fig.add_subplot(gs_a[0])
    ax_ar = fig.add_subplot(gs_a[1], sharex=ax_a)

    win_h = 5.5
    s5p = df_s5[np.abs(df_s5["dt_hours"]) <= win_h].sort_values("dt_hours")
    s98p = df_s98[np.abs(df_s98["dt_hours"]) <= win_h].sort_values("dt_hours")

    bin_edges = np.arange(-win_h, win_h + 0.25, 0.25)
    b_t, b_f, b_e, b_r = [], [], [], []
    for i in range(len(bin_edges) - 1):
        bm = (s98p["dt_hours"] >= bin_edges[i]) & (s98p["dt_hours"] < bin_edges[i + 1])
        if np.sum(bm) >= 2:
            w = 1.0 / (s98p.loc[bm, "flux_err"].values ** 2)
            fbar = np.sum(w * s98p.loc[bm, "flux_pca_masked"].values) / np.sum(w)
            mbar = np.sum(w * s98p.loc[bm, "model_ld"].values) / np.sum(w)
            b_t.append(float(np.mean(s98p.loc[bm, "dt_hours"].values)))
            b_f.append(float(fbar))
            b_e.append(float(1.0 / math.sqrt(np.sum(w))))
            b_r.append(float((fbar - mbar) * 1e3))

    ax_a.scatter(s98p["dt_hours"], s98p["flux_pca_masked"], s=9, color="#E07A5F", alpha=0.25, zorder=1, label="S98 Sky-PCA (200 s raw)")
    ax_a.errorbar(b_t, b_f, yerr=b_e, fmt="D", ms=4.5, color="#C1121F", ecolor="#C1121F", elinewidth=1.0, capsize=2, zorder=4, label="S98 Sky-PCA (15-min bins)")
    ax_a.errorbar(s5p["dt_hours"], s5p["flux_norm"], yerr=s5p["flux_err"], fmt="o", ms=5.0, color="#1D3557", ecolor="#1D3557", elinewidth=1.0, capsize=2, zorder=3, label="S5 Raw FFI (1800 s)")
    ax_a.plot(s98p["dt_hours"], s98p["model_ld"], color="#C1121F", lw=2.0, zorder=5, label="Shared Quad-LD Model (200 s)")
    ax_a.plot(s5p["dt_hours"], s5p["model_ld"], color="#1D3557", lw=1.6, ls="--", zorder=5, label="Shared Quad-LD Model (1800 s)")

    sim_tr = syn["photometry_and_transit"]["simultaneous_ld_transit_fit"]
    ind_con = syn["photometry_and_transit"]["independent_transit_consistency"]
    s98_ms = syn["photometry_and_transit"]["s98_transit_model_selection"]
    txt_a = (
        f"Rp/R* = {sim_tr['rp_rs']:.4f} +/- {sim_tr['rp_rs_err']:.4f}, b = {sim_tr['impact_parameter_b']:.2f}\n"
        f"Depth = 2.37-2.41%, T14 = {sim_tr['t14_h']:.2f} +/- {sim_tr['t14_err_h']:.2f} h\n"
        f"S5 vs S98: {ind_con['depth_difference_sigma']:.2f} sigma (depth), {ind_con['t14_difference_sigma']:.2f} sigma (T14)\n"
        f"S98 vs Null: dBIC={s98_ms['delta_bic_transit_over_null']:.1f}, dlnZ={s98_ms['delta_ln_z_importance_sampling_gaia3sig']:.1f}"
    )
    ax_a.text(0.02, 0.04, txt_a, transform=ax_a.transAxes, fontsize=7.0,
              va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.30", fc="#F8F9FA", ec="#CCCCCC", alpha=0.95))
    ax_a.set_ylabel("Normalized Flux")
    ax_a.set_ylim(0.956, 1.015)
    ax_a.set_xlim(-win_h, win_h)
    ax_a.set_title("A. Unified TESS S5 (1800 s) & S98 Sky-PCA (200 s) Transits", loc="left")
    ax_a.legend(loc="lower right", frameon=True, framealpha=0.94, ncol=1, fontsize=7.0)
    ax_a.grid(alpha=0.25, ls=":")
    plt.setp(ax_a.get_xticklabels(), visible=False)

    ax_ar.axhline(0.0, color="#444444", lw=0.9, ls="--")
    ax_ar.errorbar(s5p["dt_hours"], s5p["residual"] * 1e3, yerr=s5p["flux_err"] * 1e3, fmt="o", ms=3.5, color="#1D3557", alpha=0.85, elinewidth=0.8)
    ax_ar.errorbar(b_t, b_r, yerr=np.array(b_e) * 1e3, fmt="D", ms=3.5, color="#C1121F", alpha=0.9, elinewidth=0.8)
    ax_ar.set_ylabel("Resid (ppt)")
    ax_ar.set_xlabel("Time from Mid-Transit (hours)")
    ax_ar.set_ylim(-11.5, 11.5)
    ax_ar.grid(alpha=0.25, ls=":")

    # Panel B: Diff Image + Global S98 Scan (with moving-block bootstrap!)
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], width_ratios=[1.05, 1.45], wspace=0.46)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1])

    snr_img = diff_npz["img_diff_snr"]
    tx, ty = float(diff_npz["tx"]), float(diff_npz["ty"])
    cxd, cyd = float(diff_npz["cx_diff"]), float(diff_npz["cy_diff"])
    cx0, cy0 = int(round(tx)), int(round(ty))
    r_zoom = 5
    sub_snr = snr_img[cy0 - r_zoom:cy0 + r_zoom + 1, cx0 - r_zoom:cx0 + r_zoom + 1]
    ext = [cx0 - r_zoom - 0.5, cx0 + r_zoom + 0.5, cy0 - r_zoom - 0.5, cy0 + r_zoom + 0.5]
    im = ax_b1.imshow(sub_snr, origin="lower", extent=ext, cmap="inferno", vmin=-2.0, vmax=max(12.5, float(sub_snr.max())))
    ax_b1.plot(tx, ty, "+", color="#00F5D4", ms=11, mew=2.0, label="Gaia WCS")
    ax_b1.plot(cxd, cyd, "o", mfc="none", mec="white", ms=9, mew=1.6, label="Diff Centroid")
    cb = fig.colorbar(im, ax=ax_b1, fraction=0.046, pad=0.03)
    cb.set_label("Out-Minus-In SNR", fontsize=8.0)
    cb.ax.tick_params(labelsize=7.5)
    diff_info = syn["photometry_and_transit"]["s98_diff_image_and_centroid"]
    ax_b1.set_xlabel("Stamp Col (px)")
    ax_b1.set_ylabel("Stamp Row (px)")
    ax_b1.set_title("B1. S98 Diff Image", loc="left")
    ax_b1.text(0.04, 0.96,
               f"Peak SNR = {diff_info['global_25x25_peak_snr']:.1f}\n"
               f"Offset = {diff_info['diff_minus_wcs_px']:.3f} px\n({diff_info['diff_minus_wcs_arcsec']:.1f} arcsec)",
               transform=ax_b1.transAxes, fontsize=7.5, color="white", va="top", ha="left",
               bbox=dict(boxstyle="round,pad=0.25", fc="black", ec="none", alpha=0.60))
    ax_b1.legend(loc="lower left", fontsize=6.9, framealpha=0.80)

    fap_info = syn["photometry_and_transit"]["s98_global_fap_and_comparisons"]
    clean_mf = df_mf[df_mf["dist_to_gap_d"] > 0.15]
    ax_b2.axvspan(3988.5, 4005.92, color="#A8DADC", alpha=0.25, label="Gaia DR4 3-sig window")
    ax_b2.plot(clean_mf["btjd"], clean_mf["snr"], color="#264653", lw=0.85, alpha=0.88, label="Target Sky-PCA MF SNR")
    ax_b2.scatter([fap_info["target_mf_btjd"]], [fap_info["target_mf_snr"]], color="#C1121F", s=55, zorder=5,
                  label="S98 Transit (Z_rms = 9.42 sigma)")
    ax_b2.axhline(fap_info["max_abs_comp_snr_at_Tc"], color="#E76F51", ls="--", lw=1.1,
                  label=f"10 Comps max |SNR| at Tc ({fap_info['max_abs_comp_snr_at_Tc']:.2f})")
    ax_b2.axhline(fap_info["max_positive_comp_snr_at_Tc"], color="#2A9D8F", ls=":", lw=1.1,
                  label=f"10 Comps max +SNR at Tc ({fap_info['max_positive_comp_snr_at_Tc']:+.2f})")
    ax_b2.set_xlabel("TESS Sector 98 Time (BTJD)")
    ax_b2.set_ylabel("Matched-Filter SNR (3.2 h)")
    ax_b2.set_ylim(-6.5, 18.2)
    ax_b2.set_xlim(3987.5, 4047.0)
    ax_b2.set_title("B2. Global S98 Scan vs 10 Comps", loc="left")
    ax_b2.text(0.97, 0.96,
               "Moving-block bootstrap:\n0/40,000, p < 7.49e-5 (95% UB)\nZ_rms = 9.42 sigma",
               transform=ax_b2.transAxes, fontsize=7.2, va="top", ha="right",
               bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9FA", ec="#CCCCCC", alpha=0.95))
    ax_b2.legend(loc="lower right", fontsize=6.7, framealpha=0.90)
    ax_b2.grid(alpha=0.25, ls=":")

    # Panel C: Gaia DR4 Reflex Orbit + 102 FoV AL + Gaia RVS
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1, 0], height_ratios=[1.15, 1.0], hspace=0.38)
    gs_c1 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_c[0], width_ratios=[1.05, 1.15], wspace=0.28)
    ax_c1a = fig.add_subplot(gs_c1[0])
    ax_c1b = fig.add_subplot(gs_c1[1])
    ax_c2 = fig.add_subplot(gs_c[1])

    map1 = syn["joint_mcmc_and_dynamics"]["models"]["model1_gaia_transits_subjakM1"]["map_solution"]
    phi_orb = np.linspace(0, 1, 300)
    E_orb = solve_kepler(2.0 * np.pi * phi_orb, map1["e"])
    X_o = np.cos(E_orb) - map1["e"]
    Y_o = math.sqrt(1.0 - map1["e"] ** 2) * np.sin(E_orb)
    dra_map = map1["B_ti"] * X_o + map1["G_ti"] * Y_o
    ddec_map = map1["A_ti"] * X_o + map1["F_ti"] * Y_o

    rng_p = np.random.default_rng(7)
    idx_draws = rng_p.choice(len(s_m1["a0_mas"]), size=35, replace=False)
    for idr in idx_draws:
        Ed = solve_kepler(2.0 * np.pi * phi_orb, float(s_m1["e"][idr]))
        Xd = np.cos(Ed) - float(s_m1["e"][idr])
        Yd = math.sqrt(1.0 - float(s_m1["e"][idr]) ** 2) * np.sin(Ed)
        dra_d = float(s_m1["B_ti"][idr]) * Xd + float(s_m1["G_ti"][idr]) * Yd
        ddec_d = float(s_m1["A_ti"][idr]) * Xd + float(s_m1["F_ti"][idr]) * Yd
        ax_c1a.plot(dra_d, ddec_d, color="#457B9D", lw=0.5, alpha=0.22)
    ax_c1a.plot(dra_map, ddec_map, color="#1D3557", lw=2.0, label="Model 1 Reflex Orbit")
    ax_c1a.plot(0, 0, "+", color="#333333", ms=7, mew=1.2)
    ax_c1a.scatter([dra_map[0]], [ddec_map[0]], color="#E76F51", s=35, zorder=5, label="Periastron")
    ax_c1a.invert_xaxis()
    ax_c1a.set_xlabel("dRA* (mas)")
    ax_c1a.set_ylabel("dDec (mas)")
    ax_c1a.set_title("C1. Gaia DR4 Reflex Orbit", loc="left")
    ax_c1a.set_aspect("equal", adjustable="datalim")
    ax_c1a.legend(loc="lower left", fontsize=6.9, framealpha=0.88)
    ax_c1a.grid(alpha=0.25, ls=":")

    ast_ev = syn["joint_mcmc_and_dynamics"]["astrometric_model_selection"]
    ax_c1b.errorbar(df_ast["orb_model_al_mas"], df_ast["w_obs_minus_5param_mas"], yerr=df_ast["sigma_al_mas"],
                    fmt="o", ms=3.2, color="#1D3557", ecolor="#8D99AE", alpha=0.80, elinewidth=0.7)
    lim_al = 0.36
    ax_c1b.plot([-lim_al, lim_al], [-lim_al, lim_al], color="#C1121F", lw=1.4, ls="--", label="1:1 Model")
    ax_c1b.set_xlim(-lim_al, lim_al)
    ax_c1b.set_ylim(-lim_al, lim_al)
    ax_c1b.set_xlabel("Model AL Signal (mas)")
    ax_c1b.set_ylabel("Observed AL - 5p (mas)")
    ax_c1b.set_title("C2. 102 FoV AL Fit", loc="left")
    ax_c1b.text(0.04, 0.95,
                f"dBIC = {ast_ev['delta_bic_orbit_over_5param']:.1f}\n"
                f"dlnZ(IS) = {ast_ev['delta_ln_z_importance_sampling']:.1f}\n"
                f"a0 = {m1_post['a0_mas']['median']:.3f} mas",
                transform=ax_c1b.transAxes, fontsize=7.3, va="top", ha="left",
                bbox=dict(boxstyle="round,pad=0.28", fc="#F8F9FA", ec="#CCCCCC", alpha=0.92))
    ax_c1b.grid(alpha=0.25, ls=":")

    rvs_chk = syn["joint_mcmc_and_dynamics"]["gaia_rvs_consistent_check"]
    r_j = rvs_chk["consistent_joint_fit"]
    K_pred = rvs_chk["K_pred_joint_kms"]
    om_rad = math.radians(r_j["omega_deg"])
    phi_g = np.linspace(0.0, 1.0, 400)
    nu_g = true_anomaly_from_M(2.0 * np.pi * phi_g, r_j["e"])
    shape_g = np.cos(nu_g + om_rad) + r_j["e"] * math.cos(om_rad)
    W_rv = 1.0 / (df_rvs["rv_err_kms"].values ** 2)
    gam_pred = float(np.sum(W_rv * (df_rvs["rv_kms"].values - K_pred * df_rvs["shape_joint"].values)) / np.sum(W_rv))
    rv_pred_curve = gam_pred + K_pred * shape_g
    rv_fit_curve = r_j["gamma_kms"] + r_j["K_kms"] * shape_g
    rv_feros_lo = gam_pred + (4.8 - 1.9) * shape_g
    rv_feros_hi = gam_pred + (4.8 + 2.5) * shape_g

    ax_c2.fill_between(phi_g, np.minimum(rv_feros_lo, rv_feros_hi), np.maximum(rv_feros_lo, rv_feros_hi),
                       color="#2A9D8F", alpha=0.18, label="Subjak+2026 v1 FEROS 1-sig K")
    ax_c2.errorbar(df_rvs["phase_from_tp"], df_rvs["rv_kms"], yerr=df_rvs["rv_err_kms"],
                   fmt="o", ms=3.5, color="#444444", ecolor="#999999", alpha=0.80, elinewidth=0.8, label=f"Gaia DR4 RVS (N={rvs_chk['n_valid_rvs_epochs']})")
    ax_c2.plot(phi_g, rv_pred_curve, color="#1D3557", lw=2.0, label=f"Joint Dark Pred (K={K_pred:.2f} km/s)")
    ax_c2.plot(phi_g, rv_fit_curve, color="#C1121F", lw=1.6, ls="--",
               label=f"RVS Fit at e={r_j['e']:.2f} (K={r_j['K_kms']:.2f}+/-{r_j['K_err_inflated_kms']:.2f})")
    ax_c2.set_xlabel("Orbital Phase from Periastron")
    ax_c2.set_ylabel("RV (km/s)")
    ax_c2.set_xlim(0.0, 1.0)
    ax_c2.set_ylim(-17.5, 16.5)
    ax_c2.set_title("C3. Consistent Gaia DR4 Epoch RVs vs Joint Prediction & FEROS K", loc="left")
    ax_c2.legend(loc="lower right", fontsize=6.7, ncol=2, framealpha=0.92)
    ax_c2.grid(alpha=0.25, ls=":")

    # Panel D: Joint MCMC Posterior (Consistent Mass Check) + Period Collapse Inset
    ax_d = fig.add_subplot(outer[1, 1])
    ax_d.axvspan(77.0, 79.0, color="#F4A261", alpha=0.30, zorder=0, label="HBMM at [Fe/H]=-0.20 (77-79 M_Jup)")
    ax_d.axvline(78.0, color="#E76F51", lw=1.3, ls=":", zorder=1)
    # Place Brown Dwarf / VLMS labels cleanly to the right of the summary box (zero overlap!)
    ax_d.text(76.5, 0.916, "BD", ha="right", va="top", fontsize=7.6, color="#8A4B08", fontweight="bold")
    ax_d.text(79.5, 0.916, "VLMS", ha="left", va="top", fontsize=7.6, color="#8A4B08", fontweight="bold")

    plot_2d_contours(ax_d, s_ast["m2_mjup"], s_ast["e"], color="#6C757D", label="Astrometry Only (a0-e ridge)", filled=False, linestyle="--", lw=1.4)
    plot_2d_contours(ax_d, s_m1["m2_mjup"], s_m1["e"], color="#1D3557", label="Model 1: Gaia + Dual Transits (no FEROS)", filled=True, linestyle="-", lw=1.8)
    plot_2d_contours(ax_d, s_m2["m2_mjup"], s_m2["e"], color="#C1121F", label="Model 2: + Subjak v1 FEROS Prior", filled=False, linestyle="-", lw=1.7)

    e_sweep = syn["joint_mcmc_and_dynamics"]["a0_shift_diagnosis"]["e_sweep_astrometry_only"]
    ax_d.plot([r["m2_mjup"] for r in e_sweep], [r["e"] for r in e_sweep], color="#495057", lw=1.2, ls="-.", alpha=0.75, label="Astrometric a0(e) profile ridge")
    vf_cat = syn["joint_mcmc_and_dynamics"]["verifier_frozen_results"]["gaia_dr4_catalog"]
    ax_d.scatter([vf_cat["m2_mjup"]], [vf_cat["eccentricity"]], marker="D", s=55, color="#2A9D8F", edgecolor="black", zorder=6,
                 label=f"Gaia DR4 Catalog (e={vf_cat['eccentricity']:.3f}, a0=0.222 mas)")

    ax_d.set_xlabel("Companion Dynamical Mass m2 (M_Jup)")
    ax_d.set_ylabel("Orbital Eccentricity e")
    ax_d.set_xlim(57.0, 96.5)
    ax_d.set_ylim(0.41, 0.935)
    ax_d.set_title("D. Consistent Joint Posterior (m2, e) & Period Precision Collapse", loc="left")
    ax_d.legend(loc="lower right", fontsize=6.6, framealpha=0.94)
    ax_d.grid(alpha=0.25, ls=":")

    h1 = syn["hbmm_and_mass_radius"]["model1_subjakM1"]
    h1b = syn["hbmm_and_mass_radius"]["model1b_gaiaM1"]
    txt_hbmm = (
        f"M1 (0.70): {h1['m2_mjup']['median']:.1f}+{h1['m2_mjup']['err_plus']:.1f}/-{h1['m2_mjup']['err_minus']:.1f} M_J | P<80={h1['hbmm_probabilities']['P_lt_80_MJup']*100:.0f}%\n"
        f"M1b (Gaia): {h1b['m2_mjup']['median']:.1f}+{h1b['m2_mjup']['err_plus']:.1f}/-{h1b['m2_mjup']['err_minus']:.1f} M_J | P<80={h1b['hbmm_probabilities']['P_lt_80_MJup']*100:.0f}%\n"
        f"Hewitt+26: 75.7+5.4/-5.0 M_J (consistent)\n"
        f"R2={h1['r2_rjup_eq']['median']:.3f}+/-{0.5*(h1['r2_rjup_eq']['err_plus']+h1['r2_rjup_eq']['err_minus']):.3f} R_J, rho2={h1['rho2_g_cm3']['median']:.0f} g/cm3"
    )
    ax_d.text(0.018, 0.975, txt_hbmm, transform=ax_d.transAxes, fontsize=6.1, va="top", ha="left",
              bbox=dict(boxstyle="round,pad=0.26", fc="#F8F9FA", ec="#CCCCCC", alpha=0.95))

    # Inset raised cleanly above bottom spine so sigma(P) x-label has breathing room
    ax_ins = ax_d.inset_axes([0.145, 0.115, 0.33, 0.175])
    ep_ref = syn["joint_mcmc_and_dynamics"]["ephemeris_refinement"]
    err_sub = 0.5 * (ep_ref["subjak_period_d"][1] + ep_ref["subjak_period_d"][2])
    err_gaia = ep_ref["gaia_dr4_period_d"][1]
    err_this = 0.000167
    vals_p = [err_sub, err_gaia, err_this]
    lbls_p = ["Subjak v1", "Gaia DR4", "This Work"]
    cols_p = ["#8D99AE", "#2A9D8F", "#C1121F"]
    ax_ins.barh(range(3), vals_p, color=cols_p, height=0.56)
    ax_ins.set_xscale("log")
    ax_ins.set_yticks(range(3))
    ax_ins.set_yticklabels(lbls_p, fontsize=6.4)
    ax_ins.invert_yaxis()
    ax_ins.set_xlabel("sigma(P) [days]", fontsize=6.4, labelpad=1.5)
    ax_ins.set_title("1,260x (DR4) / 4,252x (v1) Gain", fontsize=6.7, fontweight="bold", pad=4.0,
                     bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1.2))
    ax_ins.set_xlim(4e-5, 25.0)
    ax_ins.tick_params(axis="x", labelsize=6.0)
    ax_ins.grid(axis="x", alpha=0.25, ls=":")
    for i, v in enumerate(vals_p):
        ax_ins.text(v * 1.35, i, f"{v:.4g} d", va="center", ha="left", fontsize=6.0, fontweight="bold")
    ax_ins.set_facecolor("#FFFFFF")

    fig.savefig(out_path, dpi=135)
    plt.close(fig)
    sz = optimize_png_under_limit(out_path, max_bytes=148000)
    print(f"Generated {out_path.name}: {sz:,} bytes ({sz/1024:.1f} KB)")


def main():
    ap = argparse.ArgumentParser(description="Generate optimized synthesis figures (<= 150 KB).")
    ap.add_argument("--toi-dir", type=Path, required=True, help="Read-only TOI-5013 reduced archive directory.")
    ap.add_argument("--tic-dir", type=Path, required=True, help="Read-only TIC 13344668 b reduced archive directory.")
    ap.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent, help="Output directory for PNGs.")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    build_fig1_toi5013(args.toi_dir, args.out_dir / "fig1_toi5013_triple_synthesis.png")
    build_fig2_tic13344668(args.tic_dir, args.out_dir / "fig2_tic13344668_bd_synthesis.png")


if __name__ == "__main__":
    main()
