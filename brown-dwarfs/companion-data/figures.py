"""Generate report figures from the frozen measurements, fits and trial summaries."""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from astropy.time import Time
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter

from orbits import projected

D = Path("figures")
D.mkdir(exist_ok=True)
INK = "#182f46"
TEAL = "#007873"
ORANGE = "#BD4E21"
BLUE = "#356EA9"
TINT = "#dfede9"
GREY = "#657487"
DULL = "#aebcc6"
CREAM = "#f8f5ec"
CMAP = LinearSegmentedColormap.from_list("night", [INK, BLUE, "#3bb5ab", "#fff5ca", "#ffffff"])
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.axisbelow": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#b4c3cc",
        "axes.labelcolor": INK,
        "text.color": INK,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.grid": True,
        "grid.color": "#e2e9ec",
        "grid.linewidth": 0.75,
        "axes.titlepad": 9,
        "lines.linewidth": 1.6,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 178,
    }
)


def table(stem):
    return pd.read_csv("results/" + stem + ".csv", dtype={"source_id": str, "reference_id": str})


def page(title, blurb, size=(11, 6.45), top=0.815, bottom=0.145):
    f = plt.figure(figsize=size)
    f.subplots_adjust(top=top, left=0.079, right=0.97, bottom=bottom, wspace=0.34, hspace=0.62)
    f.text(0.041, 0.947, title, ha="left", va="top", weight="bold", size=15.5)
    f.text(0.042, 0.947 - 0.34 / size[1], blurb, ha="left", va="top", color=GREY, size=10.4)
    return f


def end(f, name, note):
    f.text(0.042, 0.027, note, color=GREY, fontsize=8.2, va="bottom")
    f.savefig(D / (name + ".png"))
    plt.close(f)
    print(name, flush=True)


def label(a, title, x="", y=""):
    a.set_title(title, loc="left")
    if x:
        a.set_xlabel(x)
    if y:
        a.set_ylabel(y)


def rv_panel(a, star, t, y, se, P, e, ph, c, px, alt=False):
    v, k = projected(c, t, P, e, ph, px)
    dates = t / P % 1
    x = np.linspace(0.0, 1.0, 601)
    model, _ = projected(c, x * P, P, e, ph, px)
    w = 1.0 / se ** 2
    offset = lambda x: np.average(x, weights=w)
    chi = lambda x: np.sum((x - offset(x)) ** 2 * w)
    sign = 1 if chi(y - v) < chi(y + v) else -1
    cost = chi(y - sign * v) - chi(y)
    assert abs(cost - (12.4119 if alt else 14.4731)) < 0.001
    a.axhline(offset(y), color=GREY, ls=":", lw=1.15)
    a.plot(x, offset(y - sign * v) + sign * model, color=ORANGE)
    a.plot(x, offset(y + sign * v) - sign * model, color=ORANGE, ls="--", lw=1.15, alpha=0.65)
    for j in range(len(t)):
        uv = alt and j == len(t) - 1
        a.errorbar(
            dates[j],
            y[j],
            se[j],
            fmt="s" if uv else "o",
            color=BLUE if uv else TEAL,
            mec="white",
            ms=7.0,
            mew=0.7,
            zorder=4,
            capsize=2,
        )
    a.set_xlim(-0.02, 1.02)
    label(
        a,
        star + "   ·   %.2f days" % P,
        "Orbital phase from the Gaia time origin",
        "Radial velocity  (km/s)",
    )
    a.text(
        0.03,
        0.94,
        "Δχ² = +%.1f" % cost,
        fontsize=9,
        color=ORANGE,
        weight="bold",
        va="top",
        transform=a.transAxes,
        bbox=dict(fc="white", ec="none", alpha=0.86, pad=2),
    )


def velocity():
    from gj_joint import GJ, gaia_peak, observed
    from rv1510 import PLX, templates

    f = page(
        "How well do the selected Gaia orbits predict the velocities?",
        "The solid and dashed curves are the two possible RV signs. The dotted line is a constant velocity.",
        (11, 7.5),
        top=0.79,
        bottom=0.143,
    )
    gs = f.add_gridspec(2, 2, height_ratios=[1.65, 1], hspace=0.71)
    a, b = [f.add_subplot(gs[0, j]) for j in range(2)]
    r = table("rv1510")
    _, P, e, ph, c = templates()[0]
    s = r.sigma_kms.to_numpy().copy()
    s[-1] = np.hypot(s[-1], 1.0)
    rv_panel(
        a, "2M1510 B", r.tcb_from_2017.to_numpy(), r.rv_kms.to_numpy(), s, P, e, ph, c, PLX, True
    )
    g = gaia_peak(GJ)
    rv_panel(
        b,
        "GJ 1048 B",
        *[v[:-1] for v in observed()],
        float(g["grid_day"]),
        float(g["ecc"]),
        float(g["phase"]),
        np.array([float(g[k]) for k in "AFBG"]),
        float(g["parallax_mas"]),
    )
    c, d = [f.add_subplot(gs[1, j]) for j in range(2)]
    z = table("wide_models")
    z = z[z.window == "1-300"]
    q = table("gj_models")
    q = q[q.rv == "Keck"]
    for a, sets, title in [
        (
            c,
            [
                (z[z.model == k], "GR", s)
                for k, s in [
                    ("independent", "Independent"),
                    ("group7", "7-day groups"),
                    ("group7_scan", "Groups + scan angle"),
                ]
            ],
            "2M1510 B   ·   full 1–300 d range",
        ),
        (
            d,
            [(q[q.host_mj == p], "GR", f"{int(p)} Jupiter masses") for p in [50, 65, 82]],
            "GJ 1048 B   ·   full 1–300 d range",
        ),
    ]:
        a.axvline(1.0, color=ORANGE, ls=":", lw=1.4)
        for i, (frame, col, name) in enumerate(sets):
            vals = frame[col].to_numpy()
            a.plot([vals.min(), vals.max()], [i, i], color=TEAL, lw=2.2)
            a.scatter(vals, np.full(vals.shape, i), color=TEAL, s=26, zorder=3, ec="white", lw=0.65)
            a.text(0.015, i + 0.26, name, ha="left", va="center", size=8.4)
        a.set_xlim(0, 1.08)
        a.set_ylim(2.44, -0.43)
        a.set_yticks([])
        label(a, title, "Joint evidence ratio     ·     1 = equal support")
    end(
        f,
        "velocity",
        "Circles are Keck measurements. The square includes 1 km/s of UVES offset uncertainty. Lower panels show mass priors and noise choices, with Keck only for GJ 1048 B.",
    )


def al189():
    from al_holdout import orbit_list
    from aljoint import Fit

    f = page(
        "AL 189 B   /   A slow wobble, with a weaker infrared counterpart",
        "A two-year orbit would require a large mass ratio if both bands trace the same dark companion.",
        (11, 7.55),
        top=0.8,
        bottom=0.14,
    )
    gs = f.add_gridspec(2, 2, hspace=0.65, wspace=0.31)
    a, b, c, d = [f.add_subplot(gs[i, j]) for i, j in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    z = table("al_periods")
    z = z[z.window == "300 to 2000"]
    for k, col, s in [("Gaia", BLUE, "Gaia B"), ("joint", TEAL, "Gaia B + Ks")]:
        w = z[z.model == k]
        a.plot(
            w.period_d.values, w.gain.values, color=col, label=s, ls="--" if k == "Gaia" else "-"
        )
    a.set_xlim(300, 2000)
    a.set_ylim(bottom=0)
    a.legend(loc="upper right")
    label(a, "Period search at fixed parallax", "Period  (days)", "χ² improvement")
    _, p, e, h, coeff = next(o for o in orbit_list() if o[0] == "both Gaia circular")
    xline = np.linspace(-7, 7, 50)
    b.plot(xline, xline, ls=":", color=GREY, lw=1.3, label="Full prediction")
    for kind, col, marker, legend in [
        ("vista", TEAL, "o", "Tiles"),
        ("paw", ORANGE, "^", "Exposures"),
    ]:
        fit = Fit(sample="ir", kind=kind, plx="free")
        x = fit.R @ fit.basis(p, e, h) @ coeff
        y = fit.r
        scalar = (x @ y) / (x @ x)
        b.scatter(x * fit.s, y * fit.s, marker=marker, s=23, c=col, alpha=0.77, ec="white", lw=0.4)
        b.plot(xline, xline * scalar, color=col, label=legend + "  ×%.2f" % scalar)
    b.legend(loc="lower right", fontsize=7.4, ncol=1, handlelength=1.7)
    label(
        b,
        "Infrared positions held out of the fit",
        "Gaia prediction  (mas)",
        "Detrended Ks coordinate  (mas)",
    )
    v = table("al_samples")
    c.axvspan(0, 13, facecolor="#f6eadd")
    c.text(6.5, 0.023, "≤13", color=ORANGE, ha="center")
    for k, col, name in [("rescaled", ORANGE, "Larger errors"), ("Kepler", TEAL, "Nominal errors")]:
        w = v[v.model == k]
        c.hist(
            w.mass.values,
            np.arange(0, 82, 2.0),
            density=True,
            histtype="stepfilled",
            color=col,
            alpha=0.16,
        )
        c.hist(
            w.mass.values,
            np.arange(0, 82, 2.0),
            density=True,
            histtype="step",
            color=col,
            label=name,
            lw=1.4,
        )
    c.set_xlim(0, 80)
    c.set_ylim(bottom=0)
    c.legend(loc="upper left")
    label(
        c,
        "Inferred mass if the orbit is real",
        "Secondary mass  (Jupiter masses)",
        "Probability density",
    )
    u = table("al_cadence")
    colors = [TEAL, BLUE, ORANGE]
    x = np.arange(2, 6)
    for j, sig in enumerate([0.5, 1.0, 2.0]):
        r = u[u.error_kms == sig].groupby("nights").avg_detect
        lo = r.min().values
        hi = r.max().values
        d.fill_between(x, lo, hi, color=colors[j], alpha=0.13)
        d.plot(x, r.mean().values, ".-", label=f"{sig:g} km/s", color=colors[j])
    d.legend(ncol=3, loc="lower right", fontsize=7.5, handlelength=1.3)
    d.set_xticks(x)
    d.set_ylim(-0.05, 1.04)
    label(
        d, "Simulated RV variability test", "Nights at the proposed dates", "Detection probability"
    )
    end(
        f,
        "al189",
        "Both reductions use the same light. Each dot or triangle represents one coordinate on one night. Bands span four orbit models at each assumed RV precision.",
    )


def stamp(a, z, row):
    x, y = np.mean([row.xa, row.xb]), np.mean([row.ya, row.yb])
    rad = np.hypot(row.xa - row.xb, row.ya - row.yb) * 1.13
    pix = 1000 / np.hypot(row.ee, row["ne"])
    sub = z - np.nanmedian(z)
    m = np.nanpercentile(sub, 99.96)
    a.grid(False)
    a.imshow(
        np.arcsinh(sub / (0.018 * m)),
        origin="lower",
        vmin=-0.04,
        vmax=4.75,
        cmap=CMAP,
        interpolation="nearest",
    )
    a.set(xlim=(x - rad, x + rad), ylim=(y - rad, y + rad), xticks=[], yticks=[])
    for i, j, t in [(row.xa, row.ya, "Ba"), (row.xb, row.yb, "Bb")]:
        a.text(
            i,
            j + rad * 0.32,
            t,
            ha="center",
            va="bottom",
            fontsize=8.7,
            color="white",
            weight="bold",
        )
    k = x - rad * 0.83
    l = y - rad * 0.81
    a.plot([k, k + pix / 2], [l, l], color="white", lw=1.3)
    a.text(k, l + rad * 0.07, "0.5″", fontsize=7.7, color="white", va="bottom")


def indi():
    f = page(
        "ε Indi Ba and Bb   /   Resolved images and sensitivity",
        "The binary orbit predicts the new positions well. A smaller satellite would be harder to recover at short periods.",
        (11, 7.9),
        top=0.81,
        bottom=0.137,
    )
    gs = f.add_gridspec(2, 12, height_ratios=(0.86, 1.13), wspace=1.65, hspace=0.57)
    d = table("image_measures")
    with np.load("input/image_blocks.npz") as blocks:
        for j, (key, title) in enumerate(
            [
                ("n8qt01020_mos", "NICMOS   ·   May 2004"),
                ("hst_11593_57_acs_wfc_f814w_jb1r57_drz", "ACS   ·   Sep 2010"),
                ("jwst_nirspec_g140h_f100lp_04", "NIRSpec   ·   Oct 2025"),
                ("jwst_miri_ch1_short_02", "MIRI   ·   Oct 2025"),
            ]
        ):
            a = f.add_subplot(gs[0, 3 * j : 3 * j + 3])
            stamp(a, blocks[key], d[d.key == key].iloc[0])
            a.set_title(title, fontsize=9.6)
    a = f.add_subplot(gs[1, :6])
    b = f.add_subplot(gs[1, 6:])
    r = table("indi_holdout")
    a.axvline(0, color=DULL, ls=":")
    idx = np.arange(len(r))
    for k, dy, name, col in [("e", -0.12, "East", TEAL), ("n", 0.12, "North", ORANGE)]:
        err = np.hypot(r.sigma_mas, r["pred_" + k + "_se"]).values
        a.errorbar(
            (r["resid_" + k].values / err),
            idx + dy,
            xerr=1,
            fmt="o",
            ms=4,
            alpha=0.9,
            color=col,
            label=name,
        )
    a.set(
        yticks=idx,
        yticklabels=[s[2:].replace("-", " / ") for s in r.date],
        ylim=(6.15, -0.65),
        xlim=(-2.5, 2.5),
    )
    a.tick_params(axis="y", labelsize=7.5)
    a.legend(loc="lower right", ncol=2, handlelength=1)
    label(a, "Withheld visits   ·   Bb relative to Ba", "Observed − predicted  (standard errors)")
    r = table("indi_10_180_added_limits")
    for (noise, host), q in r.groupby(["noise", "host"]):
        q = q.sort_values("period_d")
        b.plot(
            q.period_d.values,
            q.m90_mj.values,
            marker="o" if host == "Ba" else "s",
            ms=6 if host == "Ba" else 4,
            markerfacecolor="white" if host == "Ba" else None,
            color=TEAL if noise == "wild" else BLUE,
            ls="-" if host == "Ba" else "--",
            label=host + " · " + ("Grouped" if noise == "wild" else "Gaussian"),
        )
    b.set_ylim(0.25, 6.4)
    b.set_xticks([20, 60, 100, 150, 180])
    b.legend(loc="upper right")
    label(
        b,
        "Simulated 90% recovery   ·   10–180 days",
        "Injected period  (days)",
        "Tested mass  (Jupiter masses)",
    )
    end(
        f,
        "indi",
        "Example detector cutouts have different orientations and display stretches. Dates are YY / MM / DD. Recovery requires the correct host and frequency. Some points coincide.",
    )


def g196():
    f = page(
        "G 196−3 B   /   Imaging and astrometry probe different scales",
        "The proposed 228-day orbit is well inside the Keck image core. Gaia directly tests a persistent east–west signal.",
        (11, 4.72),
        top=0.69,
        bottom=0.215,
    )
    g = f.add_gridspec(1, 3, wspace=0.39)
    a, b, c = [f.add_subplot(g[j]) for j in range(3)]
    with np.load("results/g196_ao_maps.npz") as d:
        im = d["native"]
    dr = 9.952 / 1000
    sub = im - np.nanmedian(im)
    a.grid(False)
    a.imshow(
        np.arcsinh(sub / (0.00045 * np.nanmax(sub))),
        origin="lower",
        vmin=-0.12,
        vmax=7.9,
        extent=[-110.5 * dr, 110.5 * dr] * 2,
        cmap=CMAP,
    )
    a.set(xlim=(-0.59, 0.59), ylim=(-0.59, 0.59), xticks=[], yticks=[])
    for rad in [0.2, 0.5]:
        a.add_patch(plt.Circle((0, 0), rad, color="white", ls=":", lw=0.75, fill=False))
    a.plot([-0.5, -0.3], [-0.49, -0.49], lw=1.8, color="white")
    a.text(-0.5, -0.45, "0.2″", color="white", size=8)
    label(a, "Keck / NIRC2   ·   Ks")
    r = table("g196_ao")
    for k, color, name in [("all", TEAL, "All 10"), ("sharpest five", ORANGE, "Sharpest 5")]:
        w = r[r.set == k]
        b.plot(w.sep_mas.values, w.dm95.values, "o-", ms=4.0, color=color, label=name)
    b.set(xlim=(0, 940), ylim=(6.15, 0))
    b.axvspan(9.7, 12.2, color=GREY, lw=1.4)
    b.legend(loc="upper right")
    label(b, "95% of injection angles", "Separation  (mas)", "Contrast  ΔKs  (mag)")
    r = table("g196_grid")
    q = r[r.model == "B minus A"].sort_values("period_d")
    c.axhline(11, color=ORANGE, ls="--", label="Reported scale")
    c.plot(q.period_d.values, q.east_upper95.values, color=TEAL, label="95% upper bound")
    c.plot(q.period_d.values, q.east_mas.values, color=BLUE, label="Gaia fit")
    c.axvline(228.46, color=DULL, ls=":", lw=1.0)
    c.set(xlim=(214, 243), ylim=(0, 12))
    c.legend(loc="center", fontsize=8.1)
    label(c, "Matched Gaia transits", "Period  (days)", "East semiamplitude  (mas)")
    end(
        f,
        "g196",
        "Dotted rings mark 0.2″ and 0.5″. The grey line near zero marks the expected separation scale. Bounds are pointwise and assume circular orbits.",
    )


def cd35():
    f = page(
        "CD−35 2722 B   /   The 171-day signal in archival spectroscopy",
        "The new reduction shares 21 dates with the published series. One additional spectrum has adequate signal.",
        (11, 4.97),
        top=0.705,
        bottom=0.21,
    )
    g = f.add_gridspec(1, 2, width_ratios=(1.87, 1), wspace=0.29)
    a, b = [f.add_subplot(g[j]) for j in range(2)]
    r = table("cd_reductions")
    r = r[(r.model == "nominal") & r.published]
    x, y, err = np.loadtxt("input/cd_rv.dat").T
    w = pd.read_csv("input/cd_curve.csv")
    dt = lambda x: Time(np.array(x), format="jd", scale="tdb").datetime
    a.fill_between(dt(w.bjd), w.p05_ms.values, w.p95_ms.values, color=TINT, lw=0.0)
    a.plot(dt(w.bjd), w.p50_ms.values, color=TEAL, label="Published-data fit")
    a.errorbar(dt(x), y, yerr=err, fmt="o", ms=4, color=INK, label="Published RV", capsize=1.0)
    p = table("cd_additional")
    p = p[p.usable]
    a.errorbar(
        dt(p.bjd_tdb),
        p.derived_relative_ms.values,
        yerr=p.working_error.values,
        color=ORANGE,
        fmt="D",
        capthick=1.0,
        capsize=3,
        ms=5,
        label="Extra date",
    )
    a.xaxis.set_major_locator(mdates.MonthLocator(bymonth=[1, 7]))
    a.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    a.set_ylim(-690, 680)
    a.legend(loc="lower left", ncol=3, handlelength=1.4, fontsize=7.7)
    label(
        a,
        "One eccentric orbit   ·   median and central 90%",
        "Epoch  (BJD, TDB)",
        "Relative RV  (m/s)",
    )
    xx = np.linspace(-520, 490, 130)
    z = np.polyfit(r.signal, r.relative_ms, 1)
    b.plot(xx, xx, ls=":", lw=1.1, color=GREY, label="Equal response")
    b.plot(xx, np.polyval(z, xx), color=TEAL, label="Slope = %.2f" % z[0])
    b.errorbar(
        r.signal.values,
        r.relative_ms.values,
        xerr=r.error.values,
        yerr=r.internal_ms.values,
        color=INK,
        ecolor=DULL,
        fmt="o",
        ms=3.9,
        capsize=0,
        elinewidth=0.95,
    )
    b.set(xlim=(-580, 580), ylim=(-580, 580))
    b.legend(loc="lower right")
    label(b, "Same-night comparison", "Published  (m/s)", "Re-extracted  (m/s)")
    end(
        f,
        "cd35",
        "The additional point uses an offset derived from overlapping spectra. The panel at right shows internal errors only. A constant velocity offset is arbitrary.",
    )


def followup():
    f = page(
        "What the extra spectra can rule out",
        "The measurements constrain some high amplitudes. Low masses and nearly face-on orbits can remain invisible.",
        size=(11.8, 8.15),
        top=0.836,
        bottom=0.125,
    )
    ax = f.subplots(2, 2, gridspec_kw={"wspace": 0.30, "hspace": 0.54})
    a, b, c, d = ax.ravel()
    q = table("koe_velocity")
    u = table("koe_fixed")
    z = u[(u.window == "short") & (u.model == "offset")].iloc[0]
    a.axhline(z["mean"], color=DULL, ls="--", lw=1.5)
    for source, symbol, col in [("UVES", "o", TEAL), ("HIRES", "D", ORANGE)]:
        r = q[q.source == source]
        yerr = np.hypot(r.error.values, float(source == "HIRES"))
        a.errorbar(
            Time(r.bjd_tdb.values, format="jd").decimalyear,
            r.rv_kms.values,
            yerr,
            fmt=symbol,
            ms=5,
            color=col,
            capsize=2,
            label=source,
        )
    a.set(xlim=(1997.9, 2011.05), ylim=(1.25, 6.05))
    a.legend(loc="lower right", ncol=2)
    label(a, "Königstuhl 1 B   ·   seven nights", "Year", "Radial velocity  (km/s)")
    q = table("koe_power")
    for j, mass in enumerate([1.0, 3.0, 5.0]):
        z = q[(q.model == "offset") & (q.host_mass < 50.0) & (q.e_max == 0.0) & (q.mass_mj == mass)]
        b.plot(
            z.period_d.values,
            100 * z.power.values,
            "o-",
            ms=4,
            color=[GREY, BLUE, TEAL][j],
            label="%d Jupiter mass%s" % (mass, "" if j == 0 else "es"),
        )
    b.set_xscale("log")
    b.set(ylim=(-3, 105), xticks=[1, 3, 10, 30, 100, 300, 1000], yticks=[0, 25, 50, 75, 100])
    b.xaxis.set_major_formatter(ScalarFormatter())
    b.legend(
        loc="upper right", frameon=True, ncol=1, facecolor="white", edgecolor="none", fontsize=7.5
    )
    label(
        b,
        "Königstuhl 1 B   ·   simulated variability test",
        "Period  (days)",
        "Detection probability  (%)",
    )
    a = table("lcr_nights").sort_values("night")
    w = a.working_kms.values ** -2
    idx = np.arange(1, len(a) + 1)
    r = table("lcr_signals")
    c.axhline(0, color=DULL, lw=1)
    for h, col, ms, xoff in [("A", ORANGE, "^", -0.17), ("B", BLUE, "s", 0.17)]:
        v = (
            r[(r.host == h) & (r.metric == "joint") & (r.kind == "per_host")]
            .set_index("night")
            .loc[a.night]
            .A_minus_B.values
        )
        v -= np.average(v, weights=w)
        sign = 1 if np.sum(a.residual.values * w * v) > 0 else -1
        c.plot(idx + xoff, sign * v, ms, color=col, label="Orbit on %s" % h, ms=4.5)
    c.errorbar(
        idx,
        a.residual.values,
        yerr=a.working_kms.values,
        fmt="o",
        color=INK,
        label="Observed",
        ms=4,
        capsize=1.7,
        lw=1.2,
    )
    c.set(xticks=idx, ylim=(-0.92, 0.90), xlim=(0.35, 11.65))
    c.legend(loc="lower center", ncol=3, handletextpad=0.25)
    label(
        c,
        "Luhman 16   ·   binary motion removed",
        "Night in time order  (2013–2014)",
        "A − B residual  (km/s)",
    )
    r = table("sips_test")
    p = r[np.isclose(r.noise_floor, 1.0)].sort_values("period")
    assert len(p) == 2
    d.axvline(0, color=DULL, lw=1)
    for j, sgn in enumerate([-1, 1]):
        d.plot(
            sgn * p.predicted_abs_change.values,
            [1, 0],
            "D",
            color=ORANGE,
            ms=4.6,
            label="Gaia, either node" if j == 0 else None,
        )
    d.errorbar(
        p["median"].values,
        [1, 0],
        xerr=p.se_adopted.values,
        fmt="o",
        color=INK,
        lw=1.5,
        ms=5.3,
        capsize=3,
        label="Observed",
    )
    d.set(xlim=(-5.0, 5.0), ylim=(-0.86, 1.5), yticks=[0, 1], yticklabels=["Fainter", "Brighter"])
    d.legend(loc="lower center", ncol=2)
    label(d, "SIPS J2045−6332   ·   65 days apart", "October minus August 2023  (km/s)")
    end(
        f,
        "followup",
        "Königstuhl tests use a 1 km/s Keck offset error, circular orbits and a 47.4 Jupiter-mass host. The SIPS bars show the assumed 1 km/s uncertainty on a change.",
    )


def fast():
    f = page(
        "Luhman 16   ·   velocity changes within a night",
        "The 18-hour peak is consistent with random changes in velocity from night to night.",
        size=(11.8, 7.22),
        top=0.814,
        bottom=0.139,
    )
    gs = f.add_gridspec(2, 2, width_ratios=[1.05, 1.0], hspace=0.65, wspace=0.31)
    a = f.add_subplot(gs[0, 0])
    b = f.add_subplot(gs[1, 0])
    c = f.add_subplot(gs[:, 1])
    z = table("lcr_fast_pairs")
    for i, (night, r) in enumerate(z.groupby("night")):
        t = 24 * (r.bjd_tdb.values - r.bjd_tdb.min())
        dy = r.resid_kms.values - np.average(r.resid_kms, weights=r.weight_error_kms.values ** -2)
        if night in (56417, 56724):
            gaps = np.flatnonzero(np.diff(t) > 0.65) + 1
            for j, g in enumerate(np.split(np.arange(len(t)), gaps)):
                a.plot(
                    t[g],
                    dy[g],
                    "o-",
                    lw=1.1,
                    ms=3.5,
                    color=TEAL if night == 56417 else ORANGE,
                    label="MJD " + str(night) if j == 0 else None,
                    zorder=4,
                )
        else:
            a.scatter(
                t,
                dy,
                s=8.0,
                color=DULL,
                alpha=0.72,
                lw=0.0,
                label="Other nights" if i == 0 else None,
            )
    a.set_ylim(-1.08, 1.16)
    a.legend(loc="upper right", ncol=3, handlelength=1.0, columnspacing=1.0, fontsize=7.35)
    a.set(xlim=(-0.23, 8.56))
    label(a, "175 pairs across 11 nights", "Hours from first pair", "A − B, centred  (km/s)")
    q = table("lcr_fast_curve")
    m = table("lcr_fast").iloc[0]
    b.plot(q.frequency.values, q.night.values, color=BLUE, lw=0.66)
    b.axhline(m.threshold_99, color=ORANGE, ls="--", lw=1.3, label="1% search threshold")
    b.plot([1.0 / m.period_d], [m.gain], marker="o", ms=4, color=TEAL)
    b.annotate(
        "18.03 h", (1.0 / m.period_d, m.gain), xytext=(8, 2), textcoords="offset points", fontsize=8
    )
    b.set(xlim=(0, 6.8), ylim=(0, 145))
    b.legend(loc="upper right", handlelength=1.8)
    label(b, "Coherent circular search", "Frequency  (cycles per day)", "Improvement in χ²")
    r = table("lcr_limits")
    for name, h, col, sty, leg in [
        ("night", "A", BLUE, "o-", "A, nightly offsets"),
        ("night", "B", TEAL, "s-", "B, nightly offsets"),
        ("trend", "B", ORANGE, "^--", "B, nightly offsets and slopes"),
    ]:
        z = r[(r["mode"] == name) & (r.host == h)]
        c.plot(
            z.period_d.values,
            z.mass95_orientation_mj.values,
            sty,
            color=col,
            ms=5,
            lw=1.5,
            label=leg,
        )
    c.axhline(1.0, color=GREY, lw=1.1, ls=":")
    c.set_xscale("log")
    c.set_yscale("log")
    c.set(
        xlim=(0.21, 5.8),
        ylim=(0.10, 15.5),
        xticks=[0.25, 0.5, 1, 2, 3, 5],
        yticks=[0.1, 0.2, 0.5, 1, 2, 5, 10],
    )
    c.xaxis.set_major_formatter(ScalarFormatter())
    c.yaxis.set_major_formatter(ScalarFormatter())
    c.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="none", fontsize=8.1)
    label(
        c, "Mass rejected for 95% of orientations", "Trial period  (days)", "Mass  (Jupiter masses)"
    )
    end(
        f,
        "fast",
        "Each mass test assumes a circular orbit, a 1% pointwise threshold and independent nights. Grouping adjacent nights weakens the constraints substantially.",
    )


def stellar():
    f = page(
        "Can the brighter star account for the motion?",
        "The velocity test assigns the full fitted displacement to the reference star. The second panel changes the reference itself.",
        size=(11.55, 5.45),
        top=0.755,
        bottom=0.226,
    )
    g = f.add_gridspec(1, 2, left=0.144, right=0.967, width_ratios=[1.04, 1.0], wspace=0.55)
    a = f.add_subplot(g[0, 0])
    z = table("stellar_screen")
    z = z[z.min_tested > 25].sort_values("min_tested")
    assert len(z) == 7
    f1 = np.arange(len(z))
    a.grid(axis="y", visible=False)
    a.hlines(f1, z.min_tested, z.nominal_min, color=DULL, lw=2.8, zorder=1)
    a.scatter(z.min_tested, f1, c=BLUE, s=35, label="Smallest across tests", zorder=3)
    a.scatter(z.nominal_min, f1, s=40, c=TEAL, marker="D", label="Nominal model", zorder=3)
    names = {
        "HD 16270": "GJ 1048 A",
        "G 239-25": "G 239−25 A",
        "CD-28 8692": "HIP 54597",
        "MCC 760": "GJ 618.1 A",
        "BD+75 510": "HIP 66074",
    }
    a.set_yticks(f1)
    a.set_yticklabels([names.get(u, u) for u in z.reference])
    a.set_xscale("log")
    a.set_xlim(79, 63000)
    a.set_ylim(-0.6, 7.55)
    a.legend(loc="upper left", ncol=2, columnspacing=0.9, handletextpad=0.35, fontsize=8.25)
    label(a, "Stellar velocity mismatch", "Increase in χ² for the fixed orbit")
    b = f.add_subplot(g[0, 1])
    u = table("j0844_astro")
    u = u[(u.source == "relative") & (u.window == "short") & ~u.alt_A1].set_index("series")
    cats = ["B-A1 common", "B-A2 common", "B", "A1", "A2", "A2-A1"]
    for j, code in enumerate(cats):
        row = u.loc[code]
        c = TEAL if "B" in code else BLUE
        # Keep at least the original measurement uncertainty for the display.
        se = row.se / min(1.0, row.scale)
        b.errorbar(
            row.multiplier,
            5 - j,
            xerr=se,
            marker="o",
            markersize=5.8,
            ls="none",
            color=c,
            elinewidth=1.8,
            capsize=3,
        )
    b.axvline(0, color=GREY, lw=1, zorder=-1)
    b.axvline(1, color=ORANGE, lw=1.1, ls="--", zorder=-1)
    b.text(1.09, 5.8, "Fitted template", fontsize=8.3, color=ORANGE)
    b.set(xlim=(-1.0, 3.65), ylim=(-0.56, 6.26), yticks=[5, 4, 3, 2, 1, 0])
    b.set_yticklabels(
        ["B − A1  ·  48", "B − A2  ·  48", "B  ·  62", "A1  ·  59", "A2  ·  60", "A2 − A1  ·  52"]
    )
    b.grid(axis="y", visible=False)
    label(b, "J0844+1208 at 85.37 days", "Fitted multiple of the astrometric displacement")
    end(
        f,
        "stellar",
        "Left shows the seven short orbits with a strong mismatch. Right shows 1σ errors, with no downward rescaling. The two 48-visit tests share all B measurements.\nThe tests constrain attribution at a selected period. They cannot establish that the signal on B is astrophysical.",
    )


def bounds():
    f = page(
        "What can the velocities exclude at an unknown phase?",
        "99% upper bounds on projected orbital semiamplitude. Lower values give tighter constraints.",
        size=(11.6, 6.45),
        top=0.765,
        bottom=0.19,
    )
    a, b = f.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.05, 1.0]))
    f.subplots_adjust(wspace=0.44)
    bands = table("rv_phase_bands")
    circular = table("rv_phase_limits")
    eccentric = table("rv_ecc_limits")
    targets = ["Luhman 16 A", "GJ 1048 B", "Königstuhl 1 B", "2M1510 B"]
    labels = ["Luhman 16 A−B", *targets[1:]]
    colors = [TEAL, BLUE, ORANGE, INK]
    y = [3, 2, 1, 0]
    for j, (name, col) in enumerate(zip(targets, colors)):
        d = bands[(bands.target == name) & (bands.variant == "nominal")]
        x = np.arange(5) + 0.135 * (j - 1.5)
        a.vlines(x, d.K_p10, d.K_p90, color=col, lw=1.9, alpha=0.76)
        a.scatter(x, d.K_median, c=col, label=labels[j], s=27, zorder=4)
        k = circular[
            (circular.target == name)
            & (circular.variant == "nominal")
            & (circular.period_d == 30.0)
        ].K_max.iloc[0]
        q = eccentric[
            (eccentric.target == name)
            & (eccentric.variant == "nominal")
            & (eccentric.period_d == 30.0)
        ].sort_values("ecc")
        v = [k, *q.K_upper_kms.tolist()]
        b.plot([min(v), max(v)], [y[j]] * 2, color=col, lw=1.6, alpha=0.7)
        for p, (lab, mark) in enumerate(zip(("0", "0.3", "0.6"), ("o", "D", "^"))):
            b.scatter(
                v[p],
                y[j],
                s=49 if p != 1 else 41,
                color=col,
                marker=mark,
                zorder=4,
                edgecolor="white",
                lw=0.55,
                label="e = " + lab if j == 0 else None,
            )
        for p in (0, 2):
            b.annotate(
                f"{v[p]:.2f}",
                (v[p], y[j]),
                xytext=(0, 9 if p == 0 else -16),
                textcoords="offset points",
                ha="center",
                color=col,
                fontsize=8.5,
                weight="bold",
            )
    a.set_yscale("log")
    ticks = [0.3, 0.5, 1, 2, 3, 5, 10, 20]
    a.set_yticks(ticks, labels=[str(k) for k in ticks])
    a.set_ylim(0.27, 44)
    a.set_xticks(range(5), labels=["1–3", "3–10", "10–30", "30–100", "100–300"])
    a.xaxis.grid(False)
    a.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, 1.006),
        ncol=2,
        frameon=True,
        framealpha=0.94,
        edgecolor="white",
        columnspacing=1.15,
        handletextpad=0.25,
        fontsize=8.0,
    )
    label(
        a,
        "Circular orbits across sampled periods",
        "Period range (days)",
        "Upper bound on K (km/s)",
    )
    b.set_xscale("log")
    b.set_xlim(0.28, 165)
    b.set_ylim(-0.65, 3.85)
    b.set_yticks(y, labels=labels)
    ticks = [0.3, 1, 3, 10, 30, 100]
    b.set_xticks(ticks, labels=[str(k) for k in ticks])
    b.yaxis.grid(False)
    b.legend(
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.015),
        columnspacing=1.25,
        handletextpad=0.2,
        fontsize=8.5,
    )
    label(b, "Allowing eccentricity at 30 days", "Upper bound on K (km/s)")
    end(
        f,
        "bounds",
        "Left shows the median and 10th–90th percentiles across log-spaced periods. Right allows all phases and periastron angles at each stated eccentricity.\nThe Luhman 16 differences use one putative host at a time. The calculations assume the adopted errors and a single extra orbit.",
    )


def scr_stamp(ax, store, meta, row):
    """Display the registered image in sky coordinates using its recorded parity."""
    from scipy.ndimage import map_coordinates

    field = row.date.replace("-", "") + "_" + row.band
    image = store[field].astype(float)
    n = len(image) // 2
    w = (
        meta.loc[(meta.date == row.date) & (meta.band == row.band), ["ee", "en", "ne", "nn"]]
        .iloc[0]
        .to_numpy(float)
        .reshape(2, 2)
    )
    xlo, xhi, ylo, yhi = 1.34, -2.28, -1.49, 2.13
    x, y = np.meshgrid(np.linspace(xlo, xhi, 400), np.linspace(ylo, yhi, 400))
    xy = np.linalg.inv(w) @ np.array([x.ravel(), y.ravel()]) * 1000.0
    z = map_coordinates(image, [n + xy[1], n + xy[0]], order=1).reshape(x.shape)
    z = z - np.nanmedian(z)
    a = np.arcsinh(z / max(1.0e-12, 0.0009 * np.nanmax(z)))
    ax.grid(False)
    ax.imshow(
        a,
        origin="lower",
        cmap=CMAP,
        vmin=-0.14,
        vmax=6.5,
        extent=(xlo, xhi, ylo, yhi),
        interpolation="nearest",
    )
    ax.set(xticks=[], yticks=[], xlim=(xlo, xhi), ylim=(ylo, yhi))
    for name, dx, dy in [("A", 0.0, 0.0), ("B", row.east / 1000.0, row.north / 1000.0)]:
        ax.text(
            dx + 0.16 if name == "A" else dx,
            dy + 0.24,
            name,
            ha="center",
            va="bottom",
            color="white",
            size=8.4,
            weight="bold",
        )
    ax.plot([1.06, 0.06], [-1.16, -1.16], color="white", lw=1.6)
    ax.text(1.06, -1.04, "1″", size=8.2, color="white", ha="left")
    ax.text(
        -2.05, -1.19, f"{row.sep/1000:.3f}″", ha="right", color="white", weight="bold", size=8.5
    )
    ax.set_title(
        ("ERIS NIX" if row.instrument == "ERIS" else "NACO") + "  ·  " + row.date[:4],
        fontsize=10.4,
        loc="left",
    )


def scr():
    f = page(
        "SCR J1845−6357   /   Eighteen years of relative astrometry",
        "The images track B around A. A short wobble would also have to reproduce the positions on individual dates.",
        size=(11, 7.66),
        top=0.821,
        bottom=0.146,
    )
    outer = f.add_gridspec(
        2, 2, height_ratios=[1.04, 1.0], width_ratios=[1.0, 1.03], wspace=0.29, hspace=0.54
    )
    left = outer[0, 0].subgridspec(1, 2, wspace=0.11)
    epochs = table("scr_epochs")
    raw = pd.read_csv("input/scr_products.csv")
    with np.load("scratch/scr_panels.npz") as data:
        for j, day in enumerate(["2011-09-04", "2023-06-09"]):
            row = epochs[(epochs.date == day) & epochs.adopt].iloc[0]
            scr_stamp(f.add_subplot(left[0, j]), data, raw, row)
    a = f.add_subplot(outer[0, 1])
    im = table("scr_positions")
    trace = table("scr_orbits")
    trend = trace[trace.variant == "joint"]
    a.plot(trend.east.values / 1000.0, trend.north.values / 1000.0, color=INK, zorder=2, lw=1.3)
    for key, style, col, name in [
        ("published", "s", BLUE, "Published"),
        ("NACO", "o", TEAL, "NACO"),
        ("ERIS", "D", ORANGE, "ERIS"),
    ]:
        o = im[im["mode"] == key]
        a.scatter(
            o.east.values / 1000.0,
            o.north.values / 1000.0,
            marker=style,
            s=38,
            c=col,
            label=name,
            zorder=4,
            edgecolor="white",
            linewidth=0.6,
        )
    a.scatter([0], [0], marker="*", c=INK, s=73)
    a.annotate("A", (0, 0), xytext=(8, 0), textcoords="offset points", weight="bold", va="center")
    for i, tx, ty in [(0, 1, -15), (4, 9, -12), (12, 8, -11), (14, -37, 3)]:
        r = im.iloc[i]
        a.annotate(
            r.date[:4],
            (r.east / 1000.0, r.north / 1000.0),
            xytext=(tx, ty),
            textcoords="offset points",
            size=8.1,
        )
    a.set(xlim=(0.58, -2.42), ylim=(-1.55, 1.45))
    a.legend(loc="upper left", fontsize=8.3, handletextpad=0.36, borderaxespad=0.2)
    label(a, "B relative to A", "East offset (arcsec)", "North offset (arcsec)")
    b = f.add_subplot(outer[1, 0])
    view = table("scr_timing_profile")
    b.axhspan(-100.0, 0.0, color=TINT, alpha=0.72)
    b.axhline(0.0, color=GREY, lw=0.75)
    b.axvline(149.6508055, ls=":", color=DULL)
    for key, col, tag in [("imaging only", ORANGE, "Imaging"), ("joint", TEAL, "Joint")]:
        x = view[view.data == key]
        b.plot(x.period.values, x.near_phase.values, c=col, label=tag)
    b.legend(loc="upper left", fontsize=8.1, ncol=2, columnspacing=1.0)
    b.set(xlim=(147.5, 151.86), xticks=[148, 149, 150, 151], ylim=(-9, 1.2 * view.near_phase.max()))
    b.text(
        149.65,
        -3.2,
        "149.65 d",
        ha="center",
        va="center",
        size=8,
        color=GREY,
        bbox=dict(facecolor=TINT, edgecolor="none", pad=0.2),
    )
    label(
        b,
        "Sensitivity to the assumed period",
        "Period of the proposed eccentric orbit (days)",
        "Extra χ² at proposed size",
    )
    c = f.add_subplot(outer[1, 1])
    v = table("scr_periods")
    # Draw upper envelopes in short logarithmic bins to keep individual peaks legible.
    group = np.floor(460.0 * np.log(v.day / 10.0) / np.log(30.0))
    peaks = v.loc[v.groupby(group, sort=True).score.idxmax()]
    c.plot(peaks.day.values, peaks.score.values, lw=0.73, color=BLUE)
    peak = v.iloc[v.score.argmax()]
    c.scatter([peak.day], [peak.score], color=ORANGE, s=34, zorder=3)
    c.annotate(
        f"{peak.day:.2f} d",
        (peak.day, peak.score),
        xytext=(8, -2),
        textcoords="offset points",
        size=8.6,
        color=ORANGE,
        weight="bold",
    )
    cut = table("scr_peaks")
    level = cut.loc[(cut.statistic == "score") & (cut.noise == "group signs"), "p95"].iloc[0]
    c.axhline(level, ls="--", color=GREY, lw=1.2)
    c.text(10.7, level + 1.25, "95th percentile of grouped noise maxima", size=8.25, color=GREY)
    c.set_xscale("log")
    ticks = [10, 20, 40, 70, 100, 150, 200, 300]
    c.set_xticks(ticks, labels=[str(k) for k in ticks])
    c.set(xlim=(10.0, 300.0), ylim=(0.0, 33.0))
    label(c, "Search for a circular orbit on B", "Trial period (days)", "χ² improvement")
    end(
        f,
        "scr",
        "Top images show north up and east left. The curve follows the fitted wide orbit. The astrometry plot uses separate scales on the two axes.\nLower left profiles phase within half a grid step. Lower right shows the strongest gain per bin with a 13 Jupiter mass cap for a 45 Jupiter mass host.",
    )


def scr_validation():
    """Separate the fixed eccentric prediction from its trial-corrected search."""
    f = page(
        "SCR J1845−6357 B   /   How much does one visit matter?",
        "One 4.9σ residual drives much of the 72.14-day signal. A had no clean measurement on that transit.",
        size=(11, 7.82),
        top=0.835,
        bottom=0.15,
    )
    outer = f.add_gridspec(2, 2, height_ratios=[0.88, 1.12], wspace=0.34, hspace=0.51)
    a, b, c, d = (f.add_subplot(cell) for cell in outer)
    inf = table("scr_influence")
    x = np.arange(1, len(inf) + 1)
    peak = np.argmax(abs(inf.standardized.values))
    assert np.argmin(inf.leave_gain.values) == peak
    y = table("scr_validation")
    ref = y.loc[y.label == "joint", "gain_full"].iloc[0]
    for z, k in [(a, "standardized"), (b, "leave_gain")]:
        for ok, col, tag, marker in [(True, BLUE, "Paired", "o"), (False, ORANGE, "B only", "D")]:
            mask = inf.matched.values == ok
            z.scatter(
                x[mask],
                inf[k].values[mask],
                color=col,
                marker=marker,
                s=32,
                label=tag,
                zorder=3,
                ec="white",
                lw=0.6,
            )
        z.axvspan(x[peak] - 0.55, x[peak] + 0.55, color=CREAM, zorder=0)
        z.set(xlim=(0.25, 25.75), xticks=[1, 5, 10, 15, 20, 25])
    a.axhline(0, c=GREY, lw=0.8)
    a.annotate(
        "−4.92σ",
        (x[peak], inf.standardized.iloc[peak]),
        xytext=(10, 0),
        textcoords="offset points",
        color=ORANGE,
        va="center",
        weight="bold",
    )
    a.set(ylim=(-5.75, 3.45), yticks=[-4, -2, 0, 2])
    a.legend(ncol=2, loc="lower right", handletextpad=0.28)
    label(
        a,
        "Residuals after fitting the wide orbit",
        "Gaia visit on B, in time order",
        "Residual / adopted error",
    )
    b.axhline(ref, c=GREY, ls="--", lw=1.0)
    b.text(24.8, ref + 2.2, "All 25 visits", color=GREY, size=8.6, ha="right")
    b.annotate(
        "9.24",
        (x[peak], inf.leave_gain.iloc[peak]),
        xytext=(10, 0),
        textcoords="offset points",
        va="center",
        color=ORANGE,
        weight="bold",
    )
    b.set(ylim=(5, 39))
    label(b, "Fit with each visit removed", "Omitted visit on B", "χ² gain at fixed orbit")
    sims = table("scr_ecc_null")
    score = table("scr_eccentric")
    obs = score.loc[score.statistic == "score", "gain"].iloc[0]
    for key, col, name in [
        ("normal_score", BLUE, "Gaussian noise"),
        ("grouped_score", TEAL, "Grouped signs"),
    ]:
        samples = np.sort(sims[key].values)
        p = np.arange(len(samples) + 1, 0, -1) / (len(samples) + 1.0)
        c.step(np.r_[samples, 44.0], p, where="pre", color=col, label=name)
        c.scatter(
            obs,
            (1.0 + np.sum(samples >= obs)) / (len(samples) + 1.0),
            color=col,
            s=34,
            ec="white",
            lw=0.6,
            zorder=4,
        )
    c.axvline(obs, c=ORANGE, lw=1.0, ls="--")
    c.text(obs + 0.7, 0.43, "Observed", ha="left", color=ORANGE, size=8.5)
    c.set_yscale("log")
    c.set(xlim=(10, 42), ylim=(0.00076, 1.4))
    c.set_yticks([0.001, 0.01, 0.1, 1.0], ["0.1%", "1%", "10%", "100%"])
    c.legend(loc="lower left", fontsize=8.2)
    label(
        c,
        "Noise trials with all 25 visits",
        "Largest χ² gain in a full search",
        "Fraction at least this large",
    )
    repeat = table("scr_repeat")
    keys = ["joint", "scatter", "all unblended", "drift", "without extreme", "matched"]
    names = [
        "Baseline",
        "CCD scatter",
        "All unblended",
        "Extra drift",
        "Omit visit 2",
        "Paired only",
    ]
    pos = np.arange(len(keys))
    for key, col, tag, diff, mark in [
        ("Gaussian", BLUE, "Gaussian", -0.19, "o"),
        ("7 d bins", TEAL, "7-day bins", 0.0, "s"),
        ("7 d gaps", ORANGE, "7-day gaps", 0.19, "D"),
    ]:
        v = repeat[repeat.noise == key].set_index("data").loc[keys]
        d.scatter(
            v.global_p.values,
            pos + diff,
            s=32,
            c=col,
            label=tag,
            marker=mark,
            ec="white",
            lw=0.55,
            zorder=3,
        )
    d.axvline(0.05, c=GREY, ls="--", lw=1.0)
    d.text(0.052, -0.56, "5%", ha="left", va="center", size=8.0, color=GREY)
    d.set_xscale("log")
    d.set(xlim=(0.00077, 1.16), ylim=(6.68, -0.92))
    d.set_xticks([0.001, 0.01, 0.1, 1.0], ["0.1%", "1%", "10%", "100%"])
    d.set_yticks(pos, names, fontsize=8.3)
    d.legend(loc="lower left", fontsize=8.1, handletextpad=0.13, ncol=3, columnspacing=0.85)
    label(
        d,
        "Repeating the search under other assumptions",
        "False-alarm probability for the best period",
    )
    end(
        f,
        "scr_validation",
        "Top panels test the same 72.14-day orbit. Lower panels search 10–300 days and 13 orbit shapes with a 13 Jupiter mass ceiling.\nLeft uses 1,999 noise trials per method. Right uses 999 new trials per case. These probabilities cover one target and exclude selection across systems.",
    )


def indi_update():
    days = table("indi_extra")
    pred = table("indi_new_predictions")
    pred = pred[pred.source == "wide orbit"].sort_values("date")
    check = days[days.calibrated & days.control & days.quality]
    early = table("indi_bounds")
    full = table("indi_ellipses")
    f = page(
        "ε Indi   /   Testing the short periods with more NACO images",
        "The upper panels check the calibration and predict the extra positions. The lower panels include the new NACO dates.",
        size=(11, 8.25),
        top=0.835,
        bottom=0.143,
    )
    f.subplots_adjust(hspace=0.59, wspace=0.265, left=0.081, right=0.97)
    a, b, c, d = f.subplots(2, 2).flat
    label(
        a,
        f"{len(check)} published dates as controls",
        "Radial difference  (mas)",
        "Transverse difference  (mas)",
    )
    a.axhline(0, color=GREY, lw=1)
    a.axvline(0, color=GREY, lw=1)
    a.scatter(
        check.check_radial, check.check_transverse, color=TEAL, s=33, ec="white", lw=0.6, zorder=5
    )
    a.scatter(
        [check.check_radial.median()],
        [check.check_transverse.median()],
        s=68,
        marker="x",
        lw=2,
        color=ORANGE,
        label="Median",
        zorder=6,
    )
    lim = max(3, np.ceil(np.nanmax(np.abs(check[["check_radial", "check_transverse"]])) + 0.2))
    a.set(xlim=(-lim, lim), ylim=(-lim, lim))
    a.legend(loc="upper right")
    a.text(
        0.04, 0.93, "J band − published", va="top", transform=a.transAxes, color=GREY, fontsize=8
    )
    label(
        b,
        f"{len(pred)} additional dates against the binary orbit",
        "Observation date  (YY-MM-DD)",
        "Observed − predicted  (mas)",
    )
    x = np.arange(len(pred))
    b.axhline(0, color=GREY, lw=1)
    for off, var, lab, col, mark in [
        (-0.115, "radial", "Radial", BLUE, "o"),
        (0.115, "transverse", "Transverse", ORANGE, "s"),
    ]:
        b.errorbar(
            x + off,
            pred[var],
            pred[var + "_se"],
            fmt=mark,
            ms=4.5,
            capsize=2.6,
            color=col,
            elinewidth=1.2,
            label=lab,
        )
    b.set_xticks(x)
    b.set_xticklabels([v[2:] for v in pred.date], rotation=30, ha="right", size=8)
    b.set_xlim(-0.6, len(pred) - 0.4)
    bot, top = b.get_ylim()
    b.set_ylim(bot, top + 0.2 * (top - bot))
    b.legend(ncol=2, loc="upper center")
    grid = np.array([10, 20, 30, 60, 100, 150, 180])
    for h, ax in zip(("Ba", "Bb"), (c, d)):
        label(
            ax,
            "Satellite around " + h,
            "Tested period  (days)",
            "99% upper bound  (Jupiter masses)",
        )
        select = early[(early.model == "Gaia only") & (early.host == h)].set_index("day").loc[grid]
        fit = full[(full.setting == "combined") & (full.host == h)]
        pro = fit[fit.ecc == 0.0].set_index("day").loc[grid]
        ecc = fit[fit.ecc == 0.6].set_index("day").loc[grid]
        x = np.arange(len(grid))
        ax.set_yscale("log")
        ax.set_yticks([1, 2, 5, 10, 20, 40])
        ax.set_yticklabels([1, 2, 5, 10, 20, 40])
        ax.set_ylim(0.75, 60)
        ax.vlines(x, pro.mass_99, select.mass_99_mj, lw=2.3, color="#c8d4dc")
        ax.scatter(x, select.mass_99_mj, color=GREY, marker="o", s=31, label="Gaia only", zorder=5)
        ax.scatter(x, pro.mass_99, color=TEAL, marker="o", s=37, label="With imaging", zorder=6)
        ax.scatter(
            x, ecc.mass_99, color=ORANGE, marker="D", s=23, label="With imaging, e = 0.6", zorder=6
        )
        ax.set_xticks(x)
        ax.set_xticklabels(grid)
        ax.set_xlim(-0.52, len(grid) - 0.48)
        ax.legend(
            loc="upper right",
            ncol=1,
            fontsize=7.8,
            labelspacing=0.3,
            handletextpad=0.35,
            frameon=True,
            facecolor="white",
            edgecolor="none",
            framealpha=0.9,
        )
    end(
        f,
        "indi_update",
        "Error bars include orbit prediction and measurement uncertainty. Controls share exposures with published positions and enter the fit only once.\nMass bounds assume one dark companion, Gaussian errors and a specified period. Circles use circular orbits. Diamonds span 64 sampled periastron times.",
    )


def fors():
    from inventory import read

    frames = read("input/fors_frames.csv")
    stamps = np.load("input/fors_windows.npz")["target"]
    fits = table("fors_pair").set_index("key")
    df = table("fors_predictions")
    pred = df[df.origin == "binary"].sort_values("date")
    f = page(
        "ε Indi   /   A separate optical test of the orbit",
        "The two dwarfs are visible in single VLT/FORS2 exposures. Each accepted night contributes one projected separation.",
        size=(11, 8.4),
        top=0.838,
        bottom=0.192,
    )
    f.subplots_adjust(left=0.077, right=0.966)
    area = f.add_gridspec(2, 3, height_ratios=[1.04, 1.1], hspace=0.38, wspace=0.35)
    for j, date in enumerate(["2005-05-12", "2007-10-11", "2016-07-21"]):
        ax = f.add_subplot(area[0, j])
        eligible = [
            i for i, r in enumerate(frames) if r["date"] == date and fits.loc[r["key"], "use"]
        ]
        i = min(eligible, key=lambda k: fits.loc[frames[k]["key"], "fwhm_mas"])
        r = frames[i]
        z = fits.loc[r["key"]]
        panel = stamps[i].astype(float)
        cr = panel.shape[0] // 2
        sky = z.sky
        ax.imshow(
            np.arcsinh((panel - sky) / max(z.noise * 1.7, z.peak / 40)),
            origin="lower",
            cmap=CMAP,
            vmin=-0.25,
            vmax=4.45,
            extent=(-cr - 0.5, cr + 0.5, -cr - 0.5, cr + 0.5),
            interpolation="nearest",
        )
        ax.set(xlim=(-14.0, 14.0), ylim=(-14.0, 14.0))
        for cx, cy, txt, dx, dy in [
            (z.p0, z.p1, "Ba", 5.8, 4.2),
            (z.p0 + z.p2, z.p1 + z.p3, "Bb", -4.2, -2.8),
        ]:
            ax.annotate(
                txt,
                (cx, cy),
                xytext=(cx + dx, cy + dy),
                color="white",
                fontweight="bold",
                ha="center",
                va="center",
                size=9,
                arrowprops=dict(arrowstyle="-", color="white", lw=0.85, shrinkA=2.0, shrinkB=11.0),
            )
        px = 500.0 / float(r["pix"])
        ax.plot([11.3 - px, 11.3], [-11.0, -11.0], color="white", lw=2.3)
        ax.text(11.3 - px / 2, -9.8, "0.5″", color="white", ha="center", fontsize=8.2)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(date, loc="left", size=10.7)
        ax.set_title("I band", loc="right", size=8.5, color=GREY)
        for edge in ax.spines.values():
            edge.set_visible(False)
    b = f.add_subplot(area[1, :2])
    x = np.arange(len(pred))
    mask = pred.published_naco.to_numpy()
    label(b, "Orbital predictions on withheld dates", "", "Offset from prediction  (mas)")
    b.axhline(0, lw=1.2, color=INK)
    for selected, mark, caption, color in [
        (~mask, "o", "Separate date", TEAL),
        (mask, "D", "Also observed by NACO", ORANGE),
    ]:
        b.errorbar(
            x[selected],
            pred.difference.to_numpy()[selected],
            pred.sigma.to_numpy()[selected],
            fmt=mark,
            ms=5.0,
            color=color,
            capsize=3.0,
            elinewidth=1.45,
            label=caption,
        )
    b.legend(loc="upper left", ncol=2, handletextpad=0.44, columnspacing=1.5)
    b.set_xticks(x)
    b.set_xticklabels([d[2:] for d in pred.date], rotation=52, size=7.9, ha="right")
    b.set_xlim(-0.65, len(x) - 0.35)
    low, high = b.get_ylim()
    b.set_ylim(low, high + 0.215 * (high - low))
    c = f.add_subplot(area[1, 2])
    label(c, "100-day upper bounds", "", "Jupiter masses")
    base = table("indi_bounds")
    naco = table("indi_ellipses")
    full = table("fors_bounds")
    for i, h in enumerate(["Ba", "Bb"]):
        vals = [
            base[
                (base.model == "Gaia only") & (base.host == h) & (base.day == 100.0)
            ].mass_99_mj.iloc[0],
            full[
                (full.setting == "Gaia and FORS2") & (full.host == h) & (full.day == 100.0)
            ].mass_99.iloc[0],
            naco[
                (naco.setting == "combined")
                & (naco.host == h)
                & (naco.day == 100.0)
                & (naco.ecc == 0.0)
            ].mass_99.iloc[0],
            full[(full.setting == "all") & (full.host == h) & (full.day == 100.0)].mass_99.iloc[0],
        ]
        xx = np.arange(4) + (0.2 if i else -0.2)
        c.bar(xx, vals, color=BLUE if i else TEAL, width=0.36, label=h, zorder=3)
        for u, v in zip(xx, vals):
            if u < 0.5 or u > 2.5:
                c.text(u, v + 0.12, f"{v:.2f}", ha="center", va="bottom", fontsize=7.3)
    c.set_ylim(0, 8)
    c.set_xticks(range(4))
    c.set_xticklabels(
        ["Gaia", "Gaia + optical", "Gaia + prior images", "All data"],
        rotation=42,
        size=8.0,
        ha="right",
    )
    c.legend(loc="upper right", ncol=2, handlelength=1.15, columnspacing=0.96)
    end(
        f,
        "fors",
        "The detector images have north approximately up and east to the left. The error bars combine prediction and position uncertainties.\nOnly the direction perpendicular to the zenith is used for FORS2. Mass limits use 99% Gaussian confidence at a specified period for one dark circular orbit.",
    )


def indi_split():
    grid = table("indi_split_grid")
    fitted = table("indi_split_search")
    band = table("indi_split_local")
    curve = table("indi_final_recovery")
    f = page(
        "ε Indi   /   Do the periods agree across instruments?",
        "Separate fits let the wide orbit adjust independently to Gaia and to the images. Only Gaia can distinguish which body moves.",
        size=(11, 8.1),
        top=0.835,
        bottom=0.144,
    )
    f.subplots_adjust(wspace=0.30, hspace=0.49)
    a, b, c, d = f.subplots(2, 2).flat
    days = [10, 15, 20, 30, 45, 70, 110, 180]
    for ax, col, name, tag, clr in [
        (a, "Gaia_Ba", "Gaia alone   ·   displacement of Ba", "Ba", BLUE),
        (b, "relative", "Images alone   ·   Bb relative to Ba", "Bb-Ba", TEAL),
    ]:
        x = grid.period.to_numpy()
        y = grid[col].to_numpy()
        threshold = fitted[(fitted.host == tag) & (fitted.noise == "wild")].threshold.iloc[0]
        j = np.argmax(y)
        g = np.geomspace(10, 180, 391)
        bins = np.clip(np.digitize(x, g) - 1, 0, len(g) - 2)
        peak = np.full(len(g) - 1, -np.inf)
        np.maximum.at(peak, bins, y)
        ok = np.isfinite(peak)
        label(ax, name, "Trial period  (days)", "Improvement in χ²")
        ax.set_xscale("log")
        ax.plot(np.sqrt(g[1:] * g[:-1])[ok], peak[ok], lw=0.95, color=clr)
        ax.scatter(x[j], y[j], s=40, fc=ORANGE, ec="white", lw=0.6, zorder=4)
        ax.axhline(threshold, color=GREY, ls="--", lw=1.25)
        ax.text(
            10.4,
            threshold + 0.34,
            "99th percentile of grouped trials",
            color=GREY,
            fontsize=8,
            va="bottom",
        )
        ax.annotate(
            f"{x[j]:.2f} d",
            (x[j], y[j]),
            xytext=(8, -12 if tag == "Ba" else 2),
            size=8.9,
            weight="bold",
            textcoords="offset points",
            color=ORANGE,
            bbox=dict(boxstyle="round,pad=.16", fc="white", ec="none", alpha=0.95),
        )
        ax.set_xticks(days)
        ax.set_xticklabels(days)
        ax.set_xlim(10, 180)
        ax.set_ylim(0, 15.6 if tag == "Ba" else 11.35)
        ax.minorticks_off()
    z = band[(band.source == "Gaia") & (band.host == "Ba")].sort_values("period")
    y = z[z.below_local_max <= 1.0]
    label(c, "Testing the Gaia prediction on Ba", "Tested period  (days)", "Increase in χ²")
    c.axvspan(y.period.min(), y.period.max(), color=TINT, lw=0)
    c.axvline(z.grid_peak.iloc[0], lw=0.95, color=GREY, ls=":")
    c.plot(
        z.period.to_numpy(),
        z.change_test.to_numpy(),
        lw=1.9,
        color=ORANGE,
        label="Fixed prediction in the images",
    )
    c.plot(
        z.period.to_numpy(),
        z.tension.to_numpy(),
        lw=1.9,
        color=TEAL,
        label="Cost of agreeing on one motion",
    )
    c.axhline(0, lw=0.8, color=INK)
    c.set_xlim(53.5, 55.9)
    part = z[(z.period >= 53.5) & (z.period <= 55.9)]
    c.set_ylim(min(-3.0, part.change_test.min() - 2.0), 1.35 * part.change_test.max())
    c.legend(loc="upper right", labelspacing=0.36)
    label(
        d, "Recovery at 100 days", "Injected mass  (Jupiter masses)", "Correct host and period",
    )
    for noise, title, color in [("wild", "Grouped", TEAL), ("gaussian", "Gaussian", BLUE)]:
        for h, style in [("Ba", "-"), ("Bb", "--")]:
            q = curve[
                (curve.noise == noise)
                & (curve.host == h)
                & (curve.period_d == 100)
                & (curve.mass_mj >= 0.3)
                & (curve.mass_mj <= 3.0)
            ]
            d.plot(
                q.mass_mj.to_numpy(),
                q.recovery.to_numpy(),
                color=color,
                ls=style,
                marker="o" if h == "Ba" else "s",
                ms=5.3 if h == "Ba" else 2.7,
                mfc="white" if h == "Ba" else color,
                label=title + " on " + h,
            )
    d.set_xticks([0.3, 0.5, 1, 1.5, 2, 2.5, 3])
    d.set_xticklabels(["0.3", "0.5", "1", "1.5", "2", "2.5", "3"])
    d.set_xlim(0.24, 3.07)
    d.set_ylim(-0.04, 1.06)
    d.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    d.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
    d.legend(
        loc="lower right",
        fontsize=7.9,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.94,
    )
    end(
        f,
        "indi_split",
        "Upper panels show the largest gain per period bin. Shading marks fits within one χ² unit of the local Gaia maximum. Lower left uses linearized wide orbits.\nRecovery uses 4,096 trials per mass and noise model, random orientations and a 1% threshold over both hosts and all 10–180 day periods.",
    )


def joint():
    from orbits import KM, MJ, TAU, YR

    limits = table("joint_limits")
    orig = limits[(limits.setup == "nominal") & (limits.ecc == 0.0)]
    luh = table("luhman_edge")

    def row(target, day):
        dat = orig[(orig.target == target) & (np.abs(orig.period - day) < 0.002)]
        assert len(dat) == 1
        return dat.iloc[0]

    f = page(
        "One orbit in the sky and along the line of sight",
        "Inclination determines the Doppler signal. The joint bound includes the nearly face-on orbits with weak velocity changes.",
        size=(11, 8.5),
        top=0.842,
        bottom=0.14,
    )
    f.subplots_adjust(left=0.085, right=0.961, wspace=0.48, hspace=0.52)
    a, b, c, d = f.subplots(2, 2).flat
    label(
        a,
        "GJ 1048 B   ·   30-day example",
        "Inclination from face-on  (degrees)",
        "Upper bound  (Jupiter masses)",
    )
    rv = table("rv_phase_limits")
    vals = rv[(rv.target == "GJ 1048 B") & (rv.variant == "nominal") & (rv.period_d == 30.0)].iloc[
        0
    ]
    z = row("GJ 1048 B", 30.0)
    m = np.linspace(vals.edge_mj, 23.0, 2000)
    edge = (
        TAU * KM * m * (1.0 / (MJ * YR * YR * 30.0)) ** (1.0 / 3.0) / (m + z.host_mj) ** (2.0 / 3.0)
    )
    angle = np.rad2deg(np.arcsin(np.minimum(1.0, vals.K_max / edge)))
    angle[0] = 90.0
    a.plot(angle, m, color=GREY, lw=2.0)
    a.axhline(z.joint_upper_mj, lw=1.95, color=TEAL)
    a.set(ylim=(0, 22), xlim=(0, 90))
    a.set_xticks([0, 15, 30, 45, 60, 75, 90])
    a.scatter(z.witness_inclination_deg, z.witness_mj, color=ORANGE, s=36, zorder=4)
    a.text(
        88.0,
        z.joint_upper_mj + 0.67,
        "All inclinations, joint fit   %.2f" % z.joint_upper_mj,
        ha="right",
        color=TEAL,
        fontsize=8.2,
        weight="bold",
    )
    a.text(88.0, 4.55, "RV alone at each inclination", color=GREY, fontsize=8.4, ha="right")
    a.annotate(
        "Allowed orbit at %.1f°" % z.witness_inclination_deg,
        (z.witness_inclination_deg, z.witness_mj),
        xytext=(24, 10),
        fontsize=8.1,
        color=ORANGE,
        arrowprops=dict(arrowstyle="-", lw=0.85, color=ORANGE, shrinkB=4.0),
    )

    def compare(ax, labels, points, title, xmax):
        label(ax, title, "99% upper bound  (Jupiter masses)")
        for j, (point, style, color, caption) in enumerate(
            [("sky_upper_mj", "o", GREY, "Astrometry"), ("joint_upper_mj", "D", TEAL, "With RVs")]
        ):
            v = [r[point] for r in points]
            y = np.arange(len(points))[::-1]
            if not j:
                ax.hlines(y, v, [r.joint_upper_mj for r in points], color=DULL, lw=2.1)
            ax.scatter(
                v,
                y,
                marker=style,
                s=37 if j else 40,
                facecolor=color if j else "white",
                edgecolor=color,
                linewidth=1.4,
                label=caption,
                zorder=4 - j,
            )
        ax.set_yticks(y)
        ax.set_yticklabels(labels, size=8.0)
        ax.set_xlim(0, xmax)
        ax.set_ylim(-0.67, len(points) + 0.29)
        ax.legend(loc="upper center", ncol=2, handletextpad=0.35, columnspacing=1.0)

    pairs = [(t, p) for t in ["2M1510 B", "GJ 1048 B"] for p in [30, 100]]
    compare(
        b,
        [t + "   " + str(p) + " d" for t, p in pairs],
        [row(t, p) for t, p in pairs],
        "Two wide systems",
        42.0,
    )
    pairs = [("A", 28.32), ("B", 46.166), ("A", 30), ("B", 30), ("A", 100), ("B", 100)]
    compare(
        c,
        [h + "   " + str(round(p, 2)) + " d" for h, p in pairs],
        [row("Luhman 16 " + h, p) for h, p in pairs],
        "Luhman 16   ·   circular orbits",
        1.55,
    )
    label(d, "Luhman 16   ·   214.48 days", "99% upper bound  (Jupiter masses)")
    setup = ["nominal", "free drift", "HST drift", "inflate astrometry", "omit HST"]
    y = np.arange(len(setup))[::-1]
    d.axvline(luh.mass.iloc[0], ls=":", color=ORANGE, label="Test mass", lw=1.8)
    for h, color, dot in [("A", BLUE, "o"), ("B", TEAL, "D")]:
        v = luh[luh.target == "Luhman 16 " + h].set_index("setup").loc[setup, "upper_mj"]
        d.scatter(v.to_numpy(), y, label=h, marker=dot, color=color, s=32, zorder=4)
    d.set_yticks(y)
    d.set_yticklabels(
        ["Nominal", "RV drift", "HST drift", "+25% sky errors", "Without HST"], size=8.0
    )
    d.set_ylim(-0.67, len(y) + 0.29)
    d.set_xlim(0.14, 0.445)
    d.set_xticks([0.15, 0.2, 0.25, 0.3, 0.35, 0.4])
    d.legend(
        loc="upper right",
        ncol=3,
        handlelength=1.35,
        columnspacing=0.94,
        handletextpad=0.35,
        frameon=True,
        facecolor="white",
        edgecolor="none",
    )
    end(
        f,
        "joint",
        "Bounds use one dark companion, a specified period and fixed noise. Four sky coefficients enter the astrometric region and six enter the joint region.\nWith weak spectra the joint bound can be larger. The orange dotted line marks 0.179275 Jupiter masses. A change in HST calibration matters more than rounding.",
    )


if __name__ == "__main__":
    for plot in (
        velocity,
        al189,
        indi,
        g196,
        cd35,
        followup,
        fast,
        stellar,
        bounds,
        scr,
        scr_validation,
        indi_update,
        fors,
        indi_split,
        joint,
    ):
        if len(sys.argv) == 1 or plot.__name__ in sys.argv[1:]:
            plot()
