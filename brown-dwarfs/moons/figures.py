"""Publication-scale figures from the observational and simulation tables."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter

from catalog import table
from followup import B16, DENIS, WIDE
from long_checks import J05, J19
from physical import clipped
from search import reflex, score
from survey import model

INK = "#142e46"
TEAL = "#067469"
GREY = "#5f7183"
LIGHT = "#c2cdd5"
GRID = "#e3e9ed"
GOLD = "#b4531d"
BLUE = "#395ea6"
HEAT = LinearSegmentedColormap.from_list(
    "recovered", ["#f0f5f6", "#add9d4", "#50aca4", "#00716c", "#063745"]
)
LABELS = [
    "2M1510 B",
    "G 196-3 B",
    "Beta Cir B",
    "G 203-50 B",
    "SCR J1845-6357 B",
    "2M0915+0422 A",
    "2M0915+0422 B",
]


def make_profiles(samples, meta, out):
    """Save full grid values for the two detailed plots."""
    rows = []
    for sid in [WIDE, B16]:
        t = meta.loc[meta.source_id == sid].iloc[0]
        s = model(samples[sid])
        bound = reflex(
            s.period, min(13.0, 0.3 * t.mass_for_sim_mj), t.mass_for_sim_mj, t.parallax_mas
        )
        clipped_score = score(clipped(s.gain, s.alpha, bound) / s.chi, s.df0)
        rows.append(
            pd.DataFrame(
                dict(
                    source_id=sid,
                    period_d=s.period,
                    alpha_mas=s.alpha,
                    max_mas=bound,
                    score=s.stat,
                    capped_score=clipped_score,
                )
            )
        )
    pd.concat(rows).to_csv(out / "profiles.csv", index=False, float_format="%.10g")


def canvas(title, subtitle, height=8.5):
    fig = plt.figure(figsize=(13.2, height), facecolor="white")
    fig.text(0.065, 0.949, title, fontsize=20, color=INK, weight="bold", va="center")
    fig.text(0.065, 0.908, subtitle, fontsize=10.8, color=GREY, va="center")
    return fig


def style(ax, label, letter=None):
    if letter:
        ax.set_title(
            letter + "    " + label, fontsize=12, loc="left", weight="bold", pad=12, color=INK
        )
    else:
        ax.set_title(label, fontsize=12, loc="left", weight="bold", pad=12, color=INK)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(LIGHT)
    ax.tick_params(axis="both", which="both", labelsize=9, colors=INK, color=LIGHT)
    ax.grid(True, axis="y", color=GRID, lw=0.7)
    ax.set_axisbelow(True)


def period_scale(ax):
    ax.set_xscale("log")
    ax.set_xlim(1, 300)
    ax.set_xticks([1, 3, 10, 30, 100, 300])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.set_xlabel("Trial period (days)")


def save(fig, out, name):
    fig.savefig(out / (name + ".png"), dpi=170, facecolor="white")
    fig.savefig(out / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def survey_plot(out):
    first = table(out, "survey")
    targets = table(out, "targets")
    peaks = first.merge(targets[["source_id", "mass_for_sim_mj", "parallax_mas"]], on="source_id")
    caps = table(out, "constrained_all")
    detail = table(out, "profiles")
    fig = canvas(
        "Astrometric signals in Gaia-resolved systems",
        "Gaia DR4    /    81 distinct sources in 68 systems    /    5,123 observing visits    /    1–300 days",
        9.5,
    )
    grid = fig.add_gridspec(
        2, 2, left=0.082, right=0.963, bottom=0.117, top=0.824, hspace=0.48, wspace=0.34
    )
    ax = fig.add_subplot(grid[0, 0])
    style(ax, "Size of the strongest unrestricted wobble", "A")
    a = peaks.loc[peaks.mass_for_sim_mj.notna()].copy()
    h = a.mass_for_sim_mj.to_numpy()
    limit = reflex(a.day.to_numpy(), np.minimum(13.0, 0.3 * h), h, a.parallax_mas.to_numpy())
    a["ratio"] = a.alpha_mas / limit
    ax.set_yscale("log")
    ax.set_ylim(0.12, 1800)
    ax.axhspan(0.12, 1, color="#e1f2ef")
    ax.axhline(1, c=TEAL, lw=1.1)
    for isbench, c, z in [(False, "#92a3b3", 28), (True, TEAL, 55)]:
        sub = a[(a.tier == "benchmark") == isbench]
        ax.scatter(sub.day, sub.ratio, c=c, s=z, ec="white", lw=0.6, zorder=3)
    for sid, txt, offset in [(DENIS, "DENIS 2200 A", (-69, 7)), (B16, "2M1633 B", (7, 1))]:
        r = a.loc[a.source_id == sid].iloc[0]
        ax.scatter(r.day, r.ratio, c=GOLD, s=42, zorder=5, ec="white", lw=0.6)
        ax.annotate(
            txt,
            (r.day, r.ratio),
            xytext=offset,
            textcoords="offset points",
            color=INK,
            fontsize=8.5,
        )
    ax.text(1.15, 0.24, "Within size limit", fontsize=8.5, color=TEAL)
    ax.text(
        0.97,
        0.91,
        "7 benchmarks in teal",
        ha="right",
        transform=ax.transAxes,
        color=TEAL,
        fontsize=9,
    )
    ax.set_ylabel("Fitted semimajor axis / size limit")
    period_scale(ax)
    ax = fig.add_subplot(grid[0, 1])
    style(ax, "False-alarm rate across seven benchmarks", "B")
    c = caps.loc[caps.source_id.isin(first.loc[first.tier == "benchmark", "source_id"])]
    c = c.sort_values("score", ascending=False)
    ys = np.arange(len(c))[::-1]
    ax.set_xscale("log")
    ax.set_xlim(0.62, 135)
    ax.set_ylim(-0.68, 7.7)
    ax.set_yticks(ys, c.name.str.replace("-", "−", regex=False).tolist())
    ax.set_xticks([1, 2, 5, 10, 20, 50, 100])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.axvline(1, c=GOLD, ls="--", lw=1.4)
    ax.text(1.15, 0.3, "1% threshold", color=GOLD, fontsize=8.6)
    for col, offset, color, label, marker in [
        ("wild_bench", 0.105, TEAL, "Grouped residuals", "o"),
        ("gaussian_bench", -0.105, BLUE, "Gaussian", "D"),
    ]:
        ax.scatter(
            100 * c[col],
            ys + offset,
            c=color,
            label=label,
            marker=marker,
            ec="white",
            lw=0.5,
            s=39,
            zorder=3,
        )
    ax.set_xlabel("Amplitude-limited search, false-alarm rate (%)")
    ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=9, handletextpad=0.3, borderpad=0)
    ax.text(14.5, 6, "4.0%  /  10.8%", va="center", color=INK, fontsize=9)
    for col, sid in enumerate([WIDE, B16]):
        ax = fig.add_subplot(grid[1, col])
        title = ["2M1510 B   ·   wide tertiary", "2M1633−6808 B   ·   conditional mass"][col]
        style(ax, title, ["C", "D"][col])
        data = detail.loc[detail.source_id == sid]
        group = np.floor(150 * np.log10(data.period_d))
        for var, color, lw in [("score", LIGHT, 1.0), ("capped_score", TEAL, 1.45)]:
            p = data.loc[data.groupby(group)[var].idxmax()].sort_values("period_d")
            ax.plot(p.period_d.to_numpy(), p[var].to_numpy(), c=color, lw=lw)
        r = caps.loc[caps.source_id == sid].iloc[0]
        cut = r.wild_99 if col == 0 else r.wild_all_99
        ax.axhline(cut, c=GOLD, lw=1.2, ls="--")
        ax.set_ylim(0, [6.15, 9.7][col])
        ax.set_ylabel("Periodogram score")
        ax.text(
            1.15,
            cut + 0.13,
            f"1% for {7 if col==0 else 75} sources",
            color=GOLD,
            fontsize=8.4,
            va="bottom",
        )
        ax.scatter(r.grid_day, r.score, c=TEAL, s=36, zorder=5, ec="white", lw=0.65)
        ax.annotate(
            f"{r.grid_day:.2f} d",
            (r.grid_day, r.score),
            xytext=(7, 0),
            va="center",
            textcoords="offset points",
            color=TEAL,
            weight="bold",
            fontsize=9,
        )
        period_scale(ax)
    fig.text(
        0.065,
        0.043,
        "Panels C and D show the largest score per display bin. Grey shows the open fit, teal the amplitude-limited fit. Dashed lines use grouped noise.",
        fontsize=9.3,
        color=GREY,
    )
    save(fig, out, "signals")


def recovery_plot(out):
    sim = table(out, "recovery")
    wild = sim.loc[sim.noise == "wild"]
    fig = canvas(
        "What could Gaia recover?",
        "Simulations on the observed schedules    /    512 circular orbits per cell    /    1% false-alarm threshold across the seven benchmarks",
        9.1,
    )
    grid = fig.add_gridspec(
        2,
        2,
        left=0.152,
        right=0.963,
        top=0.815,
        bottom=0.116,
        hspace=0.53,
        wspace=0.26,
        height_ratios=[1.12, 1],
    )
    for j, m in enumerate([5, 10]):
        ax = fig.add_subplot(grid[0, j])
        a = wild[(wild.moon_mj == m) & wild.within_cap]
        tab = a.pivot(index="name", columns="period_d", values="capped_fraction").reindex(LABELS)
        ax.set_title(f"{m} Jupiter masses", loc="left", pad=13, color=INK, weight="bold")
        vals = tab.to_numpy()
        ax.imshow(vals, aspect="auto", vmin=0, vmax=1, cmap=HEAT, interpolation="none")
        for i, k in np.ndindex(vals.shape):
            p = vals[i, k]
            txt = (
                "—"
                if np.isnan(p)
                else "0"
                if p == 0
                else "<1"
                if p < 0.01
                else ">99"
                if 0.99 < p < 1
                else f"{100*p:.0f}"
            )
            ax.text(
                k, i, txt, ha="center", va="center", fontsize=9, color="white" if p > 0.56 else INK
            )
        ax.set_yticks(np.arange(len(tab)), [x.replace("-", "−") for x in LABELS] if j == 0 else [])
        ax.set_xticks(np.arange(len(tab.columns)), [f"{q:.0f}" for q in tab.columns])
        ax.set_xlabel("Injected period (days)")
        ax.set_xticks(np.arange(len(tab.columns) + 1) - 0.5, minor=True)
        ax.set_yticks(np.arange(len(tab) + 1) - 0.5, minor=True)
        ax.grid(which="minor", color="white", lw=1.3)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(which="both", length=0, colors=INK, labelsize=9, pad=5)
    fig.text(
        0.152,
        0.451,
        "Cells show percent recovered with grouped noise. A dash marks a mass above the search limit. Darker cells indicate higher recovery.",
        fontsize=9,
        color=GREY,
    )
    ax = fig.add_subplot(grid[1, 0])
    style(ax, "2M1510 B at 82.27 days")
    for typ, c, label in [("wild", TEAL, "Grouped residuals"), ("gaussian", BLUE, "Gaussian")]:
        sub = sim[
            (sim.name == "2M1510 B")
            & (sim.noise == typ)
            & (sim.period_d == 82.26734)
            & sim.within_cap
        ]
        x = sub.moon_mj.to_numpy()
        ax.fill_between(
            x,
            100 * sub.capped_lo95.to_numpy(),
            100 * sub.capped_hi95.to_numpy(),
            color=c,
            alpha=0.11,
        )
        ax.plot(x, 100 * sub.capped_fraction.to_numpy(), c=c, marker="o", ms=4, label=label)
    ax.axvline(8.93, c=GOLD, lw=1.2, ls="--")
    ax.text(8.71, 94, "8.93", color=GOLD, ha="right", va="center", fontsize=9)
    ax.set_xlim(0, 10.35)
    ax.set_ylim(-3, 103)
    ax.set_xlabel("Injected mass (Jupiter masses)")
    ax.set_ylabel("Correct period recovered (%)")
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    ax = fig.add_subplot(grid[1, 1])
    style(ax, "Grouped residuals at 300 days")
    for name, c in zip(LABELS[:4], [TEAL, BLUE, GOLD, "#855994"]):
        sub = wild[(wild.period_d == 300) & (wild.name == name) & wild.within_cap]
        ax.plot(
            sub.moon_mj.to_numpy(),
            100 * sub.capped_fraction.to_numpy(),
            color=c,
            label=name.replace("-", "−"),
            marker="o",
            ms=3.5,
        )
    ax.set_xlim(0, 13.45)
    ax.set_ylim(-3, 103)
    ax.set_xticks([0, 2, 4, 6, 8, 10, 13])
    ax.set_xlabel("Injected mass (Jupiter masses)")
    ax.legend(frameon=False, loc="upper left", fontsize=8.3, handlelength=1.25)
    fig.text(
        0.065,
        0.038,
        "All panels use the amplitude-limited search. Recovery requires both a significant peak and a correct period. Shading gives 95% Monte Carlo intervals.",
        fontsize=9.3,
        color=GREY,
    )
    save(fig, out, "sensitivity")


def long_plot(out):
    fig = canvas(
        "Longer-period candidates and a published signal",
        "Main sample of 81 sources. The 300–900 day extension requires at least two cycles within each observing window.",
        8.5,
    )
    grid = fig.add_gridspec(
        2, 2, left=0.085, right=0.96, bottom=0.122, top=0.819, hspace=0.54, wspace=0.29
    )
    profiles = table(out, "long_profiles")
    fits = table(out, "long_checks").set_index("source_id")
    for j, (sid, label) in enumerate([(J05, "2MASS J05253876−7426008"), (J19, "L 347−72 B")]):
        ax = fig.add_subplot(grid[0, j])
        style(ax, label, ["A", "B"][j])
        f = fits.loc[sid]
        for name, c, pat in [
            ("quadratic", TEAL, "-"),
            ("fixed companion parallax", BLUE, "--"),
            ("linear", LIGHT, "-"),
        ]:
            p = profiles.loc[(profiles.source_id == sid) & (profiles.variant == name)]
            ax.plot(
                p.period_d.to_numpy(),
                p.score.to_numpy(),
                color=c,
                ls=pat,
                lw=1.7 if name == "quadratic" else 1.3,
                label={
                    "quadratic": "Quadratic sky",
                    "linear": "Linear sky",
                    "fixed companion parallax": "Primary parallax",
                }[name],
            )
        ax.scatter([f.day], [f.score], zorder=3, c=TEAL, ec="white", lw=0.5)
        ax.annotate(
            f"{f.day:.0f} d   ·   {f.alpha_mas:.2f} mas",
            (f.day, f.score),
            xytext=((-104, 5) if not j else (20, 5)),
            textcoords="offset points",
            fontsize=9,
            color=INK,
        )
        ax.set_xlim(300, 900)
        ax.set_ylim(0, 10)
        ax.set_xticks([300, 400, 500, 600, 700, 800, 900])
        ax.set_xlabel("Trial period (days)")
        ax.set_ylabel("Periodogram score")
        if not j:
            ax.legend(loc="upper left", frameon=False, fontsize=8.9)
    ax = fig.add_subplot(grid[1, 0])
    style(ax, "Implied dark mass depends on host mass", "C")
    from search import dark_mass

    host = np.linspace(13, 80, 81)
    for sid, c, name in [(J05, TEAL, "2M0525"), (J19, BLUE, "L 347−72 B")]:
        fit = fits.loc[sid]
        y = [dark_mass(fit.day, fit.alpha_mas, x, fit.host_plx) for x in host]
        ax.plot(host, y, color=c, label=name, lw=2)
    ax.set_ylim(0, 54)
    ax.set_xlim(13, 80)
    ax.axhline(13, c=GOLD, ls="--", lw=1)
    ax.text(77, 8.3, "13 Jupiter masses", fontsize=9, color=GOLD, ha="right")
    ax.set_ylabel("Dark companion (Jupiter masses)")
    ax.set_xlabel("Assumed host mass (Jupiter masses)")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax = fig.add_subplot(grid[1, 1])
    style(ax, "G 196−3 B at the published period", "D")
    band = table(out, "g196_band")
    data = band[(band["axes"] == 2) & (band.variant == "baseline")]
    x = data.period_d.to_numpy()
    ax.plot(x, data.east_mas.to_numpy(), c=TEAL, lw=2, label="Eastward semiamplitude")
    ax.plot(x, data.alpha_mas.to_numpy(), c=BLUE, lw=2, label="Projected semimajor axis")
    ax.set_ylim(0, 1.25)
    ax.set_xlim(x[0], x[-1])
    ax.axvline(228.46, c=GOLD, ls="--", lw=1.2)
    ax.text(228.9, 0.1, "228.46 d", color=GOLD, fontsize=9)
    ax.set_ylabel("Gaia optical amplitude (mas)")
    ax.set_xlabel("Trial period (days)")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    fig.text(
        0.065,
        0.038,
        "A–C use circular fits. The masses are illustrative and assume no light from the secondary. D tests the infrared period with Gaia optical observations.",
        fontsize=9.3,
        color=GREY,
    )
    save(fig, out, "long_periods")


def candidate_plot(out):
    """Compare held-out measurements and the effect of changing reductions."""
    from family import MODELS

    paired = table(out, "paired_models").set_index("variant").loc[list(MODELS)]
    stars = table(out, "paired_search")
    star = stars[stars.source_id == WIDE].set_index("variant").loc[list(MODELS)]
    folds = table(out, "paired_folds")
    keck = table(out, "rv_predictions")
    velocities = table(out, "rv_predictive")
    fig = canvas(
        "2M1510 B    /    Testing the 82-day signal",
        "The wide brown dwarf has its own Gaia source. The three independent Keck velocities also refer to this component.",
        height=9.1,
    )
    layout = fig.add_gridspec(
        2, 2, left=0.087, bottom=0.115, right=0.97, top=0.81, wspace=0.28, hspace=0.59
    )
    ax = fig.add_subplot(layout[0, 0])
    labels = ["Original", "Instrument", "Field", "Both"]
    x = np.arange(4)
    style(ax, "How often does noise produce a stronger peak?", "A")
    ax.axhline(1, color=GREY, lw=1, ls="--")
    ax.text(3.43, 1.09, "1%", color=GREY, fontsize=9, ha="right", va="bottom")
    for col, sign, c, marker, label in [
        ("wild_bench", -0.10, TEAL, "o", "Grouped residuals"),
        ("gaussian_bench", 0.10, GOLD, "D", "Gaussian noise"),
    ]:
        f = star[col].to_numpy() * 100
        ax.scatter(
            x + sign,
            f,
            color=c,
            marker=marker,
            s=53,
            edgecolor="white",
            lw=0.7,
            label=label,
            zorder=3,
        )
    low = min(0.05, min(star.wild_bench.min(), star.gaussian_bench.min()) * 55)
    ax.set_yscale("log")
    ax.set_ylim(low, 45.0)
    ax.set_yticks([0.1, 1, 10])
    ax.set_yticklabels(["0.1", "1", "10"])
    ax.set_ylabel("Seven-source false alarm (%)")
    ax.set_xticks(x, labels)
    ax.set_xlim(-0.55, 3.57)
    ax.legend(frameon=False, ncol=2, loc="upper right", fontsize=9, handletextpad=0.25)
    ax = fig.add_subplot(layout[0, 1])
    style(ax, "Which period wins after removing a time block?", "B")
    ax.set_xlim(-0.5, 4.5)
    ax.set_ylim(3.5, -0.5)
    ax.grid(False)
    ax.set_xticks(np.arange(5), [f"Fold {i}" for i in range(1, 6)])
    ax.set_yticks(x, labels)
    for k, m in enumerate(MODELS):
        for r in folds[folds.variant == m].itertuples():
            j = r.fold - 1
            ax.add_patch(
                plt.Rectangle(
                    (j - 0.49, k - 0.48),
                    0.98,
                    0.96,
                    color=TEAL if r.close else "#eef2f4",
                    ec="none",
                )
            )
            ax.text(
                j,
                k,
                f"{r.selected_day:.1f}",
                ha="center",
                va="center",
                color="white" if r.close else INK,
                fontsize=10.2,
                weight="bold" if r.close else "normal",
            )
    ax.set_xlabel("Days   ·   green marks a match to the 82-day frequency")
    ax = fig.add_subplot(layout[1, 0])
    style(ax, "Do the Keck velocities match the Gaia fit?", "C")
    source = keck[keck.variant == "nominal"]
    rows = source[source.sign == 1]
    xx = np.arange(len(rows))
    ax.axhline(rows.mean_kms.iloc[0], color=GREY, lw=1, ls="--", zorder=0)
    ax.errorbar(
        xx,
        rows.rv_kms.to_numpy(),
        yerr=rows.sigma_kms.to_numpy(),
        color=INK,
        fmt="o",
        capsize=4,
        ms=6,
        label="Keck",
        zorder=4,
    )
    for sign, c, dx, mark, s in [(1, TEAL, -0.12, "^", "Gaia +"), (-1, GOLD, 0.12, "v", "Gaia −")]:
        sel = source[source.sign == sign]
        ax.scatter(
            xx + dx, sel.fitted_rv_kms.to_numpy(), color=c, marker=mark, s=62, zorder=3, label=s
        )
    ax.set_ylabel("Radial velocity (km/s)")
    ax.set_xlim(-0.48, 2.48)
    ax.set_ylim(-15.18, -8.05)
    ax.set_xticks(xx, [f"{t:.2f}" for t in rows.hjd_minus_2400000])
    ax.legend(ncol=3, loc="upper left", fontsize=9, frameon=False, handletextpad=0.3)
    ax.set_xlabel("HJD − 2,400,000   ·   separate fitted offsets for the two nodes")
    ax = fig.add_subplot(layout[1, 1])
    style(ax, "Does allowing for orbit uncertainty help?", "D")
    clean = velocities[(velocities.time_offset_d == 0) & (velocities.jitter_kms == 0)]
    ax.axhline(1, ls="--", color=GREY, lw=1)
    ax.text(3.42, 1.04, "Equal predictive likelihood", color=GREY, ha="right", fontsize=8.7)
    for prior, c, shift, tag in [
        ("uniform", TEAL, -0.17, "Uniform mass"),
        ("log uniform", BLUE, 0.17, "Uniform log mass"),
    ]:
        f = (
            clean[clean.prior == prior]
            .set_index("variant")
            .loc[list(MODELS), "predictive_ratio"]
            .to_numpy()
        )
        ax.bar(x + shift, f, 0.3, color=c, label=tag)
        for j, v in enumerate(f):
            ax.text(j + shift, v + 0.032, f"{v:.2f}", ha="center", fontsize=8.5, color=c)
    ax.set_ylim(0, 1.17)
    ax.set_xlim(-0.55, 3.55)
    ax.set_xticks(x, labels)
    ax.set_ylabel("Orbit / constant velocity")
    ax.set_xlabel("Values below one favor a constant velocity")
    ax.legend(ncol=2, frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(0.5, 0.85))
    w = 100 * paired.loc["field+instrument", "wild_minp"]
    g = 100 * paired.loc["field+instrument", "gaussian_minp"]
    fig.text(
        0.065,
        0.04,
        f"Field + instrument, adjusted for four reductions, gives {w:.3f}% (grouped) and {g:.3f}% (Gaussian).  Keck data from Triaud et al. (2020), Suppl. Table 3.",
        fontsize=9.3,
        color=GREY,
    )
    save(fig, out, "wide_component")


def time_and_noise(out):
    from matplotlib.lines import Line2D

    from epochs import YEAR

    visits = table(out, "fitted_visits")
    weights = table(out, "correlation")
    fig = canvas(
        "How shared errors affect the two short-period leads",
        "The left panels show Gaia along-scan residuals. The right panels compare a circular orbit anywhere in 1–300 days with no orbit.",
        9.1,
    )
    grid = fig.add_gridspec(
        2,
        2,
        left=0.083,
        right=0.956,
        top=0.782,
        bottom=0.165,
        width_ratios=[1.56, 1],
        wspace=0.42,
        hspace=0.58,
    )
    for i, sid in enumerate([WIDE, B16]):
        raw = visits[(visits.source_id == sid) & (visits.variant == "nominal")]
        name = raw.name.iloc[0]
        ax = fig.add_subplot(grid[i, 0])
        style(
            ax, f"{name}   /   {raw.period_d.iloc[0]:.2f} d   /   {len(raw)} visits", ("A", "C")[i]
        )
        t = 2010.0 + raw.tcb_days_j2010.to_numpy() / YEAR
        obs = raw.null_residual_mas.to_numpy()
        ref = raw.projected_orbit_mas.to_numpy()
        ax.axhline(0, color=LIGHT, lw=1, zorder=1)
        ax.errorbar(
            t, obs, yerr=raw.sigma_mas.to_numpy(), fmt="none", ecolor=LIGHT, lw=0.8, zorder=1
        )
        ax.plot(t, obs, "o", color=INK, ms=3.7, mec="white", mew=0.45, zorder=3)
        ax.plot(t, ref, marker="_", ms=7, mew=1.9, ls="none", color=GOLD, zorder=4)
        ax.set_ylabel("Offset along scan (mas)")
        ax.set_xlim(2014.4, 2020.22)
        ax.set_xticks(np.arange(2015, 2021))
        ax.set_xlabel("Observation year (TCB)")
        ax = fig.add_subplot(grid[i, 1])
        style(ax, ("Gaia + Keck velocities", "Gaia only")[i], ("B", "D")[i])
        ax.set_xscale("log")
        ax.set_xlim(0.12, 600.0)
        ax.set_xticks(
            [0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 300.0],
            ["0.2", "0.5", "1", "2", "5", "10", "30", "100", "300"],
        )
        ax.minorticks_off()
        ax.set_yticks(np.arange(4), ["Fixed · flat", "Fixed · log", "Free · flat", "Free · log"])
        ax.set_ylim(3.5, -0.5)
        ax.axvline(1, color=INK, lw=1.1, zorder=1)
        ax.set_xlabel("Marginal likelihood ratio   /   orbit to no orbit")
        for j, (scale, prior) in enumerate(
            [
                ("fixed", "uniform"),
                ("fixed", "log uniform"),
                ("integrated", "uniform"),
                ("integrated", "log uniform"),
            ]
        ):
            a = weights[
                (weights.source_id == sid)
                & (weights.noise_scale == scale)
                & (weights.mass_prior == prior)
            ]
            for v, offset, col in [("nominal", -0.14, TEAL), ("field+instrument", 0.14, BLUE)]:
                m = a[a.variant == v]
                b = m[m.rho == 0].iloc[0]
                c = m[m.average].iloc[0]
                y = j + offset
                ax.plot([b.ratio, c.ratio], [y, y], lw=1.15, color=col, alpha=0.7, zorder=2)
                for r, fill in ((b, False), (c, True)):
                    ax.errorbar(
                        r.ratio,
                        y,
                        xerr=r.ratio_se,
                        marker="o",
                        markersize=5.4,
                        lw=1.0,
                        color=col,
                        mec=col,
                        mfc=col if fill else "white",
                        zorder=3 + fill,
                    )
    handles = [
        Line2D([], [], lw=0, marker="o", ms=5, color=INK, label="Measured residual"),
        Line2D([], [], lw=0, marker="_", ms=10, mew=2, color=GOLD, label="Projected orbit"),
        Line2D([], [], lw=2, color=TEAL, label="Nominal"),
        Line2D([], [], lw=2, color=BLUE, label="Field + instrument"),
        Line2D([], [], lw=0, marker="o", ms=5, mfc="white", mec=INK, label="Independent"),
        Line2D([], [], lw=0, marker="o", ms=5, color=INK, label="Allow correlation"),
    ]
    fig.legend(
        handles=handles,
        loc="center",
        bbox_to_anchor=(0.5, 0.859),
        ncol=6,
        frameon=False,
        handlelength=1.6,
        columnspacing=1.8,
        fontsize=9.5,
    )
    fig.text(
        0.065,
        0.076,
        "Offsets are residuals after fitting motion and parallax. The projected orbit accounts for the changing scan direction and refitting of that baseline.",
        fontsize=9.35,
        color=GREY,
    )
    fig.text(
        0.065,
        0.047,
        "Fixed or free refers to the visit noise scale. Flat or log describes the mass prior. Ratios above 1 favour an orbit for the selected source. Bars show numerical error.",
        fontsize=9.35,
        color=GREY,
    )
    save(fig, out, "visit_correlations")


def j1726_plot(out):
    from j1726 import J17
    from search import dark_mass

    d = table(out, "j1726_visits")
    fit = table(out, "j1726_residual").iloc[0]
    profiles = table(out, "j1726_profiles")
    deletion = table(out, "j1726_delete")
    mass = table(out, "long_physics")
    mass = mass[(mass.source_id == J17) & (~mass.bound)]
    fig = canvas(
        "A large, slow displacement in 2MASS J17264054−2237529",
        "Gaia DR4 4111704752338441856    /    46 single-peak transits in 25 groups    /    substellar status uncertain",
        8.8,
    )
    grid = fig.add_gridspec(
        2, 2, left=0.08, right=0.96, top=0.823, bottom=0.155, wspace=0.26, hspace=0.56
    )
    ax = fig.add_subplot(grid[0, 0])
    style(ax, "Projected displacement at the 957-day fit", "A")
    ax.axhline(0, color=LIGHT, lw=1)
    influential = d.groupby("group").gain.sum().nlargest(2).index
    special = d.group.isin(influential)
    for use, c, tag in [(~special, INK, "Gaia visit"), (special, GOLD, "Two groups")]:
        frame = d.loc[use]
        ax.errorbar(
            frame.year.to_numpy(),
            frame.null_mas.to_numpy(),
            yerr=frame.sigma.to_numpy(),
            linestyle="none",
            marker="o",
            ms=4.4,
            color=c,
            elinewidth=0.9,
            label=tag,
            alpha=0.86,
        )
    ax.plot(
        d.year.to_numpy(),
        d.orbit_mas.to_numpy(),
        ls="none",
        marker="_",
        ms=9,
        mew=2,
        color=TEAL,
        label="Orbit projection",
    )
    ax.set_ylim(-7.5, 11.5)
    ax.set_xticks(np.arange(2015, 2021))
    ax.set_xlim(2014.95, 2020.1)
    ax.set_ylabel("Along-scan residual (mas)")
    ax.set_xlabel("Observing year")
    ax.legend(
        ncol=3, loc="upper left", frameon=False, fontsize=8.3, columnspacing=1.0, handletextpad=0.3
    )

    ax = fig.add_subplot(grid[0, 1])
    style(ax, "The fitted period depends on the drift", "B")
    for tag, col, ls, name in [
        ("quadratic", TEAL, "-", "Quadratic"),
        ("linear", BLUE, "-", "Linear"),
        ("difference", GOLD, "--", "Differential"),
    ]:
        frame = profiles[profiles.variant == tag]
        ax.plot(frame.day.to_numpy(), frame.score.to_numpy(), color=col, lw=1.9, ls=ls, label=name)
        r = frame.loc[frame.score.idxmax()]
        ax.plot(r.day, r.score, "o", ms=5, color=col)
    ax.axvline(np.ptp(d.day.to_numpy()) / 2, color=GREY, lw=1, ls=":")
    ax.text(825, 14.4, "2 cycles", ha="right", va="top", fontsize=8.6, color=GREY)
    ax.set_xlim(300, 1700)
    ax.set_ylim(0, 15.1)
    ax.set_xticks([300, 500, 700, 900, 1100, 1300, 1500, 1700])
    ax.set_ylabel("Circular search score")
    ax.set_xlabel("Trial period (days)")
    ax.legend(frameon=False, fontsize=8.8, loc="upper left", handlelength=1.8)

    ax = fig.add_subplot(grid[1, 0])
    style(ax, "Assessing leverage by leaving out visits", "C")
    ax.scatter(fit.day, fit.alpha_mas, marker="*", s=115, c=INK, label="All 46", zorder=5)
    for tag, sel, color, mark in [
        (
            "One group",
            deletion.variant.eq("group") & (~deletion.deleted.str.contains(r"\+")),
            TEAL,
            "o",
        ),
        ("One year", deletion.variant.eq("year"), BLUE, "s"),
        ("Both leading groups", deletion.deleted.str.contains(r"\+"), GOLD, "D"),
    ]:
        r = deletion[sel]
        ax.scatter(
            r.day.to_numpy(),
            r.alpha_mas.to_numpy(),
            s=24,
            alpha=0.85,
            marker=mark,
            c=color,
            label=tag,
        )
    ax.set_xlim(705, 1110)
    ax.set_ylim(3.15, 7.35)
    ax.set_ylabel("Refitted semimajor axis (mas)")
    ax.set_xlabel("Best circular period after deletion (days)")
    ax.legend(loc="upper left", frameon=False, fontsize=8.5, handletextpad=0.4)
    ax = fig.add_subplot(grid[1, 1])
    style(ax, "Dark companion mass at the primary distance", "D")
    m = np.linspace(13.0, 75.0, 121)
    for name, kepl, col, lab in [
        ("quadratic", False, TEAL, "Quadratic, circular"),
        ("linear", True, BLUE, "Linear, eccentric"),
    ]:
        r = mass[(mass.variant == name) & (mass.kepler == kepl)].iloc[0]
        y = np.array([dark_mass(r.day, r.axis_mas, value, r.assumed_plx) for value in m])
        ax.plot(m, y, lw=2, color=col, label=lab + "  ·  " + str(round(r.day)) + " d")
    limit = np.minimum(13.0, 0.3 * m)
    ax.fill_between(m, 0.0, limit, color="#f9eadc")
    ax.plot(m, limit, lw=1.3, color=GOLD, ls="--")
    ax.text(72, 7.2, "Satellite screening range", ha="right", color=GOLD, fontsize=9)
    ax.set_xlim(13, 75)
    ax.set_ylim(0, 36)
    ax.set_ylabel("Inferred mass (Jupiter masses)")
    ax.set_xlabel("Assumed host mass (Jupiter masses)")
    ax.legend(loc="upper left", frameon=False, fontsize=8.6)
    portion = d.loc[special, "gain"].sum() / fit.gain
    fig.text(
        0.065,
        0.073,
        f"Three visits account for {portion:.0%} of the nominal fit improvement. The differential fit uses the brighter pair as a reference and models its 100.56-day orbit.",
        color=GREY,
        fontsize=9.5,
    )
    fig.text(
        0.065,
        0.044,
        "Panel D assumes a parallax of 22.83 mas. The secondary contributes no light in this calculation. Neither the host mass nor a unique orbit is established.",
        color=GREY,
        fontsize=9.5,
    )
    save(fig, out, "j1726")


def overview(out):
    """Every point is a measured unrestricted maximum with an adopted scale."""
    data = table(out, "combined").dropna(subset=["host_mj"]).copy().set_index("source_id")
    data["max_axis"] = reflex(
        data.open_day.to_numpy(), 13.0, 13.0 / 0.3, data.parallax_mas.to_numpy()
    )
    data["relative"] = data.open_alpha_mas / data.max_axis
    p = table(out, "combined_recovery")
    selected = ["2M1633-6808 B", "J2045-6332", "G 210-26 B", "2M1559+4403 B"] + LABELS
    rows = p[(p.period_d == 300) & (p.noise == "wild") & p.moon_mj.isin([1.0, 3.0, 5.0, 10.0])]
    values = rows.pivot(index="name", columns="moon_mj", values="capped_fraction").loc[selected]
    n = len(data)
    n_above = int((data.relative > 1.0).sum())
    fig = canvas(
        "Gaia could detect only the largest satellite wobbles",
        f"{n_above} of {n} strongest unrestricted peaks are too large for the adopted mass limits. Smaller peaks were tested in a separate search.",
        7.8,
    )
    ax = fig.add_axes([0.086, 0.205, 0.411, 0.58])
    style(ax, "Strongest observed peak per source", "A")
    period_scale(ax)
    ax.set_yscale("log")
    ax.set_ylim(0.1, 1000)
    ax.set_yticks([0.1, 1.0, 10.0, 100.0, 1000.0], ["0.1×", "1×", "10×", "100×", "1,000×"])
    ax.set_ylabel("Measured axis / largest allowed axis")
    ax.axhspan(0.1, 1.0, color="#e0f1ed")
    ax.axhline(1, color=TEAL, ls="--", lw=1.2)
    ax.scatter(
        data.open_day.to_numpy(),
        data.relative.to_numpy(),
        s=26,
        color="#99abb9",
        ec="white",
        linewidth=0.5,
        alpha=0.92,
        zorder=3,
    )
    for sid, label, pt in [
        (WIDE, "2M1510 B", (2.3, 10.5)),
        (B16, "2M1633 B", (4.3, 0.20)),
        (DENIS, "DENIS 2200 A", (28, 3.5)),
        ("4111704752338441856", "J1726", (8.0, 98.0)),
        ("149629479408410240", "FU Tau B", (2.4, 430.0)),
    ]:
        x = data.loc[sid, "open_day"]
        y = data.loc[sid, "relative"]
        c = TEAL if y <= 1 else GOLD
        ax.scatter(x, y, s=57, color=c, ec="white", linewidth=0.8, zorder=5)
        ax.annotate(
            label,
            (x, y),
            xytext=pt,
            color=c,
            fontsize=9,
            weight="bold",
            ha="left",
            va="center",
            arrowprops=dict(arrowstyle="-", color=c, lw=0.9, shrinkA=2, shrinkB=4),
            bbox=dict(facecolor="white" if y > 1 else "#e0f1ed", alpha=0.88, pad=1, ec="none"),
            zorder=4,
        )
    ax.text(1.2, 0.57, "Allowed amplitude", color=TEAL, weight="bold", fontsize=9)
    heat = fig.add_axes([0.666, 0.205, 0.275, 0.58])
    style(heat, "Blind recovery at 300 days", "B")
    heat.grid(False)
    heat.spines[["bottom", "left"]].set_visible(False)
    heat.imshow(values.to_numpy(), vmin=0, vmax=1, aspect="auto", cmap=HEAT)
    heat.set_yticks(range(len(selected)), [s.replace("-", "−") for s in selected])
    heat.set_xticks(range(4), ["1", "3", "5", "10"])
    heat.set_xlabel("Injected mass (Jupiter masses)")
    heat.tick_params(length=0, pad=6)
    heat.axhline(3.5, lw=2.5, color="white")
    for i, v in enumerate(values.to_numpy()):
        for j, u in enumerate(v):
            label = (
                "—"
                if not np.isfinite(u)
                else ("<1%" if 0 < u < 0.01 else (">99%" if 0.99 < u < 1.0 else f"{100*u:.0f}%"))
            )
            heat.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                color="white" if u > 0.51 else INK,
                fontsize=9,
            )
    fig.text(
        0.065,
        0.079,
        "A   The ceiling maximises circular reflex motion for any host mass, with a dark satellite ≤13 Jupiter masses and mass ratio ≤0.30.",
        fontsize=9.5,
        color=GREY,
    )
    fig.text(
        0.065,
        0.048,
        "B   Grouped noise, 256 injections per cell and a 1% threshold across all 93 targets. A dash marks a mass outside that host’s ceiling.",
        fontsize=9.5,
        color=GREY,
    )
    save(fig, out, "overview")


def j1726_field(out):
    """Orientation on the sky and conditional contamination tests."""
    from neighbour_flux import EAST, PRIMARY, SOUTH

    a = table(out, "j1726_alignment")
    all_sky = a[a.variant == "quadratic"]
    sky = all_sky[all_sky.direction == "neighbour"].set_index("reference_id")
    y_minus_z = all_sky[all_sky.direction == "PS1 y minus z"].iloc[0]
    shifts = table(out, "j1726_field_checks")
    checks = shifts[shifts.reference_id == SOUTH].set_index("variant")
    fig = canvas(
        "A background star lies along the apparent wobble",
        "2MASS J17264054−2237529     /     Directions on the sky and checks at the 956.94-day period     /     Gaia DR4 and Pan-STARRS1",
        height=7.0,
    )
    ax = fig.add_axes([0.075, 0.19, 0.375, 0.61])
    style(ax, "Three closest Gaia sources at J2017.5", "A")
    ax.set_aspect("equal")
    ax.set_xlim(6.1, -1.7)
    ax.set_ylim(-5.3, 2.5)
    ax.set_xlabel("East offset (arcsec)")
    ax.set_ylabel("North offset (arcsec)")
    ax.grid(axis="x", color=GRID, lw=0.7)

    def ray(angle, lo, hi, color, kind):
        r = np.array([lo, hi])
        theta = np.deg2rad(angle)
        ax.plot(r * np.sin(theta), r * np.cos(theta), kind, color=color, lw=1.8, zorder=2)

    ray(y_minus_z.free_pa_deg, -2.0, 4.9, TEAL, "-")
    ray(y_minus_z.pa_deg, 0.0, 5.6, BLUE, "--")
    ax.scatter([0.0], [0.0], s=95, color=TEAL, edgecolors="white", zorder=4)
    ax.text(-0.14, -0.55, "J1726", weight="bold", color=TEAL, fontsize=10)
    for sid, label, ms, c in [
        (PRIMARY, "Bright pair   G 12.5", 140, BLUE),
        (EAST, "G 20.4", 36, GREY),
        (SOUTH, "Background star   G 17.5", 95, GOLD),
    ]:
        r = sky.loc[sid]
        a = np.deg2rad(r.pa_deg)
        dx = r.sep_arcsec * np.sin(a)
        dy = r.sep_arcsec * np.cos(a)
        ax.scatter([dx], [dy], s=ms, color=c, edgecolors="white", zorder=4)
        if sid == PRIMARY:
            ax.text(5.8, 2.0, label, weight="bold", color=c, fontsize=9)
        elif sid == EAST:
            ax.text(dx + 0.5, dy - 0.51, label, color=c, fontsize=9)
        else:
            ax.text(dx + 0.38, dy - 0.08, label, ha="right", weight="bold", color=c, fontsize=9)
            ax.text(
                dx + 0.38,
                dy - 0.53,
                f"{r.sep_arcsec:.2f}″ away   ·   PA {r.pa_deg:.1f}°",
                ha="right",
                color=GREY,
                fontsize=9,
            )
    ax.text(5.85, 0.62, "PS1 y − z direction", fontsize=9, color=BLUE)
    ax.annotate(
        f"Gaia major axis   {y_minus_z.free_pa_deg:.1f}°",
        xy=(0.268, -2.03),
        xytext=(5.8, -2.65),
        arrowprops=dict(arrowstyle="-", color=TEAL),
        fontsize=9,
        color=TEAL,
    )
    ax = fig.add_axes([0.66, 0.24, 0.28, 0.56])
    style(ax, "Fit at the same period", "B")
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color=GRID, lw=0.7)
    rows = [("J1726, all visits", 46, y_minus_z.major_mas, TEAL)]
    for label, key in [
        ("J1726, matched", "target with matched visits"),
        ("J1726 minus star", "difference"),
        ("G flux term", "g trim flux along separation"),
        ("RP flux term", "rp trim flux along separation"),
        ("Across-scan cut", "exclude AC < 2.10 arcsec"),
        ("Star alone", "neighbour alone"),
    ]:
        r = checks.loc[key]
        rows.append((label, int(r.n), r.axis_at_trial, GOLD if label == "Star alone" else TEAL))
    for i, (label, n, axis, c) in enumerate(rows):
        ax.plot([0.0, axis], [i, i], color=c, lw=2.4, alpha=0.65)
        ax.scatter(axis, i, s=50, edgecolors="white", zorder=3, color=c)
        ax.text(axis + 0.17, i, f"{axis:.2f}", va="center", fontsize=9.5, weight="bold", color=c)
    ax.set_xlim(0, 6.1)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks(range(len(rows)), [f"{r[0]}   ({r[1]})" for r in rows])
    ax.set_xlabel("Fitted semimajor axis (mas)")
    fig.text(
        0.065,
        0.08,
        "Lines indicate direction only. PA is east of north. The dashed line uses the y − z shift in two exposures taken 29 minutes apart.",
        color=GREY,
        fontsize=9.6,
    )
    fig.text(
        0.065,
        0.045,
        "Numbers in parentheses count visits. Flux terms use the background star. The across-scan cut keeps projected offsets ≥ 2.10″. These are diagnostic fits.",
        color=GREY,
        fontsize=9.6,
    )
    save(fig, out, "j1726_field")


def render(out):
    matplotlib.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.labelsize": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.unicode_minus": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    overview(out)
    survey_plot(out)
    recovery_plot(out)
    long_plot(out)
    candidate_plot(out)
    time_and_noise(out)
    j1726_plot(out)
    j1726_field(out)
