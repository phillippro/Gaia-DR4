"""Figures for the manuscript. Run after the tabular analyses."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.ticker import MaxNLocator
from observations import ROOT, CACHE, OUT, b, read, velocities
from profiles import fit
from reduce import offsets, Q

FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
INK, SLATE, LIGHT, FAINT, TEAL, BLUE, ORANGE, RED = (
    "#112F42",
    "#4B6575",
    "#D4E1E6",
    "#EFF4F6",
    "#087766",
    "#255691",
    "#B85C1F",
    "#A63D34",
)
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#A7BDC6",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "xtick.color": SLATE,
        "ytick.color": SLATE,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "legend.fontsize": 8.2,
        "legend.frameon": False,
        "axes.labelsize": 9,
        "axes.axisbelow": True,
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)


def export(fig, name):
    fig.savefig(FIG / (name + ".png"), dpi=280, facecolor="white")
    plt.close(fig)
    print(name, flush=True)


def title(ax, t):
    ax.set_title(t, loc="left", pad=10)


def spectroscopy_plot():
    from lineage import match_releases

    s, a, b04, j, _ = match_releases()
    x = b04[j, 1] / 1000.0
    x -= x.mean()
    dv = s[:, 1] - a[j, 1]
    fig, (ax, az) = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw=dict(width_ratios=(1.18, 1)))
    fig.subplots_adjust(left=0.087, right=0.97, bottom=0.218, top=0.838, wspace=0.41)
    title(ax, "a   Two reductions of one exposure")
    t = a[j[1:], 0] - 2452200
    v1 = a[j[1:], 1] - 42500
    v2 = s[1:, 1] - 42500
    ax.vlines(t, v1, v2, color=LIGHT, lw=0.9, zorder=1)
    ax.scatter(t, v1, c=TEAL, s=11, label="A from TODCOR", lw=0, zorder=3)
    ax.scatter(t, v2, c=ORANGE, s=11, label="Blended", marker="^", lw=0, zorder=4)
    ax.set(
        xlabel="JD − 2,452,200", ylabel="RV − 42,500 m/s  (m/s)", ylim=(-63, 133), xlim=(15, 130)
    )
    ax.set_xticks([20, 40, 60, 80, 100, 120])
    ax.legend(
        loc="upper left",
        ncol=2,
        handletextpad=0.22,
        columnspacing=0.6,
        borderpad=0.05,
        fontsize=8.0,
    )
    title(az, "b   Dependence on B")
    m, q = np.polyfit(x, dv, 1)
    w = np.linspace(min(x), max(x), 60)
    az.axhline(0, color=LIGHT, lw=0.8)
    az.plot(w, q + m * w, c=ORANGE, lw=1.4, zorder=1)
    az.scatter(x, dv, s=12, c=INK, alpha=0.76, lw=0, zorder=2)
    az.set(
        xlabel="B velocity − mean  (km/s)",
        ylabel="Blended − A  (m/s)",
        ylim=(-103, 40),
        xlim=(-8.2, 8.2),
        xticks=[-6, -3, 0, 3, 6],
    )
    az.text(-7.55, 20, f"r = {np.corrcoef(x,dv)[0,1]:.3f}", fontsize=8.5)
    for panel in (ax, az):
        panel.grid(axis="y", color=FAINT)
    export(fig, "lineage")


def rv_figure():
    t, y, _, _, _ = velocities()
    t0 = 2452000.0
    gamma = 42500.0
    grid = np.linspace(t.min() - 16, t.max() + 16, 2000)
    profiles = read("rv_profiles.tsv")
    rows = read("drift_prior.tsv")
    fig, (ax, az) = plt.subplots(
        1, 2, figsize=(7.4, 2.95), gridspec_kw=dict(width_ratios=(1.45, 1))
    )
    fig.subplots_adjust(left=0.095, right=0.97, bottom=0.213, top=0.843, wspace=0.41)
    title(ax, "a   CORALIE velocities of A")
    ax.grid(axis="y", color=FAINT)
    gap = int(np.argmin(np.abs(np.diff(t) - 242.23)))
    ax.axvspan(t[gap] - t0, t[gap + 1] - t0, color="#E8F0F2", zorder=0)
    ax.scatter(t - t0, y - gamma, s=8, c=INK, linewidths=0, alpha=0.6, zorder=4)
    for p, col, ls in [(821, TEAL, "-"), (963, ORANGE, "--")]:
        r = next(
            x
            for x in profiles
            if x["model"] == "trend" and float(x["emax"]) == 0.95 and int(x["P_d"]) == p
        )
        val = lambda k: float(r[k])
        z = b.ellipse(
            b.TAU * (grid - val("T_peri_JD")) / p, val("e"), np.radians(val("omega_deg"))
        )[2]
        rv = val("K_mps") * z + val("gamma_mps") + val("slope_mps_yr") * (grid - b.REF_A) / b.YEAR
        ax.plot(grid - t0, rv - gamma, color=col, ls=ls, label=f"{p} d", lw=1.75)
    ax.set(
        xlabel="JD − 2,452,000",
        ylabel="RV − 42,500 m/s  (m/s)",
        xlim=(-125, 1045),
        ylim=(-115, 158),
    )
    ax.text(500, 138, "242 d gap", ha="center", size=8, color=SLATE)
    ax.set_xticks([0, 250, 500, 750, 1000])
    ax.legend(loc="upper left", handlelength=1.75, borderpad=0.1)
    title(az, "b   Drift prior sensitivity")
    a = np.array(
        [
            [float(d[k]) for k in ("sd_mpsyr", "lnZ_963_minus_821")]
            for d in rows
            if d["period"] == "963" and int(d["seed"]) == 31 and float(d["sd_mpsyr"]) <= 30
        ]
    )
    az.axhline(0, color=SLATE, lw=0.8)
    az.grid(axis="y", color=FAINT)
    az.plot(*a.T, lw=1.6, marker="o", ms=3.7, color=BLUE)
    az.set(
        xlabel="Drift prior SD  (m/s per yr)",
        ylabel="ln Z(963 d) − ln Z(821 d)",
        xlim=(-0.7, 31.0),
        ylim=(-1, 18),
    )
    az.set_yticks([0, 4, 8, 12, 16])
    az.text(7.8, 14.6, "Zero drift  +16.61", size=8.4, color=INK)
    az.text(8.0, 5.8, "Free drift  −0.16", size=8.4, color=INK)
    az.text(8.0, 3.9, "10 m/s per yr  +0.37", size=8.1, color=SLATE)
    export(fig, "velocity")


def windows():
    d = dict(np.load(CACHE / "windows.npz"))
    mask = d["af"] > 1
    dx, dy = offsets(d, mask, 12, "catalogue")
    # A geometry-based example. No residuals or orbit statistics enter its choice.
    idx = np.argmin(abs(np.abs(dx * d["w"][mask]) - np.percentile(abs(dx * d["w"][mask]), 85)))
    i = np.flatnonzero(mask)[idx]
    z = d["Z"][i : i + 1]
    ps = np.load(CACHE / "templates.npz")["train12"]
    P, M = zip(
        *(fit(z, d["cx"][i : i + 1], dx[idx : idx + 1], dy[idx : idx + 1], ps, q) for q in (0.0, Q))
    )
    xx, yy = P[1][0, :2]
    b.save_json(
        OUT / "example_window.json",
        dict(
            transit_id=str(d["tid"][i]),
            AF=int(d["af"][i]),
            separation_al_mas=dx[idx] * d["w"][i],
            separation_ac_mas=dy[idx] * 176.8,
            loss_single=float(((z - M[0]) ** 2).sum()),
            loss_double=float(((z - M[1]) ** 2).sum()),
        ),
    )
    fig = plt.figure(figsize=(7.4, 2.56))
    axes = [fig.add_axes([0.055 + 0.322 * j, 0.305, 0.274, 0.492]) for j in range(3)]
    colors = LinearSegmentedColormap.from_list("div", [BLUE, "#FCFBF7", ORANGE])
    allmaps = [100 * z[0], 100 * (z - M[0])[0], 100 * (z - M[1])[0]]
    maxlimit = max(abs(a).max() for a in allmaps[1:])
    lim = np.ceil(maxlimit * 10) / 10
    for j, ax in enumerate(axes):
        title(ax, ("a   Observed flux", "b   One-star residual", "c   Two-star residual")[j])
        opts = (
            {"cmap": "magma", "norm": PowerNorm(0.42, vmin=0, vmax=allmaps[0].max())}
            if j == 0
            else dict(cmap=colors, vmin=-lim, vmax=lim)
        )
        artist = ax.imshow(
            allmaps[j].T, origin="lower", interpolation="nearest", aspect="auto", **opts
        )
        ax.scatter(
            [xx + dx[idx]],
            [yy + dy[idx]],
            s=92,
            edgecolor="#6FF9E2" if j == 0 else INK,
            lw=1.1,
            marker="o",
            facecolor="none",
        )
        ax.set_xticks([0, 5, 10, 15])
        ax.set_yticks([0, 5, 10])
        ax.tick_params(labelsize=8, pad=2)
        for s in ax.spines.values():
            s.set_visible(False)
        if j == 0:
            ax.set_ylabel("AC sample", labelpad=1)
            cb = fig.colorbar(
                artist, cax=fig.add_axes([0.055, 0.105, 0.274, 0.041]), orientation="horizontal"
            )
            cb.set_ticks([0, 2, 6, 12, 20] if allmaps[0].max() > 20 else [0, 2, 6, 12])
            cb.ax.tick_params(labelsize=7.4, pad=1)
        elif j == 1:
            ax.set_xlabel("AL sample", labelpad=0.3)
    cb = fig.colorbar(
        artist, cax=fig.add_axes([0.70, 0.105, 0.274, 0.041]), orientation="horizontal"
    )
    cb.set_ticks([-lim, 0, lim])
    cb.ax.tick_params(labelsize=7.4, pad=1)
    export(fig, "window")


def error_plot():
    rows = read("group_scores.tsv")

    def series(k):
        a = [
            r
            for r in rows
            if r["rv"] == "trend"
            and r["design"] == "standard"
            and r["rho"] == "0.0"
            and r["P"] == "821"
            and r["method"] == k
            and r["days"] == "4"
        ]
        return np.array([np.sqrt(float(r["ref_sse"]) / int(r["n"])) for r in a])

    a, c = series("gaia"), series("empirical")
    fig, (ax, az) = plt.subplots(1, 2, figsize=(7.4, 3.07), gridspec_kw=dict(width_ratios=[1, 1.1]))
    fig.subplots_adjust(left=0.090, right=0.957, bottom=0.201, top=0.848, wspace=0.715)
    title(ax, "a   Withheld groups")
    ax.plot([0, 1.1], [0, 1.1], ls="--", color=SLATE, lw=1.0)
    ax.scatter(a[a > c], c[a > c], s=27, c=TEAL, alpha=0.92, edgecolors="white", lw=0.5)
    ax.scatter(a[a < c], c[a < c], s=32, marker="^", c=ORANGE, edgecolors="white", lw=0.5)
    ax.text(
        0.975,
        0.79,
        f"{sum(a>c)} of {len(a)}\nimproved",
        ha="right",
        transform=ax.transAxes,
        color=TEAL,
        fontsize=8.6,
        fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.3),
    )
    ax.set(
        xlabel="Released AL RMS  (mas)",
        ylabel="Corrected AL RMS  (mas)",
        xlim=(-0.025, max(a) * 1.13),
        ylim=(-0.018, max(c) * 1.23),
    )
    ax.grid(color=FAINT)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    title(az, "b   Prediction error")
    f = read("flexible_fits.tsv")
    s = read("scores.tsv")
    a0 = [
        float(next(r["test_rms"] for r in f if r["reduction"] == "empirical" and int(r["P"]) == p))
        for p in [0, 821, 963]
    ]
    a1 = [
        float(
            next(
                r["prediction_rms"]
                for r in s
                if r["rv"] == "trend"
                and r["P"] == p
                and r["method"] == "empirical"
                and r["design"] == "standard"
                and r["rho"] == "0.0"
                and r["days"] == "4"
            )
        )
        for p in ("821", "963", "free")
    ]
    colors = [INK, TEAL, ORANGE, TEAL, ORANGE, BLUE]
    y = [5.6, 4.4, 3.55, 2.2, 1.35, 0.50]
    az.axvline(a0[0], ls="--", lw=0.9, color=SLATE)
    for val, l, col in zip(a0 + a1, y, colors):
        az.scatter([val], [l], color=col, s=33, edgecolors="white", lw=0.5, zorder=3)
        az.text(
            val + 0.005,
            l,
            f"{val:.3f}",
            va="center",
            fontsize=8.35,
            color=col,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.5),
        )
    az.set_ylim(-0.07, 6.2)
    az.set_yticks(y)
    az.set_yticklabels(
        ["No orbit", "Free fit  821 d", "Free fit  963 d", "RV  821 d", "RV  963 d", "RV  free P"],
        fontsize=8.2,
    )
    az.tick_params(axis="y", length=0)
    az.set_xlim(0.262, 0.403)
    az.set_xticks([0.27, 0.30, 0.33, 0.36, 0.39])
    az.set_xlabel("Corrected AL RMS  (mas)")
    az.grid(axis="x", color=FAINT)
    export(fig, "prediction")


def power_plot():
    records = read("paired_shifts.tsv")
    sim = read("classification.tsv")
    fig, (ax, az) = plt.subplots(
        1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(width_ratios=[1.12, 1.0])
    )
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.21, top=0.844, wspace=0.525)
    title(ax, "a   Known displacement")
    data = []
    for star, col, marker in [("A", TEAL, "o"), ("B", ORANGE, "^")]:
        ok = [d for d in records if d["star"] == star and d["anchor"] == "proxy"]
        a = np.array([[float(d[k]) for k in ("remaining_rms_mas", "gain")] for d in ok])
        uv = 1000 * a[:, 0]
        ax.scatter(
            uv,
            a[:, 1],
            s=22,
            color=col,
            edgecolors="white",
            lw=0.4,
            marker=marker,
            alpha=0.87,
            label=f"Move {star}",
        )
        data.extend(uv)
    ax.axhline(1, color=SLATE, ls="--", lw=0.9)
    ax.axhline(0, color=SLATE, ls="--", lw=0.9)
    ax.set(
        xlabel="Projected input RMS  (µas)", ylabel="Gain along injected orbit", ylim=(-0.08, 1.12)
    )
    ax.set_xscale("log")
    ticks = [
        k
        for k in [5, 10, 20, 40, 80, 160, 320, 640, 1280]
        if min(data) * 0.76 <= k < max(data) * 1.37
    ]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(k) for k in ticks])
    ax.minorticks_off()
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.legend(loc="center", ncol=2, columnspacing=1.2, handletextpad=0.2)
    ax.grid(axis="x", color=FAINT)
    title(az, "b   Unknown period")
    for j, (label, color) in enumerate([("gaussian", BLUE), ("group_sign", TEAL)]):
        for i, kind in enumerate(["ideal", "proxy"]):
            matches = [
                r
                for r in sim
                if r["recovery"] == "pooled" and r["response"] == kind and r["noise"] == label
            ]
            acc = 100 * np.mean([float(r["accuracy"]) for r in matches])
            x = 1 - i + (0.14 if j == 0 else -0.14)
            az.barh(
                x,
                acc,
                height=0.205,
                color=color,
                label=("Gaussian", "Grouped")[j] if i == 0 else "",
            )
            az.text(acc + 1.8, x, f"{acc:.1f}%", va="center", color=color, fontsize=8.7)
    az.axvline(50, ls="--", lw=1.0, color=SLATE)
    az.set_yticks([0, 1])
    az.set_yticklabels(["Proxy", "Ideal"])
    az.set(xlim=(0, 100), ylim=(-0.54, 1.91), xlabel="Correct period  (%)")
    az.set_xticks([0, 25, 50, 75, 100])
    az.legend(loc="upper center", ncol=2, handlelength=1.1, columnspacing=1.0, fontsize=8)
    az.grid(axis="x", color=FAINT)
    export(fig, "response")


def group_plot():
    rows = read("sensitivity.tsv")
    main = read("scores.tsv")

    def one(table, tag):
        return [
            float(
                next(
                    r["sum_log_score"]
                    for r in table
                    if r["method"] == tag and r["P"] == str(p) and r.get("case", "light") == "light"
                )
            )
            for p in (821, 963)
        ]

    a = [
        (0.035, *one(main, "low_q")),
        (0.05, *one(rows, "q50")),
        (0.054, *one(main, "pilot_q")),
        (0.05625, *one(main, "empirical")),
        (0.06, *one(rows, "q60")),
        (0.065, *one(rows, "q65")),
        (0.07, *one(rows, "q70")),
        (0.075, *one(main, "high_q")),
    ]
    q, left, right = np.array(a).T
    fig, (ax, az) = plt.subplots(1, 2, figsize=(7.4, 2.87))
    fig.subplots_adjust(left=0.084, right=0.97, bottom=0.228, top=0.845, wspace=0.39)
    title(ax, "a   Sensitivity to B/A")
    ax.axvspan(0.05, 0.07, color="#E4EFF2")
    variants = read("calibration.tsv")
    for ratio in (0.050, 0.05625, 0.06125, 0.070):
        vals = [
            float(r["score_821_963"])
            for r in variants
            if r["omitted"] != "none" and float(r["q"]) == ratio
        ]
        if len(vals) != 16:
            raise ValueError("calibrator deletion grid incomplete")
        ax.vlines(ratio, min(vals), max(vals), color=TEAL, lw=1.3, zorder=2)
        ax.hlines(
            [min(vals), max(vals)], ratio - 0.00052, ratio + 0.00052, color=TEAL, lw=1.3, zorder=2
        )
    ax.plot(q, left - right, lw=1.6, color=BLUE, marker="o", ms=4, zorder=3)
    ax.axhline(0, ls="--", color=SLATE, lw=0.9)
    ax.set(
        xlabel="Assumed flux ratio",
        ylabel="Δ log score  (821 − 963 d)",
        xlim=(0.033, 0.077),
        ylim=(min(-1.0, min(left - right) - 0.28), max(2.9, max(left - right) + 0.55)),
    )
    ax.set_xticks([0.04, 0.05, 0.06, 0.07])
    ax.text(0.04, 0.07, "963 d preferred", color=ORANGE, transform=ax.transAxes, fontsize=8)
    ax.text(0.57, 0.87, "821 d preferred", color=TEAL, transform=ax.transAxes, fontsize=8)
    title(az, "b   Comparison stars")
    names = ["HD 137510", "HD 136118", "HD 41004 A"]
    rows = read("comparison_stars.tsv")
    f = read("flexible_fits.tsv")
    v = [[float(r["test_rms"]) for r in rows if r["name"] == name] for name in names[:2]]
    v.append([float(r["test_rms"]) for r in f if r["reduction"] == "empirical"])
    for j, (label, col) in enumerate([("No orbit", SLATE), ("Trial 1", TEAL), ("Trial 2", ORANGE)]):
        az.bar(
            np.arange(3) + 0.24 * (j - 1), np.array(v)[:, j], color=col, width=0.211, label=label
        )
    az.legend(loc="upper center", ncol=3, columnspacing=0.9, handlelength=1.0, fontsize=7.6)
    az.set_xticks(range(3))
    az.set_xticklabels(names, fontsize=7.8, rotation=12, ha="right")
    az.set_ylabel("Withheld RMS  (mas)")
    az.set_ylim(0, 0.605)
    az.grid(axis="y", color=FAINT)
    export(fig, "sensitivity")


def plan_plot():
    rows = read("future_rv.tsv")
    fig, ax = plt.subplots(1, 1, figsize=(7.4, 2.32))
    fig.subplots_adjust(left=0.295, right=0.96, bottom=0.244, top=0.836)
    plans = ("compact6", "annual6", "staggered6", "season12")
    for j, (phase, sigma, degree, color, label, marker) in enumerate(
        [
            ("coherent", 10, 1, TEAL, "10 m/s", "o"),
            ("coherent", 20, 1, ORANGE, "20 m/s", "s"),
            ("coherent", 10, 2, BLUE, "Quadratic drift", "^"),
            ("random", 10, 1, SLATE, "Random phase", "x"),
        ]
    ):
        vals = []
        for tag in plans:
            values = [
                float(r["balanced"])
                for r in rows
                if r["phase"] == phase
                and r["plan"] == tag
                and float(r["noise_mps"]) == sigma
                and int(r["degree"]) == degree
            ]
            assert len(values) == 2
            vals.append(np.mean(values) * 100)
        ax.scatter(
            vals, np.arange(4)[::-1] + (0.22 - j * 0.147), label=label, c=color, marker=marker, s=29
        )
    ax.set_yticks(np.arange(4))
    ax.set_yticklabels(
        ["12 visits to 2032", "6 staggered to 2032", "6 annual to 2032", "6 visits to 2029"]
    )
    ax.set(xlabel="Correct period range  (%)", xlim=(48, 100), ylim=(-0.42, 3.47))
    ax.axvline(50, ls="--", color=SLATE, lw=0.9)
    ax.legend(
        loc="lower right",
        bbox_to_anchor=(1.04, 1.0),
        ncol=4,
        columnspacing=1.0,
        handletextpad=0.25,
        fontsize=8.2,
    )
    ax.grid(color=FAINT)
    export(fig, "observations")


if __name__ == "__main__":
    rv_figure()
    windows()
    error_plot()
    power_plot()
    group_plot()
    plan_plot()
    spectroscopy_plot()
    import sys
    import gaia_plots
    gaia_plots.draw(sys.modules[__name__])
