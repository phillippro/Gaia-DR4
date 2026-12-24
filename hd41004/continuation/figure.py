"""Regenerate the observational diagnostics and the separate forecast panel."""
import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from binary import DEFAULT, Joint, REF_A, forecast_branch, inner, load, outer, unpack

INK, BLUE, RUST, TEAL, LIGHT = "#162c43", "#3068a6", "#b64726", "#007c73", "#dfe6ed"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def make_figure(data, out):
    model = Joint(load(data))
    fixed = [r for r in read(out / "fixed.tsv") if r["converged"] == "True"]
    branches = [fixed[0], forecast_branch(out)]
    inj = [r for r in read(out / "injections.tsv") if r["psf"] == "matched"]
    qs = sorted({float(r["q"]) for r in inj})

    plt.rcParams.update(
        {
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#9db0c1",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.titlepad": 10,
            "axes.titleweight": "bold",
            "axes.titlesize": 12,
        }
    )
    fig, ((rv, sep), (leak, limit)) = plt.subplots(2, 2, figsize=(12.2, 8.6))
    fig.subplots_adjust(left=0.088, right=0.967, top=0.84, bottom=0.115, wspace=0.255, hspace=0.79)
    fig.text(
        0.045,
        0.955,
        "HD 41004   /   What can a 963-day fit tell us?",
        fontsize=20,
        weight="bold",
        va="top",
    )
    fig.text(
        0.046,
        0.898,
        "OBSERVATIONS     Two fixed-period solutions across a 242-day gap in the primary RVs",
        fontsize=11,
        color=BLUE,
        weight="bold",
    )
    fig.text(
        0.046,
        0.433,
        "SIMULATION     0.20 mas injected separately into A and B at 75 predicted visits",
        fontsize=11,
        color=TEAL,
        weight="bold",
    )
    for ax in (rv, sep, leak, limit):
        ax.grid(axis="y", color=LIGHT, lw=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)

    jd = model.ta
    t = np.linspace(min(jd), max(jd), 3200)
    gap = np.searchsorted(jd, REF_A)
    rv.axvspan(jd[gap - 1] - REF_A, jd[gap] - REF_A, color="#f4e7d6", alpha=0.8, lw=0)
    rv.scatter(jd - REF_A, model.ya - 42500, color=INK, s=11, alpha=0.75, zorder=5)
    rv.set(
        title="The velocity peak falls between observations",
        ylabel="RV of A − 42,500 m/s  (m/s)",
        xlabel="JD − 2,452,500  (days)",
        xlim=(-630, 540),
        ylim=(-100, 1080),
    )
    sep.axhspan(-1, 1, color="#e9f3f2", lw=0, zorder=0)
    sep.axhline(0, color="#8395a7", lw=1)
    sep.set(
        title="Two separations stand out in both fits",
        ylabel="Model − observed  (quoted σ)",
        xlabel="Epoch  (year)",
        xticks=[1991, 2000, 2008, 2014, 2022],
        ylim=(-4.5, 7.7),
    )
    for row, color, symbol, offset in zip(branches, [RUST, BLUE], ["o", "D"], [-0.15, 0.15]):
        x = unpack(row)
        v = (
            inner(t, x[6:], REF_A)[2]
            - model.mb / model.total * outer(t, x, model.total, model.plx)[1]
        )
        rv.plot(
            t - REF_A,
            v + float(row["offset_A_mps"]) - 42500,
            color=color,
            lw=1.8,
            label=f"K = {x[10]:.0f} m/s, e = {x[7]:.2f}",
        )
        residual = model.residual(x)[model.na + model.nb :][: len(model.rel[0])]
        sep.scatter(
            2000 + (model.rel[0] - 2451545) / 365.25 + offset,
            residual,
            color=color,
            s=30,
            marker=symbol,
            zorder=3,
            edgecolors="white",
            linewidth=0.55,
            label=f"K = {x[10]:.0f} m/s",
        )
    rv.legend(frameon=False, loc="upper left", fontsize=9.3)
    sep.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.4, 1.03), fontsize=9.3)

    def span(ax, key, component, factor, shift, label, color, marker):
        y = np.array(
            [
                [
                    float(r[key]) * factor
                    for r in inj
                    if r["injected"] == component and float(r["q"]) == q
                ]
                for q in qs
            ]
        )
        med = np.median(y, axis=1)
        ax.errorbar(
            np.arange(len(qs)) + shift,
            med,
            yerr=[med - y.min(1), y.max(1) - med],
            label=label,
            color=color,
            fmt=marker,
            markersize=7,
            lw=2,
            capsize=5,
        )

    for ax in (leak, limit):
        ax.set(xlim=(-0.46, len(qs) - 0.54), xlabel="B/A flux ratio")
        ax.set_xticks(range(len(qs)))
        ax.set_xticklabels([str(q) for q in qs])
    span(leak, "gain", "B", 100, 0.0, "B signal in fitted A", TEAL, "o")
    leak.set(
        title="More light from B increases contamination",
        ylabel="B motion recovered as A  (%)",
        ylim=(0, 5.1),
    )
    for j, q in enumerate(qs):
        vals = [float(r["gain"]) for r in inj if r["injected"] == "A" and float(r["q"]) == q]
        leak.text(
            j, 0.48, f"A gain {100*np.median(vals):.1f}%", ha="center", color=TEAL, weight="bold"
        )
    span(limit, "null95_mas", "A", 1.0, -0.08, "Independent", BLUE, "o")
    span(limit, "grouped95_mas", "A", 1.0, 0.08, "Grouped", RUST, "D")
    limit.set(
        title="Sensitivity depends on the noise model",
        ylabel="Null 95% upper endpoint  (mas)",
        ylim=(0.125, 0.192),
    )
    limit.legend(frameon=False, loc="upper left", ncol=2, fontsize=9.2)
    fig.text(
        0.046,
        0.026,
        "Lower panels show the median and range over 12 phases. Forecasts assume a known template and matched PSFs. No measured Gaia windows enter.",
        fontsize=9.5,
        color="#475f75",
    )
    fig.savefig(out / "comparison.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("results"))
    args = cli.parse_args()
    make_figure(args.data, args.out)
