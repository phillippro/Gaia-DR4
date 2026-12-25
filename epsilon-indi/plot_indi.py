"""Draw the observations, orbit, conditional q profile and selection tests."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from indi_model import relative

NAVY, GREY, TEAL, RUST, BLUE = "#172e46", "#51667b", "#007c77", "#bb572b", "#496599"


def plot(folder, best, raw, cases, prof, visits, naco, info):
    plt.rcParams.update({"font.size": 10.5, "text.color": NAVY, "axes.labelcolor": GREY,
                         "axes.titlecolor": NAVY, "xtick.color": GREY, "ytick.color": GREY,
                         "axes.edgecolor": "#c8d5df", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "bold"})
    fig, panels = plt.subplots(2, 2, figsize=(12.8, 9.0))
    fig.subplots_adjust(left=.084, right=.964, top=.822, bottom=.102, wspace=.25, hspace=.47)
    fig.text(.082, .946, "EPSILON INDI Ba + Bb     /     RESOLVED ASTROMETRY", color=TEAL, weight="bold")
    fig.text(.082, .889, "The relative orbit and the Bb-to-Ba mass ratio", fontsize=19, weight="bold")
    for ax in panels.flat:
        ax.tick_params(length=0, pad=6)
        ax.grid(color="#e5ebef", lw=.7)
        ax.set_axisbelow(True)

    ax = panels[0, 0]
    ax.set_title("A    Relative orbit of Bb around Ba", loc="left", pad=11)
    p = best.p
    orbit = relative(p, np.linspace(p[2], p[2] + p[0], 501))
    arc = relative(p, np.linspace(*info["selection"]["year_range"], 250))
    ang = np.deg2rad(naco.pa)
    ax.plot(*orbit, lw=1.6, color=NAVY, label="Joint orbit")
    ax.plot(*arc, color=TEAL, lw=4, label="Model over Gaia span")
    ax.scatter(naco.rho*1000*np.sin(ang), naco.rho*1000*np.cos(ang), facecolors="white",
               edgecolors=RUST, s=25, lw=1.2, zorder=3, label="NACO positions")
    ax.plot(0, 0, "*", color=NAVY, markersize=12)
    ax.annotate("Ba", (0, 0), xytext=(-26, -3), textcoords="offset points", weight="bold")
    ax.set_aspect("equal", adjustable="datalim")
    ax.invert_xaxis()
    ax.set(xlabel="East offset (mas)", ylabel="North offset (mas)")
    ax.legend(loc="lower right", frameon=False, fontsize=9.5)

    ax = panels[0, 1]
    ax.set_title("B    Along-scan residuals against the joint fit", loc="left", pad=11)
    ax.axhline(0, color=GREY, lw=1)
    for host, col in [("Ba", BLUE), ("Bb", TEAL)]:
        v = visits[(visits.host == host) & ~visits.multipeak]
        ax.scatter(v.year, v.residual_mas, color=col, label=f"{host}  ·  {len(v)} visits",
                   ec="white", lw=.6, s=29, zorder=3)
    v = visits[visits.multipeak]
    ax.scatter(v.year, v.residual_mas, color=RUST, s=24, marker="x", lw=1.1, label="Multipeak, held out")
    ax.set(xlabel="Julian year", ylabel="Observed − model (mas)", ylim=(-15, 19))
    ax.legend(loc="upper left", frameon=False, fontsize=9.5)

    ax = panels[1, 0]
    ax.set_title("C    Why the original scan reached its lower limit", loc="left", pad=11)
    for key, free, label, col in [("all", True, "82 pairs, free acceleration", RUST),
                                  ("agis", True, "74 AGIS pairs, free", GREY),
                                  ("single", True, "45 single-peak pairs, free", BLUE),
                                  ("single", False, "45 single-peak pairs, zero", TEAL)]:
        sample = raw[(raw["sample"] == key) & (raw.acceleration == free)]
        best_q = sample.loc[sample.score.idxmin(), "q"]
        ax.plot(sample.q.to_numpy(), sample.delta.to_numpy(), color=col, lw=1.8, label=f"{label}   ({best_q:.3f})")
        ax.scatter(best_q, 0, color=col, s=28, zorder=4)
    ax.set(xlim=(.08, 1.04), ylim=(-1.8, 42), xlabel="Mass ratio  q = M(Bb) / M(Ba)",
           ylabel="Score above each curve’s minimum")
    ax.legend(loc="upper left", framealpha=1, edgecolor="none", fontsize=8.8)

    ax = panels[1, 1]
    ax.set_title("D    Joint orbit with the other parameters refitted", loc="left", pad=11)
    q = p[3]
    lo, hi = info["q_delta_chi2_1"]
    drops = cases[cases.case.str.startswith("omit_")].q
    ax.axvspan(lo, hi, color=TEAL, alpha=.1)
    ax.axhline(1, color=GREY, lw=.9, ls="--")
    ax.plot(prof.q.to_numpy(), prof.delta_chi2.to_numpy(), lw=2.1, color=TEAL)
    ax.scatter(q, 0, color=TEAL, s=44, zorder=5)
    ax.scatter(drops, np.full(len(drops), -.65), marker="|", s=65, color=BLUE, label="Omit one Gaia year")
    ax.text(.5, .86, f"q = {q:.4f}", ha="center", transform=ax.transAxes, color=TEAL, fontsize=13, weight="bold")
    ax.text(.5, .78, f"Δχ² = 1 interval\n{lo:.4f} to {hi:.4f}", transform=ax.transAxes, ha="center", va="top", fontsize=9.5)
    ax.set(xlim=(.760, .822), ylim=(-1.1, 14), xlabel="Mass ratio  q = M(Bb) / M(Ba)", ylabel="Δχ²")
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    fig.text(.082, .025, "Gaia DR4 epoch astrometry and 32 NACO positions from Chen et al. (2022), Table 3.   "
             "The joint fit assumes a 0.5 mas shared error per visit.", color=GREY, fontsize=9.5)
    fig.savefig(folder / "orbit.png", dpi=155)
    plt.close(fig)
