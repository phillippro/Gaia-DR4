from fit import *
import matplotlib.pyplot as plt

p = fit()[0]
b, r, hres, (rr, er, co) = residual(p, detail=True)
fig, ax = plt.subplots(2, 2, figsize=(11, 6.1), layout="constrained")
nav = "#143654"
teal = "#007D76"
rust = "#B64F21"
a, bx, cc, d = ax.flat
time = 2000 + (T - 2451545) / 365.25
model = orb(T, p, G[:, 0], G[:, 1]) * b[2]
a.errorbar(
    time,
    model - r,
    np.hypot(gs, 0.075),
    fmt=".",
    color=teal,
    alpha=0.8,
    label="Observed",
)
a.scatter(time, model, marker="_", s=55, color=nav, label="Model")
a.set(ylabel="Along-scan orbit (mas)", xlabel="Year", title="Gaia  •  71 transit means")
a.legend(fontsize=8, ncol=2, loc="upper left")
phase = lambda t: ((t - 2458388 - p[3]) / p[0] + 0.5) % 1 - 0.5
grid = np.linspace(-0.5, 0.5, 600)
bx.plot(grid, rvmodel(grid * p[0] + 2458388 + p[3], p), c=nav)
for idx, label, col in [
    ([0], "AAT", rust),
    ([1], "HARPS", teal),
    ([2, 3], "ESPRESSO", "#7550AC"),
    ([4, 5, 6], "CORALIE", "#BA9228"),
]:
    m = np.isin(inst, idx)
    bx.scatter(phase(rt[m]), (rvmodel(rt, p) - rr)[m], s=9, color=col, label=label)
bx.set(
    title="RV  •  292 instrument nights",
    ylabel="Stellar RV (m/s)",
    xlabel="Phase from periastron",
)
bx.legend(ncol=2, fontsize=8)
loo = np.loadtxt("transits.csv", delimiter=",")[:, -1]
cc.axhline(p[5], color=nav, lw=1)
cc.scatter(time, loo, c=teal, s=14)
cc.axvspan(2018.3, 2019.3, color=rust, alpha=0.09)
cc.set(
    title="Omit one Gaia transit",
    xlabel="Year of omitted transit",
    ylabel="Refitted inclination (deg)",
    ylim=(61.45, 62.25),
)
for j, (name, v, u) in enumerate(
    [
        ("Joint", 61.854, 0.719),
        ("No Hipparcos", 62.33, 0.75),
        ("Gaia only", 61.789, 2.521),
        ("DR4 alternative", 63.34, 2.115),
        ("Damasso 2020", 45.8, 1.25),
    ]
):
    d.errorbar(
        v,
        j,
        xerr=([[1.1], [1.4]] if j == 4 else u),
        color=teal if j < 3 else rust,
        fmt="o",
        capsize=3,
    )
d.set(
    yticks=range(5),
    yticklabels=[
        "Joint",
        "No Hipparcos",
        "Gaia only",
        "DR4 alternative",
        "Damasso 2020",
    ],
    xlabel="Inclination (deg)",
    title="Formal uncertainties",
    ylim=(4.5, -0.5),
)
for q in ax.flat:
    q.spines[["right", "top"]].set_visible(False)
    q.grid(alpha=0.16)
    q.set_axisbelow(True)
    q.title.set_color(nav)
fig.savefig("fit.png", dpi=185)
