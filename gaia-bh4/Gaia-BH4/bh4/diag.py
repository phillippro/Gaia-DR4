from stats import *
import matplotlib.pyplot as plt
from astropy.timeseries import LombScargle
from lc import S, Tc, P

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9caebb",
        "xtick.color": "#354d62",
        "ytick.color": "#354d62",
    }
)
x = np.vstack([np.load("base%d.npy" % i) for i in [71, 89, 122]])
out = get(x)
pd.DataFrame(out).to_csv("derived.csv", index=False)
full = np.median(x, 0)[None, :]
pred = evaluate(full, 1)[0][0]
ls = []
fig, axes = plt.subplots(2, 4, figsize=(10, 4.2), sharex=True, sharey=True)
for j, s in enumerate(S):
    a = np.load("s%d.npz" % s)
    t = a["t"]
    b = a["b"]
    z = ((t - Tc) / P) % 1
    r = b - np.interp(z, ph / (2 * pi), pred[j], period=1.0)
    freq = np.linspace(0.32, 0.78, 2000)
    per = LombScargle(t, r).power(freq)
    ls.append([s, 1 / freq[per.argmax()], per.max()])
    ax = axes.flat[j]
    u = np.arange(96) / 96
    ax.plot(u, data[j], ".", color="#578095", ms=2.7)
    ax.plot(u, pred[j], color="#cf652b", lw=1.5)
    ax.set_title("S%d" % s)
fig.supxlabel("Phase from reference conjunction", fontsize=10)
fig.supylabel("Relative flux (ppt)", fontsize=10)
fig.tight_layout()
fig.savefig("phase.png", dpi=180)
pd.DataFrame(ls, columns=["sector", "peak_days", "power"]).to_csv(
    "spin.csv", index=False
)
print(ls)
fig, axs = plt.subplots(1, 2, figsize=(9, 3.2))
for a, col in [("base71", "#008579"), ("loose71", "#c16d24"), ("shared41", "#495784")]:
    X = np.load(a + ".npy")
    axs[0].hist(
        np.hypot(X[:, 2], X[:, 3]),
        bins=np.arange(0, 0.072, 0.0015),
        density=True,
        histtype="step",
        color=col,
        lw=1.8,
        label=a.rstrip("714"),
    )
axs[0].legend(frameon=False)
axs[0].set_xlabel("Eccentricity")
axs[0].set_ylabel("Density")
for k, l, c in [
    ("gr", "GR", "#008579"),
    ("tide", "Tide", "#c16d24"),
    ("rot", "Rotation", "#495784"),
]:
    axs[1].hist(
        np.log10(out[k]),
        bins=np.linspace(-2.5, 1.0, 70),
        density=True,
        histtype="step",
        label=l,
        color=c,
        lw=1.7,
    )
axs[1].set_xlabel("log10 advance (deg/yr)")
axs[1].legend(frameon=False)
fig.tight_layout()
fig.savefig("hist.png", dpi=180)
print("classical larger", np.mean(out["ratio"] > 1), "pulse", np.mean(out["pulse"]))
print(pd.DataFrame(out).quantile([0.16, 0.5, 0.84, 0.95]).T.round(6).to_string())
