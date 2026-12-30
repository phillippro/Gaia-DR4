"""Supplement: 6 total RV visits on N, no new RV on S, including early 2027 windows.
Also test sensitivity to the bright, putative ASAS-SN pulse with the same rejection rules.
"""

from campaign import *
from analyse import estimate, load, cluster
import windows


def early():
    # Use the exact same B1 prior forecast; never use Jan-Feb RV data retroactively.
    obs = []
    nodes = []
    for i in (4, 5, 6):
        a, b = windows.run(("S", i, [44, 45, 46]))
        obs.extend(a)
        nodes += b
    u = pd.DataFrame(obs).sort_values(["cycle", "index"])
    v = pd.DataFrame(nodes).drop_duplicates("cycle")
    u.to_csv(D / "early.csv", index=False, float_format="%.12f")
    v.to_csv(D / "early_centers.csv", index=False, float_format="%.12f")
    a = load("S", "noRV")
    for cy in sorted(u.cycle.unique()):
        keys = pieces(("S", "noRV", cy, 12000))
        for j, i in keys:
            s = np.load(f"cache/S_noRV_{j}_{i}_stat.npy")
            y = np.load(f"cache/S_noRV_{j}_{i}.npy")
            h = s[:, [0, 1, 2, 4, 3, 5]].copy()
            h[:, 3:5] /= 60
            if j in a:
                a[j][0][:, :5] += h[:, :5]
                a[j][1][:] += y
            else:
                a[j] = (h, y)
    out = estimate("S", "noRV", a) + estimate("S", "noRV", a, large=True)
    pd.DataFrame(out).to_csv(D / "six_total_S.csv", index=False, float_format="%.10g")

    # A prospective hybrid schedule: the first two epochs keep the original B1
    # prediction. Both S searches use exactly the same duration and phase bank.
    assert np.array_equal(bank_for("S", "noRV"), bank_for("S", "base"))
    mixed = load("S", "base")
    mixed.update({j: v for j, v in a.items() if j < 47})
    new = pd.DataFrame(estimate("S", "base", mixed))
    new["mode"] = "early_B1_then_six_RV"
    new.to_csv(D / "hybrid_S.csv", index=False, float_format="%.10g")


def strong():
    # All subsets on the 5 usable dates: one common conservative threshold over all 31.
    from itertools import combinations

    a = load("S", "base")
    d = np.load("network_draws_S.npz")
    bank = bank_for("S", "base")
    n = len(d["P"])
    phase = bank[:, 0]
    z = {}
    stats = []
    order = []
    for cy, (ss, y) in a.items():
        v = y[:, 1] * 7000 / d["peak"][:, None]
        delta = abs(ss[:, 5, None] - phase)
        ok = (delta <= 30) & (v > 0) & (y[:, 0] > 1e-7)
        per = (y[:, 4:6] + v[:, None, :]) / np.sqrt(np.maximum(1e-7, y[:, None, 0]))
        z[cy] = (y[:, 0], y[:, 2:], v, ok[:, None, :] & (per >= 2), ok)
    null = np.zeros((n, 4))
    for k in range(1, len(a) + 1):
        for comb in combinations(sorted(a), k):
            info, noise, sig, votes, ok = [
                np.sum(x, axis=0) for x in zip(*(z[j] for j in comb))
            ]
            den = np.sqrt(np.maximum(1e-7, info))[:, None, :]
            null = np.maximum(null, (noise / den).max(axis=2))
            stat = (noise[:, 2:] + sig[:, None, :]) / den
            pick = stat.argmax(axis=2)
            rest = votes[np.arange(n)[:, None], np.arange(2)[None, :], pick] >= 2
            timed = ok[np.arange(n)[:, None], pick] > 0
            stats.append((comb, stat.max(axis=2), timed, rest))
    cut = np.quantile(null[:, :2], 0.9975, method="higher")
    for cycles, best, timed, rest in stats:
        r, se = cluster((best > cut) & rest)
        order.append(
            dict(
                cycles="+".join(map(str, cycles)),
                n_cycles=len(cycles),
                cut=cut,
                null_fpr=(null[:, 2:] > cut).mean(),
                p_timed=((best > cut) & timed).mean(),
                p_repeat=r,
                se=se,
                lo95=max(r - 1.96 * se, 0.0),
            )
        )
    pd.DataFrame(order).to_csv(
        D / "large_signal_subsets.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    early()
    strong()
