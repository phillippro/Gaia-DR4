"""Rank diagnostics for independent ensembles. Walkers in one run are coupled."""
import argparse
import json
import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata
from model import DIR, GM, MASS_RATIO, NAMES


def load(folder, burn=3, end=None):
    files = [sorted((folder / f"chain{i}").glob("[0-9][0-9][0-9].npz")) for i in range(4)]
    if end is None:
        end = min(map(len, files))
    if not all(len(f) >= end > burn for f in files):
        raise ValueError("Missing completed chunks")
    p = []
    lp = []
    rates = []
    for chain in files:
        arrays = []
        v = []
        a = []
        for j in range(burn, end):
            assert int(chain[j].stem) == j
            with np.load(chain[j]) as z:
                arrays.append(z["p"])
                v.append(z["lp"])
                a.append(float(z["accept"]))
        p.append(np.concatenate(arrays))
        lp.append(np.concatenate(v))
        rates.append(np.mean(a))
    return np.asarray(p), np.asarray(lp), rates


def elements(p, state_jd=2457589.5):
    # In projected-radial, projected-tangential and receding coordinates.
    P, tp, e, w, K, c, o, r, pa, z, vr, vt, vz, m, star = np.moveaxis(p[..., :15], -1, 0)
    f = (
        P
        / 365.25
        / (2 * np.pi * GM)
        * (K / 4740.470463533348 * np.sqrt((1 - e ** 2) / (1 - c * c))) ** 3
    )
    mb = np.cbrt(f * star ** 2)
    for _ in range(8):
        mb -= (mb ** 3 / (star + mb) ** 2 - f) * (star + mb) ** 3 / (mb * mb * (3 * star + mb))
    mu = GM * (star + mb + m / MASS_RATIO)
    R = np.hypot(r, z)
    a = 1 / (2 / R - (vr * vr + vt * vt + vz * vz) / mu)
    pc = 2 * np.pi * np.sqrt(a ** 3 / mu)
    hr, ht, hz = -z * vt, z * vr - r * vz, r * vt
    h = np.sqrt(hr ** 2 + ht ** 2 + hz ** 2)
    cc = hz / h
    node = pa + np.arctan2(hr, -ht)
    er = (vt * hz - vz * ht) / mu - r / R
    et = (vz * hr - vr * hz) / mu
    ez = (vr * ht - vt * hr) / mu - z / R
    ec = np.sqrt(er ** 2 + et ** 2 + ez ** 2)
    omega = np.arctan2(ez / np.sqrt(1 - cc * cc), er * np.cos(node - pa) + et * np.sin(node - pa))
    E = np.arctan2((r * vr + z * vz) / np.sqrt(mu * a), 1 - R / a)
    M = E - ec * np.sin(E)
    mutual = c * cc + np.sqrt((1 - c * c) * (1 - cc * cc)) * np.cos(o - node)
    deg = np.rad2deg
    return dict(
        P_b=P,
        Tp_b=2451145 + tp,
        e_b=e,
        omega_b=deg(w),
        K_b=K,
        i_b=deg(np.arccos(c)),
        node_b=deg(o),
        m_b=mb * MASS_RATIO,
        a_b=np.cbrt(GM * (star + mb) * (P / (2 * np.pi * 365.25)) ** 2),
        P_C=pc,
        e_C=ec,
        omega_C=deg(omega) % 360,
        Tp_C=state_jd - M * pc * 365.25 / (2 * np.pi),
        M_C_2016=deg(M + 2 * np.pi * (2457589.5 - state_jd) / (365.25 * pc)),
        a_C=a,
        K_C=m
        / MASS_RATIO
        / (mu / GM)
        * 2
        * np.pi
        * a
        / pc
        * 4740.470463533348
        * np.sqrt((1 - cc * cc) / (1 - ec * ec)),
        i_C=deg(np.arccos(cc)),
        node_C=deg(node) % 360,
        m_C=m,
        mutual=deg(np.arccos(np.clip(mutual, -1, 1))),
        star=star,
        **{name: p[..., j] for j, name in enumerate(NAMES) if j in range(7, 13) or j >= 15},
    )


def split(a):
    n = a.shape[1] // 2
    return np.concatenate([a[:, :n], a[:, -n:]])


def rhat(y):
    n = y.shape[1]
    W = np.mean(np.var(y, axis=1, ddof=1))
    return float(np.sqrt((n - 1) / n + np.var(y.mean(axis=1), ddof=1) / W))


def rank(a):
    return ndtri((rankdata(a) - 0.375) / (a.size + 0.25)).reshape(a.shape)


def ess(a):
    # Spectral variance of the independent *population means*, including
    # dependence across walkers, with an initial monotone positive sequence.
    y = split(a.mean(axis=2))
    m, n = y.shape
    y = y - y.mean(axis=1, keepdims=True)
    ft = np.fft.rfft(y, axis=1, n=2 * n)
    acov = np.fft.irfft(np.mean(abs(ft) ** 2, axis=0), n=2 * n)[:n] / n
    pairs = acov[: 2 * (n // 2)].reshape(-1, 2).sum(axis=1)
    pairs = np.minimum.accumulate(pairs)
    spec = 2 * pairs[pairs > 0].sum() - acov[0]
    return float(min(a.size, m * n * a.var() / max(acov[0], spec)))


def diagnostics(y):
    lo, med, hi = np.quantile(y, [0.05, 0.5, 0.95])
    a = rank(y)
    b = rank(abs(y - med))

    def one(z):
        return rhat(split(z.mean(axis=2)))

    def walkers(z):
        s = split(z)
        return rhat(s.transpose(0, 2, 1).reshape(-1, s.shape[1]))

    return dict(
        rhat=max(one(a), one(b)),
        walker_rhat=max(walkers(a), walkers(b)),
        ess_bulk=ess(a),
        ess_tail=min(ess((y <= lo).astype(float)), ess((y >= hi).astype(float))),
    )


def summarize(p, lp):
    e = elements(p)
    e["log_posterior"] = lp
    results = {}
    for name, x in e.items():
        q = np.percentile(x, [2.5, 16, 50, 84, 97.5])
        results[name] = dict(q=q.tolist(), **diagnostics(x))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", nargs="?", default="shared")
    parser.add_argument("--burn", type=int, default=3)
    parser.add_argument("--end", type=int)
    args = parser.parse_args()
    folder = DIR / args.case
    p, lp, rates = load(folder, args.burn, args.end)
    print(p.shape, rates)
    results = summarize(p, lp)
    for name, metrics in results.items():
        print(
            "%-15s" % name,
            np.round(metrics["q"], 3),
            *[round(metrics[k], 4) for k in ("rhat", "walker_rhat")],
            *[int(metrics[k]) for k in ("ess_bulk", "ess_tail")],
        )
    (folder / "summary.json").write_text(
        json.dumps(dict(burn=args.burn, shape=p.shape, accept=rates, stats=results), indent=2) + "\n"
    )
