"""Posterior summaries, conditional linear draws and importance sensitivity checks."""
import argparse
import json
import numpy as np
from scipy.special import logsumexp
from diagnostics import elements, split, rank, rhat
from model import DIR, Model, data, REFERENCE

LEVELS = [0.025, 0.16, 0.50, 0.84, 0.975]
MAIN = ["i_b", "m_b", "node_b", "P_C", "e_C", "m_C", "i_C", "node_C", "mutual", "J_Gaia"]


def chains(case, burn=2000):
    p = []
    lp = []
    accept = []
    for index in range(4):
        with np.load(DIR / case / f"production{index}.npz") as z:
            p.append(z["p"][burn:])
            lp.append(z["lp"][burn:])
            accept.append(z["hits"] / z["counts"])
    return (
        np.concatenate(p, axis=1).transpose(1, 0, 2),
        np.concatenate(lp, axis=1).T,
        np.array(accept),
    )


def neff(y):
    """Split chain ESS with Geyer initial monotone truncation and between-chain variance."""
    s = split(y)
    m, n = s.shape
    means = s.mean(axis=1)
    f = np.fft.rfft(s - means[:, None], n=2 * n, axis=1)
    acov = np.fft.irfft(np.mean(abs(f) ** 2, axis=0), n=2 * n)[:n] / n
    W = acov[0] * n / (n - 1)
    total = acov[0] + np.var(means, ddof=1)
    if total <= 0:
        return 0.0
    corr = 1 - (W - acov) / total
    corr[0] = 1.0
    pairs = np.minimum.accumulate(corr[: n // 2 * 2].reshape(-1, 2).sum(axis=1))
    return float(m * n / max(1.0, 2 * pairs[pairs > 0].sum() - 1))


def summary(y):
    q = np.quantile(y, LEVELS)
    a = rank(y)
    b = rank(abs(y - q[2]))
    return dict(
        q=q.tolist(),
        rhat=max(rhat(split(a)), rhat(split(b))),
        bulk=neff(a),
        tail=min(
            neff((y <= np.quantile(y, 0.05)).astype(float)),
            neff((y >= np.quantile(y, 0.95)).astype(float)),
        ),
    )


def sensitivity(e, logw):
    w = np.exp(logw - logsumexp(logw))
    res = dict(weight_ess=1 / (w @ w), max_weight=float(w.max()))
    for name in MAIN:
        x = e[name]
        ix = np.argsort(x)
        res[name] = np.interp(LEVELS, np.cumsum(w[ix]), x[ix]).tolist()
    res["mutual_gt90"] = float(w @ (e["mutual"] > 90))
    return res


def solve_transposed(L, rhs):
    """Batched back substitution for the transposed lower Cholesky factor."""
    x = np.empty_like(rhs)
    for j in reversed(range(rhs.shape[1])):
        tail = np.einsum("bi,bi->b", L[:, j + 1 :, j], x[:, j + 1 :])
        x[:, j] = (rhs[:, j] - tail) / L[:, j, j]
    return x


def reconstruct(mod, p, lp, hip, rng):
    n = len(p)
    score, extra = mod(p, True)
    np.testing.assert_allclose(score, lp, rtol=0, atol=1e-7)
    el = elements(p, mod.state_jd)
    for j, name in enumerate(["m_b", "P_C", "e_C", "i_C", "node_C", "a_C"]):
        measured = extra[:, j]
        if name == "i_C":
            measured = np.rad2deg(np.arccos(measured))
        if name == "node_C":
            measured = np.rad2deg(measured) % 360
        np.testing.assert_allclose(measured, el[name], atol=1e-7, rtol=1e-9)
    L = extra[:, 35:156].reshape(-1, 11, 11)
    rhs = extra[:, 24:35] + rng.normal(size=(n, 11))
    draws = solve_transposed(L, rhs)
    draws[:, :4] += REFERENCE[:4]
    offsets = extra[:, 10:17] + rng.normal(size=(n, 7)) * extra[:, 17:24]
    names = [
        "east",
        "north",
        "pmra",
        "pmdec",
        "parallax",
        "colour",
        "frame_E",
        "frame_N",
        "frame_pmE",
        "frame_pmN",
        "frame_plx",
    ]
    if not hip:
        el.pop("J_Hip")
        names = names[:6]
        draws = draws[:, :6]
    complete = {
        **el,
        **dict(zip(names, draws.T)),
        **{"offset_" + k: v for k, v in zip(mod.meta["n_rv"], offsets.T)},
    }
    complete["node_b_360"] = complete["node_b"] % 360
    return complete, names + ["offset_" + k for k in mod.meta["n_rv"]]


def conditional(folder, p, lp, shared, hip, nchains):
    arrays = data()
    mod = Model(arrays, shared=shared, hip=hip)
    n = len(p)
    complete, linear_keys = reconstruct(mod, p, lp, hip, np.random.default_rng(411324))
    el = complete
    linear_diag = {
        k: summary(x.reshape(nchains, -1)) for k, x in complete.items() if k in linear_keys
    }
    linear = {k: s["q"] for k, s in linear_diag.items()}
    complete["chain"] = np.repeat(np.arange(nchains), n // nchains)
    complete["step"] = np.tile(2000 + 20 * np.arange(n // nchains), nchains)
    np.savez_compressed(folder / "joint_draws.npz", **complete)
    weights = {
        "base": np.zeros(n),
        "uniform_period": np.log(el["P_C"]),
        "thermal_eccentricity": np.log(el["e_C"]),
        "uniform_mass_C": np.log(el["m_C"]),
    }
    if hip:
        weights["independent_gaia"] = Model(arrays, shared=False)(p) - lp
        weights["frame_sd_x4"] = Model(arrays, inflate=4)(p) - lp
        weights["uncorrected"] = Model(data(frame="raw"))(p) - lp
    return linear, linear_diag, {k: sensitivity(el, w) for k, w in weights.items()}


def main(case):
    folder = DIR / case
    p, lp, accept = chains(case)
    stats = {}
    values = elements(p)
    values["log_posterior"] = lp
    for name, y in values.items():
        if case != "shared" and name == "J_Hip":
            continue
        stats[name] = summary(y)
    branches = {}
    for name, a in [
        ("mutual_gt90", values["mutual"] > 90),
        ("i_b_gt90", values["i_b"] > 90),
        ("P_C_gt300", values["P_C"] > 300),
    ]:
        z = a.astype(float)
        branches[name] = dict(
            rate=float(z.mean()), ess=neff(z), by_run=z.reshape(4, -1).mean(axis=1).tolist()
        )
    result = dict(
        case=case,
        shape=p.shape,
        discarded=2000,
        accept=accept.tolist(),
        stats=stats,
        branches=branches,
    )
    print(
        case,
        "rhat, bulk, tail",
        max(s["rhat"] for s in stats.values()),
        min(s["bulk"] for s in stats.values()),
        min(s["tail"] for s in stats.values()),
        flush=True,
    )
    for k in MAIN:
        print(k, np.round(stats[k]["q"], 3), round(stats[k]["rhat"], 5), flush=True)
    # Systematic thinning only for conditional reconstruction and sensitivity checks.
    linear, linear_diag, sens = conditional(
        folder, p[:, ::20].reshape(-1, 24), lp[:, ::20].ravel(), True, case == "shared", len(p)
    )
    result.update(linear=linear, linear_diagnostics=linear_diag, sensitivity=sens)
    (folder / "posterior.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["shared", "nohip", "nohip2"])
    main(parser.parse_args().case)
