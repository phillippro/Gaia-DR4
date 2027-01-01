"""Reconstruct all physical weights and conditional Gaussian predictions from integrated tracks."""
import argparse, math, sys
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import logsumexp, softmax
from core import ROOT, jobs, key, read, save, save_npz, check_inputs, ess
from fits import Draws, getfile, check_draws, prepared, status, controls, proposal_predictions
from observations import schedule, density, pair, isolation, match, ratio_test, jac, Model
from posterior import table

SLOW = [9, 12, 15]
FREE = (
    "mb",
    "m2B",
    "Mb_tot",
    "qB",
    "PB",
    "eB",
    "incB",
    "photoB",
    "beta",
    "arelB",
    "a1B",
    "PA",
    "m2A",
    "plxA",
    "plxB",
    "aw",
    "ew",
    "qw",
    "rwide",
    "vratio",
    "dist",
)
CONST = 0.5 * math.log(2.0 * math.pi)


def state_path(job):
    return ROOT / "tmp" / "retained" / (str(job["seed"]) + ".npz")


def allowed(law):
    return np.arange(16) if law == "U" else np.array(SLOW)


def score(a, C):
    L = np.linalg.cholesky(C)
    u = solve_triangular(L, a.T, lower=True, check_finite=False)
    return -0.5 * np.sum(u * u, axis=0) - np.log(L.diagonal()).sum() - len(L) * CONST


class TestBlock:
    """Full covariance with a shared 27-epoch test block and both earlier tracks."""

    def __init__(self):
        self.train = Model("g", threads=1, sky="gpGrid", early_b=True, omit_field=True)
        self.full = Model("g", threads=1, sky="gpGrid", early_b=False, omit_field=True)
        self.i, self.j = match(self.train, self.full)
        assert len(self.i) == 138 and len(self.j) == 27
        self.blocks = []
        for V, C in zip(self.full.d["covariance"], self.train.d["covariance"]):
            np.testing.assert_array_equal(V[np.ix_(self.i, self.i)], C)
            B = V[np.ix_(self.i, self.j)]
            G = np.linalg.solve(C, B)
            S = V[np.ix_(self.j, self.j)] - B.T @ G
            np.testing.assert_allclose(S, S.T, atol=5.0e-10)
            self.blocks.append((C, G, (S + S.T) * 0.5, V))

    def conditional(self, m, p, b, pred, late, sel, law, w):
        i, j = self.i, self.j
        ng = self.full.n
        ga = np.empty((len(p), ng))
        if m.n == ng:
            ga[:] = pred[:, :ng]
            assert late.shape == (len(p), 0)
        else:
            ga[:, i] = pred[:, : m.n]
            ga[:, j] = late
        a = self.full.d["observations"]
        residual = a[:, -1] - ga - a[:, 5] * b[:, (a[:, 0].astype(int) * 5 + 4)]
        u = residual[:, i]
        v = residual[:, j]
        ll0 = np.empty((len(p), 16))
        llc = np.empty_like(ll0)
        cm = np.empty((len(p), 16, len(j)))
        diag = np.empty((16, len(j)))
        worst = 0.0
        for k, (C, G, S, V) in enumerate(self.blocks):
            ll0[:, k] = score(u, C)
            cm[:, k, :] = v - u @ G
            llc[:, k] = score(cm[:, k, :], S)
            diag[k] = S.diagonal()
            check = score(residual[sel], V)
            worst = max(worst, np.max(abs(check - ll0[sel, k] - llc[sel, k])))
        assert worst < 1.0e-6, worst
        # Independently evaluate fixed-state likelihoods in the compiled model,
        # including RV, at every covariance choice. The Jacobian changes.
        trial = p[sel].copy()
        astrom = ll0 if m.n != ng else ll0 + llc
        native = []
        for k in range(16):
            trial[:, 27] = k
            _, aux, _ = m.run(trial, b[sel], 3, aux=True, over=pred[sel])
            native.append(aux[:, 2] - jac(m, trial) - m.n * CONST)
        err = np.max(abs(np.array(native).T - astrom[sel]))
        assert err < 1.0e-6, err
        use = allowed(law)
        weight = softmax(ll0[:, use], axis=1) * w[:, None]
        assert abs(weight.sum() - 1.0) < 1.0e-8
        # Training moments are for actual posterior prediction only. Full fits
        # never enter them. The second moment includes the conditional noise.
        if m.n == ng:
            first = second = np.zeros(len(j))
        else:
            first = np.einsum("ij,ijk->k", weight, cm[:, use])
            second = np.einsum("ij,ijk->k", weight, cm[:, use] ** 2 + diag[use][None])
            assert np.all(second > first * first)
        return (
            dict(grid0=ll0, held=llc, first=first, second=second),
            dict(block_err=worst, native_grid_err=err),
        )


def inspect(d, job, block, rerun_gravity=True):
    check_draws(d, job)
    st = status(d)
    seq = read(d.file.with_name(f"stages_{d.seed}.csv"))
    assert len(seq) == d.info["stages"] and float(seq[-1]["t"]) == 1.0
    assert np.all(np.diff([0.0] + [float(v["t"]) for v in seq]) > 0.0)
    logp = float(seq[-1]["logZ"])
    assert abs(logp - d.info["logZ_pilot"]) < 1.0e-10
    np.testing.assert_allclose(d.post.log(d.u), d.pilot, atol=2.0e-6, rtol=1.0e-9)
    corr = d.l - d.logref
    np.testing.assert_allclose(softmax(corr), d.w, rtol=1.0e-10, atol=1.0e-12)
    assert abs(logp + logsumexp(corr) - math.log(len(corr)) - d.info["logZ"]) < 1.0e-8
    idx, m, p, r, b, base = prepared(d)
    ref = proposal_predictions(m, p, b)
    with np.load(d.directfile) as a:
        field = a["field"]
        late = a["late"]
        diff = a["difference"]
        sel = a["check_rows"]
        stat = a["stat"]
        expected = a["pred"]
        err = a["error"]
        pred = np.ascontiguousarray(ref + diff)
        pred.ravel()[a["exceptional"]] = a["corrected"]
    np.testing.assert_allclose(pred[sel], expected, rtol=0.0, atol=1.0e-7)
    np.testing.assert_allclose(abs(ref - pred), abs(diff), atol=1.0e-8, rtol=0.0)
    ll, v, _ = m.run(p, b, 3, aux=True, over=pred)
    recompute = np.c_[
        ll - base,
        abs(diff[:, : m.n]).max(1),
        abs(diff[:, m.n :]).max(1),
        v[:, 2] - r[:, 2],
        v[:, 3] - r[:, 3],
    ]
    np.testing.assert_allclose(stat, recompute, atol=2.0e-7, rtol=0.0)
    dz, w, _ = d.weight(idx, stat)
    u = corr[idx] + recompute[:, 0]
    np.testing.assert_allclose(softmax(u), w, atol=1.0e-9, rtol=5.0e-7)
    assert abs(st["logW"] - logp - logsumexp(u) + math.log(len(corr))) < 1.0e-7
    other = pair(m, d.opt["early_b"])
    timing = schedule(other)
    a = np.c_[pred[:, : m.n], field, pred[:, m.n :]]
    ratio = ratio_test(m, other, p, b, a)
    checks = (
        controls(m, other, p[sel], b[sel], pred[sel], field[sel], late[sel], timing)
        if rerun_gravity
        else {}
    )
    val, _ = density(other, field)
    cond, diag = block.conditional(m, p, b, pred, late, sel, job["law"], w)
    t = table(p, r)
    if not d.post.nb:
        for q in ("qB", "m2B", "PB", "eB", "incB", "photoB", "beta", "arelB", "a1B"):
            t[q] = np.zeros(len(w))
    assert all(np.isfinite(t[k]).all() for k in FREE)
    wide_ok = (t["vratio"] < 1.0) & (t["ew"] <= 1.0) & (t["qw"] > 0.0)
    assert wide_ok.all() and np.isfinite(val).all()
    save_npz(
        state_path(job),
        w=w,
        parent=idx // d.r,
        value=val,
        cell=p[:, 27].astype(int),
        **cond,
        **{k: t[k] for k in FREE},
    )
    rec = dict(
        **job,
        **st,
        stages=len(seq),
        lineages=int(seq[-1]["lineages"]),
        n_checked=len(sel),
        max_ratio_error=ratio,
        max_stat_error=np.max(abs(stat - recompute)),
        max_position_change=np.max(stat[:, 1]),
        max_velocity_change=np.max(stat[:, 2]),
        max_loglike_change=np.max(abs(stat[:, 0])),
        **{"integration_" + str(i): a for i, a in enumerate(err.max(axis=0))},
        **diag,
        **checks,
    )
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--seeds", type=int, nargs="+")
    opts = ap.parse_args()
    assert opts.threads > 0
    check_inputs()
    save("isolation", list(isolation()))
    block = TestBlock()
    data = []
    if opts.seeds:
        assert set(opts.seeds) <= {j["seed"] for j in jobs()}
    for job in jobs():
        if opts.seeds and job["seed"] not in opts.seeds:
            continue
        d = Draws(getfile(job["name"], job["seed"]), opts.threads)
        info = inspect(d, job, block)
        data.append(info)
        print(
            "verified",
            len(data),
            d.name,
            d.seed,
            info["n_used"],
            info["max_ratio_error"],
            info["block_err"],
            flush=True,
        )
    if opts.seeds:
        return
    save("fits", data)
    print(
        "Verified",
        len(data),
        sum(r["n_used"] for r in data),
        "states and",
        sum(r["n_checked"] for r in data),
        "trajectories",
    )


if __name__ == "__main__":
    main()
