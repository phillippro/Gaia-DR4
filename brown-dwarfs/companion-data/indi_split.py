"""Independent fits of the epsilon Indi Gaia and relative imaging series.

Fit the wide orbit separately on each side. Use no Gaia position, mass ratio,
distance or kinematics in the relative fit. Relative astrometry alone constrains
Bb minus Ba and is exactly degenerate in host. Test each absolute assignment
with the corresponding sign, retaining all four sky coefficients in transfer.
"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import least_squares

from fors_orbit import Projected
from indi_follow import make, visits
from indi_model import BOUNDS, START, physical
from inventory import read, save
from orbit_bounds import orientations, support
from satellite import HOSTS, YEAR, jacobian, reflex, template, time_blocks

DRAWS = 4095


@dataclass
class Estimate:
    theta: np.ndarray
    c: np.ndarray
    residual: np.ndarray

    @property
    def chi2(self):
        return float(self.residual @ self.residual)


class Channel:
    def __init__(self, m, relative):
        self.m = m
        self.relative = relative
        self.name = "images" if relative else "Gaia"
        self.nonlinear = 3 if relative else 4
        if relative:
            self.ix = np.setdiff1d(np.arange(m.ng, len(m.y)), m.empty)
            self.y = m.y[self.ix] / m.sigma[self.ix]
        else:
            assert len(m.n) == 0
            self.ix = np.arange(m.ng)
            self.y = m.whiten(m.y)
        self.blocks = np.unique(time_blocks(m)[self.ix], return_inverse=True)[1]
        self.null = self.fit()
        j = self.derivative()
        assert np.linalg.matrix_rank(j) == j.shape[1]
        self.basis = np.linalg.qr(j)[0]
        self.dof = len(self.y) - j.shape[1]
        self.leverage = np.sum(self.basis ** 2, axis=1)
        assert self.leverage.max() < 1.0
        self.r = self.project(self.null.residual)
        observed = self.ix if relative else self.ix[m.g.host.to_numpy() != "depth"]
        self.span = np.ptp(m.year[observed]) * YEAR
        self.measured = len(observed)
        if self.relative:
            assert self.dof == 2 * 43 + 15 - 7
        else:
            ref = m.fit()
            np.testing.assert_allclose(self.null.chi2, ref.white @ ref.white, atol=1.0e-6)
            assert self.dof == ref.dof

    def matrix(self, x):
        if self.relative:
            # The mass ratio affects the absolute rows only. Drop all those
            # rows, their columns and the distance tie from the image fit.
            a = self.m.design(np.r_[x, 0.75])[self.ix, 5:9]
            return a / self.m.sigma[self.ix, None]
        return self.m.whiten(self.m.design(x))

    def project(self, a):
        return a - self.basis @ (self.basis.T @ a)

    def derivative(self):
        c = self.null.c
        x = self.null.theta
        cols = []
        for j, d in enumerate([1.0e-5, 1.0e-6, 1.0e-5, 1.0e-6][: len(x)]):
            u = np.zeros_like(x)
            u[j] = d
            cols.append(((self.matrix(x + u) - self.matrix(x - u)) @ c) / (2 * d))
        return np.column_stack(cols + [self.matrix(x)])

    def waves(self, host, periods):
        a = template(self.m, host, periods)
        if self.relative:
            return a[:, self.ix, :] / self.m.sigma[self.ix][None, :, None]
        z = self.m.whiten(a.transpose(1, 0, 2).reshape(len(self.y), -1))
        return z.reshape(len(self.y), -1, 4).transpose(1, 0, 2)

    def fit(self, signal=None, shape=None):
        y = self.y if signal is None else self.y - signal
        n = self.nonlinear
        x0 = self.null.theta if hasattr(self, "null") else START[:n]

        def residual(x, full=False):
            a = self.matrix(x)
            if shape is not None:
                a = np.column_stack((a, shape))
            c, _, rank, _ = np.linalg.lstsq(a, y, rcond=None)
            assert rank == a.shape[1]
            r = y - a @ c
            return Estimate(x, c, r) if full else r

        opt = least_squares(
            residual,
            x0,
            bounds=tuple(v[:n] for v in BOUNDS),
            x_scale=np.array([1, 0.1, 1, 0.1])[:n],
            ftol=1.0e-11,
            xtol=1.0e-12,
            gtol=1.0e-9,
            max_nfev=300,
        )
        if not opt.success:
            raise RuntimeError(opt.message)
        return residual(opt.x, True)

    def fit_at(self, host, day):
        w = self.waves(host, [day])[0]
        est = self.fit(shape=w)
        return est.c[-4:], self.null.chi2 - est.chi2

    def project_many(self, w):
        a = self.project(w.transpose(1, 0, 2).reshape(len(self.y), -1))
        return a.reshape(len(self.y), -1, 4).transpose(1, 0, 2)


def group_trials(c, p, seed):
    hosts = ("Bb",) if c.relative else HOSTS
    # Relative sign cancels exactly in the score. Search one image series.
    if c.relative:
        np.testing.assert_allclose(c.waves("Ba", p[:12]), -c.waves("Bb", p[:12]), atol=1.0e-11)
    q = []
    for h in hosts:
        w = c.project_many(c.waves(h, p))
        v, r = np.linalg.qr(w)
        assert np.min(np.abs(np.diagonal(r, axis1=1, axis2=2))) > 1.0e-8
        q.append(v.transpose(0, 2, 1).astype(np.float32))
    bank = np.ascontiguousarray(q).reshape(-1, len(c.y))

    def scores(y):
        d = bank @ np.ascontiguousarray(y, dtype=np.float32)
        return np.square(d).reshape(len(hosts), len(p), 4, -1).sum(axis=2)

    obs = scores(c.r[:, None])[:, :, 0]
    rng = np.random.default_rng(seed)
    out = []
    null = []
    for noise in ("wild", "gaussian"):
        if noise == "wild":
            sign = rng.choice([-1.0, 1.0], (c.blocks.max() + 1, DRAWS))
            errors = sign[c.blocks] * (c.null.residual / np.sqrt(1.0 - c.leverage))[:, None]
        else:
            errors = rng.standard_normal((len(c.y), DRAWS))
        peaks = np.concatenate(
            [scores(errors[:, j : j + 96]).max(axis=(0, 1)) for j in range(0, DRAWS, 96)]
        )
        for j, g in enumerate(peaks):
            null.append(dict(source=c.name, noise=noise, draw=j + 1, gain=g))
        for h, s in zip(hosts, obs):
            i = int(np.argmax(s))
            above = int(np.count_nonzero(peaks >= s[i]))
            out.append(
                dict(
                    source=c.name,
                    host="Bb-Ba" if c.relative else h,
                    noise=noise,
                    period=p[i],
                    gain=s[i],
                    n=DRAWS,
                    above=above,
                    p=(above + 1.0) / (DRAWS + 1.0),
                    nfreq=len(p),
                    threshold=float(np.quantile(peaks, 0.99, method="higher")),
                )
            )
    return out, null, obs


def transfer(key, host, p, train, test):
    vec, gain = train.fit_at(host, p)
    alt, free = test.fit_at(host, p)
    w = test.waves(host, [p])[0]
    pred = w @ vec
    null = test.null.chi2
    fixed = test.fit(signal=pred)
    # Allow a signed multiple only as a diagnostic of the alignment.
    scale = test.fit(shape=pred)
    v = test.project(pred)
    sigsq = v @ v
    response = float(v @ test.r / sigsq)
    drift = fixed.chi2 - null
    return dict(
        selection=key,
        host=host,
        period=p,
        source=train.name,
        target=test.name,
        gain_train=gain,
        change_test=drift,
        gain_test_free=free,
        fixed_vs_free=drift + free,
        scale=scale.c[-1],
        scale_se=1.0 / np.sqrt(sigsq),
        linear_scale=response,
        linear_change=sigsq * (1.0 - 2.0 * response),
        gain_scaled=null - scale.chi2,
        axis_train=np.linalg.norm(vec.reshape(2, 2), 2),
        axis_test=np.linalg.norm(alt.reshape(2, 2), 2),
        cos_E=vec[0],
        sin_E=vec[1],
        cos_N=vec[2],
        sin_N=vec[3],
    )


def same_orbit(a, b, host, p):
    """Fit a common four-vector and otherwise unrelated long-period solutions."""
    y = np.r_[a.y, b.y]
    w = np.vstack([c.waves(host, [p])[0] for c in (a, b)])
    n = a.nonlinear
    z = b.nonlinear
    x0 = np.r_[a.null.theta, b.null.theta]
    bounds = tuple(np.r_[v[:n], v[:z]] for v in BOUNDS)
    scale = np.array([1.0, 0.1, 1.0, 0.1])

    def residual(x):
        X = np.column_stack((block_diag(a.matrix(x[:n]), b.matrix(x[n:])), w))
        coef, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
        assert rank == X.shape[1]
        return y - X @ coef

    fit = least_squares(
        residual,
        x0,
        bounds=bounds,
        x_scale=np.r_[scale[:n], scale[:z]],
        ftol=1.0e-11,
        xtol=1.0e-12,
        gtol=1.0e-9,
        max_nfev=300,
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    return a.null.chi2 + b.null.chi2 - 2.0 * fit.cost


def covariance(x, t, ya, yb):
    """Vectorized linear normal equations for two disjoint measurements."""
    xt = x.transpose(0, 2, 1)
    tt = t.transpose(0, 2, 1)
    a = xt @ x
    b = tt @ t
    u = (xt @ ya)[:, :, None]
    v = (tt @ yb)[:, :, None]
    left = np.linalg.solve(a, u)
    right = np.linalg.solve(b, v)
    joint = np.linalg.solve(a + b, u + v)
    penalty = left - right
    precision = np.linalg.inv(np.linalg.inv(a) + np.linalg.inv(b))
    distance = np.sum(penalty * (precision @ penalty), axis=(1, 2))
    ga = np.sum(left * u, axis=(1, 2))
    gb = np.sum(right * v, axis=(1, 2))
    together = np.sum(joint * (u + v), axis=(1, 2))
    np.testing.assert_allclose(ga + gb - together, distance, atol=1.0e-8)
    return left, ga, gb, together, distance


def compare(model, gaia, images, moves):
    """Separate amplitude transfer, agreement and single-system constraints."""
    out = []
    fit = model.fit()
    ref = physical(fit.p)
    q = np.linalg.qr(jacobian(model, fit.p))[0]
    n = 96
    angles = orientations(n)
    inflate = 1.0 / np.cos(0.5 * np.pi / n) ** 2
    seen = set()
    for row in moves:
        host = row["host"]
        p = row["period"]
        if (host, p) in seen:
            continue
        seen.add((host, p))
        x = gaia.project_many(gaia.waves(host, [p]))
        t = images.project_many(images.waves(host, [p]))
        _, ga, gb, joint, tension = covariance(x, t, gaia.r, images.r)
        common = same_orbit(gaia, images, host, p)
        w = template(model, host, [p])[0]
        one = model.fit(fit.p[:4], extra=w)
        gain = fit.white @ fit.white - one.white @ one.white
        k = reflex(p, 1.0, ref["mass_" + host], ref["parallax"])
        z = model.whiten(w)
        z -= q @ (q.T @ z)
        y = fit.white - q @ (q.T @ fit.white)
        caps = {}
        for key, design, r in [("gaia", x[0], gaia.r), ("images", t[0], images.r), ("full", z, y)]:
            coef, edge, _, axis = support(design, r, angles, inflate)
            caps["axis_" + key + "_99"] = axis
            caps["mj_" + key + "_99"] = axis / k
            caps["mj_" + key + "_best"] = np.linalg.norm(coef.reshape(2, 2), 2) / k
            if key == "full":
                limit = model.fit(one.p[:4], data=model.y - w @ edge)
                edge_delta = limit.white @ limit.white - one.white @ one.white
        separate = row["gain_train"] + row["gain_test_free"]
        out.append(
            dict(
                selection=row["selection"],
                host=host,
                period=p,
                gaia_gain=ga[0],
                images_gain=gb[0],
                shared_gain=joint[0],
                tension=tension[0],
                nonlinear_separate=separate,
                nonlinear_shared=common,
                nonlinear_tension=separate - common,
                full_gain=gain,
                mas_per_mj=k,
                edge_delta=edge_delta,
                **caps
            )
        )
    save("results/indi_split_agreement.csv", out)
    for r in out:
        print(
            r["selection"],
            r["host"],
            round(r["period"], 4),
            "agreement, common gain, full gain, full limit",
            np.round(
                [
                    r[k]
                    for k in ("nonlinear_tension", "nonlinear_shared", "full_gain", "mj_full_99")
                ],
                4,
            ),
            flush=True,
        )


def vicinity(host, day, train, test):
    """Sensitivity to frequency within one local Fourier width on each side.

    This deliberately uses the training likelihood only for neighbourhood
    selection. Conditioning on a peak is not significance calibration.
    """
    f = np.linspace(
        max(1 / 180.0, 1 / day - 1 / train.span), min(0.1, 1 / day + 1 / train.span), 257
    )
    periods = 1.0 / np.unique(np.r_[f, 1 / day])
    x = train.project_many(train.waves(host, periods))
    t = test.project_many(test.waves(host, periods))
    b, gain, gb, joint, tension = covariance(x, t, train.r, test.r)
    predicted = (t @ b)[:, :, 0]
    delta = np.sum(predicted ** 2, axis=1) - 2.0 * (predicted @ test.r)
    return [
        dict(
            source=train.name,
            host=host,
            grid_peak=day,
            period=p,
            gain=u,
            below_local_max=gain.max() - u,
            change_test=v,
            gain_test=free,
            shared_gain=c,
            tension=d,
        )
        for p, u, v, free, c, d in zip(periods, gain, delta, gb, joint, tension)
    ]


def main():
    optical = [r for r in read("results/fors_epochs.csv") if r["accepted"] == "True"]
    model = Projected(visits(), optical)
    images = Channel(model, True)
    gaia = Channel(make([], part="gaia"), False)
    span = np.ptp(model.year) * YEAR
    periods = 1.0 / np.linspace(1.0 / 180.0, 0.1, 1 + int(np.ceil(6 * span * (0.1 - 1.0 / 180.0))))
    binary = []
    searches = []
    trials = []
    scores = []
    for j, c in enumerate([gaia, images]):
        e = c.null
        binary.append(
            dict(
                source=c.name,
                n=len(c.y),
                measured=c.measured,
                dof=c.dof,
                groups=c.blocks.max() + 1,
                period=e.theta[0],
                ecc=e.theta[1],
                tp=e.theta[2],
                q="" if c.relative else e.theta[3],
                chi2=e.chi2,
                reduced=e.chi2 / c.dof,
                span_days=c.span,
            )
        )
        print(binary[-1], flush=True)
        rows, draws, obs = group_trials(c, periods, 49221 + j)
        scores.extend(obs)
        searches.extend(rows)
        trials.extend(draws)
        print(c.name, [(u["host"], round(u["period"], 5), u["p"]) for u in rows], flush=True)
    save("results/indi_split_binary.csv", binary)
    save("results/indi_split_search.csv", searches)
    save("results/indi_split_null.csv", trials)
    save(
        "results/indi_split_grid.csv",
        [dict(period=p, Gaia_Ba=a, Gaia_Bb=b, relative=r) for p, a, b, r in zip(periods, *scores)],
    )
    moves = []
    local = []
    for r in searches:
        if r["noise"] != "wild":
            continue
        train, test = (gaia, images) if r["source"] == "Gaia" else (images, gaia)
        for h in HOSTS if train.relative else [r["host"]]:
            moves.append(transfer(train.name, h, r["period"], train, test))
            local.extend(vicinity(h, r["period"], train, test))
    # Joint peaks use both streams for selection. Transfers at these
    # periods are descriptive only and cannot confirm the discovery.
    for r in read("results/fors_search.csv"):
        if r["lo"] == "10" and r["noise"] == "wild":
            for a, b in [(gaia, images), (images, gaia)]:
                moves.append(transfer("joint", r["host"], float(r["period"]), a, b))
    save("results/indi_split_transfer.csv", moves)
    save("results/indi_split_local.csv", local)
    compare(model, gaia, images, moves)
    for u in moves:
        print(
            u["selection"],
            u["host"],
            u["source"],
            u["target"],
            np.round(
                [
                    u[k]
                    for k in [
                        "period",
                        "gain_train",
                        "change_test",
                        "gain_test_free",
                        "scale",
                        "scale_se",
                    ]
                ],
                4,
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
