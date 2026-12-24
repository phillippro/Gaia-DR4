"""Paired real-window perturbations and their local response, A and B separately.

The Gaia centroiding pipeline is not rerun. As in the pilot, use the
*change* of an analytic one-star fit as a proxy for the change in the
released centroid. Compare with perfect geometric anchoring and the
two-source empirical estimator on its own. Never use the proxy as data.
"""
import argparse
import numpy as np
from observations import b, CACHE, OUT
from profiles import fit, profile
from reduce import Q, mask_size, offsets, transits
from predict import design, observed, projected, PERIODS

METHODS = ("proxy", "geometric", "double", "analytic")


class Experiment:
    def __init__(self):
        self.d = d = dict(np.load(CACHE / "windows.npz"))
        self.params = p = dict(np.load(CACHE / "positions.npz"))
        self.templates = dict(np.load(CACHE / "templates.npz"))
        self.real = r = observed()
        assert transits(d) == list(r["transit_id"])
        self.index = [np.flatnonzero(d["tid"] == tid) for tid in r["transit_id"]]
        self.base = d["u"] + d["w"] * (p["empirical"][:, 0] - p["emp_single"][:, 0])
        np.testing.assert_allclose(self.bin(self.base), r["empirical"], rtol=0, atol=1e-7)
        self.Q = np.linalg.qr(design(r))[0]
        self.grid = []
        for m in (6, 12):
            I = mask_size(d, m)
            dx, dy = offsets(d, I, m, "catalogue")
            xx, yy, sx, sy, amp, _ = p["empirical"][I].T[:, :, None, None]
            xx = np.arange(18)[None, :, None] - xx
            yy = np.arange(m)[None, None, :] - yy
            self.grid.append((m, I, dx, dy, xx, yy, sx, sy, amp))

    def bin(self, y):
        return np.stack([np.median(y[..., j], axis=-1) for j in self.index], axis=-1)

    def residualize(self, y):
        return y - (y @ self.Q) @ self.Q.T

    def inject(self, al, ac, star):
        """Shift the component in detector coordinates, retain the actual noise."""
        if star not in ("A", "B"):
            raise ValueError(star)
        d = self.d
        estimates = np.empty((3, len(self.base)))
        for m, I, dx, dy, xx, yy, sx, sy, amp in self.grid:
            gen = self.templates[f"holdout{m}"]
            ps = self.templates[f"train{m}"]
            if star == "B":
                xx = xx - dx[:, None, None]
                yy = yy - dy[:, None, None]
                amp = amp * Q
            du = (al[I] / d["w"][I])[:, None, None]
            dv = (ac[I] / (176.8 * 12 / m))[:, None, None]
            change = amp * (
                profile(gen, (xx - du) / sx, (yy - dv) / sy) - profile(gen, xx / sx, yy / sy)
            )
            Z = d["Z"][I, :, :m] + change
            Z = Z / Z.sum((1, 2))[:, None, None]
            for k, (ref, model, q) in enumerate(
                (("emp_single", ps, 0.0), ("empirical", ps, Q), ("analytic_single", None, 0.0))
            ):
                p, _ = fit(Z, d["cx"][I], dx, dy, model, q)
                estimates[k, I] = (p[:, 0] - self.params[ref][I, 0]) * d["w"][I]
        one, two, anchor = estimates
        return np.stack((anchor + two - one, (al if star == "A" else 0.0) + two - one, two, anchor))

    def jacobian(self, step=0.4):
        z = np.zeros_like(self.base)
        assert np.max(abs(self.inject(z, z, "A"))) < 2e-7
        responses = []
        for star in ("A", "B"):
            for u, v in ((z + step, z), (z, z + step)):
                delta = (self.inject(u, v, star) - self.inject(-u, -v, star)) / (2 * step)
                print("derivative", star, np.round(np.median(delta, axis=1), 4), flush=True)
                responses.append(delta)
        jac = np.stack(responses).reshape(2, 2, len(METHODS), -1)
        np.save(CACHE / "response.npy", jac)
        return jac

    def linear(self, al, ac, J):
        """CCD response to a common displacement per transit. Re-take medians."""
        out = np.empty_like(al)
        for i, ind in enumerate(self.index):
            out[:, i] = (
                np.median(
                    self.base[ind] + al[:, i, None] * J[0, ind] + ac[:, i, None] * J[1, ind], axis=1
                )
                - self.real["empirical"][i]
            )
        return out

    def direct(self, jac, n=24):
        rows = []
        cache = []
        for period in PERIODS:
            rng = np.random.default_rng(2718 + period)
            a = np.load(CACHE / f"rv_trend_{period}_79.npy")[:n]
            ci = rng.uniform(-1, 1, n)
            node = rng.uniform(0, b.TAU, n)
            al, ac, alpha = projected(a, ci, node, b.EPOCH + b.YEAR * self.d["t"], self.d["h"])
            u, v, _ = projected(a, ci, node, self.real["bjd_tcb"], self.real["h"])
            for k in range(n):
                input_al = self.residualize(u[k])
                for side, star in enumerate(("A", "B")):
                    # Equal-displacement counterfactuals on B are a leakage check,
                    # not predictions for the short-period companion.
                    if side and k >= n // 2:
                        continue
                    raw = self.inject(al[k], ac[k], star)
                    y = self.bin(self.base + raw) - self.real["empirical"]
                    for j, name in enumerate(METHODS):
                        appr = self.linear(u[k : k + 1], v[k : k + 1], jac[side, :, j])[0]
                        direct = self.residualize(y[j])
                        rms = lambda s: np.sqrt(np.mean(s * s))
                        rows.append(
                            dict(
                                P=period,
                                trial=k,
                                star=star,
                                anchor=name,
                                alpha_mas=alpha[k],
                                input_rms_mas=rms(u[k]),
                                remaining_rms_mas=rms(input_al),
                                remaining_fraction=np.linalg.norm(input_al) / np.linalg.norm(u[k]),
                                gain=direct @ input_al / (input_al @ input_al),
                                response_rms_mas=rms(direct),
                                off_template_rms_mas=rms(
                                    direct - input_al * (direct @ input_al) / (input_al @ input_al)
                                ),
                                approximation_rms_mas=rms(self.residualize(y[j] - appr)),
                            )
                        )
                    cache.append(np.r_[period, k, side, u[k], y[0]])
                if k % 4 == 3:
                    print("direct", period, k + 1, flush=True)
                    b.write_table(OUT / "paired_shifts.tsv", rows)
                    np.save(CACHE / "direct_shifts.npy", cache)
        b.write_table(OUT / "paired_shifts.tsv", rows)
        np.save(CACHE / "direct_shifts.npy", cache)
        return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trials", type=int, default=24)
    p.add_argument("--reuse-derivatives", action="store_true")
    o = p.parse_args()
    ex = Experiment()
    jac = np.load(CACHE / "response.npy") if o.reuse_derivatives else ex.jacobian()
    ex.direct(jac, o.trials)
