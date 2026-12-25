"""Within-night search for rapid A minus B velocity changes in Luhman 16.

Contiguous pairs share a night. Remove a separate intercept (or a separate
line or activity model) in each night. Test coherence by flipping entire
nights, including any within-night correlated variation, and enumerating
all distinct signs up to a global reversal. This test is conditional on
independent, sign-symmetric nightly excursions around the nuisance model.
"""
from collections import defaultdict

import numpy as np
from scipy.stats import qmc

import luhman
from inventory import read, save
from lcr_test import center
from orbits import KM, MJ, TAU, YR, projected

ROT = [5.28, 6.94, 2.50]


def obs():
    meta = defaultdict(list)
    for r in read("input/lcr.csv"):
        if r["chip"] == "1":
            meta[r["pair_id"]].append(r)
    m = read("results/lcr_pairs.csv")
    t = np.array([center([float(r["bjd_tdb"]) for r in meta[a["pair_id"]]]) for a in m])
    dt = np.array([[float(r["exptime"]) for r in meta[a["pair_id"]]] for a in m]) / 86400.0
    assert t.shape == (len(m), 2)
    assert np.max(abs(t.mean(axis=1) - center([float(r["bjd_tdb"]) for r in m]))) < 1e-6
    p, d = luhman.load()
    predicted = lambda t: projected(p[9:13], t, p[0] * YR, p[1], -p[2] / p[0], p[8])[0]
    sign = np.sign(np.mean(predicted(t)))
    binary = sign * predicted(t).mean(axis=1)
    y = np.array([float(r["dv"]) for r in m]) - binary
    # With few orders the internal scatter is noisy. Test equal weights too.
    err = np.array([max(0.20, float(r["scatter"]) / np.sqrt(int(r["n"]) - 1)) for r in m])
    g = np.array([int(r["night"]) for r in m])
    table = []
    for i, r in enumerate(m):
        table.append(
            dict(
                **r,
                tcb1=t[i, 0],
                tcb2=t[i, 1],
                exposure1_d=dt[i, 0],
                exposure2_d=dt[i, 1],
                binary_kms=binary[i],
                resid_kms=y[i],
                weight_error_kms=err[i]
            )
        )
    save("results/lcr_fast_pairs.csv", table)
    return t, dt, y, err, g, d


def basis(t, dt, freq):
    a = freq[:, None, None] * t[None, :, :] * TAU
    window = np.sinc(freq[:, None, None] * dt[None, :, :])
    return np.stack([(np.cos(a) * window).mean(axis=2), (np.sin(a) * window).mean(axis=2)], axis=2)


class NightModel:
    def __init__(self, t, dt, y, err, group, mode):
        self.t, self.dt = t, dt
        self.val = y
        self.groups = group
        sigma = np.ones_like(err) * 0.30 if mode == "equal" else err
        labels = np.unique(group)
        self.labels = labels
        # The cluster variant keeps a single sign for adjacent nights
        # separated by no more than two days. Offsets remain nightly.
        if mode == "cluster":
            index = np.r_[0, np.cumsum(np.diff(labels) > 2)]
            block = index[np.searchsorted(labels, group)]
            self.window = (np.unique(index)[:, None] == block).astype(float)
        else:
            self.window = (labels[:, None] == group).astype(float)
        self.blocks = len(self.window)
        self.proj = np.zeros((len(y), len(y)))
        # Fit only linearly independent parameters. Short nights can have
        # exactly no information left in the rotation sensitivity check.
        for label in labels:
            mask = group == label
            cols = [np.ones(mask.sum())]
            if mode == "trend":
                cols += [(t[mask].mean(axis=1) - t[mask].mean()) * 24.0]
            if mode == "rotation":
                rr = basis(t[mask], dt[mask], 24.0 / np.array(ROT))
                cols.extend(rr.transpose(0, 2, 1).reshape(2 * len(ROT), -1))
            X = np.stack(cols, axis=1) / sigma[mask, None]
            U, D, V = np.linalg.svd(X, full_matrices=False)
            u = U[:, D > 1.0e-9 * D[0]]
            self.proj[np.ix_(mask, mask)] = (np.eye(mask.sum()) - u @ u.T) / sigma[None, mask]
        self.y = self.proj @ y
        self.df = np.linalg.matrix_rank(self.proj)
        self.resid = self.window * self.y
        self.signs = 1.0 - 2 * (
            (np.arange(2 ** (self.blocks - 1))[:, None] >> np.arange(self.blocks)[None, :]) & 1
        )
        self.mode = mode
        self.null = float(self.y @ self.y)
        assert np.allclose(self.resid.sum(axis=0), self.y)

    def test(self, f):
        X = self.proj @ basis(self.t, self.dt, f)
        N = X.transpose(0, 2, 1) @ X
        inv = np.linalg.inv(N)
        cross = X.transpose(0, 2, 1) @ self.resid.T
        u = cross @ self.signs.T
        sc = np.sum((inv @ u) * u, axis=1)
        a = (inv @ u[:, :, 0, None])[:, :, 0]
        assert np.allclose(sc[:, 0], np.sum((X @ a[:, :, None]) ** 2, axis=(1, 2)), atol=1.0e-8)
        return sc, a, inv, cross

    def scan(self, f):
        grid = []
        rank = []
        mx = np.zeros(len(self.signs))
        for i in range(0, len(f), 320):
            r = f[i : i + 320]
            s, a, inv, cross = self.test(r)
            mx = np.maximum(mx, np.max(s, axis=0))
            grid.append(
                np.stack(
                    [
                        s[:, 0],
                        np.linalg.norm(a, axis=1),
                        np.mean(s >= s[:, 0, None] - 1e-10, axis=1),
                    ],
                    axis=1,
                )
            )
        scores = np.concatenate(grid)
        j = np.argmax(scores[:, 0])
        stat, K, local = scores[j]
        assert abs(mx[0] - stat) < 1e-8
        p = np.mean(mx >= stat - 1.0e-9)
        crit = np.sort(mx)[int(np.ceil(0.99 * len(mx))) - 1]
        peak = dict(
            mode=self.mode,
            n_pairs=len(self.val),
            n_nights=len(self.labels),
            blocks=self.blocks,
            dof0=self.df,
            chi0=self.null,
            nfreq=len(f),
            trial_signs=len(mx),
            period_d=1.0 / f[j],
            hours=24.0 / f[j],
            K_kms=K,
            gain=stat,
            threshold_99=crit,
            local_sign_p=local,
            global_sign_p=p,
        )
        selected = []
        for order, k in enumerate(np.argsort(-scores[:, 0])):
            if selected and np.min(abs(f[k] - f[selected])) < 1.0 / np.ptp(self.t):
                continue
            selected.append(k)
            if len(selected) == 8:
                break
        for place, k in enumerate(selected):
            rank.append(
                dict(
                    mode=self.mode,
                    rank=place + 1,
                    period_d=1.0 / f[k],
                    hours=24.0 / f[k],
                    K_kms=scores[k, 1],
                    gain=scores[k, 0],
                    local_sign_p=scores[k, 2],
                    global_sign_p=np.mean(mx >= scores[k, 0] - 1e-9),
                )
            )
        for hours in [] if self.mode == "rotation" else ROT:
            s, a, inv, cross = self.test(np.array([24.0 / hours]))
            rank.append(
                dict(
                    mode=self.mode,
                    rank="rotation diagnostic",
                    period_d=hours / 24.0,
                    hours=hours,
                    K_kms=np.linalg.norm(a),
                    gain=s[0, 0],
                    local_sign_p=np.mean(s >= s[0, 0] - 1e-10),
                    global_sign_p=np.mean(mx >= s[0, 0] - 1e-9),
                )
            )
        self.crit = crit
        return peak, rank, scores, mx

    def inject(self, masses):
        # Random sign draws from the real nightly residuals and isotropic
        # orientations. Test the gain at the injected period against the
        # global threshold of this fixed data set. No recovery claim.
        periods = np.array([0.25, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0])
        s, a, H, G = self.test(1.0 / periods)
        points = qmc.Sobol(3, scramble=True, seed=85992).random_base2(13)
        ci, ph, idx = points.T
        si = np.sqrt(1.0 - ci * ci)
        ang = ph * TAU
        unit = np.stack([si * np.cos(ang), si * np.sin(ang)])
        jitter = G @ self.signs[(idx * len(self.signs)).astype(int)].T
        N = np.linalg.inv(H)
        out = []
        for h, M in zip("AB", masses):
            for mass in [0.01, 0.03, 0.1, 0.1793, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
                k = TAU * KM * (M / MJ * (periods / YR) ** 2) ** (1.0 / 3.0) / periods * mass / M
                a = jitter + (N @ unit) * k[:, None, None]
                sc = np.sum((H @ a) * a, axis=1)
                pr = np.mean(sc > self.crit, axis=1)
                for i, P in enumerate(periods):
                    out.append(
                        dict(
                            mode=self.mode,
                            host=h,
                            total_mj=M,
                            period_d=P,
                            mass_mj=mass,
                            K_edge_kms=k[i],
                            fraction=pr[i],
                            samples=len(ci),
                            threshold=self.crit,
                        )
                    )
        return out


def main():
    t, dt, y, err, g, d = obs()
    freq = np.linspace(
        1.0 / 10.0, 1.0 / 0.15, 1 + int(np.ceil((1.0 / 0.15 - 1.0 / 10.0) * np.ptp(t) * 8))
    )
    peaks = []
    ranks = []
    power = []
    byfreq = {}
    nulls = {}
    for mode in ["night", "equal", "trend", "rotation", "cluster"]:
        obj = NightModel(t, dt, y, err, g, mode)
        z, top, grid, mx = obj.scan(freq)
        print(z, flush=True)
        peaks.append(z)
        ranks.extend(top)
        byfreq[mode] = grid[:, 0]
        nulls[mode] = mx
        if mode in ("night", "trend"):
            power += obj.inject(d["masses"])
    save("results/lcr_fast.csv", peaks)
    save("results/lcr_fast_peaks.csv", ranks)
    save("results/lcr_fast_power.csv", power)
    save(
        "results/lcr_fast_null.csv",
        [dict(id=i, **{k: v[i] for k, v in nulls.items()}) for i in range(len(mx))],
    )
    save(
        "results/lcr_fast_curve.csv",
        [dict(frequency=f, **{k: v[i] for k, v in byfreq.items()}) for i, f in enumerate(freq)],
    )


if __name__ == "__main__":
    main()
