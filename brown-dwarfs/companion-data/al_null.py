"""Circular period searches on AL 189 B, including nuisance-refitted null trials."""
import numpy as np

from aljoint import Fit
from inventory import save


def search(f, tag, seed, ntrial=32767, wide=False, oversample=8):
    rng = np.random.default_rng(seed)
    keep = f.part != "A"
    # For null calibration the primary fixes the distance. Comparing the B
    # and infrared fits avoids adding many nearly noiseless primary visits.
    assert keep.all()
    n = len(f.t)
    span = np.ptp(f.t)
    freq = np.linspace(
        1 / 2000.0, 1 / 300.0, int(np.ceil(span * (1.0 / 300.0 - 1.0 / 2000.0) * oversample)) + 1
    )
    windows = [("300 to 2000", freq, ntrial)]
    if wide:
        high = np.linspace(
            1 / 300.0, 1.0 / 10.0, int(np.ceil(span * (1.0 / 10.0 - 1.0 / 300.0) * oversample)) + 1
        )[1:]
        windows.append(("10 to 300", high, min(8191, ntrial)))
    z = rng.standard_normal((n, ntrial))
    a = f.r[:, None] * rng.choice([-1.0, 1.0], (f.g.max() + 1, ntrial))[f.g]
    sims = np.ascontiguousarray(np.column_stack([f.r, a, z]).astype("f4"))
    # Refit every nuisance in every trial. Test both absolute gain and
    # fraction of the refitted null sum of squares explained by the orbit.
    norm = np.sum((sims - f.Q @ (f.Q.T @ sims)) ** 2, axis=0)
    grid = []
    out = []
    base = {}
    for win, fr, draws in windows:
        ix = np.r_[0 : draws + 1, 1 + ntrial : 1 + ntrial + draws]
        Y = np.ascontiguousarray(sims[:, ix])
        scores = np.zeros(len(ix))
        peak = 0.0
        period = None
        for j in range(0, len(fr), 48):
            p = 1.0 / fr[j : j + 48]
            X = f.R @ f.basis(p[:, None])
            q = np.linalg.qr(X)[0].transpose(0, 2, 1).reshape(-1, n).astype("f4")
            obs = q @ Y
            g = np.sum(obs.reshape(len(p), 4, -1) ** 2, axis=1)
            scores = np.maximum(scores, g.max(axis=0))
            if g[:, 0].max() > peak:
                peak = g[:, 0].max()
                period = p[g[:, 0].argmax()]
            grid.extend(dict(model=tag, window=win, period_d=k, gain=v) for k, v in zip(p, g[:, 0]))
        sets = [(win, scores, period)]
        if win.startswith("300"):
            base = (scores, period)
        else:
            val, bp = base
            early = val[ix]
            sets.append(
                ("10 to 2000", np.maximum(early, scores), period if scores[0] > early[0] else bp)
            )
        for label, test, p in sets:
            for method, arr in [("gain", test), ("fraction", test / norm[ix])]:
                for kind, v in [("wild", arr[1 : draws + 1]), ("Gaussian", arr[draws + 1 :])]:
                    k = int(np.sum(v >= arr[0]))
                    out.append(
                        dict(
                            model=tag,
                            window=label,
                            statistic=method,
                            period_d=p,
                            n=n,
                            groups=int(f.g.max() + 1),
                            noise=kind,
                            peak=arr[0],
                            critical=np.quantile(v, 0.99),
                            exceed=k,
                            draws=draws,
                            fap=(1 + k) / (1 + draws),
                            seed=seed,
                        )
                    )
    return out, grid


def run():
    rows = []
    grid = []
    for i, (name, args, wide) in enumerate(
        [
            ("Gaia", dict(sample="B"), True),
            ("IR", dict(sample="ir"), False),
            ("joint", dict(sample="B+ir"), True),
            ("conservative", dict(sample="B+ir", gaia_err="null", rho=0.5), False),
            ("equal", dict(sample="B+ir", err="constant"), False),
            ("scan", dict(sample="B+ir", nuisance="scan"), False),
        ]
    ):
        f = Fit(plx="fixed", **args)
        res, curve = search(f, name, 725010 + i, wide=wide)
        rows += res
        grid += curve
        for a in res:
            if a["statistic"] == "fraction":
                print(
                    name,
                    a["window"],
                    a["noise"],
                    round(a["period_d"], 2),
                    a["exceed"],
                    a["fap"],
                    flush=True,
                )
    save("results/al_null.csv", rows)
    save("results/al_periods.csv", grid)


if __name__ == "__main__":
    run()
