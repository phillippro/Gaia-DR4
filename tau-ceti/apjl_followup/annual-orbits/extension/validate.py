"""Compare the fast search to direct GLS and independently check the holdouts."""
import math, sys
import numpy as np
import paired as p
from select_stars import dump
from summarize_search import combine

sys.path.insert(0, str(p.HERE.parent / "community"))
from gaia_al import orbital_terms, projected_track, weighted_cosine


def rss(A, y):
    b, _, rank, _ = np.linalg.lstsq(A, y, rcond=None)
    assert rank == A.shape[1]
    return np.sum((y - A @ b) ** 2, axis=0)


def direct(d, y, H, mean, w):
    n = len(d.t)
    cov = np.diag(d.sigma ** 2)
    X = d.X
    if np.isinf(w):
        X = np.column_stack([X, np.ones(n)])
    else:
        cov += w * w
    L = np.linalg.cholesky(cov)
    z = np.linalg.solve(L, np.column_stack((X, H, y - mean)))
    raw = rss(z[:, : X.shape[1]], z[:, -y.shape[1] :])
    alt = rss(z[:, : -y.shape[1]], z[:, -y.shape[1] :])
    return 1.0 - alt / raw


def independent_orbits(d, sid, scale, periods, Y):
    n = len(periods)
    r = np.random.default_rng([20261230, int(sid)])
    orig = r.uniform(0.0, 100.0, n) + np.repeat([210, 310, 410], n // 3)
    e = r.uniform(0, 0.6, n)
    inc = np.arccos(r.uniform(-1, 1, n))
    node, omega, phase = r.uniform(0, 2 * np.pi, (3, n))
    assert np.array_equal(orig, periods)
    worst = 0.0
    for i in (0, 129, 257, 400, 512, 702, 815, 1023, 1161, 1499, 1535):
        a = scale * (0.5 + 0.5 * (i % 512 // 128))
        t0 = d.t.mean() - phase[i] * periods[i] / (2 * np.pi)
        F = orbital_terms(d, periods[i], e[i], t0)
        y = projected_track(F, inc[i], node[i], omega[i], axis=a)
        worst = max(worst, float(np.max(np.abs((Y[:, i] - d.y) - y))) / scale)
    assert worst < 1.0e-9, worst
    return worst


def gaussian(X, sigma, H, sd):
    cov = np.diag(sigma ** 2)
    n = len(X)
    x = H @ np.array([0.4, -0.7, -0.2, 0.9])
    result = weighted_cosine(X, x, sigma=sigma)
    D = rss(X / sigma[:, None], 1.0 / sigma)
    # The loss below is conditional on fixed weights, curve and prior width.
    k = 1.0 / (1.0 + D * sd ** 2)
    truth = (1.0 - k) * result["common_power_loss"]
    V = np.linalg.cholesky(cov + sd ** 2)
    bound = 1 - rss(np.linalg.solve(V, X), np.linalg.solve(V, x)) / result["rss_sky"]
    assert abs(truth - bound) < 1.0e-8
    return abs(truth - bound)


def holdouts(field, data):
    check = 0
    for band in p.LABELS:
        rows = [(i, z) for i, z in enumerate(field.values()) if z["band"] == band]
        for i, z in rows:
            other = [j for j, a in rows if z["region"] != a["region"]]
            raw = [float(a["offset"]) for _, a in rows if z["region"] != a["region"]]
            m = np.median(raw)
            mad = np.median(abs(np.array(raw) - m))
            assert abs(data["calibrated"]["m"][i] - m) < 1.0e-7
            assert abs(data["calibrated"]["sd"][i] - 1.4826 * mad) < 1.0e-7
            assert data["calibrated"]["ntrain"][i] == len(other)
            assert data["calibrated"]["sd"][i] == data["zero"]["sd"][i]
            assert data["calibrated"]["m"][i] == data["fixed"]["m"][i]
            for tag in ("sky", "free"):
                for tol in ("05", "01", "10"):
                    q = np.sort(data[tag]["score"][other])
                    j = min(len(q), math.ceil((1 - int(tol) * 0.01) * (len(q) + 1))) - 1
                    assert abs(data[tag]["cut" + tol][i] - q[j]) < 1.0e-9
                    check += 1
    return check


def main():
    data, quiet, reg, masks = combine()
    field, series = p.read_fields()
    counts = holdouts(field, data)
    sid = list(field)
    # The least and most densely sampled stars in each bin stress conditioning.
    which = []
    for tag in p.LABELS:
        sizes = np.array([len(series[i].t) for i in sid])
        idx = np.flatnonzero(masks[tag])
        which.extend([idx[np.argmin(sizes[idx])], idx[np.argmax(sizes[idx])]])
    grid = np.array([210.0, 299.0, 345.0, 365.0, 365.25, 366.0, 385.0, 410.0, 509.0])
    errors = []
    prior = []
    kepler = []
    for i in which:
        d = series[sid[i]]
        s = p.Scan(d, grid)
        periods, A, y = p.injections(sid[i], d, s.scale)
        kepler.append(independent_orbits(d, sid[i], s.scale, periods, y))
        yy = np.column_stack([d.y, y[:, [0, 300, 513, 750, 900, 1200, 1535]]])
        comp = s.components(yy)
        for method in p.METHODS:
            m, w = [data[method][k][i] for k in ("m", "sd")]
            curves = s.score(comp, m, w, raw=True)
            for j, period in enumerate(grid):
                H = orbital_terms(d, period)
                v = direct(d, yy, H, m, w)
                errors.extend(abs(v - curves[j]))
                if method == "calibrated":
                    prior.append(gaussian(d.X, d.sigma, H, w))
    assert max(errors) < 1.0e-7, max(errors)
    t = p.TARGET
    gm = {x["source_id"]: x for x in p.read(t / "geometry_stars.tsv")}
    obs = p.index(p.OUT / "orbits.tsv")
    assert set(gm) == set(obs)
    for sid, z in gm.items():
        assert abs(float(z["f365"]) - float(obs[sid]["annual"])) < 1.0e-9
        assert abs(float(z["f385"]) - float(obs[sid]["at385"])) < 1.0e-9
        assert abs(float(z["C"]) - float(obs[sid]["C"])) < 1.0e-9
    result = dict(
        field=len(field),
        injected_orbits=3 * 512 * len(field),
        bright_injected_year=512 * int(masks["<4"].sum()),
        designs_checked=len(which),
        cutoffs_checked=counts,
        dense_gls_comparisons=len(errors),
        max_RSS_fraction_error=float(max(errors)),
        max_prior_error=float(max(prior)),
        max_track_error_in_scatter_units=max(kepler),
        orbit_cadences=len(gm),
    )
    print(result)
    dump(t / "validation.json", result)


if __name__ == "__main__":
    main()
