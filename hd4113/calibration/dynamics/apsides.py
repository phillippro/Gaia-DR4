"""Finite-window libration and circulation of b's argument relative to C's plane."""
import json
import numpy as np
from fourth import integrate4, fourth_parameters
from statistics_report import FITS, archive, fraction
from secular import OUT, take, sha
from variants import draws

WINDOW = 1.0e6
STEP = 200.0
CATEGORIES = ["stopped", "unresolved", "libration_plus", "libration_minus", "circulation", "other"]


def angle(state):
    """Measured from the ascending node on C's orbit, with b's relative periapse."""
    j, e, k = state[..., :3], state[..., 3:6], state[..., 6:9]

    def dot(a, b):
        return np.einsum("...j,...j->...", a, b)

    length = np.sqrt(dot(j, j))
    node = np.cross(k, j)
    u = dot(e, node)
    v = dot(e, np.cross(j, node)) / length
    return np.arctan2(v, u), np.sqrt(dot(e, e)), np.sqrt(dot(node, node) / dot(k, k)) / length


def labels(w, e, sine, full):
    """Classes are disjoint. Large sample-to-sample phase jumps are not classified."""
    idx = np.flatnonzero(full)
    result = np.zeros(len(full), dtype=np.uint8)
    if not len(idx):
        return result
    w = w[idx]
    diff = np.diff(w, axis=1)
    diff = (diff + np.pi) % (2 * np.pi) - np.pi
    phase = np.c_[np.zeros(len(w)), np.cumsum(diff, axis=1)]
    quality = (
        (np.min(e[idx], 1) > 0.003)
        & (np.min(sine[idx], 1) > 0.01)
        & (np.amax(abs(diff), axis=1) < np.pi / 6)
    )
    mid = abs(w) > np.pi / 2
    crossings = (mid[:, 1:] != mid[:, :-1]).sum(1)
    plus = (np.min(w, 1) > 0) & (crossings >= 6)
    minus = (np.max(w, 1) < 0) & (crossings >= 6)
    circulation = np.ptp(phase, axis=1) >= 2 * np.pi
    assert not np.any((plus | minus) & circulation)
    result[idx] = np.select([~quality, plus, minus, circulation], [1, 2, 3, 4], default=5)
    return result


def compute(case):
    d = draws(case)
    hist, meta = archive(case, "fourth")
    order = hist["idx"]
    part = take(d, order)
    params = fourth_parameters(part)
    n = len(order)
    dense = np.empty(n, dtype=np.uint8)
    coarse = dense.copy()
    delta = np.empty(n)
    start = np.empty(n)
    end = np.empty(n)
    for i in range(0, n, 48):
        sl = slice(i, min(i + 48, n))
        r = integrate4(
            params[sl], years=-WINDOW, tol=meta["tol"], workers=1, samples=1 + round(WINDOW / STEP)
        )
        full = r["duration"] > WINDOW - 0.01
        w, e, sine = angle(r["track"])
        start[sl] = np.rad2deg(w[:, 0])
        end[sl] = r["duration"]
        delta[sl] = r["emax"] - r["emin"]
        dense[sl] = labels(w, e, sine, full)
        coarse[sl] = labels(w[:, ::2], e[:, ::2], sine[:, ::2], full)
    ref = np.minimum(hist["duration"], WINDOW)
    np.testing.assert_allclose(end, ref, atol=0.002, rtol=1.0e-9)
    fn = OUT / f"{case}_angles.npz"
    np.savez_compressed(
        fn, idx=order, code=dense, coarse=coarse, range_e=delta, start_deg=start, duration=end
    )
    return summarize(case)


def summarize(case):
    fn = OUT / f"{case}_angles.npz"
    with np.load(fn) as archive1:
        order, dense, coarse, delta, end = [
            archive1[k] for k in ["idx", "code", "coarse", "range_e", "duration"]
        ]
    hist, _ = archive(case, "fourth")
    np.testing.assert_array_equal(order, hist["idx"])
    np.testing.assert_allclose(end, np.minimum(hist["duration"], WINDOW), atol=0.002, rtol=1.0e-9)
    assert np.all(dense < len(CATEGORIES)) and np.all(coarse < len(CATEGORIES))
    chain = draws(case)["chain"][order]
    lib = np.isin(dense, [2, 3])
    low = (hist["t10"] > 0) & (hist["t10"] <= WINDOW)
    groups = dict(zip(CATEGORIES, [dense == i for i in range(len(CATEGORIES))]))
    groups.update(
        libration=lib,
        large_change=delta > 0.30,
        low=low,
        low_and_libration=low & lib,
        classification_diff=dense != coarse,
        libration_diff=lib != np.isin(coarse, [2, 3]),
    )
    return dict(
        sha256=sha(fn),
        years=WINDOW,
        step_years=STEP,
        n=len(dense),
        groups={k: fraction(v, chain) for k, v in groups.items()},
        low_by_class={k: int(np.sum(low & (dense == i))) for i, k in enumerate(CATEGORIES)},
        median_range_in_libration=float(np.median(delta[lib])),
    )


if __name__ == "__main__":
    result = {}
    for case in FITS:
        result[case] = compute(case)
        print(case, {k: x["n"] for k, x in result[case]["groups"].items()}, flush=True)
    (OUT / "apsides.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
