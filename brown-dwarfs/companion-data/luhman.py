"""Use three CRIRES relative velocities as a held-out check on the binary."""
import json
from pathlib import Path

import numpy as np
from astropy.time import Time

from inventory import read, save
from orbits import JD, TAU, YR, projected
from power import semiamplitude


def load():
    d = dict(np.load("input/luhman.npz"))
    p = np.array(json.loads(Path("input/binary_fits.json").read_text())["luhman"]["binary"])
    assert np.allclose(p, d["params"])
    # Supplied whitening and local orbital Jacobian from the Gaia+HST fit.
    q = np.linalg.qr(d["J"])[0]
    N = np.eye(len(q)) - q @ q.T
    d["P"] = N @ d["L"]
    d["y"] = N @ d["z"]
    return p, d


def template(d, period, h):
    ix = d["host"]
    mask = np.where(ix == 2, 2 * h - 1, ix == h).astype(float) * np.sinc(d["width"] / period)
    phi = TAU * d["t"] / period
    c = np.cos(phi) * mask
    s = np.sin(phi) * mask
    u, v = d["u"], d["v"]
    X = d["P"] @ np.column_stack([c * u, s * u, c * v, s * v])
    c = np.linalg.lstsq(X, d["y"], rcond=None)[0]
    return c, np.sum((X @ c) ** 2), np.linalg.svd(c.reshape(2, 2), compute_uv=False)[0]


def check():
    p, d = load()
    rv = read("input/luhman_rv.csv")
    peaks = read("input/luhman_peaks.csv")
    Y = lambda field: np.array([float(r[field]) for r in rv])
    v, s, mjd = map(Y, ["V_A_minus_B_kms", "error_kms", "mjd"])
    # Table 3 dates are rounded. The short-period comparison is conditional.
    t = Time(mjd, format="mjd", scale="utc").tcb.jd - JD
    raw, K = projected(p[9:13], t, p[0] * YR, p[1], -p[2] / p[0], p[8])
    # Two z-reflections give the same image but opposite A-minus-B velocities.
    sig = min([-1, 1], key=lambda sign: np.sum(((v - sign * raw) / s) ** 2))
    f = sig * raw
    y = v - f
    out = []
    for i, r in enumerate(rv):
        out.append(
            dict(
                **r,
                predicted=f[i],
                predicted_other_node=-f[i],
                residual=y[i],
                residual_free_offset=y[i] - np.average(y, weights=1 / s ** 2),
                K_binary=K
            )
        )
    save("results/luhman_binary.csv", out)
    tests = []
    neighborhood = []
    for q in peaks:
        if q["metric"] != "joint" or q["kind"] == "global":
            continue
        P = float(q["period"])
        h = "AB".index(q["host"])
        co, gain, axis = template(d, P, h)
        assert abs(axis - float(q["axis_mas"])) < 1.0e-6 and abs(gain - float(q["joint"])) < 1.0e-5
        syn, k = projected(co, t, P, 0.0, 0.0, p[8])
        # Both nodes are tested, so the host sign has no effect on the best cost.
        syn *= 1.0 - 2.0 * h
        if q["kind"] == "per_host":
            # The phase need not extrapolate uniquely. Refit the astrometric
            # template throughout a half-resolution element on each side.
            for delta in np.linspace(-0.5, 0.5, 201):
                tr = 1.0 / (1.0 / P + delta / np.ptp(d["t"]))
                cf, score, amp = template(d, tr, h)
                test, Ks = projected(cf, t, tr, 0.0, 0.0, p[8])
                rr = y - y.mean()
                m = test - test.mean()
                dif = [np.sum(((rr - l * m) / s) ** 2) - np.sum((rr / s) ** 2) for l in [-1, 1]]
                neighborhood.append(
                    dict(
                        host=q["host"],
                        base_period=P,
                        period=tr,
                        delta_resolution=delta,
                        gaia_hst=score,
                        axis=amp,
                        rv_cost=min(dif),
                        gain_minus_rv_cost=score - min(dif),
                        K=Ks,
                    )
                )
        for dt in (0.0, 0.5):
            for zero in ("fixed", "free"):
                err = np.hypot(s, k * TAU / P * dt)

                def chi(z):
                    res = y - z
                    shift = 0 if zero == "fixed" else np.average(res, weights=1 / err ** 2)
                    return np.sum(((res - shift) / err) ** 2)

                tests.append(
                    dict(
                        host=q["host"],
                        kind=q["kind"],
                        period_d=P,
                        axis_mas=axis,
                        K_kms=k,
                        range_kms=np.ptp(syn),
                        edge_K_for_0p179mj=semiamplitude(P, 0.179275, d["masses"][h]),
                        offset=zero,
                        timing_days=dt,
                        chi0=chi(0.0),
                        chi_minus=chi(-syn),
                        chi_plus=chi(syn),
                        best_cost=min(chi(-syn), chi(syn)) - chi(0.0),
                        gaia_hst_grouped=float(q["grouped_p"]),
                    )
                )
    save("results/luhman_tests.csv", tests)
    save("results/luhman_nearby.csv", neighborhood)


if __name__ == "__main__":
    check()
