"""Independent one-night RV check on the *wide* object 2M1510 B.

Three late-type templates, matched tellurics, and an on-sky UVES transfer
using Aa and Ab's mass-weighted centre. No astrometric information enters.
"""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from inventory import read, save
from spectra import CLEAN, LAG, SKY, TEMPLATE, pieces

ZERO = {"vb10": 36.70, "trap": -52.97, "gj406": 19.57}
GAMMA_N = -12.87
GAMMA_U = -12.94
K1, K2 = 17.02, 17.35
CTRL = {r["key"]: r for r in read("input/controls.csv")}
B = ["B778", "B624"]
N = len(pieces(CLEAN))
NS = len(pieces(SKY))
STAR_GROUP = np.array([i[2] for i in pieces(CLEAN)])
SKY_GROUP = np.array([i[2] for i in pieces(SKY)])


def peak(v, z, inds=None):
    if inds is None:
        inds = np.ones(z.shape, bool)
    j = np.nonzero(inds)[0][np.argmax(z[inds])]
    if np.ptp(z[inds]) < 1.0e-10:
        return np.nan
    if j in [0, len(z) - 1]:
        return v[j]
    return v[j] + 0.5 * (z[j - 1] - z[j + 1]) / (z[j - 1] + z[j + 1] - 2 * z[j])


def double(v, q, key):
    # Published velocities identify the components for benchmarking, while
    # the positions, widths, heights and baseline of both peaks are adjusted.
    pub = np.array([float(CTRL[key][k]) for k in ["rv1", "rv2"]])
    r = (v > -57) & (v < 32)
    c = v[r]
    y = q[r] / q.max()

    def fun(x):
        return (
            x[6]
            + x[7] * (c + 13) * 0.02
            + np.exp(-0.5 * ((c[:, None] - x[:2]) / x[2:4]) ** 2) @ x[4:6]
            - y
        )

    ini = np.r_[pub, [6.0, 6.0, 0.8, 0.7, 0.0, 0.0]]
    lb = np.r_[pub - 7, 3.4, 3.4, 0.15, 0.15, -0.45, -0.5]
    ub = np.r_[pub + 7, 12.0, 12.0, 1.4, 1.4, 0.45, 0.5]
    res = least_squares(fun, ini, bounds=(lb, ub), max_nfev=300)
    m = res.x
    g = (m[0] * K2 + m[1] * K1) / (K1 + K2)
    return dict(
        pub1=pub[0],
        pub2=pub[1],
        fit1=m[0],
        fit2=m[1],
        width1=m[2],
        width2=m[3],
        height1=m[4],
        height2=m[5],
        bound=any(res.active_mask),
        centre=g,
        split=abs(pub[0] - pub[1]),
        rms=np.std(res.fun),
        use=abs(pub[0] - pub[1]) >= 20 and not any(res.active_mask[:2]),
    )


def single(v, z):
    # Global maximum, including all velocities out to 240 km/s in the
    # observatory frame. Refine the centroid without choosing an RV window.
    p = peak(v, z)
    m = abs(v - p) < 19
    a, b = v[m], z[m]
    r = least_squares(
        lambda u: u[2] * np.exp(-0.5 * ((a - u[0]) / u[1]) ** 2) + u[3] - b / z.max(),
        [p, 6, 1, 0],
        bounds=([p - 6, 2.0, 0.1, -0.6], [p + 6, 17, 1.8, 0.6]),
    )
    far = abs(v - p) > 40
    return dict(
        peak=p,
        rv=r.x[0],
        width=r.x[1],
        rms=np.std(r.fun),
        contrast=z.max() / np.std(z[far]),
        side_ratio=z[far].max() / z.max(),
    )


def analyze():
    meta = {r["key"]: r for r in read("input/uv_metadata.csv")}
    data = dict(np.load("input/uv_correlations.npz"))
    ctrl = []
    rows = []
    profiles = []
    sky = []
    pairs = []
    parts = [
        ("default", 2, True, None),
        ("uncorrected", 2, False, None),
        ("broader", 4, True, None),
    ]
    parts += [("omit_" + str(i + 1), 2, True, i) for i in range(len(CLEAN))]
    for tpl in TEMPLATE:
        for case, sig, correct, omit in parts:
            qbase = dict(template=tpl, variant=case)
            for k in B + list(CTRL):
                a = data[f"{k}_{tpl}_{sig}"].astype(float)
                cc = a[:N]
                tell = a[N:]
                if omit is not None:
                    cc = cc[STAR_GROUP != omit]
                # Prefer the dense forest at 0.93 microns. Also report an independent
                # check from the weaker 0.82 micron water band.
                ts = [peak(LAG, tell[SKY_GROUP == j].sum(0), abs(LAG) < 7) for j in range(2)]
                q = cc.sum(0)
                assert np.isfinite(ts[1])
                t = ts[1] if correct else 0
                dbc = float(meta[k]["bc_kms"]) - float(meta[tpl]["bc_kms"])
                v = LAG + dbc + ZERO[tpl] - t
                if case == "default":
                    sky.append(
                        dict(
                            key=k,
                            template=tpl,
                            blue_atm_kms=ts[0],
                            red_atm_kms=ts[1],
                            delta_bc_kms=dbc,
                        )
                    )
                    if k in B:
                        for x, y in zip(v, q):
                            profiles.append(dict(key=k, template=tpl, rv_kms=x, score=y))
                if k in B:
                    fit = single(v, q)
                    jk = [single(v, q - part)["rv"] for part in cc] if case == "default" else []
                    err = np.std(jk) * np.sqrt(len(jk) - 1) if len(jk) > 1 else np.nan
                    rows.append(dict(key=k, **qbase, **fit, jackknife=err))
                else:
                    assert (
                        abs(float(meta[k]["mjd_start"]) + 0.5 - float(CTRL[k]["hjd_minus_2400000"]))
                        < 0.01
                    )
                    fit = double(v, q, k)
                    ctrl.append(dict(key=k, **qbase, **fit))
            good = [x for x in ctrl if x["use"] and x["template"] == tpl and x["variant"] == case]
            assert len(good) >= 6
            gamma = np.array([x["centre"] for x in good])
            center = np.median(gamma)
            vb = []
            for r in rows[-2:]:
                r["ref_centre"] = center
                r["adopted_scale"] = r["rv"] - center + GAMMA_N
                vb.append(r["adopted_scale"])
            pairs.append(
                dict(
                    **qbase,
                    n_ref=len(good),
                    gamma=center,
                    scatter=np.std(gamma, ddof=1),
                    raw_mean=np.mean([r["rv"] for r in rows[-2:]]),
                    calib_shift=GAMMA_N - center,
                    rv1=vb[0],
                    rv2=vb[1],
                    night=np.mean(vb),
                    abs_difference=abs(vb[1] - vb[0]),
                )
            )
    for f, rr in [
        ("control", ctrl),
        ("block", rows),
        ("offset", sky),
        ("profile", profiles),
        ("night", pairs),
    ]:
        save(f"results/uves_{f}.csv", rr)
    data = pd.DataFrame(pairs)
    nominal = data[data.variant == "default"]
    print(nominal.round(3).to_string(index=False))
    print(data.groupby("variant").night.agg(["min", "median", "max"]).round(3))
    # The templates and reductions reuse the same two low-signal blocks.
    # Use the larger internal scatter, retaining the full transfer scatter.
    r = pd.DataFrame(rows)
    r = r[r.variant == "default"]
    val = nominal.night.median()
    error = {
        "template_scatter": nominal.night.std(),
        "extraction_change": np.max(abs(data.groupby("variant").night.median() - val)),
        "standard_transfer": nominal.scatter.max(),
        "shared_keck_gamma": 0.41,
        "internal": max(nominal.abs_difference.max() / 2, r.jackknife.max() / np.sqrt(2)),
    }
    print("estimate", val, error)
    o = np.sqrt(sum(v * v for v in error.values()))
    # Quoted comparison scale is rounded up to 0.5 km/s, at least 1 km/s.
    sigma = max(1, np.ceil(2 * o) / 2.0)
    save(
        "results/uv_epoch.csv",
        [
            dict(
                source_id="6212595980924278144",
                object="2M1510 B",
                bjd_tdb=np.mean([float(meta[k]["bjd_tdb"]) for k in B]),
                velocity_kms=val,
                working_sigma_kms=sigma,
                quadrature=o,
                **error,
            )
        ],
    )


if __name__ == "__main__":
    analyze()
