"""Use the resolved secondary of HD 142 as a check on the binary acceleration."""
import argparse
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from five_model import INPUT, OUT, HOST, stellar_pair, binary_shifts, data, JREF, DAYS
from kepler_fit import time_astro
from posterior import write, quant

SID = 4976894960284725632


def reduce(t, out, download=False):
    from dr4_epochs import EPOCH_KEYS, EPOCH_NAMES, convert, read_votable
    from download_dr4 import epochs, META, ESA
    import gaiamock as gm
    import gaiamock.dr4 as dr

    if download:
        epochs([SID], t / "b142data.vot")
        sql = f"SELECT {META} FROM gaiadr4.gaia_source WHERE source_id IN ({SID})"
        subprocess.run(
            [
                "curl",
                "-fL",
                "--retry",
                "2",
                "-G",
                ESA,
                "--data-urlencode",
                "LANG=ADQL",
                "--data-urlencode",
                "REQUEST=doQuery",
                "--data-urlencode",
                "FORMAT=csv",
                "--data-urlencode",
                "QUERY=" + sql,
                "-o",
                str(t / "b142meta.csv"),
            ],
            check=True,
        )
    s = pd.read_csv(t / "b142meta.csv", float_precision="round_trip")
    a = read_votable(t / "b142data.vot")
    if set(a) != {SID} or s.source_id.tolist() != [SID] or gm.__version__ != "1.1.0":
        raise ValueError("Wrong source or fitter")
    g = s.iloc[0]
    series = dr.reduce_epoch_astrometry(
        map(convert, a[SID]), gate4=g.phot_g_mean_mag < dr.GATE4_G_MAX
    )
    q = pd.DataFrame({name: series[key] for name, key in zip(EPOCH_NAMES, EPOCH_KEYS)})
    q["template"] = dr.field_template(q.t.to_numpy(), q.transit_id.to_numpy(), g.bp_rp)
    q["perspective"] = dr.perspective_correction(
        q.t, q.psi, q.pf, g.parallax, g.pmra, g.pmdec, g.radial_velocity
    )
    if not q.error.gt(0.0).all() or len(q) < 40 or not q.transit_id.is_unique:
        raise ArithmeticError("Unusable data")
    s["raw"] = len(a[SID])
    s["transits"] = len(q)
    s.to_csv(out / "secondary_star.tsv", index=False, sep="\t")
    q.to_csv(out / "secondary_gaia.tsv", index=False, sep="\t")
    print("Secondary", len(a[SID]), len(q), np.median(q.error), series["reasons"])


def integrate(y, A, err, nj=121):
    """Marginalize a log uniform extra AL noise term. The last column has unit prior."""
    sig = np.geomspace(0.001, 1.0, nj)
    n = A.shape[1]
    errors = np.hypot(err[None, :], sig[:, None])
    design = np.concatenate(
        (A[None, :, :] / errors[:, :, None], np.broadcast_to(np.eye(n)[-1], (nj, 1, n))), axis=1
    )
    b = np.column_stack((y / errors, np.zeros(nj)))
    q, r = np.linalg.qr(design, mode="reduced")
    u = np.linalg.inv(r)
    beta = np.einsum("nij,nkj,nk->ni", u, q, b)
    residual = b - np.einsum("nkj,nj->nk", design, beta)
    ll = -0.5 * np.sum(residual ** 2, axis=1) - np.log(errors).sum(axis=1)
    ll -= np.log(abs(r.diagonal(axis1=1, axis2=2))).sum(axis=1)
    ll[[0, -1]] -= np.log(2.0)
    total = logsumexp(ll)
    w = np.exp(ll - total)
    mean = w @ beta
    cov = np.einsum("nij,nkj,n->ik", u, u, w) + (beta - mean).T @ ((beta - mean) * w[:, None])
    return total, mean, cov, w @ sig


def check(out):
    g = data("secondary_star").iloc[0]
    t = data("secondary_gaia")
    u = np.sin(t.psi)
    v = np.cos(t.psi)
    y = (
        t.y - g.tentative_parallax_bias * t.pf - t.perspective - t.t * (g.pmra * u + g.pmdec * v)
    ).values
    X = np.column_stack((u, v, t.t * u, t.t * v, t.pf, t.template))
    errors = t.error.values
    sky = np.column_stack(
        (time_astro(t.t), y, errors ** 2, u, t.t * u, v, t.t * v, t.pf, t.template)
    )
    p, gm, f = stellar_pair()
    R = np.linalg.norm(p[0, :2])
    direction = -p[0, :2] / R
    orth = np.array([-direction[1], direction[0]])
    amax = (1.0 - f) * gm / R ** 2 * g.parallax
    A = np.column_stack(
        [
            X[:, :5],
            0.5 * t.t ** 2 * (direction[0] * u + direction[1] * v),
            0.5 * t.t ** 2 * (orth[0] * u + orth[1] * v),
            X[:, -1],
        ]
    )
    rows = []
    for tag in (
        "all",
        "no_field",
        "first_dropped",
        "last_dropped",
        "uncertainty_floor",
        "odd",
        "even",
    ):
        B = A.copy()
        err = errors
        use = np.ones(len(t), bool)
        if tag == "no_field":
            B[:, -1] = 0.0
        if tag == "first_dropped":
            use = t.t >= t.t.min() + 0.25
        if tag == "last_dropped":
            use = t.t <= t.t.max() - 0.25
        if tag == "uncertainty_floor":
            err = np.hypot(errors, 0.05)
        if tag == "odd":
            use[::2] = False
        if tag == "even":
            use[1::2] = False
        l, b, c, jitter = integrate(y[use], B[use], err[use])
        normal, transverse = b[5:7]
        r, z = np.sqrt(c.diagonal()[5:7])
        rows.append(
            dict(
                case=tag,
                n=int(np.sum(use)),
                span=np.ptp(t.t[use].values),
                jitter=jitter,
                r_au=R,
                maximum=amax,
                along=normal,
                along_error=r,
                toward_sig=normal / r,
                across=transverse,
                across_error=z,
                across_sig=transverse / z,
                pi=b[4],
            )
        )
        print(
            tag, int(np.sum(use)), np.round([normal, r, transverse, z, amax, b[4]], 5), flush=True
        )
    write(rows, "secondary_acceleration", out)
    frames = []
    for speed in [0.0, -0.8, 0.5]:
        los, reflex = binary_shifts(np.empty((0, 6)), sky, np.empty((0, 5)), n=129, shift=speed)
        # Both stars share the same barycentre. The separate five-parameter
        # solutions remove the tangents at the reference epoch.
        base = integrate(y, X, errors, nj=61)[0]
        for z, primary in zip(los, reflex):
            sec = -HOST[142][0] / 0.59 * primary
            B = X.copy()
            B[:, 4] += sec
            total, beta, c, j = integrate(y, B, errors, nj=61)
            frames.append(dict(speed=speed, z=z, log_relative=total - base, pi=beta[4], jitter=j))
    write(frames, "secondary_grid", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--t", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--reduce-only", action="store_true")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.t:
        reduce(a.t, a.out or INPUT, a.download)
    if not a.reduce_only:
        check(a.out or OUT)
