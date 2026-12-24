"""Catalog and scan diagnostics using the two Hipparcos reductions and Gaia windows."""
import csv
import os
import json
from pathlib import Path
import numpy as np
from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.table import Table
from secular import BASE, OUT, load, take, subset, sha
from orbits import barycentric
from gravity import arrays, XY
from frame import tangent, PERSPECTIVE
from model import EPOCH, ROOT, REFERENCE

AUXILIARY = OUT.parent / "catalogues"
HIP1 = Path(os.environ.get("HD4113_HIP1", AUXILIARY / "hip1.csv")).expanduser()
HGCA = Path(os.environ.get("HD4113_HGCA", AUXILIARY / "HGCA_vEDR3.csv")).expanduser()
CATS = ROOT / "HD4113_hipgaia.hg123"
CTL = BASE.parent / "controls.csv"
DIR = np.array([XY[0, 1], -XY[0, 0]]) / np.linalg.norm(XY[0])
KIN = 5.063 * 23.84 * PERSPECTIVE


def q(x):
    return np.percentile(x, [2.5, 16, 50, 84, 97.5], axis=0).tolist()


def catalog_fields():
    lookup = {}
    data = np.genfromtxt(CTL, delimiter=",", names=True, encoding="utf8")
    assert 3391 not in data["hip"]
    request = set(data["hip"].astype(int)) | {3391}
    with HIP1.open(encoding="latin1") as f:
        for row in csv.DictReader(f, delimiter="|", quoting=csv.QUOTE_NONE):
            if not (row.get("HIP") or "").strip().isdigit() or int(row["HIP"]) not in request:
                continue
            if row["MultFlag"].strip() or row["Ncomp"].strip() != "1":
                continue
            keys = ["RAICRS", "DEICRS", "pmRA", "pmDE", "Plx", "e_RAICRS", "e_DEICRS", "F2"]
            if all(row[k].strip() for k in keys):
                lookup[int(row["HIP"])] = np.array([float(row[k]) for k in keys])
    original = lookup[3391]
    assert abs(original[0] - 10.80233) < 1.0e-4 and abs(original[1] + 37.98235) < 1.0e-4
    keep = [int(h) in lookup for h in data["hip"]]
    d = data[keep]
    x = np.array([lookup[int(h)] for h in d["hip"]])

    def differential(ra, dec, pe, pn, plx):
        e, n, m1, m2 = tangent(ra, dec, d["ra"], d["dec"], pe, pn)
        dt = d["ref_epoch"] - 1991.25
        v = 1 - dt * PERSPECTIVE * np.nan_to_num(d["radial_velocity"]) * d["parallax"]
        return np.column_stack(
            (
                e + dt * d["pmra"] / v,
                n + dt * d["pmdec"] / v,
                m1 - d["pmra"] / v ** 2,
                m2 - d["pmdec"] / v ** 2,
                plx - d["parallax"],
            )
        )

    hip1 = differential(*x[:, :5].T)
    hip2 = differential(*(d[k] for k in ["hra", "hdec", "he", "hn", "hp"]))
    good = (x[:, 7] < 2) & (x[:, 5] < 2) & (x[:, 6] < 2) & (d["err_e"] < 2) & (d["err_n"] < 2)
    for a in (hip1, hip2):
        good &= (
            np.isfinite(a).all(1)
            & (np.linalg.norm(a[:, :2], axis=1) < 50)
            & (np.linalg.norm(a[:, 2:4], axis=1) < 8)
            & (abs(a[:, 4]) < 6)
        )
    d = d[good]
    matched = (abs(d["mag"] - 7.74) < 0.5) & (abs(d["bp_rp"] - 0.851) < 0.25)
    assert good.sum() > 500 and matched.sum() > 80
    east, north = tangent(d["hra"], d["hdec"], 10.8028, -37.9832, 0.0, 0.0)[:2]
    inner = np.hypot(east, north) < np.tan(np.deg2rad(8.0)) * 180 / np.pi * 3600000
    assert inner.sum() > 100
    return original, hip1[good], hip2[good], matched, inner


def hgca_row():
    # gaia_source_id has lost high bits in this legacy CSV. Use the unique
    # Hipparcos identifier plus independent position and parallax validation.
    with HGCA.open() as f:
        rows = [row for row in csv.DictReader(f) if row["hip_id"] == "3391"]
    assert len(rows) == 1
    row = {k: float(v) for k, v in rows[0].items() if k != "radial_velocity_source"}
    assert abs(row["gaia_ra"] - 10.80276) < 1.0e-4 and abs(row["gaia_dec"] + 37.98314) < 1.0e-4
    assert abs(row["parallax_gaia"] - 23.82561) < 1.0e-4
    return row


def pf_check(a, ref):
    # A sign/axis check only. Earth is a proxy for both satellite locations.
    alpha, dec = np.radians(ref)
    E = np.array([-np.sin(alpha), np.cos(alpha), 0.0])
    N = np.array([-np.cos(alpha) * np.sin(dec), -np.sin(alpha) * np.sin(dec), np.cos(dec)])
    proj = (
        get_body_barycentric("earth", Time(a[:, 0], format="jd", scale="tdb")).xyz.to_value(u.au).T
    )
    pf = -((proj @ E) * a[:, 5] + (proj @ N) * a[:, 6])
    return dict(
        correlation=float(np.corrcoef(pf, a[:, 9])[0, 1]),
        rms=float(np.sqrt(np.mean((pf - a[:, 9]) ** 2))),
    )


def projected(d, jd):
    z = barycentric(d, jd)[:, :, 0]
    offset = z[:, :, [1, 0]] * d["parallax"][:, None, None]
    t = (jd - 2451545) / 365.25 - 17.5
    return (
        offset
        + np.c_[d["east"], d["north"]][:, None, :]
        + np.c_[d["pmra"], d["pmdec"]][:, None, :] * (t / (1 + KIN * t))[None, :, None]
    )


def apparent(d, a, gaia):
    """Fit the mission observations of the model with a single-star model."""
    X = a[:, 5:11].copy() if gaia else a[:, 11:]
    if gaia:  # TCB years, constant PM, same model used for the observed subset
        t = np.sum(a[:, 7:9] * a[:, 5:7], axis=1) / np.sum(a[:, 5:7] ** 2, axis=1)
        X[:, 2:4] = X[:, :2] * (t / (1 - KIN * t))[:, None]
        cov = np.diag(a[:, 3] ** 2) + (a[:, None, 4] == a[None, :, 4]) * 0.023 ** 2
    else:
        cov = np.diag(a[:, 3] ** 2 + 1.2 ** 2)
    left = np.linalg.solve(cov, X).T
    fit = np.linalg.solve(left @ X, left)
    pos = projected(d, a[:, 0])
    y = np.sum(pos * a[:, 5:7], axis=2) + d["parallax"][:, None] * a[:, 9]
    if gaia:
        y += d["colour"][:, None] * a[:, 10]
    return y @ fit.T, fit


def hr_summary(obs, control, pred, matched, inner):
    rec = {}
    for label, mask in [
        ("all", np.ones(len(control), bool)),
        ("matched", matched),
        ("inner8deg", inner),
    ]:
        subset1 = control[mask]
        med = np.median(subset1, axis=0)
        residual = obs - med - pred
        cross = (subset1[:, :2] - med[:2]) @ DIR
        val = residual[:, :2] @ DIR
        rec[label] = dict(
            n=int(mask.sum()),
            tie=med.tolist(),
            position=q(residual[:, :2]),
            cross=q(val),
            cross_mad_sigma=float(1.4826 * np.median(abs(cross - np.median(cross)))),
            at_least_as_extreme=int(np.sum(abs(cross) >= abs(np.median(val)))),
        )
    return rec


def hg_check(d, h, g, hg, cat3, ref):
    # Use the DR4 transit geometry in the EDR3 time window as a proxy,
    # without counting catalogue proper motions in the fit again.
    t = (g[:, 0] - 2451545) / 365.25 + 2000
    window = g[(t >= 2014.5624599) & (t <= 2017.4041495)]
    G, L = apparent(d, window, True)
    measured = L @ (window[:, 2] + window[:, 5:9] @ REFERENCE[:4])
    H, _ = apparent(d, h, False)
    gt = np.array([hg["epoch_ra_gaia"], hg["epoch_dec_gaia"]])
    ht = np.array([hg["epoch_ra_hip"], hg["epoch_dec_hip"]])
    gp = G[:, :2] + G[:, 2:4] * (gt - 2017.5)
    hp = H[:, :2] + H[:, 2:4] * (ht - 1991.25)
    mu = (gp - hp) / (gt - ht)
    anomaly = G[:, 2:4] - mu
    hgpm = np.array([hg["pmra_hg"], hg["pmdec_hg"]])
    gpm = np.array([hg["pmra_gaia"], hg["pmdec_gaia"]])
    catpos = np.array(tangent(cat3["ra"], cat3["dec"], *ref, cat3["pmra"], cat3["pmdec"]))
    return dict(
        n=len(window),
        observed_hg=hgpm.tolist(),
        observed_gaia=gpm.tolist(),
        observed_anomaly=(gpm - hgpm).tolist(),
        model_hg=q(mu),
        model_gaia=q(G[:, 2:4]),
        model_anomaly=q(anomaly),
        hg_cross_resid=q((hgpm - mu) @ DIR),
        gaia_cross_resid=q((gpm - G[:, 2:4]) @ DIR),
        anomaly_cross_resid=q(((gpm - hgpm) - anomaly) @ DIR),
        dr3_minus_dr4_window_pm=(catpos[2:] - measured[2:4]).tolist(),
        dr3_minus_dr4_window_position=(catpos[:2] - measured[:2] + 1.5 * measured[2:4]).tolist(),
        dr3_minus_prediction_position=q(catpos[:2] - G[:, :2] + 1.5 * G[:, 2:4]),
    )


def structure(d, h, m):
    # Vary satellite-orbit correlations and examine disjoint chronological subsets.
    from scipy.stats import chi2

    X = h[:, 11:]
    pred = projected(d, h[:, 0])
    observed = h[:, 2] + h[:, 5:9] @ REFERENCE[:4]
    res = observed - np.sum(pred * h[:, 5:7], axis=2) - d["parallax"][:, None] * h[:, 9]
    raw = np.median(res, axis=0)
    out = {}
    middle = np.median(np.unique(h[:, 4]))
    for label, idx, noise in [
        ("all", h[:, 0] > 0, 0),
        ("early", h[:, 4] < middle, 0),
        ("late", h[:, 4] >= middle, 0),
        ("orbit1", h[:, 0] > 0, 1.0),
        ("orbit2", h[:, 0] > 0, 2.0),
        ("orbit4", h[:, 0] > 0, 4.0),
    ]:
        a = h[idx]
        W = np.diag(a[:, 3] ** 2 + 1.2 ** 2) + (a[:, 4, None] == a[None, :, 4]) * noise ** 2
        X1 = X[idx]
        left = np.linalg.solve(W, X1).T
        cov = np.linalg.inv(left @ X1)
        delta = res[:, idx] @ (cov @ left).T
        V = np.cov(delta.T) + cov + np.diag(np.square(m["tie"]["sigma"]))
        # Test remaining residual structure after allowing a position shift.
        fit = {}
        for size in [0, 2, 5]:
            A = X1[:, :size]
            v = raw[idx]
            if size:
                v = v - A @ np.linalg.solve(left[:size] @ A, left[:size] @ v)
            D = float(v @ np.linalg.solve(W, v))
            fit[str(size)] = [D, len(v) - size, float(chi2.sf(D, len(v) - size))]
        out[label] = dict(
            n=len(a),
            orbits=len(np.unique(a[:, 4])),
            mean=delta.mean(0).tolist(),
            errors=np.sqrt(V.diagonal()).tolist(),
            cross=float(delta[:, :2].mean(0) @ DIR),
            cross_sd=float(np.sqrt(DIR @ V[:2, :2] @ DIR)),
            chi2_dof_tail=fit,
        )
    return out


def main():
    rows, m, _ = arrays()
    r = Table.read(EPOCH, format="votable")[0]
    ref = [r["ra0"], r["dec0"]]
    g, h = [rows[rows[:, 1] == k] for k in (1, 2)]
    orig, c1, c2, matched, inner = catalog_fields()
    h1 = np.array([*tangent(*orig[:2], *ref, *orig[2:4]), orig[4]])
    h2 = np.array(m["raw_hip_reference"])
    hg = hgca_row()
    cat3 = np.genfromtxt(CATS, names=True)[-1]
    assert abs(cat3["ref_epoch"] - 2457388.5) < 1.0e-4
    results = dict(
        sha256={p.name: sha(p) for p in [HIP1, HGCA, CATS, CTL, EPOCH]},
        hip1_errors=orig[5:7].tolist(),
        hip1_minus_2=(h1 - h2).tolist(),
        parallax_check=dict(hip=pf_check(h, ref), gaia=pf_check(g, ref)),
    )
    full = load("nohip")
    d = take(full, subset(full, 4200, 135))
    cat_pred, _ = apparent(d, h, False)
    true = projected(d, np.array([2451545.0 - 8.75 * 365.25]))[:, 0, :]
    results["fit_minus_instantaneous"] = q(cat_pred[:, :2] - true)
    for name, obs, control in [("hip1", h1, c1), ("hip2", h2, c2)]:
        results[name] = hr_summary(obs, control, cat_pred, matched, inner)
        results[name]["raw_minus_instantaneous"] = q(obs[:2] - true)
        print(name, results[name]["all"], flush=True)
    results["scan_tests"] = structure(d, h, m)
    print(
        "cross",
        [
            (k, round(s["cross"], 2), round(s["cross_sd"], 2))
            for k, s in results["scan_tests"].items()
        ],
    )
    for case in ["nohip", "global", "nosp"]:
        if case == "nosp":
            if not (OUT / "nosp/joint_draws.npz").exists():
                continue
            with np.load(OUT / "nosp/joint_draws.npz") as zz:
                d = {k: zz[k][::4] for k in zz.files}
        else:
            full = load(case)
            d = take(full, subset(full, 4200, 135))
        hgresult = hg_check(d, h, g, hg, cat3, ref)
        results[case] = hgresult
        print(
            case,
            "DR3 minus DR4",
            hgresult["dr3_minus_dr4_window_pm"],
            "HG, G, anom residuals",
            *[round(hgresult[k + "_cross_resid"][2], 4) for k in ("hg", "gaia", "anomaly")]
        )
    (OUT / "astrometry.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
