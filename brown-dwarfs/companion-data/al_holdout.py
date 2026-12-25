"""Fit Gaia orbits to VMC with offsets/proper motion/parallax as nuisance terms."""
from collections import defaultdict

import numpy as np

from aljoint import Fit, S, blocks, positions
from inventory import read, save


def orbit_list():
    data = read("results/al_kepler.csv")
    rows = []
    for q in read("input/prior_long_checks.csv"):
        if q["source_id"] == S:
            rows.append(
                (
                    "original Gaia",
                    float(q["day"]),
                    0.0,
                    0.0,
                    np.array([float(q[k]) for k in ["cos_E", "sin_E", "cos_N", "sin_N"]]),
                )
            )
    for a in data:
        if a["scenario"] != "Gaia only" or a["limit"] != "free":
            continue
        rows.append(
            (
                "both Gaia " + a["shape"],
                float(a["period_d"]),
                float(a["ecc"]),
                float(a["phase"]),
                np.array([float(a[k]) for k in "AFBG"]),
            )
        )
    for z in read("input/joint_shapes.csv"):
        if z["source_id"] == S and z["window"] != "short":
            rows.append(
                (
                    "capped " + z["window"],
                    float(z["grid_day"]),
                    float(z["ecc"]),
                    float(z["phase"]),
                    np.array([float(z[x]) for x in "AFBG"]),
                )
            )
    return rows


def wild(y, w, group, n=16383):
    # Fit and center the nuisance design first. Each group receives one sign.
    g = np.bincount(group, weights=y * w)
    if len(g) < 15:
        arr = 1 - 2 * ((np.arange(1 << len(g))[:, None] >> np.arange(len(g))) & 1)
        return np.mean(abs(arr @ g) >= abs(g.sum()) - 1.0e-10)
    vals = np.random.default_rng(44731).choice([-1.0, 1.0], (n, len(g))) @ g
    return (np.sum(abs(vals) >= abs(g.sum()) - 1.0e-10) + 1.0) / (n + 1.0)


def study(f, orbit, extra=None):
    name, p, e, ph, c = orbit
    raw = f.basis(p, e, ph) @ c
    R = f.R
    n = f.df
    if extra is not None:
        rank = np.linalg.matrix_rank(R @ extra)
        if rank < extra.shape[1]:
            return {}
        Q = np.linalg.qr(R @ extra)[0]
        R = R - Q @ (Q.T @ R)
        n -= rank
    w = R @ raw
    y = R @ f.y
    nrm = w @ w
    fit = y @ w / nrm
    z = y - w * fit
    err = np.sqrt((z @ z) / (n - 1) / nrm)
    return dict(
        orbit=name,
        period_d=p,
        axis_mas=np.linalg.norm(c.reshape(2, 2), 2),
        epochs=len(y) // 2,
        dof=n,
        chi0=y @ y,
        chi1=(y - w) @ (y - w),
        gain=2 * y @ w - nrm,
        expected_snr=np.sqrt(nrm),
        best_scale=fit,
        fixed_noise_se=nrm ** -0.5,
        student_se=err,
        student=fit / err,
        p_group7=wild(y, w, f.g),
        groups=f.g.max() + 1,
        p_nightly=wild(y, w, blocks(f.t, 0.5) - 1),
        p_month=wild(y, w, blocks(f.t, 30) - 1),
        rms_null_mas=np.sqrt(np.mean((y * f.s) ** 2)),
        rms_at_scale_mas=np.sqrt(np.mean((z * f.s) ** 2)),
        rms_at_fixed_mas=np.sqrt(np.mean(((y - w) * f.s) ** 2)),
    )


def covariates(f):
    rows = read("results/" + f.options["images"] + "_plates.csv")
    rows = [
        r
        for r in rows
        if r["profile"] == f.options["profile"]
        and r["source_id"] == S
        and r["admit"] == "1"
        and r["band"] == "Ks"
    ]
    q = defaultdict(list)
    for r in rows:
        q[int(float(r["mjd"]))].append(r)
    for v in [
        "field_fwhm",
        "fwhm_px",
        "contrast",
        "raw_peak",
        "profile_rms",
        "nearest_px",
        "register",
        "px",
        "py",
    ]:
        u = np.array([np.median([float(a[v]) for a in q[z["night"]]]) for z in f.z])
        t = np.tile((u - np.mean(u)) / np.std(u), 2)
        yield v, np.column_stack([t * f.u, t * f.v])


def main():
    out = []
    poses = []
    profiles = []
    controls = []
    for kind in ("vista", "paw"):
        for mod in ("moffat", "gauss"):
            for calib in ("affine", "translation"):
                for bands in ["Ks", "J Y", "Ks J Y"]:
                    for plx in ("free", "fixed"):
                        for omit in (None, "last") if bands == "Ks" else (None,):
                            f = Fit(
                                sample="ir",
                                kind=kind,
                                profile=mod,
                                calib=calib,
                                bands=bands,
                                plx=plx,
                                omit=omit,
                            )
                            for r in orbit_list():
                                out.append(dict(**f.options, **study(f, r)))
                            if calib == "affine" and bands == "Ks" and not omit:
                                for v, z in covariates(f):
                                    h = study(f, orbit_list()[0], z)
                                    if h:
                                        controls.append(dict(**f.options, additional=v, **h))
                if calib == "affine":
                    z = positions(kind, mod, bands="Ks J Y")
                    for r in z:
                        poses.append(dict(images=kind, profile=mod, **r))
        for prof in ("gauss", "moffat"):
            for law in ("field", "constant"):
                for bands in ("Ks", "Ks J Y"):
                    f = Fit(kind=kind, profile=prof, err=law, bands=bands)
                    profiles.append(dict(**f.options, **f.peak()))
    save("results/al_ir_nights.csv", poses)
    save("results/al_ir_holdout.csv", out)
    save("results/al_ir_covariates.csv", controls)
    save("results/al_ir_joint.csv", profiles)
    for r in out:
        if (
            r["profile"] == "moffat"
            and r["calib"] == "affine"
            and r["plx"] == "free"
            and r["omit"] is None
            and r["orbit"] in ["original Gaia", "both Gaia circular"]
        ):
            print(
                r["images"],
                r["bands"],
                r["orbit"],
                r["epochs"],
                *[
                    round(r[k], 4)
                    for k in ["best_scale", "student", "gain", "p_group7", "p_nightly", "p_month"]
                ],
                flush=True
            )


if __name__ == "__main__":
    main()
