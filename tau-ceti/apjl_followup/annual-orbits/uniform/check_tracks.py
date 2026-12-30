"""Check the sign, units, nuisance fits and interpretation for every fixed track.

This step uses the independent bisection and SVD implementation in community/.
The eccentricity experiment fits synthetic offsets, never the observations.
The rotation experiment retains epoch, phase, eccentricity and inclination.
"""
import itertools
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
from select_stars import DATA, OUT, index, read, save, dump
from projection import design, projection, ellipse, residual

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "community"))
import gaia_al as ga

YEAR = 365.25
RELATIVE_PERI = 2457758.096401967 - (2451545.0 + 17.5 * YEAR)
EE = 0.0167


def artificial(D):
    """Fit -1 by five terms plus four orbital columns at perihelion."""
    s = 1.0 / D.sigma
    X = D.X * s[:, None]
    Q = np.linalg.qr(X)[0]
    d = -(s - Q @ (Q.T @ s))
    d = d / np.linalg.norm(d)
    loss = {}
    for label, e in [("circle", 0.0), ("earth", EE), ("twice", 2 * EE)]:
        u, v = ellipse(D.t, YEAR, e, RELATIVE_PERI)
        A = np.column_stack((u[:, None] * X[:, :2], v[:, None] * X[:, :2]))
        A = A - Q @ (Q.T @ A)
        k = np.linalg.lstsq(A, d, rcond=1.0e-10)[0]
        rem = d - A @ k
        loss[label] = rem @ rem
    return loss


def sign(H, Y):
    a, b = residual(H, np.column_stack((Y[:, 0], Y[:, 1]))).T
    return (a @ b) / np.sqrt((a @ a) * (b @ b))


def rotate(H, orb, quad, s):
    ang = np.pi * (np.arange(180) + 0.5) / 180.0
    v, u, d = residual(H, np.stack((orb / s, quad / s, -1.0 / s), axis=1)).T
    ca = np.cos(ang)
    sa = np.sin(ang)
    num = (d @ v) * ca + (d @ u) * sa
    den = (d @ d) * ((v @ v) * ca ** 2 + 2 * (u @ v) * sa * ca + (u @ u) * sa ** 2)
    c = np.abs(num / np.sqrt(den))
    return np.median(c), np.mean(c >= abs(d @ v) / np.sqrt((d @ d) * (v @ v)))


def track(sid, D, rv, o, measured, change):
    X = D.X
    s = D.sigma
    H = X / s[:, None]
    O = ga.orbital_terms(D, *[float(o[k]) for k in ("period", "eccentricity", "t_periastron")])
    u = 1000 * np.array([float(o[k + "_thiele_innes"]) for k in ("b", "a", "g", "f")])
    b, a, g, f = u
    orb = O @ u
    quad = O @ np.array([-a, b, -f, g])
    diff = np.max(abs(projection(D, o) - orb)) / max(1.0, np.max(abs(orb)))
    assert diff < 1.0e-8
    info = ga.weighted_cosine(X, orb, sigma=s)
    err = abs(info["C"] - float(measured["C"]))
    assert err < 1.0e-8
    assert abs(float(measured["equivalent"]) - info["equivalent_signed_offset"]) < 1.0e-4
    # Fit at the reported shape before and after a direct subtraction.
    y = D.y
    predict = float(change["b_reference"])
    z = np.column_stack((y, y - predict)) / s[:, None]
    fits = np.linalg.lstsq(np.column_stack([H, orb / s]), z, rcond=None)[0][-1]
    delta = fits[1] - fits[0]
    de = abs(float(change["delta_s"]) - delta)
    assert max(de, abs(fits[0] - float(measured["scale"]))) < 1.0e-7
    R = np.column_stack([orb / s, -1.0 / s])
    T = np.column_stack([H, rv["colour_al"] / s])
    alt = sign(T, R) if np.all(np.isfinite(T)) and np.linalg.matrix_rank(T) == 6 else np.nan
    # Allow different zero points for each field, retaining the common direction.
    U = np.column_stack([H, (D.fov - 1.5) / s])
    fcontrast = sign(U, R) if np.linalg.matrix_rank(U) == 6 else np.nan
    rot, tail = rotate(H, orb, quad, s)
    results = artificial(D)
    assert abs((1.0 - results["circle"]) - float(measured["annual"])) < 1.0e-7
    return dict(
        source_id=sid,
        band=o["band"],
        interval=o["interval"],
        run=o["run"],
        C=info["C"],
        color_C=alt,
        field_contrast_C=fcontrast,
        rotated_median=rot,
        rotated_tail=tail,
        orbit_error=diff,
        C_error=err,
        scale_error=de,
        direct_change=delta,
        **results
    )


def run():
    catalog = index(OUT / "roster.tsv")
    stats = index(OUT / "orbits.tsv")
    fields = index(OUT / "field.tsv")
    shifts = index(OUT / "changes.tsv")
    assert set(stats) == set(shifts)
    flags = []
    tracks = []
    visits = 0
    for sid, group in itertools.groupby(
        read(DATA / "visits.tsv.gz"), lambda row: row["source_id"]
    ):
        rows = list(group)
        D = design(rows)
        assert set(D.fov) <= {1, 2}
        order = np.argsort([float(r["t_day"]) for r in rows], kind="stable")
        rv = {
            k: np.array([float(rows[i][k]) for i in order])
            for k in ["colour_al", "gate4_weight", "upper_flags"]
        }
        assert np.allclose(
            rv["gate4_weight"],
            [ga.decode_mixture(rows[j]["gate_weights"]).get(4, 0.0) for j in order],
        )
        flags.append(
            dict(
                source_id=sid,
                n=len(rows),
                flagged=int((rv["upper_flags"] > 0).sum()),
                mixed=int(sum("," in r["gate_weights"] for r in rows)),
            )
        )
        visits += len(rows)
        if sid in fields:
            Z = np.column_stack((D.X, np.ones(len(rows))))
            coef = np.linalg.lstsq(Z / D.sigma[:, None], D.y / D.sigma, rcond=None)[0]
            assert abs(coef[-1] - float(fields[sid]["offset"])) < 1.0e-6
            continue
        tracks.append(track(sid, D, rv, catalog[sid], stats[sid], shifts[sid]))
        if len(tracks) % 500 == 0:
            print("Checked", len(tracks))
    assert set(stats) == {r["source_id"] for r in tracks}
    assert len(tracks) + len(fields) == len(flags)
    save(OUT / "track_checks.tsv", tracks)
    save(OUT / "gate_support.tsv", flags)
    quality = dict(
        n=len(tracks),
        visits=visits,
        flagged_visits=sum(z["flagged"] for z in flags),
        mixed_visits=sum(z["mixed"] for z in flags),
    )
    for key in ["circle", "earth", "twice"]:
        quality[key] = np.quantile([r[key] for r in tracks], [0.1, 0.5, 0.9]).tolist()
    for key in ["orbit_error", "C_error", "scale_error"]:
        quality[key] = float(max(z[key] for z in tracks))
    quality["twice_better"] = sum(int(z["twice"] < z["circle"]) for z in tracks)
    quality["positive_controls"] = {}
    for name, a in [
        ("below4", lambda r: r["band"] in ("<3", "3-4")),
        ("4-5", lambda r: r["band"] == "4-5"),
        ("main6+", lambda r: r["run"] == "main" and r["band"] not in ("<3", "3-4", "4-5", "5-6")),
    ]:
        group = [r for r in tracks if r["interval"] == "year" and a(r)]
        record = {}
        for k in ["C", "color_C", "field_contrast_C", "rotated_median"]:
            v = np.asarray([r[k] for r in group])
            v = v[np.isfinite(v)]
            record[k] = dict(
                n=len(v),
                positive=int(sum(v > 0)),
                median=float(np.median(v)),
                abs_median=float(np.median(abs(v))),
            )
        quality["positive_controls"][name] = record
    dump(OUT / "track_checks.json", quality)
    print(
        "Checks",
        quality["n"],
        "max |C error|",
        quality["C_error"],
        "max |change error|",
        quality["scale_error"],
    )
    print(
        "Synthetic median residual power", *[quality[k][1] for k in ["circle", "earth", "twice"]]
    )


if __name__ == "__main__":
    run()
