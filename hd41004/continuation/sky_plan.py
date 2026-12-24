"""Illustrative B-minus-A geometry and departure of the outer RV from a trend."""
import argparse
from pathlib import Path

import numpy as np
import binary as b
import epoch_audit as audit
import cadence
from speckle import read_fits


def fit_set(base, out):
    fits = {
        "original_high": read_fits(base / "fixed.tsv")[0],
        "original_moderate": b.forecast_branch(base),
        "original_free": read_fits(base / "free.tsv")[0],
    }
    for r in read_fits(out / "augmented_fits.tsv"):
        if r["converged"] == "True":
            fits.setdefault(r["test"] + "_" + r["mode"], r)
    if len(fits) != 11:
        raise ValueError("Missing a converged fit")
    return fits


def geometry(x, jd):
    rel, v = b.outer(jd, x, 1.1, 25.17)
    east, north = 25.17 * (rel - b.reflex(jd, x[6:]))
    return north + 1j * east, -0.4 / 1.1 * v


def check(base, out):
    dates = read_fits(out / "cadence_visibility.tsv")
    jd = np.array([float(r["jd_utc"]) for r in dates])
    labels = [r["date_utc"] for r in dates]
    bank = fit_set(base, out)
    pos, vel = {}, {}
    for name, row in bank.items():
        pos[name], vel[name] = geometry(b.unpack(row), jd)
    sep, pa = audit.tokovinin(2000 + (jd - 2451545.0) / b.YEAR)
    pos["visual_2018"] = sep * np.exp(1j * np.radians(pa))
    rows, contrasts, curvature = [], [], []
    comparisons = [("original_high", "original_moderate"), ("original_moderate", "original_free")]
    comparisons.extend(
        [
            (k + "_fixed", k + "_free")
            for k in ("normal", "student", "student_link", "student_scale")
        ]
    )
    for i, day in enumerate(labels):
        for name, z in pos.items():
            rows.append(
                dict(
                    date_utc=day,
                    orbit=name,
                    sep_mas=abs(z[i]),
                    PA_deg=np.angle(z[i], deg=True) % 360,
                    east_mas=z[i].imag,
                    north_mas=z[i].real,
                )
            )
        for a, d in comparisons:
            contrasts.append(
                dict(
                    date_utc=day,
                    first=a,
                    second=d,
                    sep_difference_mas=abs(pos[a][i]) - abs(pos[d][i]),
                    sky_distance_mas=abs(pos[a][i] - pos[d][i]),
                )
            )
    for program, obs in cadence.schedules():
        idx = [labels.index(d) for d in obs]
        for name, v in vel.items():
            values = {}
            for degree in (1, 2):
                W = cadence.project(jd[idx], degree) if len(obs) > degree + 1 else None
                values[("linear" if degree == 1 else "quadratic") + "_resid_norm_mps"] = (
                    np.linalg.norm(v[idx] @ W) if W is not None else ""
                )
            curvature.append(dict(program=program, orbit=name, **values))
    b.write_table(out / "imaging.tsv", rows)
    b.write_table(out / "contrast.tsv", contrasts)
    b.write_table(out / "outer_rv.tsv", curvature)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    check(args.base, args.out)
