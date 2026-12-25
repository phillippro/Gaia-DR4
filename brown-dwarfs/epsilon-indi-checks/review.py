"""Test ε Indi mass limits and recovery statistics with the companion-data tables.

Run python3 review.py [path/to/companion-data] from this folder.
The original input, products and archive manifests remain untouched.
"""
import csv
import os
import sys
from pathlib import Path
from copy import deepcopy

for name in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
DEFAULT = ROOT.parent / "companion-data"
DATA = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else DEFAULT
sys.path.insert(0, str(DATA))
os.chdir(DATA)
import numpy as np
from scipy.stats import chi2
from fors_orbit import Projected
from indi_follow import visits, make
from indi_complete import Correlated
from indi_split import Channel
from indi_model import physical
from inventory import read
from orbit_bounds import support, orientations
from satellite import HOSTS, YEAR, template, reflex, jacobian

N = 96
DIRECTIONS = orientations(N)
FACTOR = 1 / np.cos(np.pi / (2 * N)) ** 2
PERIODS = [20.0, 30.0, 54.703703703703695, 60.0, 87.0, 100.0, 150.0, 169.0, 180.0]
SIG = chi2.ppf(0.99, 4)


def write(name, rows):
    with (ROOT / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def bound(x, y, name, host, p, base):
    b, edge, low, up = support(x, y, DIRECTIONS, FACTOR)
    mass = base["mass_" + host]
    scale = reflex(p, 1.0, mass, base["parallax"])
    # The fit defines a fixed total subsystem mass.
    a = ((p / YEAR) ** 2 * mass / 1047.35) ** (1 / 3)
    assert abs(a * base["parallax"] / mass - scale) < 1.0e-12
    assert np.isclose(np.linalg.norm(x @ (edge - b)) ** 2, SIG, rtol=1.0e-8)
    return (
        dict(
            model=name,
            host=host,
            period_d=p,
            a_au=a,
            mas_per_mj=scale,
            axis_99_mas=up,
            upper_mj=up / scale,
            lower_bracket_mj=low / scale,
            gain=float(np.linalg.norm(x @ b) ** 2),
            best_mj=np.linalg.norm(b.reshape(2, 2), 2) / scale,
            edge_chi2_nonlinear="",
        ),
        edge,
    )


def split(c, host, p, base):
    raw = c.waves(host, [p])[0]
    x = c.project(raw)
    r, edge = bound(x, c.r, c.name, host, p, base)
    if p == 100:
        r["edge_chi2_nonlinear"] = c.fit(signal=raw @ edge).chi2 - c.fit(shape=raw).chi2
    return r


def solution(m):
    fit = m.fit()
    J = jacobian(m, fit.p)
    assert np.linalg.matrix_rank(J) == J.shape[1]
    Q = np.linalg.qr(J)[0]
    y = fit.white - Q @ (Q.T @ fit.white)
    return fit, Q, y


def joint(m, sol, name, host, p, base, refit=False):
    fit, Q, y = sol
    w = template(m, host, [p])[0]
    z = m.whiten(w)
    x = z - Q @ (Q.T @ z)
    row, edge = bound(x, y, name, host, p, base)
    if refit:
        # Full nonlinear re-fit at a feasible point near the angular upper bound.
        best = m.fit(fit.p[:4], extra=w)
        near = m.fit(best.p[:4], data=m.y - w @ edge)
        row["edge_chi2_nonlinear"] = near.white @ near.white - best.white @ best.white
    return row


def omitted(model, mask, remove_primary=False):
    m = deepcopy(model)
    # All selected rows are independent of the others in the nominal whitening.
    # Give excluded entries exactly zero weight. The two FORS2 slots stay paired.
    if remove_primary:
        assert not np.intersect1d(np.r_[m.first, m.second], np.r_[m.star, m.tie]).size
        m.sigma[np.r_[m.star, m.tie]] = np.inf
        m.base = m.base[:, :9].copy()
    deleted = np.where(mask)[0]
    m.sigma[m.ng + np.r_[deleted, len(m.n) + deleted]] = np.inf
    return m


def noise_by_group(c):
    # Trace of residual projection is the expected squared whitened residual.
    lab = c.m.n.instrument.to_numpy()
    labels = np.tile(lab, 2)[c.ix - c.m.ng]
    rows = []
    for g in ["all", *np.unique(labels)]:
        ind = labels == g if g != "all" else np.ones(len(labels), bool)
        e = float(np.sum(1 - c.leverage[ind]))
        r = float(np.sum(c.null.residual[ind] ** 2))
        rows.append(dict(channel=g, n=int(ind.sum()), chi2=r, expected=e, ratio=r / e))
    np.testing.assert_allclose(
        [sum(r[k] for r in rows[1:]) for k in ("chi2", "expected")], [c.null.chi2, c.dof]
    )
    write("imaging_scatter.csv", rows)
    print("Imaging-only chi2 dof lower tail", c.null.chi2, c.dof, chi2.cdf(c.null.chi2, c.dof))


def survey():
    f = Path("../moons/results/expanded_recovery.csv")
    if not f.is_file():
        print(
            "Skipping optional 126-source single-object benchmark. Requires sibling moons project."
        )
        return
    full = [r for r in read(f) if r["scope"] == "expanded"]
    rows = []
    for p, mass in sorted({(float(r["period_d"]), float(r["moon_mj"])) for r in full}):
        here = [r for r in full if (float(r["period_d"]), float(r["moon_mj"])) == (p, mass)]
        assert len(here) == len(set(r["source_id"] for r in here))
        best = max(here, key=lambda r: int(r["correct"]))
        total = sum(int(r["correct"]) for r in here)
        assert all(int(r["n"]) == 256 for r in here)
        rows.append(
            dict(
                period_d=p,
                mass_mj=mass,
                eligible_sources=len(here),
                trials=256 * len(here),
                recovered=total,
                nonzero=sum(int(r["correct"]) > 0 for r in here),
                expected_recoveries_if_one_each=total / 256,
                largest_contributor=best["name"] if total else "",
                largest_count=int(best["correct"]),
            )
        )
    assert sum(x["trials"] for x in rows if x["mass_mj"] == 0.054) == 253952
    assert sum(x["recovered"] for x in rows if x["mass_mj"] == 0.054) == 0
    write("survey_sensitivity.csv", rows)
    print([r for r in rows if r["period_d"] == 100 and r["mass_mj"] == 1])


def main():
    survey()
    extra = visits()
    optical = [r for r in read("results/fors_epochs.csv") if r["accepted"] == "True"]
    model = Projected(extra, optical)
    sol = solution(model)
    base = physical(sol[0].p)
    images = Channel(model, True)
    gaia = Channel(make([], part="gaia"), False)
    for c in [gaia, images]:
        prev = next(r for r in read("results/indi_split_binary.csv") if r["source"] == c.name)
        assert abs(c.null.chi2 - float(prev["chi2"])) < 1.0e-6 and c.dof == int(prev["dof"])
    noise_by_group(images)
    I = model.n.instrument.to_numpy()
    naco = np.char.startswith(I.astype(str), "NACO")
    years = np.floor(model.n.year.to_numpy()).astype(int)
    assert naco.sum() == 37 and len(I) == 58
    variants = {
        "joint": model,
        "Gaia and published NACO": omitted(model, I != "NACO"),
        "omit star A": omitted(model, np.zeros(len(I), bool), True),
        "omit NACO": omitted(model, naco),
        "omit 32 published NACO": omitted(model, I == "NACO"),
        "omit 5 new NACO": omitted(model, I == "NACO new"),
        "omit FORS2": omitted(model, I == "FORS2 projected"),
        "omit HST": omitted(model, np.isin(I, ["ACS", "NICMOS"])),
        "omit JWST": omitted(model, np.isin(I, ["MIRI", "NIRSPEC"])),
        "shared calibration": Correlated(extra, optical),
    }
    doubled = deepcopy(model)
    doubled.sigma[doubled.ng :] *= 2
    variants["double image errors"] = doubled
    for y in sorted(set(years[naco])):
        variants["omit NACO %d" % y] = omitted(model, naco & (years == y))
    rows = []
    for p in PERIODS:
        for host in HOSTS:
            for channel in (gaia, images):
                rows.append(split(channel, host, p, base))
    for name, m in variants.items():
        cand = sol if name == "joint" else solution(m)
        for p in PERIODS:
            for host in HOSTS:
                rows.append(joint(m, cand, name, host, p, base, refit=p == 100))
    for r in rows:
        if r["period_d"] == 100.0:
            print(
                r["model"], r["host"], round(r["upper_mj"], 4), round(r["edge_chi2_nonlinear"], 5)
            )
        if r["model"] == "images" and r["host"] == "Ba":
            peer = next(
                t
                for t in rows
                if t["period_d"] == r["period_d"] and t["host"] == "Bb" and t["model"] == "images"
            )
            np.testing.assert_allclose(r["axis_99_mas"], peer["axis_99_mas"], rtol=1.0e-9)
    previous = read("results/indi_final_bounds.csv")
    for t in previous:
        if t["setting"] != "combined" or float(t["ecc"]) != 0:
            continue
        (r,) = [
            r
            for r in rows
            if r["model"] == "joint" and r["period_d"] == float(t["day"]) and r["host"] == t["host"]
        ]
        np.testing.assert_allclose(r["upper_mj"], float(t["mass_99"]), rtol=1.0e-7)
    write("epsilon_indi_tests.csv", rows)
    # Around the 100 d example, use precisely the original frequency grid.
    pgrid = [
        float(r["period"])
        for r in read("results/indi_split_grid.csv")
        if 90 <= float(r["period"]) <= 110
    ]
    near = []
    for p in pgrid:
        for host in HOSTS:
            near.extend(
                [
                    split(gaia, host, p, base),
                    split(images, host, p, base),
                    joint(model, sol, "joint", host, p, base),
                ]
            )
    write("epsilon_indi_near_100d.csv", near)
    print("Numbers of entries", len(rows), len(near))
    for host in HOSTS:
        for name in ("Gaia", "images", "joint"):
            x = [r["upper_mj"] for r in near if r["host"] == host and r["model"] == name]
            print(host, name, len(x), np.round(np.percentile(x, [0, 50, 100]), 4))


if __name__ == "__main__":
    main()
