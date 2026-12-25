"""Age-dependent joint astrometry and injection trials on SIPS J2045-6332.

These are illustrative low- and high-mass interpretations of the unresolved
spectrum. The individual Gaia masses are unknown. The fit does not use these
models to infer the actual age.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import table
from download import ROOT
from epochs import EPOCH, YEAR, blocks, read_file, select
from family import paired
from long_sensitivity import estimate
from orbit_limit import basis, best_fit, calibrate
from physical import wilson
from resolved import stack, unambiguous
from search import JUP, Scan, angular, dark_mass, orientations, reflex, score, wave
from survey import N_NULL, NOISE, SEED, draw

BRIGHT = "6450595924277607040"
FAINT = "6450595924275742848"
IDS = (BRIGHT, FAINT)
# Endpoints of the evolutionary-model estimates in arXiv:2611.21986
# (primary values at older ages are approximate lower limits).
AGES = {"young": (0.015, 0.011), "older low": (0.043, 0.038), "older high": (0.046, 0.043)}
PERIODS = (7.0, 30.0, 100.0, 300.0, 365.25, 500.0, 650.0, 800.0)
MASSES = (0.1, 0.3, 1.0, 2.0, 3.0, 5.0)


def observations(root, out):
    refs = table(ROOT, "pair_inputs").set_index("source_id")
    frame = {}
    for sid in IDS:
        raw = read_file(root / (refs.loc[sid, "source_batch"] + ".csv"))[0]
        data, flag = select(raw[raw.source_id == sid].sort_values("day"), 2)
        if flag != "single":
            raise ValueError("Expected single peak SIPS visits")
        frame[sid] = data
    meta = table(out, "companions").set_index("source_id")
    if meta.loc[BRIGHT, "companion_id"] != FAINT or meta.loc[FAINT, "companion_id"] != BRIGHT:
        raise ValueError("Not a reciprocal pair")
    a, b = meta.loc[BRIGHT], meta.loc[FAINT]
    # A small-angle tangent direction is adequate at 0.8 arcsec.
    east = (b.ra_deg - a.ra_deg) * np.cos(np.deg2rad(0.5 * (a.dec_deg + b.dec_deg)))
    north = b.dec_deg - a.dec_deg
    direction = np.array([east, north]) / np.hypot(east, north)
    return frame, a.pair_parallax_mas, a.sep_arcsec, direction


def radial_model(frames, source, masses, direction):
    """Shared parallax, independent positions, motions and colour, radial curvature.

    The projected relative acceleration along the binary separation is fitted
    as a signed scalar. For the acceleration of A the factor is mB / (mA+mB).
    For B it is -mA / (mA+mB). The sign is free for this diagnostic.
    """
    options = {k: (1, None) for k in IDS}
    s, scales = stack(frames, options, source)
    col = []
    keys = sorted(IDS)
    for sid in keys:
        data = frames[sid]
        factor = (masses[1] if sid == BRIGHT else -masses[0]) / sum(masses)
        sky = data[["u", "v"]].to_numpy() @ direction
        col.extend(factor * 0.5 * ((data.day.to_numpy() - EPOCH) / YEAR) ** 2 * sky)
    times = np.concatenate([frames[k].day.to_numpy() for k in keys])
    extra = np.asarray(col)[np.argsort(times, kind="stable")]
    x = np.column_stack([s.x, extra])
    scan = Scan(s.data, x, build=False)
    beta = np.linalg.lstsq(scan.w, s.data.y / s.sigma, rcond=None)[0]
    cov = np.linalg.inv(scan.w.T @ scan.w)
    return (
        scan,
        dict(
            plx_fit=beta[4],
            plx_se=np.sqrt(cov[4, 4]) * scan.scale,
            accel_fit=beta[-1],
            accel_se=np.sqrt(cov[-1, -1]) * scan.scale,
            gain_accel=s.chi - scan.chi,
            bright_scale=scales[BRIGHT],
            faint_scale=scales[FAINT],
        ),
    )


def search_grid(scan, span):
    upper = min(900.0, span * 0.5)
    short = np.linspace(1.0 / 300.0, 1.0, int(np.ceil(5.0 * span * (1.0 - 1.0 / 300.0))) + 1)
    long_grid = np.linspace(
        1.0 / upper, 1.0 / 300.0, int(np.ceil(20.0 * span * (1.0 / 300.0 - 1.0 / upper))) + 1
    )
    scan.build(np.r_[long_grid[:-1], short])
    return upper


def trial(root, frames, plx, sep, direction, age, sid, n):
    masses = AGES[age]
    host = masses[IDS.index(sid)] * JUP
    cap = min(0.3 * host, 13.0)
    scan, stats = radial_model(frames, sid, masses, direction)
    span = np.ptp(frames[sid].day.to_numpy())
    upper = search_grid(scan, span)
    limits = reflex(scan.period, cap, host, plx)
    parts = basis(scan)
    j, gain, coeff, _ = best_fit(scan, limits, parts)
    axis = angular(coeff)[0]
    p = scan.period[j]
    proj = 1000.0 * sep / plx
    record = dict(
        source_id=sid,
        component="bright" if sid == BRIGHT else "faint",
        scenario=age,
        host_mj=host,
        cap_mj=cap,
        projected_au=proj,
        position_angle_deg=np.degrees(np.arctan2(*direction)) % 360.0,
        sep_arcsec=sep,
        parallax_mas=plx,
        n=len(frames[sid]),
        matches=len(unambiguous(frames[BRIGHT], frames[FAINT])[0]),
        max_accel=4 * np.pi ** 2 * sum(masses) * plx / proj ** 2,
        circular_scale_yr=np.sqrt(proj ** 3 / sum(masses)),
        **stats,
        grid_count=len(scan.period),
        upper_d=upper,
        grid_day=p,
        axis_mas=axis,
        free_at_same_mas=scan.alpha[j],
        at_cap=axis >= limits[j] * (1.0 - 1.0e-7),
        dark_mj=dark_mass(p, axis, host, plx),
        score=score(gain / scan.chi, scan.df0),
        n_null=n
    )
    labels = blocks(scan.t)
    group = (int(BRIGHT), labels, int(labels[-1] + 1))
    # Identical chronological rows, grouped signs and Gaussian fields in the
    # two directions. The covariance scales are frozen at the separate fits.
    folder = root / "sips" / sid / age.replace(" ", "_")
    folder.mkdir(exist_ok=True, parents=True)
    noise = calibrate(folder, scan, BRIGHT, group, n, limits, parts)
    print("SIPS", sid, age, p, record["score"], flush=True)
    return record, noise, group


def inject(frames, plx, direction, age, sid, cut, n):
    masses = AGES[age]
    host = masses[IDS.index(sid)] * JUP
    cap = min(0.3 * host, 13.0)
    s, _ = radial_model(frames, sid, masses, direction)
    span = np.ptp(frames[sid].day.to_numpy())
    upper = search_grid(s, span)
    limits = reflex(s.period, cap, host, plx)
    parts = basis(s)
    labels = blocks(s.t)
    group = (int(BRIGHT), labels, int(labels[-1] + 1))
    noise = {law: s.resid(draw(s, BRIGHT, group, law, n, stage=764)) for law in NOISE}
    sky = orientations(np.random.default_rng([SEED, 764, int(sid)]), n)
    for p in PERIODS:
        if p > upper:
            continue
        unit = s.resid(wave(s.data, p) @ sky / s.sigma[:, None])
        for mass in MASSES:
            if mass > cap:
                continue
            displacement = reflex(p, mass, host, plx)
            for law in NOISE:
                scores, periods = estimate(s, parts, limits, noise[law] + displacement * unit)
                ok = scores > cut[law]
                hits = int(sum(ok & (np.abs(1.0 / periods - 1.0 / p) < 0.5 / span)))
                lo, hi = wilson(hits, n)
                yield dict(
                    source_id=sid,
                    scenario=age,
                    period_d=p,
                    moon_mj=mass,
                    host_mj=host,
                    noise=law,
                    n=n,
                    axis_mas=displacement,
                    above=int(sum(ok)),
                    correct=hits,
                    within_ten_pct=int(sum(ok & (np.abs(periods / p - 1) < 0.1))),
                    fraction=hits / n,
                    lo95=lo,
                    hi95=hi,
                )


def process(root, out, n_null, n_inject):
    data, plx, sep, axis = observations(root, out)
    cases = [(age, sid) for age in AGES for sid in IDS]
    tests = [trial(root, data, plx, sep, axis, age, sid, n_null) for age, sid in cases]
    results = pd.DataFrame([r for r, _, _ in tests])
    thresholds = {}
    for law in NOISE:
        nulls = np.array([s[law] for _, s, _ in tests])
        p, rank, allp = paired(results.score.to_numpy(), nulls)
        results[law + "_source"] = p
        results[law + "_six"] = allp
        results[law + "_rank_six"] = rank
        thresholds[law] = float(np.quantile(nulls.max(axis=0), 0.99, method="higher"))
    results.to_csv(out / "sips.csv", index=False, float_format="%.10g")
    (out / "sips.json").write_text(json.dumps(thresholds, indent=2) + "\n")
    injections = []
    for age, sid in cases:
        injections.extend(inject(data, plx, axis, age, sid, thresholds, n_inject))
        print("SIPS recovery", age, sid, flush=True)
    pd.DataFrame(injections).to_csv(out / "sips_recovery.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--draws", type=int, default=N_NULL)
    p.add_argument("--inject", type=int, default=256)
    args = p.parse_args()
    process(args.cache, args.out, args.draws, args.inject)
