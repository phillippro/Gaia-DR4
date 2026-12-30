"""Check the same nuisance designs in the orbit and comparison fits.

The membership, visits, weights and magnitude bins are fixed. Each trial
uses a single intercept for the comparison stars and a single predicted
median per bin, including when we fit relative shifts of the two fields.
The colour factor always multiplies one free coefficient per star. This
is a sensitivity calculation. It does not reconstruct a Gaia pipeline.
"""
import itertools

import numpy as np
from select_stars import DATA, OUT, LABELS, read, index, save
from projection import design, projection
from summarize import SEED, BOOT, col, matching

MODELS = ("primary", "colour", "field_contrast", "both")


def project(group, item):
    v = sorted(group, key=lambda r: float(r["t_day"]))
    d = design(v)
    compare = item["run"] == "reference"
    o = d.y if compare else projection(d, item)
    factor = np.array([float(z["colour_al"]) for z in v])
    contrast = d.fov - 1.5
    assert np.isfinite(factor).all() and set(np.unique(d.fov)) == {1, 2}
    weights = 1.0 / d.sigma
    # Column 2 is the physical positive intercept. Change its sign for Eq. 2.
    T = weights[:, None] * np.column_stack([o, np.ones(len(o))])
    for label, extra in zip(MODELS, ([], [factor], [contrast], [factor, contrast])):
        x = np.column_stack([d.X, *extra]) * weights[:, None]
        x /= np.linalg.norm(x, axis=0)
        coeff, _, rank, _ = np.linalg.lstsq(x, T, rcond=1.0e-11)
        assert rank == x.shape[1]
        a, b = (T - x @ coeff).T
        aa, bb, ab = a @ a, b @ b, a @ b
        assert bb > 1.0e-18 * (weights @ weights) and aa > 0
        if compare:
            yield dict(model=label, offset=ab / bb, C="", slope="")
        else:
            yield dict(model=label, offset="", C=-ab / np.sqrt(aa * bb), slope=-ab / aa)


def paired(v, rng):
    # Resample exactly the same stars in all four models, in the same order
    # as the main estimator. Its second draw in each bin is a field contrast.
    n = len(v)
    samples = np.empty((BOOT, v.shape[1]))
    for start in range(0, BOOT, 200):
        a = samples[start : start + 200]
        i = rng.integers(n, size=(len(a), n))
        a[:] = np.median(v[i], axis=1)
    for start in range(0, BOOT, 200):
        rng.integers(n, size=(min(200, BOOT - start), n))
    p = np.quantile(samples, [0.025, 0.975], axis=0)
    diff = np.quantile(samples - samples[:, [0]], [0.025, 0.975], axis=0)
    return p, diff


def run():
    metadata = index(OUT / "roster.tsv")
    stars = index(OUT / "field.tsv")
    orbits = index(OUT / "orbits.tsv")
    checks = {r["band"]: r for r in read(OUT / "fields_by_G.tsv")}
    estimates = {}
    for uid, group in itertools.groupby(read(DATA / "visits.tsv.gz"), lambda v: v["source_id"]):
        item = metadata[uid]
        a = list(project(group, item))
        assert uid not in estimates
        estimates[uid] = a
        if uid in stars:
            assert abs(a[0]["offset"] - float(stars[uid]["offset"])) < 1.0e-5
        else:
            assert abs(a[0]["C"] - float(orbits[uid]["C"])) < 1.0e-9
            assert abs(a[0]["slope"] - float(orbits[uid]["slope"])) < 1.0e-8
        if len(estimates) % 1000 == 0:
            print("Matched alternative designs", len(estimates))
    assert set(estimates) == set(stars) | set(orbits)
    rng = np.random.default_rng(SEED)
    calibration = {}
    table = []
    for band in LABELS:
        vals = np.array(
            [
                [r["offset"] for r in estimates[sid]]
                for sid, m in stars.items()
                if m["band"] == band
            ]
        )
        bounds, changes = paired(vals, rng)
        center = np.median(vals, axis=0)
        assert len(vals) == int(checks[band]["contrast_n"]) == int(checks[band]["n"])
        assert np.allclose(
            [center[0], *bounds[:, 0]],
            [float(checks[band][k]) for k in ("median", "low", "high")],
            rtol=1.0e-9,
            atol=1.0e-6,
        )
        for j, model in enumerate(MODELS):
            calibration[band, model] = center[j]
            table.append(
                dict(
                    band=band,
                    model=model,
                    n=len(vals),
                    median=center[j],
                    low=bounds[0, j],
                    high=bounds[1, j],
                    difference=center[j] - center[0],
                    difference_low=changes[0, j],
                    difference_high=changes[1, j],
                )
            )
    save(OUT / "nuisance_field.tsv", table)
    rows = []
    targets = []
    for uid, results in estimates.items():
        r = metadata[uid]
        for t in results:
            pred = calibration[r["band"], t["model"]]
            point = dict(
                source_id=uid,
                run=r["run"],
                band=r["band"],
                interval=r["interval"],
                **t,
                b_reference=pred,
                delta_s=""
            )
            if uid in orbits:
                point["delta_s"] = pred * t["slope"]
                if r["interval"] == "year":
                    targets.append(point)
            rows.append(point)
    save(OUT / "nuisance_stars.tsv.gz", rows)
    result = []
    for run in ("supp", "main"):
        for band in LABELS + ["<4"]:
            cases = [
                r
                for r in targets
                if r["run"] == run
                and (r["band"] == band or (band == "<4" and r["band"] in LABELS[:2]))
            ]
            if not cases:
                continue
            base = col(matching(cases, "model", "primary"), "C")
            for name in MODELS:
                use = matching(cases, "model", name)
                C = col(use, "C")
                delta = col(use, "delta_s")
                z = dict(
                    run=run,
                    band=band,
                    model=name,
                    n=len(C),
                    positive=sum(C > 0),
                    sign_changes=sum(C * base < 0),
                    median_C=np.median(C),
                    decreases=sum(delta < 0),
                    median_absolute_percent=100 * np.median(abs(delta)),
                )
                if band == "<4":
                    print(z)
                result.append(z)
    save(OUT / "nuisance_orbits.tsv", result)


if __name__ == "__main__":
    run()
