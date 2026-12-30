"""Exploratory check for a gradient within a magnitude bin.

The 3–4 mag imbalance was first noticed during the revision. All selected
field stars, sky folds and bins are unchanged. No regression choice enters
the primary correction, sign counts, or figure. There is one alternative
per bin, the median pairwise slope with a median residual intercept.
"""
from pathlib import Path
import argparse

import numpy as np
from select_stars import OUT, DATA, LABELS, read, index, save, dump
from summarize import col, matching, typical


def line(x, y):
    i, j = np.triu_indices(len(x), k=1)
    diff = x[i] - x[j]
    q = diff != 0
    slope = np.median((y[i] - y[j])[q] / diff[q])
    constant = np.median(y - slope * x)
    return constant, slope


def assess(loc=OUT):
    stars = list(read(loc / "field.tsv"))
    pub = [r for r in read(loc / "orbits.tsv") if r["interval"] == "year"]
    ref = index(loc / "field_predictions.tsv")
    report = []
    points = []
    impact = []
    contrast = []
    for name in LABELS:
        use = matching(stars, "band", name)
        x = col(use, "G")
        y = col(use, "offset")
        sky = col(use, "region").astype(int)
        base = np.median(y)
        a, b = line(x, y)
        constant = np.zeros(len(use))
        linear = np.zeros(len(use))
        extr = np.zeros(len(use), bool)
        for k in np.unique(sky):
            test = sky == k
            X, Y = x[~test], y[~test]
            c, m = line(X, Y)
            constant[test] = np.median(Y)
            linear[test] = c + m * x[test]
            extr[test] = (x[test] < X.min()) | (x[test] > X.max())
        for i, r in enumerate(use):
            sid = r["source_id"]
            assert np.isclose(float(ref[sid]["heldout_prediction"]), constant[i])
            points.append(
                dict(
                    source_id=sid,
                    band=name,
                    region=sky[i],
                    G=x[i],
                    offset=y[i],
                    median_held_out=constant[i],
                    trend_held_out=linear[i],
                    extrapolation=int(extr[i]),
                )
            )
        report.append(
            dict(
                band=name,
                n=len(x),
                G_min=x.min(),
                G_median=np.median(x),
                G_max=x.max(),
                median_b=base,
                slope_uas_per_mag=b,
                intercept_uas=a,
                error_zero=np.median(abs(y)),
                error_median=np.median(abs(y - constant)),
                error_line=np.median(abs(y - linear)),
                better_line=int(np.sum(abs(y - constant) > abs(y - linear))),
                extrapolations=int(sum(extr)),
            )
        )
        for run in ["supp", "main"]:
            r = [z for z in pub if z["band"] == name and z["run"] == run]
            if not r:
                continue
            g = col(r, "G")
            v = col(r, "slope")
            S = col(r, "scale")
            predicted = a + b * g
            extrapolate = (g < x.min()) | (g > x.max())
            for k, t in enumerate(r):
                impact.append(
                    dict(
                        source_id=t["source_id"],
                        run=run,
                        band=name,
                        G=g[k],
                        scale=S[k],
                        b_constant=base,
                        b_line=predicted[k],
                        delta_constant=base * v[k],
                        delta_line=predicted[k] * v[k],
                        extrapolation=int(extrapolate[k]),
                    )
                )
            contrast.append(
                dict(
                    run=run,
                    band=name,
                    n=len(g),
                    G_field=typical(x),
                    G_track=typical(g),
                    median_field=base,
                    median_prediction=typical(predicted),
                    median_percent=100 * typical(abs(base * v)),
                    gradient_percent=100 * typical(abs(predicted * v)),
                    constant_same_direction=int(sum(base * v < 0)),
                    trend_same_direction=int(sum(predicted * v < 0)),
                    constant_below_zero=int(sum(S + base * v < 0)),
                    trend_below_zero=int(sum(S + predicted * v < 0)),
                    extrapolated=int(sum(extrapolate)),
                )
            )
    save(loc / "gradient_field.tsv", report)
    save(loc / "gradient_predictions.tsv", points)
    save(loc / "gradient_impact.tsv", impact)
    save(loc / "gradient_summary.tsv", contrast)
    g = index(DATA / "case_elements.tsv")["2452378776434477184"]["G"]
    case_score = json_read(OUT / "cases.json")["tau"]["precision"]
    a = report[1]["intercept_uas"]
    b = report[1]["slope_uas_per_mag"]
    near = [c for c in impact if float(c["G"]) < 4]

    def summary(k):
        shift = col(near, "delta_" + k)
        return dict(
            median_percent=100 * typical(abs(shift)),
            same_direction=int(sum(shift < 0)),
            negative_coefficient=int(sum(shift + col(near, "scale") < 0)),
        )

    z = dict(
        below4_median=summary("constant"),
        below4_line=summary("line"),
        tau_G=float(g),
        tau_line_b=a + b * float(g),
        tau_line_s=case_score["scale"] + case_score["slope"] * (a + b * float(g)),
    )
    dump(loc / "gradient.json", z)
    print("Within-bin gradient check", z)


def json_read(path):
    import json

    return json.loads(path.read_text())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", type=Path)
    args = p.parse_args()
    if args.preview:
        assert args.preview.resolve() != OUT.resolve()
    assess(args.preview or OUT)
