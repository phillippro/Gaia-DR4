"""Apply the field rule to fixed bright tracks, leaving each target region out.

This sensitivity check was added after the primary search results were
available. It reuses all 31 central bright tracks and both named examples.
No automatic correction of epoch files. All errors are conditional.
"""
import sys, itertools
import numpy as np
import paired as p
from select_stars import dump
from geometry import TAU

sys.path.insert(0, str(p.HERE.parent / "community"))
from gaia_al import constrained_offset, load_visits, orbital_terms, projected_track
from published import published_track

HD = "553480551264062848"


def run():
    stars = p.index(p.OUT / "field.tsv")
    orbits = p.index(p.OUT / "orbits.tsv")
    bright = p.index(p.OUT / "bright31.tsv")
    roster = p.index(p.OUT / "roster.tsv")
    examples = p.index(p.DATA / "case_elements.tsv")
    assert len(bright) == 31 and not set(bright).intersection(examples)
    cal = p.fit_calibrations(stars)
    result = []

    def one(d, track, G, group):
        from select_stars import label

        region = int(d.sid) >> 59
        b = label(G)
        fit = cal[b, region, region]
        for tag, (m, s) in zip(p.METHODS, p.recipes(fit, G)):
            if tag == "free":
                continue
            r = constrained_offset(d.X, d.y, track, m, s, sigma=d.sigma)
            if tag == "sky":
                base = r
                if d.sid != TAU:
                    ref = orbits[d.sid]
                    assert abs(float(ref["C"]) - r["C_W"]) < 1.0e-9
                    assert abs(float(ref["scale"]) - r["scale"]) < 1.0e-8
            result.append(
                dict(
                    source_id=d.sid,
                    group=group,
                    band=b,
                    G=G,
                    region=region,
                    method=tag,
                    difference=r["scale"] - base["scale"],
                    **r
                )
            )

    for sid, rows in itertools.groupby(
        p.read(p.DATA / "visits.tsv.gz"), key=lambda r: r["source_id"]
    ):
        if sid not in bright and sid != HD:
            continue
        d = load_visits(list(rows))
        one(
            d,
            published_track(d, roster[sid]),
            float(roster[sid]["G"]),
            "bright" if sid != HD else "HD33564",
        )
    d = load_visits(p.read(p.OUT / "tau_visits.tsv"))
    track = projected_track(
        orbital_terms(d, 385.2), *np.deg2rad([48.0, 60.0, 311.0]), axis=590.0
    )
    one(d, track, float(examples[TAU]["G"]), "TauCeti")
    assert len(result) == 33 * 6
    p.save(p.TARGET / "target_scales.tsv", result)

    def med(rows, k, ab=False):
        v = np.array([x[k] for x in rows])
        return float(np.median(abs(v) if ab else v))

    summary = {}
    for tag in p.METHODS:
        if tag == "free":
            continue
        sample = [r for r in result if r["group"] == "bright" and r["method"] == tag]
        assert len(sample) == 31
        summary[tag] = dict(
            delta=med(sample, "difference", True),
            loss=med(sample, "fractional_information_loss"),
            scale=med(sample, "scale"),
            negative=int(sum(z["scale"] < 0 for z in sample)),
        )
    geo = p.index(p.TARGET / "geometry_stars.tsv")
    other = [sid for sid, v in bright.items() if v["named_in_K26"] == "0"]
    sensitivity = dict(
        n=len(other),
        positive=sum(float(bright[s]["C"]) > 0 for s in other),
        correct_sense=sum(int(geo[s]["signed_match"]) for s in other),
        median_distance=float(np.median([float(geo[s]["discrepancy"]) for s in other])),
    )
    tau = {x["method"]: x for x in result if x["group"] == "TauCeti"}
    assert abs(tau["sky"]["scale"] - 0.87504391635) < 1.0e-8
    answer = dict(bright=summary, excluding_K26=sensitivity, tau=tau)
    dump(p.TARGET / "target_scales.json", answer)
    print(summary, sensitivity)
    print(tau["calibrated"])


if __name__ == "__main__":
    run()
