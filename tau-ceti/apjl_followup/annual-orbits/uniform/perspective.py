"""Optional offline sensitivity to the input parallax in the distance factor.

Use the archived packets with --parent plus --cache, or the fresh offline
batches named by epoch_replay.py with --cache. The sky fit is free to adjust
parallax in both reductions. Only the expansion point in the distance factor
changes here. No source selection, flag, gate or weight changes.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from counts import check_counts
from epoch_replay import plan
from projection import design, projection, analyze
from reduce import finite, decode, one
from select_stars import DATA, OUT, LABELS, digest, index, read


def sensitivity(cache, parent=None):
    cov = list(read(OUT / "coverage.tsv"))
    parent_hash = json.loads((DATA / "raw_sha256.json").read_text())
    roster = index(OUT / "roster.tsv")
    catalogs = check_counts()
    # Keep the full samples, reusing exact results if the expansion point is unchanged.
    stars = {**index(OUT / "orbits.tsv"), **index(OUT / "field.tsv")}
    changes = index(OUT / "changes.tsv")
    old = {
        s: {k: float(r[k]) for k in ("offset", "C", "slope") if k in r} for s, r in stars.items()
    }
    new = old.copy()
    updated = set()
    available = {
        s for s in stars if finite(roster[s]["parallax"]) != finite(catalogs[s]["parallax"])
    }
    assert len(stars) == 4715 and len(cov) == len(roster)
    packets = 0
    for key, path, rows in plan(cov, cache, parent):
        ids = [r["source_id"] for r in rows if r["source_id"] in available]
        if not ids:
            continue
        if not path.is_file() and path.with_name(path.name + ".gz").is_file():
            path = path.with_name(path.name + ".gz")
        if parent:
            assert digest(path) == parent_hash[key]
        raw = decode(path, ids)
        for r in rows:
            s = r["source_id"]
            if s not in raw:
                continue
            assert s not in updated
            item = dict(roster[s], parallax=catalogs[s]["parallax"], agis_count=r["nominal"])
            record, pts = one(item, raw[s], key)
            for k in ("status", "visits", "groups", "accepted", "ccd", "gate4", "saturated"):
                assert str(record[k]) == r[k], (s, k, record[k], r[k])
            d = design(pts)
            o = projection(d, item) if s in changes else None
            new[s] = analyze(d, o)
            updated.add(s)
        packets += 1
        if packets % 40 == 0:
            print("Reductions with a different input parallax", len(updated), file=sys.stderr)
    assert updated == available

    def medians(answers):
        return {
            k: float(
                np.median(
                    [
                        answers[s]["offset"]
                        for s, r in stars.items()
                        if r["band"] == k and r["run"] == "reference"
                    ]
                )
            )
            for k in LABELS
        }

    ref = medians(old)
    check = medians(new)

    def response_change(s):
        b = check[stars[s]["band"]]
        return abs(b * new[s]["slope"] - float(changes[s]["delta_s"]))

    bright = {s for s in changes if stars[s]["interval"] == "year" and float(stars[s]["G"]) < 4}
    return dict(
        design="Replace the Gaia source parallax in the perspective and observer factor by the all_source_astrometry parallax. Refit the same samples.",
        n=len(stars),
        orbits=len(changes),
        comparison=len(stars) - len(changes),
        different_parallaxes=len(available),
        different_in_orbits=len(available & changes.keys()),
        different_in_comparison=len(available - changes.keys()),
        field_medians_original_uas=ref,
        field_medians_alternate_uas=check,
        max_median_change_uas=max(abs(ref[k] - check[k]) for k in LABELS),
        max_individual_comparison_change_uas=max(
            abs(old[s]["offset"] - new[s]["offset"]) for s in stars if s not in changes
        ),
        max_orbit_cosine_change=max(abs(old[s]["C"] - new[s]["C"]) for s in changes),
        changed_orbit_signs=sum(int(old[s]["C"] * new[s]["C"] < 0) for s in changes),
        max_response_change=max(response_change(s) for s in changes),
        bright_positive=sum(int(new[s]["C"] > 0) for s in bright),
        bright_total=len(bright),
        bright_median_absolute_percent=100
        * float(np.median([abs(new[s]["slope"] * check[stars[s]["band"]]) for s in bright])),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    opts = p.parse_args()
    print(json.dumps(sensitivity(**vars(opts)), indent=2, allow_nan=False))
