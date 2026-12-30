"""One-time check against the parent Gaia-DR4/tau-ceti/apjl_followup files.

Write the exact archive queries used for selection. Verify the published
orbital parameters against the TAP downloads instead of relying on the
derived sky table, which also contains columns not used in this study.
"""
import argparse
import math
from pathlib import Path
import re
from urllib.parse import parse_qs, urlsplit

from select_stars import DATA, OUT, HOME, read, index, json, dump, digest, save
from queries import make


def query(q):
    return parse_qs(urlsplit(q).query)["QUERY"][0] if q.startswith("https:") else q


def verify(ap):

    h = ap / "magnitude_extension"
    rows = index(DATA / "oa_parent.tsv.gz")
    indexed = {}
    headers = {}
    for run, src in [("main", "oa_m"), ("supp", "two_s")]:
        wanted = {s: r for s, r in rows.items() if r["run"] == run}
        pos = h / "raw" / ("directions_" + run + ".csv")
        observed = index(pos)
        headers[str(pos.relative_to(ap))] = digest(pos)
        original = {
            r["source_id"]: r
            for r in read(ap / "raw" / (src + ".csv"))
            if r["solution_type"] == "OrbitalAlternative"
            and r["period"]
            and 210 <= float(r["period"]) < 510
        }
        assert set(observed) == set(original) == set(wanted)
        for s, x in wanted.items():
            other = observed[s]
            for c in (
                "period",
                "t_periastron",
                "eccentricity",
                "a_thiele_innes",
                "b_thiele_innes",
                "f_thiele_innes",
                "g_thiele_innes",
            ):
                assert math.isclose(
                    float(x[c]), float(other[c]), rel_tol=5.0e-13, abs_tol=1e-12
                ), (s, c)
            for c in ("semi_major_axis", "semi_major_axis_error", "period", "eccentricity"):
                assert math.isclose(
                    float(x[c]), float(original[s][c]), rel_tol=5.0e-13, abs_tol=1e-12
                ), (s, c)
        indexed[run] = len(wanted)
    print("Matched original orbital elements", indexed)
    # Inspect all rows in the disjoint reference frame against the independent veto.
    blocked = set()
    for key in ("orb_ids", "win_other", "oa_m", "two_s", "multi_m", "multi_s"):
        for r in read(ap / "raw" / (key + ".csv")):
            for name in ("period", "period2"):
                t = r.get(name, "")
                if t and 210 <= float(t) < 510:
                    blocked.add(r["source_id"])
    assert len(blocked) == 529726
    nearby = index(ap / "raw/nearest.csv")
    frame = index(DATA / "field_parent.tsv.gz")
    assert not set(nearby) - set(frame)
    for s, x in frame.items():
        veto = "NSS" if s in blocked else "nearby" if s in nearby else ""
        assert x["veto"] == veto
    classes = index(OUT / "roster.tsv")
    assert len(nearby) == 5 and len(set(nearby) & set(classes)) == 3
    save(
        DATA / "nearby.tsv",
        [
            dict(source_id=s, HIP=d["hip"], name=d["common_name"], in_draw=int(s in classes))
            for s, d in nearby.items()
        ],
    )
    veto = [dict(source_id=s, reason=x["veto"]) for s, x in frame.items() if x["veto"]]
    save(DATA / "field_exclusions.tsv", veto)
    print("Verified all field exclusions", len(veto))
    # Preserve the TAP requests that assembled the frozen column subsets.
    parent = {
        name: q
        for name, q in re.findall(
            "^-- (raw/[^\\n]+)\\n(SELECT .+)$", (ap / "queries.adql").read_text(), re.M
        )
    }
    exact = make()
    exact.update(json.loads((DATA / "prefix_checks.json").read_text()))
    for key in json.loads((DATA / "reference_sources.json").read_text()):
        exact[key] = parent[key]
    seq = json.loads((DATA / "sequence_sources.json").read_text())
    for k, v in seq.items():
        exact[k] = query(v["query"])
    extra = json.loads((h / "data/extra_queries.json").read_text())
    extra.update(json.loads((h / "data/join_queries.json").read_text()))
    across = json.loads((ap / "across_G/inputs/single.json").read_text())
    for key in list(headers) + list(json.loads((DATA / "ccd_sources.json").read_text())):
        name = Path(key).name
        exact[key] = query((extra if key.startswith("magnitude_extension") else across)[name])
    for k, v in json.loads((DATA / "ccd_urls.json").read_text()).items():
        exact[k] = query(v)
    for name, q in exact.items():
        assert q.startswith("SELECT ") and "gaiadr4." in q, name
    text = "-- Run each SELECT separately in ESA Gaia Archive TAP. Allow at least 2000000 rows for the full-period query.\n\n"
    text += "\n\n".join("-- " + k + "\n" + q for k, q in exact.items()) + "\n"
    (HOME / "Catalog_queries.adql").write_text(text)
    cat = dict(
        orbital_sources=indexed,
        sources_without_G=sum(not r["G"] for r in rows.values()),
        compared_field_candidates=len(frame),
        additional_order_checks=5 * 216,
        veto_count=len(veto),
        veto_catalog_size=len(blocked),
        retained_nearby_examples=sorted(set(nearby) & set(classes)),
        auxiliary_sources=headers,
        query_count=len(exact),
    )
    dump(DATA / "catalog_check.json", cat)
    print("Wrote", len(exact), "catalog queries")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    verify(p.parse_args().archive)
