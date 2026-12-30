"""Check accepted CCD totals against the underlying single-source solution."""
import argparse
from select_stars import *
from queries import url


def prepare_counts(ap):
    ccd = {}
    sources = {}
    for d, pat in [
        ("magnitude_extension/raw", "field_single_*.csv"),
        ("across_G/raw", "single_*.csv"),
    ]:
        for f in sorted((ap / d).glob(pat)):
            sources[str(f.relative_to(ap))] = digest(f)
            ccd.update(index(f))
    for run in ("main", "supp"):
        f = ap / "magnitude_extension/raw" / ("all_" + run + ".csv")
        sources[str(f.relative_to(ap))] = digest(f)
        ccd.update(index(f))
    targets = index(OUT / "roster.tsv")
    ids = sorted(set(targets) - set(ccd), key=int)
    assert all(targets[s]["run"] == "reference" for s in ids)
    job = {}
    for k in range(0, len(ids), 100):
        q = (
            "SELECT source_id,astrometric_n_good_obs_al,astrometric_params,parallax,ruwe FROM gaiadr4.all_source_astrometry WHERE source_id IN ("
            + ",".join(ids[k : k + 100])
            + ")"
        )
        job["ccd_%02d.csv" % (k // 100)] = url(q)
    dump(DATA / "ccd_urls.json", job)
    dump(DATA / "ccd_sources.json", sources)
    save(
        DATA / "ccd_known.tsv.gz",
        [ccd[s] for s in sorted(set(targets) & set(ccd))],
        ["source_id", "astrometric_n_good_obs_al", "astrometric_params", "parallax", "ruwe"],
    )
    print(
        "Already checked in source catalog",
        len(targets) - len(ids),
        "further lookups",
        len(ids),
        len(job),
    )


def check_counts():
    ccd = index(DATA / "ccd_known.tsv.gz")
    for name in json.loads((DATA / "ccd_urls.json").read_text()):
        new = index(DATA / name)
        assert not set(ccd) & set(new)
        ccd.update(new)
    roster = index(OUT / "roster.tsv")
    assert set(ccd) == set(roster)
    return ccd


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--archive", type=Path)
    ops = arg.parse_args()
    if ops.archive:
        prepare_counts(ops.archive)
    else:
        print("Validated", len(check_counts()), "underlying source counts")
