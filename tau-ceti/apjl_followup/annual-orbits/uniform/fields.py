"""Assemble the first 216 DR4 candidates in each faint G bin from contiguous ADQL ranges.

The first query ends at the last archive random index of its 96 rows.
The next 120 above that integer complete each roster. For 6-9 the two
second-stage subqueries each deliver 120 sorted rows. Merge and sort
them, then keep only the first 120 overall. No outcomes are consulted.
"""
import sys
from select_stars import *
from urllib.parse import parse_qs, urlsplit


def staged(p):
    record = {}
    early = p / "magnitude_extension"
    later = p / "across_G"
    batch = json.loads((early / "data/queries.json").read_text())
    recent = json.loads((later / "inputs/queries.json").read_text())
    for lo in [6, 9, 12, 15, 18]:
        k = "group_" + str(lo) + ".csv"
        f = early / "raw" / k
        rr = list(read(f))
        cut = int(rr[-1]["random_index"])
        assert len(rr) == 96 and int(rr[0]["random_index"]) >= 0
        record[str(f.relative_to(p))] = dict(query=batch[k], sha256=digest(f))
        nx = []
        for j in [6, 7] if lo == 6 else [lo]:
            name = "catalog_%02d.csv" % j
            q = parse_qs(urlsplit(recent[name]).query)["QUERY"][0]
            assert "g.random_index>" + str(cut) + " " in q
            f = later / "raw" / name
            a = list(read(f))
            assert len(a) == 120 and all(int(r["random_index"]) > cut for r in a)
            record[str(f.relative_to(p))] = dict(query=q, sha256=digest(f))
            nx += a
        rr += sorted(nx, key=lambda r: int(r["random_index"]))[:120]
        rank = [int(r["random_index"]) for r in rr]
        assert sorted(set(rank)) == rank and len(rank) == 216
        assert all(r["has_epoch_astrometry"] == "true" for r in rr)
        save(DATA / ("sequence_%d.tsv" % lo), rr, list(nx[0].keys()))
    dump(DATA / "sequence_sources.json", record)


def compare():
    """Check the five ordered prefixes using independent direct requests."""
    qs = json.loads((DATA / "prefix_checks.json").read_text())
    total = 0
    for lo in [6, 9, 12, 15, 18]:
        first = list(read(DATA / f"sequence_{lo}.tsv"))
        assert len(first) == 216
        last = int(first[-1]["random_index"])
        if lo == 18:
            # No faint limit. The independent joined query returned 224 rows.
            other = list(read(DATA / "field_18.csv"))
            assert len(other) == 224 and other[:216] == first
        else:
            # An independent selection from gaia_source without any availability cut.
            name = f"prefix_{lo}.csv"
            assert f"random_index<={last} " in qs[name]
            check = index(DATA / name)
            expected = {v["source_id"]: v for v in first}
            assert not set(expected) - set(check)
            outstanding = set(check) - set(expected)
            if outstanding:
                flags = f"extra_flags_{lo}.csv"
                assert all(s in qs[flags] for s in outstanding)
                rows = index(DATA / flags)
                assert set(rows) <= outstanding
                assert all(row["has_epoch_astrometry"].lower() != "true" for row in rows.values())
            for sid, row in expected.items():
                assert int(check[sid]["random_index"]) == int(row["random_index"])
                assert float(check[sid]["phot_g_mean_mag"]) == float(row["phot_g_mean_mag"])
        total += len(first)
    print(
        "Direct catalog checks confirmed",
        total,
        "ordered public candidates across all five faint bins",
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        staged(Path(sys.argv[1]))
    compare()
