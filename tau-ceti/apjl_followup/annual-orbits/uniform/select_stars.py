"""Select stars from the catalog inputs. Recreate parent tables with --archive."""
import argparse, csv, collections, gzip, hashlib, io, json, itertools
from pathlib import Path
from queries import HOME, epoch

DATA = HOME / "input"
OUT = HOME / "results"
LOW = [-99, 3, 4, 5, 6, 9, 12, 15, 18]
LABELS = ["<3", "3-4", "4-5", "5-6", "6-9", "9-12", "12-15", "15-18", "18+"]
CAP = 192
TYPES = ("reference", "supp", "main")
DEFS = ("field", "short", "year", "long")
NAMES = "source_id random_index G bp_rp ecl_lat parallax radial_velocity catalog_ccd run period eccentricity t_periastron a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes semi_major_axis semi_major_axis_error available veto".split()


def label(g):
    return LABELS[max(i for i, l in enumerate(LOW) if g >= l)]


def which(p):
    if not p:
        return "field"
    v = float(p)
    assert 210 <= v < 510
    return "short" if v < 310 else "year" if v < 410 else "long"


def read(p):
    p = Path(p)
    with (gzip.open if p.suffix == ".gz" else open)(p, "rt", newline="", encoding="utf8") as f:
        yield from csv.DictReader(f, delimiter="\t" if ".tsv" in p.name else ",")


def index(p):
    return {r["source_id"]: r for r in read(p)}


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def save(p, rr, keys=None):
    f = io.StringIO()
    w = csv.DictWriter(
        f,
        fieldnames=keys or list(rr[0]),
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    w.writeheader()
    w.writerows(rr)
    blob = f.getvalue().encode()
    p.write_bytes(gzip.compress(blob, mtime=0, compresslevel=5) if p.suffix == ".gz" else blob)


def dump(p, o):
    p.write_text(json.dumps(o, indent=2, allow_nan=False) + "\n")


def prepare(root, part="all"):
    prov = {}

    def source(s):
        p = root / s
        prov[s] = digest(p)
        return p

    if part in ("all", "orbit"):
        cols = NAMES[9:-2]
        directions = list(read(source("magnitude_extension/data/sky_directions.tsv")))
        nominal = {}
        for run in TYPES[1:]:
            nominal.update(index(source("magnitude_extension/raw/all_" + run + ".csv")))
        no_mag = [r for r in directions if not r["G"]]
        assert len(directions) == 19569 and len(no_mag) == 1
        assert set(nominal) == {r["source_id"] for r in directions}
        save(
            DATA / "oa_parent.tsv.gz",
            [
                {**r, "catalog_ccd": nominal[r["source_id"]]["astrometric_n_good_obs_al"]}
                for r in directions
            ],
            ["source_id", "run", "G", "catalog_ccd"] + cols,
        )
        dump(DATA / "orbital_sources.json", prov)
    if part in ("all", "field"):
        prov = {}
        stars = index(source("raw/bright6.csv"))
        flags = index(source("raw/rvflags.csv"))
        near = set(index(source("raw/nearest.csv")))
        assert len(near) == 5
        catalog = set()
        for f in ["orb_ids", "win_other", "oa_m", "two_s", "multi_m", "multi_s"]:
            for r in read(source("raw/" + f + ".csv")):
                if any(r.get(k) and 210 <= float(r[k]) < 510 for k in ("period", "period2")):
                    catalog.add(r["source_id"])
        assert len(catalog) == 529726
        assert set(catalog) & near and len(near - catalog) == 2
        rows = []
        for g in (0, 6, 9, 12, 15, 18):
            q = list(read(DATA / ("sequence_" + str(g) + ".tsv" if g else "bright_index.csv")))
            assert len(q) == (216 if g else 6595), (g, len(q))
            if not g:
                assert set(stars) == set(r["source_id"] for r in q)
            if g:
                orders = [int(r["random_index"]) for r in q]
                assert orders == sorted(set(orders))
            for r in q:
                sid = r["source_id"]
                if not g:
                    assert float(r["phot_g_mean_mag"]) == float(stars[sid]["phot_g_mean_mag"])
                    r = {
                        **r,
                        **stars[sid],
                        **flags.get(sid, {"has_epoch_astrometry": "missing flag"}),
                    }
                a = dict(
                    r,
                    G=r["phot_g_mean_mag"],
                    catalog_ccd=r["astrometric_n_good_obs_al"],
                    run="reference",
                    available=r["has_epoch_astrometry"],
                    veto="NSS" if sid in catalog else "nearby" if sid in near else "",
                )
                assert LOW[LABELS.index(label(float(a["G"])))] == g if g else float(a["G"]) < 6
                rows.append(a)
        assert len(rows) == len(set(x["source_id"] for x in rows))
        save(DATA / "field_parent.tsv.gz", rows, NAMES[:9] + NAMES[-2:])
        dump(DATA / "reference_sources.json", prov)


def get_population(part="all"):
    cells = collections.defaultdict(list)
    if part in ("all", "orbit"):
        archive = {run: index(DATA / ("orbits_" + run + ".csv")) for run in TYPES[1:]}
        eligible = 0
        for o in read(DATA / "oa_parent.tsv.gz"):
            sid, run = o["source_id"], o["run"]
            if not o["G"]:
                assert sid not in archive[run]
                continue
            r = archive[run][sid]
            assert abs(float(r["phot_g_mean_mag"]) - float(o["G"])) < 1e-6
            assert r["has_epoch_astrometry"].lower() == "true"
            eligible += 1
            cells[(run, label(float(o["G"])), which(o["period"]))].append(
                {**o, **r, "available": "true", "veto": ""}
            )
        assert eligible == sum(map(len, archive.values())) == 19568
    if part in ("all", "field"):
        for r in read(DATA / "field_parent.tsv.gz"):
            if not r["veto"] and r["available"].lower() == "true":
                cells[("reference", label(float(r["G"])), "field")].append(r)
    return cells


def choose(part="all"):
    cells = get_population(part)
    selected = []
    counts = []
    for run, band, interval in itertools.product(TYPES, LABELS, DEFS):
        if (run == "reference") != (interval == "field"):
            continue
        c = cells.get((run, band, interval), [])
        c.sort(key=lambda r: int(r["random_index"]))
        if run == "reference" and part != "orbit" and band != "<3":
            assert len(c) >= CAP
        if c:
            counts.append(
                dict(
                    run=run,
                    band=band,
                    interval=interval,
                    eligible_in_frame=len(c),
                    drawn=min(CAP, len(c)),
                    max_random_index=c[min(CAP, len(c)) - 1]["random_index"],
                )
            )
        for k, r in enumerate(c[:CAP], 1):
            selected.append(dict(r, band=band, interval=interval, order=k))
    assert len({r["source_id"] for r in selected}) == len(selected)
    assert len({r["random_index"] for r in selected}) == len(selected)
    if part == "all":
        save(OUT / "selection.tsv", counts)
        save(OUT / "roster.tsv", selected, NAMES + ["band", "interval", "order"])
    print("Selected stars", len(selected), dict(collections.Counter(r["run"] for r in selected)))
    return selected


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--archive", type=Path, help="Root with original apjl_followup inputs")
    arg.add_argument("--part", default="all", choices=["all", "field", "orbit"])
    opts = arg.parse_args()
    if opts.archive:
        prepare(opts.archive, opts.part)
    choose(opts.part)
