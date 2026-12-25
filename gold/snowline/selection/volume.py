"""A measured-parallax parent frame. Choose trial hosts before reading any orbit catalogue."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import GROUPS, groups, write, OUTPUT
from dr4_epochs import archive_manifest
from frames import INPUT, require
from model import HALF

VOLUME = INPUT / "volume"
N_PER_CELL = 128
PARTS = 12
COLUMNS = "source_id,random_index,parallax,parallax_error,phot_g_mean_mag,bp_rp,ipd_frac_multi_peak,tentative_parallax_bias"


def where(face, cell=0, parts=1):
    lo, hi = (((face * parts + j) << 59) // parts for j in (cell, cell + 1))
    return (
        f"source_id >= {lo} AND source_id < {hi} AND parallax >= 5 "
        "AND parallax_error > 0 AND parallax >= 10*parallax_error AND phot_g_mean_mag >= 6 "
        "AND phot_g_mean_mag < 15 AND bp_rp >= 0.3 AND bp_rp < 2.1"
    )


def complete(lines, n):
    if not lines or lines[0] != COLUMNS.encode() or len(lines) != n + 1:
        return False
    if not all(line.count(b",") == COLUMNS.count(",") for line in lines[1:]):
        return False
    return len({line.split(b",", 1)[0] for line in lines[1:]}) == n


def async_rows(query):
    """Retrieve a public ESAC TAP result as a UWS job on a slow or truncated sync response."""
    from download_dr4 import ESA, reply
    from xml.etree import ElementTree
    import time

    url = ESA.rsplit("/", 1)[0] + "/async"
    request = dict(
        REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=100000, QUERY=query, PHASE="RUN"
    )
    tree = ElementTree.fromstring(reply(url, request))
    jid = tree.findtext("{*}jobId")
    require(jid, "No public job ID")
    key = url + "/" + jid
    for _ in range(120):
        status = reply(key + "/phase").decode().strip()
        if status == "COMPLETED":
            return reply(key + "/results/result")
        if status in ("ABORTED", "ERROR"):
            return b""
        time.sleep(5)
    raise TimeoutError("ESAC did not finish the query " + jid)


def download(base):
    from download_dr4 import reply, ESA
    from urllib.parse import urlencode

    folder = base / "parent"
    folder.mkdir(exist_ok=True, parents=True)

    def get(cols, clause, use_async=False):
        q = f"SELECT {cols} FROM gaiadr4.gaia_source WHERE " + clause
        if use_async:
            return async_rows(q)
        url = (
            ESA
            + "?"
            + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=500000, QUERY=q))
        )
        return reply(url)

    for face in range(PARTS):
        counts, path = [folder / (k + str(face) + ".csv") for k in ("n", "part")]
        if not counts.exists():
            body = get("COUNT(*) AS n", where(face))
            lines = body.splitlines()
            require(len(lines) == 2 and lines[0] == b"n" and lines[1].isdigit(), "TAP count failed")
            counts.write_bytes(body)
        n = int(pd.read_csv(counts).n.iloc[0])
        if path.exists() and complete(path.read_bytes().splitlines(), n):
            continue
        # Some sync queries return HTTP 200 but stop at a server-side row boundary.
        # Retry in disjoint, finer sky cells. Never infer completeness from HTTP status.
        for parts, use_async in (
            (1, False),
            (1, True),
            (1, True),
            (4, False),
            (8, False),
            (16, False),
        ):
            lines = [COLUMNS.encode()]
            for cell in range(parts):
                try:
                    piece = get(COLUMNS, where(face, cell, parts), use_async).splitlines()
                except OSError as exc:
                    print(face, parts, cell, "retrying", exc, flush=True)
                    break
                if not piece or piece[0] != lines[0]:
                    break
                lines.extend(piece[1:])
            if complete(lines, n):
                path.write_bytes(b"\n".join(lines) + b"\n")
                print(path, n, "sources", parts, "queries", flush=True)
                break
        else:
            raise ValueError(f"Failed to obtain all {n} sources in face {face}")


def parent_frame(d):
    """Recreate stellar masses and sky strata without inspecting any orbital solution."""
    m = pd.read_csv(INPUT / "dwarf_G.csv").sort_values("m_msun")
    h = d.copy()
    require(h.source_id.is_unique and h.source_id.dtype == np.int64, "Gaia ID mismatch")
    h["sky"] = h.source_id // (1 << 59)
    h["M_G"] = h.phot_g_mean_mag + 5 * np.log10(h.parallax / 100)
    h["host_msun"] = np.interp(h.M_G, m.M_G_monotone.to_numpy()[::-1], m.m_msun.to_numpy()[::-1])
    h["colour_delta"] = h.bp_rp - np.interp(h.host_msun, m.m_msun, m.bp_rp)
    h["group"] = groups(h.host_msun)
    h["near"] = h.parallax.ge(10)
    h["half"] = (~h.sky.isin(HALF)).astype(int)
    h["stratum"] = (
        4 * np.searchsorted([0.8, 1.0], h.host_msun, side="right") + 2 * h.near.astype(int) + h.half
    )
    h["eligible"] = h.host_msun.between(0.6, 1.4) & h.colour_delta.abs().le(0.15)
    return h


def select(h, per_cell=N_PER_CELL):
    r = h[h.eligible].copy()
    sizes = r.groupby("stratum").size()
    require(
        set(sizes.index) == set(range(PARTS)) and sizes.min() >= per_cell, "Sparse parent stratum"
    )
    a = (
        r.sort_values(["stratum", "random_index", "source_id"])
        .groupby("stratum")
        .head(per_cell)
        .copy()
    )
    a["N_parent"] = a.stratum.map(sizes)
    a["weight"] = a.N_parent / per_cell
    a["star"] = np.arange(3000, 3000 + len(a))
    a["batch"] = np.where(a.half == 0, "sky_a", "sky_b")
    a["n_target"] = 0
    require(len(a) == a.source_id.nunique() == per_cell * PARTS, "Test host draw failed")
    require(np.isclose(a.weight.sum(), len(r)), "Weight mismatch")
    return a.reset_index(drop=True)


def prepare(archive, dest):
    data = []
    paths = []
    for i in range(PARTS):
        p = archive / "parent" / ("part%d.csv" % i)
        q = archive / "parent" / ("n%d.csv" % i)
        paths += [p, q]
        d = pd.read_csv(p, float_precision="round_trip")
        n = int(pd.read_csv(q).n.iloc[0])
        require(
            list(d) == COLUMNS.split(",") and len(d) == n, "Incomplete ESA response in " + str(i)
        )
        require(d.source_id.floordiv(1 << 59).eq(i).all(), "Wrong sky region")
        require(
            d.parallax.ge(5).all()
            and d.parallax_error.gt(0).all()
            and d.parallax.ge(9.999999 * d.parallax_error).all()
            and d.phot_g_mean_mag.between(6.0, 15.0).all()
            and d.bp_rp.between(0.3, 2.1).all(),
            "Changed parent gate",
        )
        for k in ["phot_g_mean_mag", "bp_rp", "parallax_error"]:
            d[k] = d[k].astype("float32").astype(float)
        data.append(d.assign(archive_n=n))
    d = pd.concat(data, ignore_index=True).sort_values("source_id").reset_index(drop=True)
    dest.mkdir(exist_ok=True, parents=True)
    archive_manifest(paths, archive).to_csv(dest / "tap.tsv", sep="\t", index=False)
    d.to_parquet(dest / "catalogue.parquet", index=False, compression="zstd", compression_level=9)
    h = parent_frame(d)
    a = select(h)
    a.to_csv(dest / "sample.tsv", sep="\t", index=False)
    print("Returned", len(h), "eligible", h.eligible.sum(), "trial stars", len(a))
    print(h[h.eligible].groupby(["group", "near", "half"]).size())


def sample(folder=VOLUME):
    return pd.read_csv(folder / "sample.tsv", sep="\t", float_precision="round_trip")


def parent(folder=VOLUME):
    d = pd.read_parquet(folder / "catalogue.parquet")
    h = parent_frame(d)
    check = h.groupby("sky").agg(n=("source_id", "size"), returned=("archive_n", "first"))
    require(
        len(check) == 12 and check.n.eq(check.returned).all() and h.source_id.is_unique,
        "Census count mismatch",
    )
    a = select(h)
    b = sample(folder)
    require(
        np.array_equal(a.source_id, b.source_id) and np.array_equal(a.star, b.star),
        "Changed sample",
    )
    return h


def trial_inputs(archive, folder, do_download=False, batch=None):
    import download_dr4 as dd
    from dr4_epochs import reduce

    a = sample(folder)
    for tag, v in a.groupby("batch"):
        if batch and tag != batch:
            continue
        if do_download:
            root = archive / tag
            root.mkdir(exist_ok=True, parents=True)
            ids = list(map(int, v.source_id))
            query = "SELECT " + dd.META + " FROM gaiadr4.gaia_source WHERE source_id IN ({values})"
            dd.tap(ids, root, "meta", query, 100)
            dd.epochs(ids, root / "delivery.vot")
        reduce(archive, tag, folder, hosts=v.set_index("source_id"))


def coverage(folder, dest):
    """Validate real transit counts and early losses without dropping any drawn star."""
    stars = sample(folder)
    outputs = []
    for tag, a in stars.groupby("batch"):
        raw = pd.read_csv(folder / (tag + "_counts.csv.gz"))
        real = pd.read_parquet(folder / (tag + "_real.parquet"))
        frame = pd.read_csv(folder / (tag + "_hosts.tsv"), sep="\t", float_precision="round_trip")
        ep = pd.read_parquet(folder / (tag + "_epochs.parquet"))
        meta = pd.read_csv(folder / (tag + "_source.csv.gz"), float_precision="round_trip")
        require(
            len(frame) == len(raw) == len(real) == len(a) == len(meta), "Unequal sky host counts"
        )
        require(not ep.duplicated(["source_id", "transit_id"]).any(), "Repeated visit")
        recorded = ep.groupby("source_id").size().reindex(raw.source_id, fill_value=0)
        require(np.array_equal(recorded, raw.n), "Unaccounted visits")
        require(np.array_equal(frame.source_id, frame.donor_id), "Transferred schedule in sky test")
        r = a[["source_id", "star", "sky", "group", "near", "stratum", "weight"]].merge(
            frame[["source_id", "star", "n", "median_sigma_mas"]],
            on=["source_id", "star"],
            validate="one_to_one",
        )
        r = r.merge(
            raw[["source_id", "raw_rows", "unique_visits", "n", "clipped_ccd"]],
            on=["source_id", "n"],
            validate="one_to_one",
        )
        r = r.merge(
            real[
                [
                    "source_id",
                    "star",
                    "n",
                    "visibility",
                    "triage",
                    "admitted",
                    "status",
                    "bits",
                    "period_days",
                    "fit_mj",
                ]
            ],
            on=["source_id", "star", "n"],
            validate="one_to_one",
        )
        r = r.merge(
            meta[["source_id", "tentative_parallax_bias"]], on="source_id", validate="one_to_one"
        )
        require(len(r) == len(a), "Lost sky host")
        r["covered"] = r.n.ge(13) & r.visibility.ge(12)
        r["selected"] = r.bits.eq(0) & r.fit_mj.ge(5) & r.fit_mj.lt(20)
        require((~r.loc[~r.covered, "admitted"]).all(), "Insufficient data admitted")
        require(
            (r.loc[~r.covered, "status"] == "insufficient_coverage").all(),
            "Coverage labels changed",
        )
        outputs.append(r)
    s = pd.concat(outputs, ignore_index=True).sort_values("star")
    write(s, "volume_trial_hosts", dest)
    rows = []
    for g in ("all", *GROUPS):
        y = s if g == "all" else s[s.group == g]
        for near in ("all", "near", "far"):
            a = y if near == "all" else y[y.near == (near == "near")]
            w = a.weight.to_numpy()
            row = dict(
                group=g,
                distance=near,
                n=len(a),
                population=w.sum(),
                input_rows=a.raw_rows.sum(),
                transits=a.n.sum(),
                median_n=a.n.median(),
                median_visibility=a.visibility.median(),
                median_error=a.median_sigma_mas.median(),
                missing_bias=a.tentative_parallax_bias.isna().sum(),
            )
            for label, z in [
                ("empty", a.n.eq(0)),
                ("short", a.n.between(1, 12)),
                ("few_groups", a.n.ge(13) & ~a.covered),
                ("covered", a.covered),
                ("triaged", a.triage),
                ("admitted", a.admitted),
                ("unflagged", a.bits.eq(0)),
                ("selected", a.selected),
            ]:
                row[label] = z.sum()
                row["p_" + label] = np.average(z, weights=w)
            require(
                row["empty"] + row["short"] + row["few_groups"] + row["covered"] == len(a),
                "Bad coverage",
            )
            rows.append(row)
    write(rows, "volume_coverage", dest)
    print(
        pd.DataFrame(rows)
        .query("distance=='all'")[
            ["group", "n", "empty", "short", "few_groups", "covered", "admitted", "selected"]
        ]
        .to_string(index=False)
    )


def check(folder, dest):
    h = parent(folder)
    ck = sample(folder)
    rows = []
    for i, g in h.groupby("sky"):
        v = g[g.eligible]
        row = dict(
            sky=i,
            queried=g.archive_n.iloc[0],
            received=len(g),
            eligible=len(v),
            sampled=int(ck.sky.eq(i).sum()),
        )
        row.update({k: int(v.group.eq(k).sum()) for k in GROUPS})
        rows.append(row)
    write(rows, "volume_parent_sky", dest)
    tab = (
        h[h.eligible]
        .groupby(["stratum", "group", "near", "half"])
        .agg(
            N=("source_id", "size"),
            median_g=("phot_g_mean_mag", "median"),
            median_mass=("host_msun", "median"),
        )
        .reset_index()
    )
    tab["n_sample"] = tab.stratum.map(ck.groupby("stratum").size())
    tab["per_star"] = tab.N / tab.n_sample
    write(tab, "volume_strata", dest)
    print(tab.to_string(index=False))
    if all((folder / (k + "_real.parquet")).exists() for k in ("sky_a", "sky_b")):
        coverage(folder, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "mode",
        nargs="?",
        default="check",
        choices=["fetch", "prepare", "epochs", "reduce", "check"],
    )
    p.add_argument("--archive", type=Path)
    p.add_argument("--batch", choices=["sky_a", "sky_b"])
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    a = p.parse_args()
    if a.mode != "check" and not a.archive:
        p.error("Please give an --archive path for raw files")
    if a.mode == "fetch":
        download(a.archive)
    elif a.mode == "prepare":
        prepare(a.archive, a.folder)
    elif a.mode in ("epochs", "reduce"):
        trial_inputs(a.archive, a.folder, a.mode == "epochs", a.batch)
    else:
        check(a.folder, a.out)
