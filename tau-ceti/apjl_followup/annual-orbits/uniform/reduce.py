"""Reduce public Gaia EPOCH_ASTROMETRY responses, retaining the sample ledger.

Use --archive path/to/apjl_followup and --packets /dir/with/additional_csv.
Before grouping, compare all accepted astrometric field CCDs in each source
against its catalog total. Blank radial velocities give zero perspective term.
Use --cache to hold packet-level summaries during a long retrieval.
"""
import argparse, io, gzip, csv, hashlib, json, collections
from pathlib import Path
import numpy as np
from counts import check_counts
from select_stars import DATA, OUT, read, index, save, dump, digest

YEAR = 365.25
SEC = YEAR * 86400
RAD = 180 * 3.6e6 / np.pi
SCOPE = "source_id run band interval status transits accepted nominal count_delta roster_ccd visits groups ccd saturated gate4 excess_mas b_ccd b_visit packet".split()
COLS = "source_id transit_id group t_day east north mu_e mu_n pf sigma_uas median_uas mean_uas fov ccd saturated gate4 p_al p_ac colour_al gate4_weight gate_weights upper_flags".split()


def finite(v):
    x = float(v) if v else 0.0
    return x if np.isfinite(x) else 0.0


def vals(rows, k):
    s = ",".join(r[k].strip("()[] ") for r in rows)
    s = s.replace("true", "1").replace("false", "0").replace("null", "nan")
    z = np.fromstring(s, sep=",")
    if len(z) != len(rows) * 10:
        raise ValueError("Bad array size for " + k)
    return z.reshape(len(rows), 10)[:, 1:]


def one(r, rows, job):
    sid = r["source_id"]
    ids = np.array([x["transit_id"] for x in rows])
    assert len(set(ids)) == len(rows)
    ok = vals(rows, "used_by_agis_al") == 1
    before = int(ok.sum())
    take = ok.sum(1) >= 5
    nominal = int(r.get("agis_count", r["catalog_ccd"]))
    rec = {k: r[k] for k in SCOPE[:4]}
    rec.update(
        status="visits",
        transits=len(rows),
        accepted=before,
        nominal=nominal,
        count_delta=before - nominal,
        roster_ccd=int(r["catalog_ccd"]),
        visits=int(take.sum()),
        groups=0,
        ccd=int(ok[take].sum()),
        saturated=0,
        gate4=0,
        packet=job,
    )
    if not take.any():
        return rec, []
    rr = [s for s, b in zip(rows, take) if b]
    ex = np.array([float(v["agis_source_excess_noise"]) for v in rr])
    assert np.isfinite(ex).all() and min(ex) >= 0 and np.ptp(ex) == 0
    rec["excess_mas"] = ex[0]
    m = ok[take]
    n = len(rr)
    gaia = vals(rr, "obs_time_tcb") / (1.0e9 * SEC) - 7.5
    angle = vals(rr, "scan_pos_angle") * np.pi / 180.0
    dt = np.array([float(s["obs_time_bary_corr"]) for s in rr])[:, None] * 1.0e-9
    p = np.array([float(s["parallax_factor_al"]) for s in rr])[:, None]
    ac = np.array([float(s["parallax_factor_ac"]) for s in rr])
    colour_af = vals(rr, "colour_factor_al")
    pos = vals(rr, "centroid_pos_al")
    err = vals(rr, "centroid_pos_error_al")
    gate = vals(rr, "gates")
    flag = vals(rr, "ccd_proc_flags")
    assert (
        np.isfinite((gaia + angle + dt + p + pos + err + gate + flag)[m]).all()
        and np.min(err[m]) > 0
    )
    f4 = ((np.where(m, gate, 0).astype(int) & 15) == 4) & m
    sat = ((np.where(m, flag, 0).astype(int) & 256) != 0) & m
    rec.update(saturated=int(sat.sum()), gate4=int(f4.sum()))
    table = np.where(m, gaia, np.nan)
    time = np.nanmedian(table, axis=1)
    seq = time.argsort()
    group = 1 + np.r_[0, np.cumsum(np.diff(time[seq]) * YEAR > 7.0)]
    rec["groups"] = int(group[-1])
    if n < 20 or group[-1] < 10:
        if n >= 20:
            rec["status"] = "groups"
        return rec, []
    t = gaia + dt / SEC
    plx = finite(r["parallax"])
    rv = finite(r["radial_velocity"])
    scale = 1 + plx / RAD * (rv / 4.74047046 * t - dt / 499.004784)
    east = np.sin(angle) / scale
    north = np.cos(angle) / scale
    x = np.stack((east, north, t * east, t * north, p / scale), axis=2)
    inv = np.divide(1.0, err ** 2 + ex[0] ** 2, out=np.zeros_like(err), where=m)
    total = inv.sum(1)
    w = inv / total[:, None]
    colour = np.sum(w * np.where(m, colour_af, 0.0), axis=1)
    H = np.sum(np.where(m[..., None], x, 0.0) * w[..., None], axis=1)
    y = (np.where(m, pos, 0.0) * w).sum(1)
    Z = np.column_stack([H, np.ones(n)])
    fit, _, rank, _ = np.linalg.lstsq(Z * np.sqrt(total[:, None]), y * np.sqrt(total), rcond=None)
    if rank != 6:
        rec["status"] = "rank"
        return rec, []
    # Independent CCD check. Visit compression is not assumed exact.
    W = np.sqrt(inv[m])
    A = np.column_stack([x[m], np.ones(len(W))])
    ccd_fit, _, rk, _ = np.linalg.lstsq(A * W[:, None], pos[m] * W, rcond=None)
    assert rk == 6
    rec.update(status="ok", b_ccd=ccd_fit[-1] * 1000, b_visit=fit[-1] * 1000)
    # Removing the same CCD sky model from the mean is a linear change of origin.
    # It also makes the comparison to the median residual reduction meaningful.
    b = np.linalg.lstsq(x[m], pos[m], rcond=None)[0]
    med = np.nanmedian(np.where(m, pos - x @ b, np.nan), axis=1)
    mean = y - H @ b
    centers = (np.where(m, t, 0.0) * w).sum(1) * YEAR
    sigma = 1.0e3 / np.sqrt(total)
    out = []
    word = np.where(m, gate, 0).astype(int) & 255
    code = word & 15
    assert np.max(code) <= 12
    flags = ((word & 240) != 0).sum(axis=1)
    for g, j in zip(group, seq):
        shares = np.bincount(code[j], weights=w[j], minlength=13)
        assert abs(shares.sum() - 1) < 1.0e-12
        mix = ",".join(
            str(k) if shares[k] == 1 else f"{k}:{shares[k]:.16g}"
            for k in np.flatnonzero(shares > 0)
        )
        tid = rr[j]["transit_id"]
        out.append(
            dict(
                zip(
                    COLS,
                    [
                        sid,
                        tid,
                        g,
                        centers[j],
                        *H[j],
                        sigma[j],
                        med[j] * 1000,
                        mean[j] * 1000,
                        1 + ((int(tid) >> 15) & 3),
                        int(m[j].sum()),
                        int(sat[j].sum()),
                        int(f4[j].sum()),
                        p[j, 0],
                        ac[j],
                        colour[j],
                        shares[4],
                        mix,
                        int(flags[j]),
                    ],
                )
            )
        )
    return rec, out


def decode(path, sids):
    data = (gzip.open if path.suffix == ".gz" else open)(path, "rb")
    rr = collections.defaultdict(list)
    with data as f:
        header = f.readline()
        assert header.startswith(b"solution_id,source_id,transit_id,")
        keys = set(x.encode() for x in sids)
        rows = (r.decode() for r in f if r.split(b",", 2)[1] in keys)
        names = next(csv.reader([header.decode()]))
        solutions = set()
        for x in csv.DictReader(rows, fieldnames=names):
            assert x["transit_id"].isdigit()
            solutions.add(x["solution_id"])
            rr[x["source_id"]].append(x)
    assert set(rr) == set(sids) and len(solutions) == 1, (path, set(sids) - set(rr))
    return rr


def collect(archive, packets, cache, final=False):
    roster = index(OUT / "roster.tsv")
    counts = check_counts()
    for sid, entry in roster.items():
        entry["agis_count"] = counts[sid]["astrometric_n_good_obs_al"]
    sources = collections.defaultdict(list)
    for s in ("field", "orbit"):
        for r in read(DATA / (s + "_packet_map.tsv")):
            sources[r["packet"]].append(r["source_id"])
    assert set(roster) == set(sum(sources.values(), [])) and len(roster) == sum(
        map(len, sources.values())
    )
    missing = []
    valid = {}
    ledger = []
    code = digest(Path(__file__))
    cache.mkdir(parents=True, exist_ok=True)
    for z, (job, sids) in enumerate(
        sorted(sources.items(), key=lambda z: (z[0].startswith("new/"), z[0]))
    ):
        path = packets / Path(job).name if job.startswith("new/") else archive / job
        if not path.is_file() and path.with_name(path.name + ".gz").is_file():
            path = path.with_name(path.name + ".gz")
        if not path.is_file():
            missing.append(job)
            continue
        shaid = hashlib.sha256(
            (code + job + repr([roster[k] for k in sids])).encode()
        ).hexdigest()[:20]
        target = cache / (shaid + ".tsv.gz")
        summaries = target.with_suffix(".json")
        if not summaries.exists() or not target.exists():
            raw = decode(path, sids)
            rr = []
            info = []
            for sid in sids:
                st, points = one(roster[sid], raw[sid], job)
                info.append(st)
                rr.extend(points)
            save(target, rr, COLS)
            dump(summaries, dict(sources=info, sha256=digest(path), reduced=digest(target)))
        log = json.loads(summaries.read_text())
        if final:
            assert digest(path) == log["sha256"] and digest(target) == log["reduced"]
        valid[job] = target
        ledger.extend(log["sources"])
        if len(valid) % 40 == 0:
            print("Completed", len(valid), "packets and", len(ledger), "stars")
    print(
        "Available",
        len(ledger),
        "stars",
        collections.Counter(z["status"] for z in ledger),
        "pending",
        len(missing),
        "packets",
    )
    print(
        "CCD count departures",
        dict(collections.Counter(z["count_delta"] for z in ledger).most_common(10)),
    )
    print(
        "Differing total in roster metadata", sum(z["nominal"] != z["roster_ccd"] for z in ledger)
    )
    save(cache / "interim.tsv", ledger, SCOPE)
    (cache / "pending.txt").write_text("\n".join(missing) + "\n")
    if final and missing:
        raise ValueError("Missing epoch packets")
    if final:
        assert len(ledger) == len(roster)
        assert all(
            z["count_delta"] == 0 for z in ledger
        ), "Investigate discrepancies before continuing"
        save(OUT / "coverage.tsv", ledger, SCOPE)
        dump(
            DATA / "raw_sha256.json",
            {
                k: json.loads(v.with_suffix(".json").read_text())["sha256"]
                for k, v in valid.items()
            },
        )
        merge(DATA / "visits.tsv.gz", valid)


def merge(dest, valid):
    with open(dest, "wb") as f, gzip.GzipFile(
        fileobj=f, mode="wb", mtime=0, compresslevel=4, filename=""
    ) as out:
        out.write(("\t".join(COLS) + "\n").encode())
        for p in valid.values():
            with gzip.open(p, "rb") as inp:
                assert inp.readline().decode().strip().split("\t") == COLS
                out.write(inp.read())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "packets", "cache"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--final", action="store_true")
    collect(**vars(parser.parse_args()))
