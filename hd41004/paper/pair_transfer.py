"""Transfer the HD 41004 reductions unchanged to sky-selected close pairs.

Read pair_plan.txt for the order of decisions. Fits never set the ranking.
No observed orbit or release-wide statement is assumed for these stars.
"""
import argparse
from collections import Counter, defaultdict
import numpy as np

from observations import b, gw, OUT, INPUT, CACHE, FILES, TARGET, csv_rows, archived_records, read
from reduce import extract, mask_size, transits
from profiles import fit
from predict import design, groups
from scan_bias import split, residuals
from gaia_fit import rms
from blend_null import make_shifts


def catalogue(prefix=""):
    primaries = {}
    neighbors = defaultdict(dict)
    for name in sorted(FILES):
        if name.startswith(prefix + "field_"):
            entries = csv_rows(INPUT / name)
            if not 0 < len(entries) < 300:
                raise ValueError("possible incomplete field")
            for a in entries:
                i = a["primary_id"]
                if i in primaries and primaries[i] != a:
                    raise ValueError("inconsistent repeated source")
                primaries[i] = a
        if name.startswith(prefix + "pair_neighbors"):
            for r in csv_rows(INPUT / name):
                neighbors[r["primary_id"]][r["neighbor"]] = r
    if set(neighbors) != set(primaries) or (not prefix and TARGET not in primaries):
        raise ValueError("candidate and neighbour lists disagree")
    return primaries, neighbors


def select(primaries, neighbors):
    forbidden = {TARGET} | {r["source_id"] for r in read("control_selection.tsv")}
    sample = []
    failures = Counter()
    records = []
    for i, a in sorted(primaries.items()):
        loc = neighbors[i]
        if i not in loc:
            raise ValueError("missing primary")
        r = dict(
            primary_id=i,
            neighbor="",
            n_neighbors=len(loc) - 1,
            sep_mas="",
            delta_G="",
            distance2="",
            reason="",
        )
        records.append(r)
        if i in forbidden:
            r["reason"] = "target_or_template"
            continue
        if len(loc) != 2:
            r["reason"] = "not_one_neighbor"
            continue
        sec = next(x for j, x in loc.items() if j != i)
        r["neighbor"] = sec["neighbor"]
        if not all(
            np.isfinite(gw.numeric(u[k])) for u in (a, sec) for k in ("ra", "dec", "pmra", "pmdec")
        ) or not np.isfinite(gw.numeric(a["parallax"])):
            r["reason"] = "incomplete_motion"
            continue
        gx = gw.numeric(a["g_a"])
        color = gw.numeric(a["bp_rp"])
        dm = gw.numeric(sec["phot_g_mean_mag"]) - gx
        east = (float(sec["ra"]) - float(a["ra"])) * np.cos(np.radians(float(a["dec"]))) * 3.6e6
        north = (float(sec["dec"]) - float(a["dec"])) * 3.6e6
        rho = np.hypot(east, north)
        r.update(sep_mas=rho, delta_G=dm if np.isfinite(dm) else "")
        if not 150 <= rho <= 500:
            r["reason"] = "separation"
            continue
        if not 1.7 <= dm <= 4.2:
            r["reason"] = "contrast"
            continue
        score = (
            ((gx - 8.416) / 0.5) ** 2
            + ((color - 1.097) / 0.45) ** 2
            + ((rho - 273) / 150) ** 2
            + ((dm - 3.154) / 1.0) ** 2
        )
        r["distance2"] = score
        r["reason"] = "beyond_rank"
        sample.append(
            dict(
                primary_id=i,
                neighbor=sec["neighbor"],
                G=gx,
                bp_rp=color,
                sep_mas=rho,
                east_mas=east,
                north_mas=north,
                east_rate=float(sec["pmra"]) - float(a["pmra"]),
                north_rate=float(sec["pmdec"]) - float(a["pmdec"]),
                delta_G=dm,
                q=10 ** (-0.4 * dm),
                distance2=score,
                unreliable_G_B=sec["unreliable_g_photometry"],
                unreliable_astrometry_B=sec["unreliable_astrometry"],
            )
        )
    sample.sort(key=lambda r: (r["distance2"], r["primary_id"]))
    chosen = sample[:12]
    for r in records:
        if r["primary_id"] in {x["primary_id"] for x in chosen}:
            r["reason"] = "selected"
        failures[r["reason"]] += 1
    if len({r["neighbor"] for r in chosen}) != len(chosen):
        raise ValueError("repeated secondary")
    print("selection", dict(failures), flush=True)
    return chosen, records


def load_pairs(chosen, prefix=""):
    ids = [r["primary_id"] for r in chosen]
    data = {}
    for name, info in FILES.items():
        if name.startswith(prefix + "pair_") and name.endswith("_images.zip"):
            if not set(ids).intersection(info["source_ids"]):
                continue
            for suffix in ["_images.zip", "_astrometry.zip"]:
                source = name.replace("_images.zip", suffix)
                for r in archived_records(INPUT / source, info["source_ids"]):
                    key = (r["source_id"], suffix)
                    entries = data.setdefault(key, {})
                    if r["transit_id"] in entries:
                        raise ValueError("duplicate transit")
                    entries[r["transit_id"]] = r
    if {i for i, _ in data} != set(ids):
        raise ValueError("missing product or changed selection")
    return data


def windows(source, cat, data):
    im = data[source, "_images.zip"]
    ast = data[source, "_astrometry.zip"]
    cells = []
    counts = Counter()
    for tid, image in im.items():
        if tid not in ast or image["g_class"] != "0":
            continue
        row = ast[tid]
        short = int(image["ccd_row"]) != 4 and len(gw.tokens(image["af19_samples"])) == 1620
        if short:
            counts["short"] += 1
            continue
        w = list(extract(image, row, catalogue=cat))
        if w:
            counts["blend"] += int(row["blended"] == "true")
            counts["multi"] += int(row["multipeak"] == "true")
        cells.extend(w)
    cells.sort(key=lambda r: (r["t"], r["tid"], r["af"]))
    w = {k: np.array([r[k] for r in cells]) for k in cells[0]} if cells else {}
    info = dict(
        primary_id=source,
        images=len(im),
        astrometry=len(ast),
        matched=len(set(im) & set(ast)),
        short=counts["short"],
        blended=counts["blend"],
        multi=counts["multi"],
        windows=len(cells),
        visits=len(set(r["tid"] for r in cells)),
        groups=0,
        status="",
    )
    return w, info


def projected(pair, t, h):
    east = pair["east_mas"] + pair["east_rate"] * t
    north = pair["north_mas"] + pair["north_rate"] * t
    return east * np.sin(h) + north * np.cos(h), -east * np.cos(h) + north * np.sin(h)


def scales(pair, w, idx, m):
    u, v = projected(pair, w["t"][idx], w["h"][idx])
    return u / w["w"][idx], v / (176.8 * 12 / m)


def compare(d, pair):
    """Independent of the raw images, for replication from the released table."""
    g = d["group"]
    h = d["h"]
    sep = projected(pair, d["t"], h)[0] / 200
    X = design(d)
    A = np.c_[X[:, :8], sep ** 3, sep ** 5]
    folds = list(split(d, "group"))
    if any(np.linalg.matrix_rank(M[tr]) < M.shape[1] for M in (X, A) for tr, te in folds):
        return None
    Y = np.c_[d["gaia"], d["empirical"], d["bias_analytic"], d["bias_empirical"]]
    r, _ = residuals(X, Y, folds)
    rc, _ = residuals(A, Y, folds)
    u = [pair["east_mas"], pair["north_mas"]]
    a = 2 * (np.array(u) / np.linalg.norm(u)) @ np.linalg.pinv(X)[6:8]
    released, corrected, pred1, pred2 = a @ Y
    return dict(
        primary_id=pair["primary_id"],
        n=len(g),
        n_groups=len(np.unique(g)),
        released=rms(r[:, 0]),
        images=rms(r[:, 1]),
        separation=rms(rc[:, 0]),
        both=rms(rc[:, 1]),
        released_mae=np.mean(abs(r[:, 0])),
        images_mae=np.mean(abs(r[:, 1])),
        ratio=rms(r[:, 1]) / rms(r[:, 0]),
        ratio_vs_sep=rms(r[:, 1]) / rms(rc[:, 0]),
        won_groups=sum(rms(r[g == k, 1]) < rms(r[g == k, 0]) for k in np.unique(g)),
        a_released=released,
        a_images=corrected,
        a_change=released - corrected,
        a_analytic=pred1,
        a_empirical=pred2,
        weight_norm=np.linalg.norm(a),
        shift_rms=rms(Y[:, 0] - Y[:, 1]),
        synthetic_shift_rms=rms(Y[:, 2]),
        shift_correlation=np.corrcoef(Y[:, 0] - Y[:, 1], Y[:, 2])[0, 1],
    )


def reduce_star(w, pair, templates, info):
    if not w:
        info["status"] = "no_usable_cells"
        return [], None
    ids = transits(w)

    def med(v):
        return np.array([np.median(v[w["tid"] == tid]) for tid in ids])

    d = {k: med(w[k]) for k in ("t", "p", "h", "c")}
    d["bjd_tcb"] = b.EPOCH + b.YEAR * d["t"]
    d["group"] = groups(d)
    info["groups"] = int(max(d["group"]))
    if len(ids) < 28 or info["groups"] < 18:
        info["status"] = "limited_sampling"
        return [], None
    change = np.empty(len(w["t"]))
    for m in (6, 12):
        j = mask_size(w, m)
        if not j.any():
            continue
        dx, dy = scales(pair, w, j, m)
        ps = templates[f"train{m}"]
        Z = w["Z"][j, :, :m]
        one = fit(Z, w["cx"][j], ps=ps)[0]
        two = fit(Z, w["cx"][j], dx, dy, ps, pair["q"])[0]
        change[j] = w["w"][j] * (two[:, 0] - one[:, 0])
    bias = make_shifts(
        w, templates, pair["q"], fit_q=pair["q"], geometry=lambda s, j, m: scales(pair, s, j, m)
    )
    d.update(
        gaia=med(w["u"]),
        empirical=med(w["u"] + change),
        bias_analytic=bias["analytic"],
        bias_empirical=bias["empirical"],
    )
    if not all(np.isfinite(v).all() for v in d.values()):
        raise ValueError("non-finite exposure")
    row = compare(d, pair)
    info["status"] = "used" if row else "rank_deficient"
    visits = [
        dict(
            primary_id=pair["primary_id"],
            transit_id=tid,
            n=sum(w["tid"] == tid),
            **{k: v[i] for k, v in d.items()},
        )
        for i, tid in enumerate(ids)
    ]
    return visits, row


def batch_fit(sample, prim, batch, prefix=""):
    archive = load_pairs(sample, prefix)
    templates = dict(np.load(CACHE / "templates.npz"))
    all_visits, summary, counts = [], [], []
    for pair in sample:
        i = pair["primary_id"]
        w, info = windows(i, prim[i], archive)
        visits, result = reduce_star(w, pair, templates, info)
        counts.append(info)
        all_visits.extend(visits)
        if result is not None:
            summary.append(result)
            print(i, info["visits"], "ratio", round(result["ratio"], 3), flush=True)
        else:
            print(info, flush=True)
    for name, items in [("counts", counts), ("transits", all_visits), ("transfer", summary)]:
        path = CACHE / f"{prefix}pairs_{batch}_{name}.tsv"
        if items:
            b.write_table(path, items)
        else:
            path.write_text("")


def replicate_target():
    """Apply the external screening and catalogue-only calibration to A as well."""
    sources = {r["source_id"]: r for r in csv_rows(INPUT / "cone.csv")}
    a = sources.pop(TARGET)
    sec = next(iter(sources.values()))
    east = (float(sec["ra"]) - float(a["ra"])) * np.cos(np.radians(float(a["dec"]))) * 3.6e6
    north = (float(sec["dec"]) - float(a["dec"])) * 3.6e6
    pair = dict(
        primary_id=TARGET,
        east_mas=east,
        north_mas=north,
        east_rate=float(sec["pmra"]) - float(a["pmra"]),
        north_rate=float(sec["pmdec"]) - float(a["pmdec"]),
        q=10 ** (-0.4 * (float(sec["phot_g_mean_mag"]) - float(a["phot_g_mean_mag"]))),
    )
    archive = {
        (TARGET, "_" + k + ".zip"): {r["transit_id"]: r for r in csv_rows(INPUT / (k + ".csv"))}
        for k in ("images", "astrometry")
    }
    w, info = windows(TARGET, a, archive)
    rows, summary = reduce_star(w, pair, dict(np.load(CACHE / "templates.npz")), info)
    if [r["transit_id"] for r in rows] != [r["transit_id"] for r in read("transits.tsv")]:
        raise ValueError("catalogue calibration changes the HD 41004 sample")
    b.write_table(OUT / "pair_target_transits.tsv", rows)
    b.write_table(OUT / "pair_target.tsv", [{**pair, **summary}])
    print("Replicated target", info, summary, flush=True)


def run(choose=False, batch=None, merge=False, prefix=""):
    prim, near = catalogue(prefix)
    sample, records = select(prim, near)
    b.write_table(OUT / (prefix + "pair_screening.tsv"), records)
    b.write_table(OUT / (prefix + "pair_selection.tsv"), sample)
    if choose:
        return
    parts = [sample[j : j + 5] for j in range(0, len(sample), 5)]
    if batch:
        batch_fit(parts[batch - 1], prim, batch, prefix)
        return
    if not merge:
        for j, part in enumerate(parts, 1):
            batch_fit(part, prim, j, prefix)
    ids = [r["primary_id"] for r in sample]
    for name in ("counts", "transits", "transfer"):
        results = [
            r
            for j in range(1, len(parts) + 1)
            for r in read(f"{prefix}pairs_{j}_{name}.tsv", CACHE)
        ]
        if name == "counts":
            if [r["primary_id"] for r in results] != ids:
                raise ValueError("inconsistent batches")
            used = [r["primary_id"] for r in results if r["status"] == "used"]
        elif name == "transfer" and [r["primary_id"] for r in results] != used:
            raise ValueError("incomplete comparisons")
        b.write_table(OUT / f"{prefix}pair_{name}.tsv", results)
    if not merge and not prefix:
        replicate_target()


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--select", action="store_true")
    arg.add_argument("--batch", type=int, choices=(1, 2, 3))
    arg.add_argument("--north", action="store_true")
    arg.add_argument("--merge", action="store_true")
    opt = arg.parse_args()
    run(opt.select, opt.batch, opt.merge, "north_" if opt.north else "")
