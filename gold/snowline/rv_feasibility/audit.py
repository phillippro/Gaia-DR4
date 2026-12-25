"""RV and astrometry target audit. No orbit search or occurrence estimate."""
import argparse
import design
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from reduce import ZONES, MASS, ROOT

INPUT = ROOT / "inputs"
GROUPS = ("low", "mid", "high", "all")
MASS_GROUPS = (*MASS, (0.3, 20))
BANDS = ("inside", "line", "outside")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def rows(name):
    with (INPUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="," if name.endswith(".csv") else "\t"))


def unique(records, key):
    d = {r[key]: r for r in records}
    require(len(d) == len(records), "Duplicate " + key)
    return d


def dump(out, name, records):
    require(len(records), "Empty " + name)
    with (out / (name + ".tsv")).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def zone(axis):
    for key, a, b in ZONES:
        if a <= axis < b:
            return key
    return "small" if axis < ZONES[0][1] else "distant"


def band(axis, host):
    off = math.log10(axis / (2.7 * host))
    for tag, lo, hi in zip(BANDS, (-0.225, -0.075, 0.075), (-0.075, 0.075, 0.225)):
        if lo <= off < hi:
            return tag
    return "other"


def population(mass):
    return "low" if mass < 0.8 else "mid" if mass < 1 else "high"


def prediction(g):
    dec = float(g["gaia_dec"])
    ra = float(g["gaia_ra"])
    cos_dec = math.cos(math.radians(dec))
    return (
        ra + (2017.5 - float(g["epoch_ra_gaia"])) * float(g["pmra_gaia"]) / (3.6e6 * cos_dec),
        dec + (2017.5 - float(g["epoch_dec_gaia"])) * float(g["pmdec_gaia"]) / 3.6e6,
    )


def separation(ra, dec, entry):
    a, d = map(math.radians, (ra, dec))
    x, y = map(math.radians, (float(entry["ra"]), float(entry["dec"])))
    h = math.sin((d - y) / 2) ** 2 + math.cos(d) * math.cos(y) * math.sin((a - x) / 2) ** 2
    return math.degrees(2 * math.asin(min(1, math.sqrt(h)))) * 3600


def identifiers(h):
    hd = defaultdict(list)
    hips = set()
    for r in rows("hip.csv"):
        hip = r["hip"]
        hips.add(hip)
        if r["hd"]:
            hd[r["hd"]].append(hip)
    ids = {}
    for name in h:
        if name.isdecimal() and len(hd[name]) == 1:
            ids[name] = hd[name][0]
        elif name.startswith("hip") and name[3:].isdecimal() and name[3:] in hips:
            ids[name] = name[3:]
    return ids


def matching(h, obs):
    ids = identifiers(h)
    mult = Counter(ids.values())
    hg = HG
    meta = unique(rows("dr4.csv"), "source_id")
    near = rows("dr4more.csv")
    oo = unique(rows("openorbit.tsv"), "source_id")
    shared = unique(rows("shared.tsv"), "source_id")
    require(set(oo) == set(shared), "Lookup sets")
    require(set(oo) == set(meta) | {r["source_id"] for r in near}, "OpenOrbit lookup domain")
    require(set(oo) == set(obs), "Epoch lookup domain")
    result = {}
    for name, star in h.items():
        hip = ids.get(name, "")
        m = dict(
            hip=hip,
            edr3_source_id="",
            dr4_source_id="",
            match="name_review",
            pos_arcsec="",
            cls_plx_gap_pct="",
            hgca_plx_mas="",
            hgca_chisq="",
            G="",
            ipd_multi_pct="",
            oo_entry="",
            in_parent="",
            in_448="",
            in_837="",
            raw_visits="",
            kept_visits="",
            span_d="",
        )
        result[name] = m
        if not hip:
            continue
        if mult[hip] > 1:
            m["match"] = "nonunique_hip"
            continue
        if hip not in hg:
            m["match"] = "no_hgca"
            continue
        g = hg[hip]
        a, d = prediction(g)
        e = g["gaia_source_id"]
        m["edr3_source_id"] = e
        if e in meta:
            target = meta[e]
        else:
            viable = [q for q in near if separation(a, d, q) <= 0.1]
            require(len(viable) == 1, "Check changed DR4 ID for " + name)
            target = viable[0]
        delta = separation(a, d, target)
        require(delta <= 0.1, "Position error " + name)
        sid = target["source_id"]
        plx = float(g["parallax_gaia"])
        old = float(star["parallax"]) * 1000
        gap = abs(plx / old - 1) if old > 0 else math.inf
        m.update(
            dr4_source_id=sid,
            match="pass" if gap <= 0.10 else "parallax_review",
            pos_arcsec=round(delta, 7),
            cls_plx_gap_pct=round(100 * gap, 5) if old > 0 else "",
            hgca_plx_mas=round(plx, 6),
            hgca_chisq=float(g["chisq"]),
            G=target["phot_g_mean_mag"],
            ipd_multi_pct=target["ipd_frac_multi_peak"],
            oo_entry=int(oo[sid]["in_release"]),
            in_parent=int(shared[sid]["in_parent"]),
            in_448=int(shared[sid]["in_448"]),
            in_837=int(shared[sid]["in_837"]),
        )
        v = obs[sid]
        m.update(
            raw_visits=int(v["raw"]),
            kept_visits=int(v["kept"]),
            span_d=round(float(v["span_d"]), 3) if v["span_d"] else "",
        )
    mapped = [m["dr4_source_id"] for m in result.values() if m["dr4_source_id"]]
    require(len(mapped) == len(set(mapped)), "Repeated Gaia match")
    return result, {**meta, **unique(near, "source_id")}


def common_motion(check, meta):
    """Mark plausible bright or faint neighbours. This does not infer a bound orbit."""
    around = rows("near.csv")
    pairs = []
    for r in check:
        sid = r["dr4_source_id"]
        t = meta[sid]
        p = r["hgca_plx_mas"]
        g = HG[r["hip"]]
        a, d = float(t["ra"]), float(t["dec"])
        for u in around:
            if u["source_id"] == sid or not all(u[k] for k in ("pmra", "pmdec", "parallax")):
                continue
            sep = separation(a, d, u)
            if not 0.2 <= sep <= min(90.0, 3.0 * p):
                continue
            plx, eplx = float(u["parallax"]), float(u["parallax_error"])
            if plx <= 5 * eplx or abs(plx / p - 1) > 0.10:
                continue
            dv = (
                math.hypot(
                    float(u["pmra"]) - float(g["pmra_gaia"]),
                    float(u["pmdec"]) - float(g["pmdec_gaia"]),
                )
                * 4.74047
                / p
            )
            if dv <= 5.0:
                pairs.append(
                    dict(
                        name=r["name"],
                        dr4_source_id=sid,
                        nearby_id=u["source_id"],
                        sep_arcsec=round(sep, 4),
                        projected_au=round(1000 * sep / p, 2),
                        vsky_diff_kms=round(dv, 4),
                        g_diff=round(float(u["phot_g_mean_mag"]) - float(t["phot_g_mean_mag"]), 4),
                        parallax_mas=round(plx, 5),
                    )
                )
    return sorted(pairs, key=lambda x: (x["name"], x["sep_arcsec"]))


def aggregate(stars, planets):
    totals = []
    for group in GROUPS:
        hosts = {k: v for k, v in stars.items() if group == "all" or v["group"] == group}
        for lo, hi in MASS_GROUPS:
            chosen = [r for r in planets if r["name"] in hosts and lo <= r["msini"] < hi]
            for k in ("all", "a01_20", "a1_5", "a5_20", *[z[0] for z in ZONES], *BANDS):
                if k == "all":
                    subset = chosen
                elif k == "a01_20":
                    subset = [r for r in chosen if 0.1 <= r["au"] < 20]
                elif k == "a1_5":
                    subset = [r for r in chosen if 1 <= r["au"] < 5]
                elif k == "a5_20":
                    subset = [r for r in chosen if 5 <= r["au"] < 20]
                else:
                    subset = [r for r in chosen if k in (r["region"], r["band"])]
                exposed = [r for r in subset if hosts[r["name"]]["match"] == "pass"]
                visited = [r for r in exposed if (hosts[r["name"]]["kept_visits"] or 0) >= 13]
                totals.append(
                    dict(
                        group=group,
                        targets=len(hosts),
                        min_mass=lo,
                        max_mass=hi,
                        zone=k,
                        companions=len(subset),
                        systems=len({r["name"] for r in subset}),
                        matched_companions=len(exposed),
                        n13_companions=len(visited),
                        n13_in_oo=sum(hosts[r["name"]]["oo_entry"] for r in visited),
                        n13_hosts=len({r["name"] for r in visited}),
                        n13_oo_hosts=len(
                            {r["name"] for r in visited if hosts[r["name"]]["oo_entry"]}
                        ),
                    )
                )
    return totals


def recover_group(stars, lower, upper, trials):
    aggregates = []
    for group in GROUPS:
        hosts = [n for n in stars if group == "all" or stars[n]["group"] == group]
        names = set(hosts)
        for tag in (*[z[0] for z in ZONES], *BANDS, "a5_20", "a1_5"):
            region = {"a5_20": ("cold", "wide"), "a1_5": ("middle", "transition")}.get(tag, (tag,))
            observed = defaultdict(lambda: [0, 0])
            for row in trials:
                if row["name"] in names and row["zone"] in region:
                    a = observed[row["name"]]
                    a[0] += int(row["trials"])
                    a[1] += int(row["hits"])
            n = sum(t for t, h in observed.values())
            count = sum(h for t, h in observed.values())
            freq = [h / t for t, h in observed.values()]
            aggregates.append(
                dict(
                    group=group,
                    targets=len(names),
                    lo=lower,
                    hi=upper,
                    zone=tag,
                    exposed=len(freq),
                    trials=n,
                    selected=count,
                    percent=round(count * 100 / n, 4),
                    equal_star_percent=round(100 * sum(freq) / len(freq), 4),
                )
            )
    return aggregates


def recovery(stars):
    trials = defaultdict(list)
    for r in rows("full_trials.tsv"):
        trials[float(r["lo"]), float(r["hi"])].append(r)
    require(set(trials) == set(MASS_GROUPS), "Projected mass groups changed")
    return [r for g in MASS_GROUPS for r in recover_group(stars, *g, trials[g])]


def shortlists(out, stars, planets):
    """Scheduling and identification only. A period match need not identify an orbit."""
    info = unique(rows("periods.tsv"), "source_id")
    areas = {"warm": [], "cold": [], "intermediate": []}
    for p in planets:
        a, m = p["au"], p["msini"]
        if not (0.3 <= m < 20 and 0.1 <= a < 20):
            continue
        name = p["name"]
        s = stars[name]
        id4 = s["dr4_source_id"] if s["match"] == "pass" else ""
        days = p["days"]
        time = s["span_d"] if id4 else ""
        oo = info.get(id4)
        fields = dict(
            name=name,
            index=p["index"],
            cls=p["status"],
            stellar_mass=p["host_msun"],
            minimum_mj=m,
            au=a,
            period_days=days,
            rv_years=s["rv_years"],
            rv_count=s["rv_epochs"],
            span_per_orbit_rv=round(s["rv_years"] * 365.25 / days, 4),
            hip=s["hip"] if id4 else "",
            dr4_source_id=id4,
            match=s["match"],
            n_gaia=s["kept_visits"] if id4 else "",
            span_per_orbit_gaia=round(time / days, 4) if time != "" else "",
            in_openorbit=s["oo_entry"] if id4 else "",
            oo_period_days=oo["period_days"] if oo else "",
            period_agrees_20pct=int(abs(float(oo["period_days"]) / days - 1) <= 0.20) if oo else "",
            flags=oo["flag_bits"] if oo else "",
            rv_trend=s["rv_trend"],
            class_screen=s["first_flag"],
        )
        areas["warm" if a < 1 else "intermediate" if a < 5 else "cold"].append(fields)
    for tag, data in areas.items():
        dump(out, tag + "_targets", sorted(data, key=lambda r: r["au"]))


def analyze(out):
    raw = rows("stars.tsv")
    h = {r["name"]: r for r in raw if 0.6 <= float(r["mass_c"]) <= 1.4 and float(r["logg_c"]) > 3.9}
    require(
        len(raw) == 719 and len(h) == 546 and all(r["dwarf"] == "True" for r in h.values()),
        "Parent sample",
    )
    tr = unique(rows("trend_list.csv"), "hostname")
    require(len(tr) == 89, "Trends")
    by_host = defaultdict(set)
    for r in rows("an.tsv"):
        by_host[r["hip"]].add(r["table"])
    obs = unique(rows("schedules.tsv"), "source_id")
    match, meta = matching(h, obs)
    detected = defaultdict(list)
    planets = []
    for r in rows("signals.tsv"):
        name = r["hostname"]
        if name not in h:
            continue
        detected[name].append(r["status"])
        if r["status"] not in ("K", "C"):
            continue
        m, a = float(r["mass_med"]), float(r["axis_med"])
        host = float(h[name]["mass_c"])
        planets.append(
            dict(
                name=name,
                index=r["pl_index"],
                status=r["status"],
                msini=m,
                au=a,
                days=float(r["per_med"]),
                host_msun=host,
                group=population(host),
                region=zone(a),
                band=band(a, host),
                **match[name]
            )
        )
    stars = {}
    for name, info in sorted(h.items()):
        m = match[name]
        trend = tr.get(name)
        passed = m["match"] == "pass"
        flags = by_host[m["hip"]] if passed else set()
        stars[name] = dict(
            name=name,
            group=population(float(info["mass_c"])),
            msun=info["mass_c"],
            rv_epochs=int(info["visits"]),
            rv_years=round(float(info["span_yr"]), 3),
            cls_codes="".join(sorted(detected[name])),
            rv_trend=int(trend is not None),
            curved=int(bool(trend and trend["curv_med"])),
            **m,
            large_delta=int(passed and m["hgca_chisq"] > 25) if passed else "",
            an_stellar=int("stellar_long" in flags) if passed else "",
            an_substellar=int("substellar" in flags) if passed else ""
        )
    check = [v for v in stars.values() if v["rv_trend"] and v["large_delta"] == 1]
    pairs = common_motion(check, meta)
    paired = {p["name"] for p in pairs}
    images = unique(rows("imaging.tsv"), "name")
    for r in check:
        r["neighbour_flag"] = int(r["name"] in paired)
        r["imaging_reference"] = images.get(r["name"], {}).get("reference", "")
        # Report each target once, retaining every individual flag.
        r["first_flag"] = next(
            (
                label
                for col, label in [
                    ("an_stellar", "stellar_fit"),
                    ("an_substellar", "substellar_fit"),
                    ("neighbour_flag", "check_neighbour"),
                    ("imaging_reference", "imaged"),
                ]
                if r[col]
            ),
            "needs_review",
        )
    for r in stars.values():
        for col in ("neighbour_flag", "imaging_reference", "first_flag"):
            r.setdefault(col, "")
    shortlists(out, stars, planets)
    dump(out, "targets", list(stars.values()))
    dump(out, "companion_coverage", planets)
    dump(out, "review", sorted(check, key=lambda r: (r["first_flag"], r["name"])))
    dump(out, "neighbours", pairs)
    response = recovery(stars)
    dump(out, "rv_recovery", response)
    numeric = design.counts(h, rows("signals.tsv"))
    dump(out, "bands", numeric)
    dump(out, "power", design.planning(numeric, response))
    # Remove shared parent stars too, not only the stars on both candidate lists.
    splits = []
    for label, usable in (
        ("all", lambda r: True),
        ("matched", lambda r: r["match"] == "pass"),
        ("exclude_448", lambda r: r["match"] == "pass" and not r["in_448"]),
        ("outside_parent", lambda r: r["match"] == "pass" and not r["in_parent"]),
        ("exclude_oo", lambda r: r["match"] == "pass" and not r["oo_entry"]),
        ("known_only", lambda r: True),
    ):
        host_frame = {n: r for n, r in h.items() if usable(stars[n])}
        z = [v for v in rows("signals.tsv") if label != "known_only" or v["status"] == "K"]
        for y in design.counts(host_frame, z):
            if y["half_width_dex"] == 0.075 and y["centre"] == "nominal":
                splits.append(dict(condition=label, targets=len(host_frame), **y))
    dump(out, "stability", splits)
    dump(out, "census", aggregate(stars, planets))
    q = [v for v in stars.values() if v["match"] == "pass"]
    print("Matching", Counter(v["match"] for v in stars.values()))
    print(
        "Published CLS trends",
        sum(v["rv_trend"] for v in stars.values()),
        "among matched",
        sum(v["rv_trend"] for v in q),
        "dual",
        len(check),
        "stellar",
        sum(r["an_stellar"] for r in check),
        "substellar",
        sum(r["an_substellar"] for r in check),
        "neighbours",
        len(paired),
    )
    print("Matched Gaia", len(q), "in OpenOrbit", sum(v["oo_entry"] for v in q))
    thresholds = []
    for plx_limit in (0.05, 0.1, 0.2):
        for chi in (11.83, 25, 50):
            base = [
                k
                for k in stars.values()
                if k["cls_plx_gap_pct"] != "" and k["cls_plx_gap_pct"] <= plx_limit * 100
            ]
            both = [k for k in base if k["rv_trend"] and k["hgca_chisq"] > chi]
            thresholds.append(
                dict(
                    plx_percent=plx_limit * 100,
                    chisq=chi,
                    targets=len(base),
                    trends=sum(k["rv_trend"] for k in base),
                    dual=len(both),
                    an_stellar=sum("stellar_long" in by_host[k["hip"]] for k in both),
                )
            )
    dump(out, "sensitivity", thresholds)
    by = []
    for group in GROUPS:
        ss = [v for v in stars.values() if group == "all" or v["group"] == group]
        ok = [v for v in ss if v["match"] == "pass"]
        ready = [v for v in ok if v["kept_visits"] >= 13]
        by.append(
            dict(
                group=group,
                parent=len(ss),
                rv_visits=sum(v["rv_epochs"] for v in ss),
                matched=len(ok),
                with_epoch=sum(v["raw_visits"] > 0 for v in ok),
                at_least_13=len(ready),
                kept=sum(v["kept_visits"] for v in ok),
                median_kept=median(v["kept_visits"] for v in ok),
                median_rv_span=round(median(float(h[v["name"]]["span_yr"]) for v in ss), 5),
                rv_in_matched=sum(v["rv_epochs"] for v in ok),
                rv_13=sum(v["rv_epochs"] for v in ready),
                gaia_13=sum(v["kept_visits"] for v in ready),
                with_oo=sum(v["oo_entry"] for v in ready),
                survey_parent=sum(v["in_parent"] for v in ok),
                survey_oo=sum(v["in_448"] for v in ok),
                survey_nss=sum(v["in_837"] for v in ok),
                trend=sum(v["rv_trend"] for v in ss),
                review=sum(v["name"] in {r["name"] for r in check} for v in ss),
            )
        )
    dump(out, "coverage", by)
    print(by[-1])


HG = unique(rows("hgca.tsv"), "hip_id")
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        analyze(args.out)
    else:
        with TemporaryDirectory() as d:
            target = Path(d)
            analyze(target)
            require(
                {p.name for p in target.iterdir()}
                == {p.name for p in (ROOT / "results").glob("*.tsv")},
                "File set",
            )
            for file in target.iterdir():
                require((ROOT / "results" / file.name).read_bytes() == file.read_bytes(), file.name)
            print("Reproduced all summary tables")
