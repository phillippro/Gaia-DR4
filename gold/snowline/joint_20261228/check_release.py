"""Offline integrity and accounting checks. Requires only the Python standard library."""
from collections import Counter
from pathlib import Path
from statistics import median
from zipfile import ZipFile
import ast
import csv
import hashlib
import math
import re

ROOT = Path(__file__).resolve().parent


def require(value, context):
    if not value:
        raise ValueError(f"Check failed for {context}")


def close(actual, expected, tol=1.e-8):
    require(math.isclose(float(actual), float(expected), rel_tol=0., abs_tol=tol),
            (actual, expected, tol))


def table(name):
    with (ROOT/"results"/(name+".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def select(rows, **criteria):
    return [r for r in rows if all(r[k] == str(v) for k, v in criteria.items())]


def one(rows, **criteria):
    result = select(rows, **criteria)
    require(len(result) == 1, (criteria, len(result)))
    return result[0]


def manifest():
    seen = set()
    for line in (ROOT/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        p = ROOT / name
        require(name not in seen and p.is_file() and not p.is_symlink()
                and ROOT in p.resolve().parents, name)
        require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, f"SHA-256 of {name}")
        seen.add(name)
        if name.endswith(".py"):
            ast.parse(p.read_text(encoding="utf-8"), filename=name)
        if name.endswith(".npz"):
            with ZipFile(p) as z:
                require(z.testzip() is None, name)
                keys = {s[:-4] for s in z.namelist() if s.endswith(".npy")}
                require(len(keys) == len(z.namelist()), name)
                if p.stem == "power":
                    require(len(keys) == 44 and all(k.endswith(("__windows","__bins")) for k in keys), name)
                else:
                    fields = {"p", "q", "m", "w"}
                    if "rv_" in name:
                        fields.add("z")
                    if "_events_" in name:
                        fields.add("background")
                    require(keys in (fields, fields | {"a"}), (name, keys))
    for name in ("run.py", "check_release.py", "render.py", "Snowline_joint_population.pdf",
                 "data/power.npz", "results/amplitudes.csv", "results/membership.csv"):
        require(name in seen, name)
    for d in ("code", "results", "data", "figures"):
        shipped = {a.relative_to(ROOT).as_posix() for a in (ROOT/d).iterdir()
                   if a.is_file() and not a.name.startswith(".")}
        require(shipped == {x for x in seen if x.startswith(d+"/")}, f"inventory in {d}")
    for path in ROOT.glob("*.md"):
        for uri in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
            if uri.startswith(("http://","https://","#")):
                continue
            dest = (path.parent/uri.split("#")[0]).resolve()
            if ROOT in dest.parents:
                require(dest.exists(), (path.name, uri))
    print(f"Verified {len(seen)} file digests and the public input schema.")


def samples():
    parent = table("fit_inputs")
    for survey, n, events, hosts, nodes in [("Gaia", 339385-786, 448-5, 443, 15734),
                                           ("RV", 1167-10, 132, 117, 221190)]:
        v = one(parent, survey=survey)
        require([int(v[k]) for k in ("stars","events","hosts","proposals","exposure_nodes")]
                == [n,events,hosts,events*256,nodes], survey)
        require(int(v["sky_or_target_0"])+int(v["sky_or_target_1"]) == n, survey)
    candidates = table("membership")
    require(len({v["planet"] for v in candidates}) == len(candidates) == 152, "orbit list")
    figure = select(candidates, role="plot")
    kept = select(candidates, retained=1)
    require(len(figure) == 136 and len({v["host"] for v in figure}) == 120, "reconstruction")
    require(len(kept) == 132 and len({v["host"] for v in kept}) == 117, "RV membership")
    require(all(x in figure for x in kept), "selected RV orbit sources")
    require(Counter(v["method"] for v in kept) ==
            {"inclination_fit":96, "rv_isotropic":4, "catalogue_proxy":32}, "mass methods")
    require(sum(float(v["nominal_stellar_mass"]) < .8 for v in kept) == 4, "low-mass RV orbits")
    sampled = table("followup")
    require(len({v["host"] for v in sampled}) == len(sampled) == 89
            and len(select(sampled, paired=1)) == 88, "low-mass pilot")
    extra = table("second_hosts")
    require(len({r["host"] for r in extra}) == len(extra) == 57
            and sum(int(r["n_extra"]) for r in extra) == 8975, "second survey")
    require(len(select(table("second_orbits"), usable=1)) == 3, "additional fits")
    mass = table("mass_comparison")
    delta = [abs(float(v["nonlinear_median"])/float(v["grid_median"])-1) for v in mass]
    require(len(mass) == 90 and all(r["overlaps_adopted"] == "1" for r in mass), "intervals")
    for a, v in zip(delta, mass):
        close(a, v["absolute_change"])
        require(int(a > .2) == int(v["large_change"]), v["planet"])
    close(median(delta), .006732875, .000001)
    require([v["planet"] for v in mass if v["large_change"] == "1"] == ["HD 73526 c"], "medians")
    print("Checked sample counts, mass medians and the two RV records per matched star.")


def population():
    fits = table("amplitudes")
    held = table("held_out")
    power = table("power_window_stress")
    require(len(fits) == 50 and len(held) == 34 and len(power) == 22, "model inventory")
    for row in select(fits, sample="Gaia+RV"):
        pair = select(fits, feature=row["feature"], band=row["band"])
        require({x["sample"] for x in pair} == {"Gaia","RV","Gaia+RV"}, "survey pair")
        for tag in ["score0","doubling","slope0"]:
            close(row[tag], sum(float(p[tag]) for p in pair if p != row), .0001)
    for model, band, score, sensitivity in [
            ("fixed","planet",-5.9114,.865), ("small_grains","planet",-.3986,.10067),
            ("grown_grains","planet",-1.248,.118), ("early","planet",.8561,.177),
            ("fixed","heavy",-6.9607,.813), ("fixed","jupiter",-2.0805,.438)]:
        label = "RV" if band == "jupiter" else "Gaia+RV"
        tag = dict(sample=label, feature=model, band=band)
        fit = one(fits, **tag)
        close(fit["doubling"], score, .0001)
        close(one(power, **tag)["adjusted_power"], sensitivity, .0006)
        parts = select(held, feature=model, band=band)
        require(sum(int(v["test"]) for v in parts) == int(fit["n"]), tag)
        for v in parts:
            close(float(v["mark_gain"])+float(v["exposure_gain"]), v["predicted_gain"])
    for feat, value in [("fixed", -.07229), ("early", 1.07076)]:
        close(sum(float(r["predicted_gain"]) for r in select(held, feature=feat, band="planet")), value, .001)
    for v in power:
        require(int(v["n"]) == 3000 and .02 < float(v["adjusted_false_rate"]) < .09,
                (v["feature"], v["sample"]))
    family = table("model_family")
    require(len(family) == 54 and all(int(v["replicates"]) == 8192 for v in family), "family")
    close(one(family, method="poisson_bins", feature="early")["eight_disks"], .17869, .0001)
    close(one(family, method="centered_hosts_and_windows", feature="early")["eight_disks"], .29843, .0001)
    grid = table("location_scan")
    require(len(grid) == 135, "search over radii and slopes")
    close(min(float(row["grid_null"]) for row in grid), .44, .01)
    for age, au in [("0.5",5.30), ("3.0",1.62)]:
        close(one(table("tracks"), msun="1.0", time_myr=age)["small"], au, .005)
    print("Checked fitted scores, validation folds, disk histories and simulated power.")


def recovery():
    cls = table("cls_replay_summary")
    for row in cls:
        n, a, b, c, first, second, neither = [int(row[k]) for k in
            ("trials","archive","proxy_hits","both","archive_only","proxy_only","neither")]
        require(n == c+first+second+neither and a == c+first and b == c+second, "trial counts")
        close(a/n, row["published"])
        close(b/n, row["estimated"])
    for proxy, hits in [("independent_05",47765),("correlated_05",45513),("intact_05",37238)]:
        r = one(cls, sample="all", mass="all", region="full", proxy=proxy)
        require([int(r[k]) for k in ("targets","trials","archive","proxy_hits")] ==
                [546,65382,42311,hits], proxy)
    low = table("cls_replay_low")
    for region in ("inside","central","outside"):
        sample = select(low, region=region)
        require(len({r["name"] for r in sample}) == len(sample) == 52, region)
        summary = one(cls, sample="low52", mass="jupiter", region=region, proxy="independent_05")
        for key, total in (("trials","trials"), ("archive_05","archive")):
            require(sum(int(r[key]) for r in sample) == int(summary[total]), region)
    central = one(table("intact_lines"), window="central")
    require(int(central["trials"]) == 88*128, "low-mass injections")
    close(central["rv_accurate"], .7182, .0001)
    close(central["joint_accurate"], .8117, .0001)
    close(float(central["joint_accurate"])-float(central["rv_accurate"]), central["gain"])
    for band, n, fractions in [("all",4907,(.1852,.3819,.3895)), ("jupiter",1534,(.1442,.2764,.2754))]:
        sub = select(table("second_recovery"), noise="intact", region="4-10", metric="accurate", band=band)
        first = one(sub, before="primary_rv", after="both_rv")
        second = one(sub, before="both_rv", after="both_joint")
        require(int(first["trials"]) == int(second["trials"]) == n, band)
        close(first["final"], second["initial"])
        for v, ref in zip([first["initial"],first["final"],second["final"]], fractions):
            close(v, ref, .0001)
    print("Checked the published CLS recoveries and paired period comparisons.")


if __name__ == "__main__":
    manifest()
    samples()
    population()
    recovery()
