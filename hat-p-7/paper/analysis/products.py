"""Build the manuscript numbers and independently check the underlying evidence.

Default mode is read-only. Use --write only to regenerate the derived products.
Run from any directory with Python 3.9 or later and assertions enabled.
"""
import argparse
from collections import Counter
import csv
import io
import json
import math

from paired import (AGE, DATA, DIRECT, EVIDENCE, GROUPS, OUT, SYSTEM, at, compare,
                    forecast, pairs, quantile, rare_bounds, read, select, source)


def tabular(rows):
    f = io.StringIO()
    writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for r in rows:
        writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v for k, v in r.items()})
    return f.getvalue()


def latex_row(*fields):
    return " & ".join(map(str, fields)) + r" \\" + "\n"


def interval(r, prefix=""):
    return "$[" + ", ".join(f"{float(r[prefix+k+'_pp']):+.2f}" for k in ("lo95", "hi95")) + "]$"


def sample_table():
    rows, tex = [], ""
    samples = {"main": read("initial", SYSTEM / "recheck/results")[::4],
               "rep": read("rep_ic", DIRECT / "inputs")}
    assert len({r["source"] for block in samples.values() for r in block}) == 120
    assert len({tuple(r[k] for k in ("star", "mass", "sma", "ecc", "w"))
                for block in samples.values() for r in block}) == 120
    for k, label, unit, places in [
        ("star", r"$M_A/M_\odot$", 1., 2), ("mass", r"$M_c/M_\odot$", 1047.35, 2),
        ("sma", r"$a_c$ (au)", 1., 1), ("ecc", r"$e_c$", 1., 2),
        ("qc", r"$q_c$ (au)", 1., 1), ("tB", r"$t_B$ (Myr)", 1e6, 2),
    ]:
        values = []
        for group, block in samples.items():
            x = [float(r[k])/unit for r in block]
            if k == "tB":
                for r, t in zip(block, x):
                    expected = 8/(15*math.pi)*730**3/(.15*float(r["period"]))*(1-.7**2)**1.5
                    assert math.isclose(t*1e6, expected, rel_tol=1e-10)
            v = [quantile(x, q) for q in (0, .16, .5, .84, 1)]
            rows.append(dict(group=group, field=k, n=len(block), minimum=v[0], p16=v[1],
                             median=v[2], p84=v[3], maximum=v[4]))
            lo, med, hi = (f"{t:.{places}f}" for t in v[1:4])
            values.append(f"{med} [{lo}, {hi}]")
        tex += latex_row(label, *values)
    return rows, tex


def verify_events(rows, macros):
    order = read("order")
    pat = at(read("setting_patterns"), age=AGE, B=1)
    assert len(at(pat, c10="YYYY")) == 28
    for name, n in (("precision", 23), ("all", 20)):
        for param, suffix in (("c10", "Outer"), ("e90", "Inner")):
            key = name + "_" + param + "_span_yr"
            values = [float(r[key]) for r in pat if r[key]]
            assert len(values) == n
            med = quantile(values, .5)
            macros[name.title()+suffix] = format(med, ".2f" if med < 10 else ".0f")
    path = at(order, group="main", age=AGE, B=1, ordered_loss=1)
    assert len(path) == 24 and len({r["id"] for r in path}) == 6
    assert all(float(r["t_c10"]) < float(r["t_e40"]) <= float(r["t_e90"]) <= float(r["t_loss"])
               for r in path)
    assert Counter(r["status"] for r in path) == {"escape": 7, "disruption_A": 16, "disruption_c": 1}
    macros["MinLead"] = str(round(min(float(r["lag_c40_yr"]) for r in path)))
    macros["MedianLossLag"] = str(round(quantile([r["lag_loss_yr"] for r in path], .5)))
    cascade = read("cascade")
    for group, n in GROUPS.items():
        z = [r for r in rows if r["group"] == group and float(r["qc0"]) > 10]
        assert len(z) == 52
        for b in ("0", "1"):
            s = select(cascade, group=group, age=AGE, B=b, mode="combined")
            assert sum(bool(r["t_c10_" + b]) for r in z) == int(s["crossed"])
    for group, expected in [("main", [28, 24, 24, 0]), ("rep", [33, 26, 25, 1])]:
        r = select(cascade, group=group, B=1, age=AGE, mode="combined")
        assert [int(r[k]) for k in ("crossed", "ordered", "loss", "hot")] == expected
    nc = select(read("no_c_contrasts"), age=AGE, endpoint="e90")
    assert int(nc["pairs"]) == 52 and float(nc["max_e1"]) < 2.75e-4
    ctl = select(read("control_contrasts"), start_gt_au=10, age=AGE, endpoint="c10")
    assert (int(ctl["without"]), int(ctl["with_B"])) == (0, 40)
    # A first crossing in a captured orbit and survival at a fixed age are distinct.
    survivors = read("survivors")
    attempts = at(survivors, age=AGE)
    hot = at(attempts, outcome="hot")
    assert len(attempts) == 18 and len(hot) == 12
    assert sum(float(r["psi_first"]) > 90 for r in attempts) == 1
    assert len({(r["group"], r["j"]) for r in attempts}) == 18
    assert all(int(r["retro_at"]) == 0 for r in hot)
    period, = {float(r["observed_period_d"]) for r in survivors}
    assert sum(float(r["period_first_d"]) < period for r in attempts) == 17
    assert period == forecast()[0]["period_d"]
    psi = max(float(r["psi_deg_"+s]) for r in hot for s in ("16", "32"))
    assert psi < 83
    macros["MaxSurvivorTilt"] = f"{psi:.2f}"
    near = min(hot, key=lambda r: abs(float(r["period_d_32"]) - period))
    assert (near["group"], near["j"]) == ("tight", "73")
    macros["ClosestPeriod"] = f"{float(near['period_d_32']):.3f}"
    macros["ClosestTilt"] = f"{float(near['psi_deg_32']):.1f}"
    macros["NearMiss"] = f"{100*(1-float(near['period_d_32'])/period):.1f}"
    cases = [r for r in at(rows, group="main") if r["hot_0"] or r["hot_1"]]
    assert len(cases) == 3 and all(r["outcome_"+str(r["hot_0"])] == "disruption_A" for r in cases)
    baseline = [r for r in at(rows, group="main") if r["entry_0"] or r["entry_1"]]
    assert len(baseline) == 4 and all(float(r["qc0"]) < 10 for r in baseline)
    assert not ({r["j"] for r in at(attempts, group="main")} &
                {r["j"] for r in at(attempts, group="tight")})
    max_gap = max(float(r["loss_gap_yr"]) for r in attempts if r["loss_gap_yr"])
    macros["MaxTimeGap"] = f"{max_gap/1000:.1f}"
    late = at(survivors, group="main", age=10000000)
    assert len(late) == 4 and len(at(late, outcome="hot")) == 1
    lifetimes = ""
    for r in sorted(late, key=lambda row: float(row["t_HJ"])):
        loss = float(r["loss_yr_32"])/1e6 if r["loss_yr_32"] else None
        lifetimes += latex_row(r["j"], ("Yes" if r["B"] == "1" else "No"),
                               f"{float(r['t_HJ'])/1e6:.3f}", f"{float(r['period_first_d']):.3f}",
                               f"{float(r['psi_first']):.1f}", f"{loss:.3f}" if loss else r"$>10$")
    return lifetimes


def verify_tides(macros):
    trials = at(read("draw65"), j=125)
    selected = select(trials, group="full")
    assert len(trials) == 5 and selected["j"] == "125"
    assert float(selected["psi_first"]) > 90
    assert all(float(r["psi_first"]) < 90 for r in trials if r["group"] != "full")
    margin = 100*(float(selected["min_d_over_dis"])-1)
    macros["Margin"] = f"{margin:.2f}"
    tests = read("start_comparison")
    assert len(at(tests, build="local")) == 8
    assert all(r["entry"] == "0" for r in at(tests, build="local", B=0))
    weaker = [r for r in at(tests, build="local", B=1) if float(r["QA"]) == 1e8]
    assert sorted(r["state"] for r in weaker) == ["disruption_A", "escape"]
    assert all(r["entry"] == "0" for r in weaker)
    states = at(read("host_states"), age=AGE)
    w = at(states, model="weak_host")
    original = at(states, model="original")
    assert len(w) == len(original) == 2
    assert all(r["outcome"] == "hot" and float(r["psi_deg"]) > 90 for r in w)
    assert all(r["outcome"] == "loss" for r in original)
    macros["PostPeriodGap"] = f"{abs(float(w[0]['period_d'])-float(w[1]['period_d']))*86400:.2f}"
    macros["RetroLoss"] = f"{float(select(original, resolution=32)['loss_yr'])/1e6:.4f}"
    fine = select(w, resolution=32)
    macros["PostPeriod"] = f"{float(fine['period_d']):.3f}"
    macros["PostTilt"] = f"{float(fine['psi_deg']):.2f}"
    checks = read("host_check")
    assert len(checks) == 8 and all(r["passes"] == "1" for r in checks)
    cut = at(read("disruption_sensitivity"), age=AGE, endpoint="HJ")
    for r in at(cut, eta="2.7") + at(cut, eta="2.2", group="main"):
        assert (r["without"], r["with_B"]) == ("0", "0")
    assert [(r["without"], r["with_B"]) for r in at(cut, eta="2.2", group="rep")] == [("0","0")]
    assert len(at(cut, eta="2.7")) == 5 and len(at(cut, eta="2.2", group="main")) == 1
    eta = [float(r["eta_limit"]) for r in read("captures")]
    assert len(eta) == 18 and max(eta) < 2.7
    macros["EtaMin"], macros["EtaMax"] = f"{min(eta):.3f}", f"{max(eta):.3f}"
    tide = forecast()
    for key, n, bound in (("decay_check", 34, .001), ("host_decay", 2, .003)):
        checks = [r for r in read(key) if r["complete"] == r["overlap_passed"] == "1"
                  and float(r["max_sampled_e"]) <= .001]
        assert len(checks) == n and max(abs(float(r["ratio"])-1) for r in checks) < bound
    for tag, fac in [("Nominal", 1.), ("Reduced", .1)]:
        r = select(tide, psi_deg=90, lag_fraction=fac)
        macros[tag+"Lag"] = f"{r['lag_s']:.4f}"
        macros[tag+"Drift"] = f"{r['pdot_ms_yr']:.2f}"
        macros[tag+"Accel"] = f"{r['equivalent_accel_mps_yr']:.2f}"
        macros[tag+"Time"] = f"{r['fixed_polar_time_myr']:.1f}"
    return tide


def build():
    EVIDENCE.clear()
    macros = {}
    rows = pairs()
    estimates, splits = compare(rows)
    rare = [rare_bounds(r) for r in at(estimates, group="rep", subset="all")]
    for key, field in (("Hot", "hot"), ("Loss", "loss")):
        d = select(rare, endpoint=field)
        for side in ("lo", "hi"):
            macros["Safe"+key+side.title()] = f"{d[side+'95_pp']:+.2f}"
    samples, input_tex = sample_table()
    direct = read("contrasts")
    census = at(read("census"), mode="combined")
    summary_tex, strata_tex, bounds_tex, age_tex = "", "", "", ""
    for g, label in GROUPS.items():
        def est(endpoint, subset="all"):
            return select(estimates, group=g, subset=subset, endpoint=endpoint)
        def sides(endpoint, subset="all"):
            d = est(endpoint, subset)
            return f"{d['without']}/{d['with_B']}"
        loss = est("loss")
        hot = est("hot")
        for b in (0, 1):
            r = select(census, group=g, age=AGE, B=b)
            assert int(r["n"]) == 96 and int(r["open"]) == 0
            for key, tag in [("hot", "hot"), ("escape", "escape"), ("loss", "loss"), ("entry", "first_HJ")]:
                assert est(key)[("without", "with_B")[b]] == int(r[tag])
        summary_tex += latex_row(label, loss["draws"], sides("e90"), sides("entry"), sides("hot"),
                                 sides("loss"), sides("escape"), f"${loss['delta_pp']:+.2f}$",
                                 interval(loss))
        def direct_bounds(tag):
            return select(direct, age=AGE, subset="all", endpoint=tag, group=g)
        def fmt(d):
            return "$[" + ", ".join(f"{float(d[k+'_delta_pp']):+.2f}" for k in ("min","max")) + "]$"
        x, y = direct_bounds("HJ_at"), direct_bounds("loss")
        assert all(float(d["min_delta_pp"])-1e-8 <= z["delta_pp"] <= float(d["max_delta_pp"])+1e-8
                   for d, z in [(x, hot), (y, loss)])
        bounds_tex += latex_row(label, f"{x['unknown0']}/{x['unknown1']}", fmt(x), fmt(y))
        if g not in ("main", "rep"):
            continue
        for key, text in [("passes", "Pass"), ("fails", "Fail")]:
            e = est("loss", key)
            strata_tex += latex_row(label, text, e["pairs"], e["draws"], sides("entry", key),
                                    sides("hot", key), sides("escape", key), sides("loss", key),
                                    f"$+{e['delta_pp']:.2f}$", interval(e))
        prefix = "Base" if g == "main" else "Fresh"
        for tag, record in [("Loss", loss), ("Hot", hot)]:
            macros[prefix+tag] = f"{record['delta_pp']:+.2f}"
            macros[prefix+tag+"Lo"] = f"{record['lo95_pp']:+.2f}"
            macros[prefix+tag+"Hi"] = f"{record['hi95_pp']:+.2f}"
        z = select(splits, group=g, subset="all")
        macros[prefix+"Diff"] = f"{z['difference_pp']:.2f}"
        macros[prefix+"DiffLo"] = f"{z['lo95_pp']:.2f}"
        macros[prefix+"DiffHi"] = f"{z['hi95_pp']:.2f}"
        assert est("loss", "passes")["without"] == 0
    for age in (100000, 500000, 1000000, 2000000, 5000000, 10000000):
        x, y = [select(census, group="main", B=b, age=age) for b in (0, 1)]
        assert x["open"] == y["open"] == "0"
        age_tex += latex_row(f"{age/1e6:g}", *(x[k]+"/"+y[k] for k in ("first_HJ", "hot", "loss", "escape")))
    clearance = []
    for r in rows:
        for b in ("0", "1"):
            if r["escape_"+b]:
                clearance.append(dict(group=r["group"], j=r["j_"+b], id=r["id"], phase=r["phase"],
                                      B=b, passes=int(r["passes"]), in_grid=int(r["grid"]),
                                      min_scaled_sep=r["clearance_"+b]))
    escaped = at(clearance, group="rep", B=1, passes=1)
    assert len(escaped) == 12 and len(at(escaped, in_grid=1)) == 10
    val = min(r["min_scaled_sep"] for r in escaped)
    assert val > 2.7
    macros["MinClearance"] = f"{val:.2f}"
    note = json.loads(source(DATA / "audit.json").read_text())
    assert note["traced_branches"] == 960 and note["ias_warnings"] == 0
    assert note["guard_checks"]["guards"] == note["guard_checks"]["returns"] == 19
    overlap = read("overlap")
    assert len(overlap) == 36 and all(r["passes"] == "1" for r in overlap)
    for name, col in [("OverlapA","relative_delta_a"), ("OverlapE","d_e"), ("OverlapPsi","d_psi")]:
        macros[name] = f"{max(abs(float(r[col])) for r in overlap):.6g}"
    lifetimes = verify_events(rows, macros)
    tides = verify_tides(macros)
    img = at(read("imaging", SYSTEM / "recheck/results"), method="pilot")
    peak = select(img, object="KOI-0002")
    assert len(img) == 7 and sum(float(r["peak_pct"]) > float(peak["peak_pct"]) for r in img) == 5
    assert peak["peak_mas"] == "84" and round(float(peak["peak_pct"]), 2) == 1.04
    # Include other evidence used by figures and text in the read-only integrity check.
    for f in ("host32.tsv.gz", "continuations.tsv.gz", "events.tsv.gz", "incidence.tsv",
              "decay_check.tsv", "sampled_matches.tsv", "returns.tsv", "wide_exits.tsv",
              "continuation_history.tsv", "loss_history.tsv", "tilts.tsv", "anchors/full_125_check.txt"):
        source(DATA / f)
    for f in ("protocol.md", "compact.md", "full.md", "replication.md", "from_start.md",
              "retro.md", "host.md", "inputs/states.txt", "inputs/rep_states.txt"):
        source(DIRECT / f)
    macro_tex = "".join("\\newcommand{\\" + k + "}{" + v + "}\n" for k, v in sorted(macros.items()))
    return {"architecture.tsv": tabular(samples), "paired.tsv": tabular(estimates),
            "discordance.tsv": tabular(rare),
            "strata.tsv": tabular(splits), "escapes.tsv": tabular(clearance), "forecast.tsv": tabular(tides),
            "numbers.tex": macro_tex, "ensembles.tex": summary_tex, "screen.tex": strata_tex,
            "architecture.tex": input_tex, "bounds.tex": bounds_tex, "ages.tex": age_tex,
            "lifetimes.tex": lifetimes,
            "inputs.sha256": "".join(f"{v}  {k}\n" for k, v in sorted(EVIDENCE.items()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write only in paper/generated")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O")
    products = build()
    if args.write:
        OUT.mkdir(exist_ok=True)
    for name, text in products.items():
        file = OUT / name
        if args.write:
            file.write_bytes(text.encode("utf-8"))
        if not file.exists() or file.read_bytes() != text.encode("utf-8"):
            raise SystemExit("Differs from the checked-in draft: " + name)
    print(f"Checked {len(EVIDENCE)} evidence files, 480 matched pairs and {len(products)} manuscript products.")
    print("2 Myr counts, without / with B")
    print(products["ensembles.tex"].replace("$", "").replace(" & ", "  ").replace("\\\\", ""), end="")


if __name__ == "__main__":
    main()
