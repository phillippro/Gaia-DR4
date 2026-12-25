"""Validate the secular summaries, selected direct integrations and generated LaTeX."""
import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
PAPER = ROOT / "paper"
KEYS = "HLWS"


def read(name):
    return json.loads((OUT/name).read_text())


def check_examples(examples):
    assert set(examples["fits"]) == {"H","L"}
    for k, stats in examples["fits"].items():
        with (OUT/f"example_{k}.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        with (OUT/f"libration_{k}.tsv").open() as stream:
            full = list(csv.DictReader(stream, delimiter="\t"))
        assert [int(r["lookback_yr"]) for r in full] == list(range(0,1_000_001,1000))
        angle = [float(r["omega_sec_deg"]) for r in full]
        assert min(angle)>0 or max(angle)<0
        assert sum((abs(a)>90)!=(abs(b)>90) for a,b in zip(angle,angle[1:])) >= 6
        assert 1000 % examples["step_yr"] == 0
        for a,b in zip(full,rows[::1000//examples["step_yr"]]):
            for name in a:
                assert math.isclose(float(a[name]),float(b[name]),abs_tol=2.e-5,rel_tol=0)
        assert stats["candidates"] > 0
        assert stats["end_yr"] == examples["years"]
        assert [int(r["lookback_yr"]) for r in rows] == list(
            range(0, examples["years"]+1, examples["step_yr"]))
        for method in ("sec","direct"):
            ecc = [float(r["e_"+method]) for r in rows]
            assert 0 < min(ecc) <= max(ecc) < 1
            for func in (min,max):
                assert math.isclose(func(ecc),stats[f"{func.__name__}_e_{method}"], abs_tol=1.e-8)
        assert stats["min_e_sec"] < 0.10
        for key in ("e", "I", "omega"):
            suffix = "" if key=="e" else "_deg"
            pairs = [(float(r[f"{key}_sec{suffix}"]),float(r[f"{key}_direct{suffix}"])) for r in rows]
            assert math.isclose(*pairs[0],abs_tol=2.e-8)
            delta = lambda u,v: abs((u-v+180.)%360.-180.) if key=="omega" else abs(u-v)
            assert math.isclose(max(delta(u,v) for u,v in pairs),stats["max_abs_d"+key+suffix],abs_tol=2.e-8)


def check(data, tests):
    """Check all denominators, disjoint classifications and subset relationships."""
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    assert (data["years"],data["step_yr"],data["qstop_au"]) == (1_000_000,200,.03)
    assert data["quantile_levels"] == [.16,.50,.84]
    n = data["chains"]*data["per_chain"]
    assert n == 19200
    runs = read("runs.json")
    assert set(data["fits"]) == set(runs) == set(KEYS)
    for k, case in data["fits"].items():
        assert case["n"] == n == runs[k]["n"]*runs[k]["keep"]//20
        assert case["input_matrix"] == runs[k]["matrix"], k
        ev = case["events"]
        counts = {name:item["n"] for name,item in ev.items()}
        for item in ev.values():
            assert 0 <= item["n"] <= n and item["chain_mcse"] >= 0
            assert math.isclose(item["n"]/n, item["fraction"])
        assert counts["libration"] == counts["libration_plus"]+counts["libration_minus"]
        assert sum(counts[name] for name in ("stopped","libration","circulation","unresolved","other")) == n
        assert counts["low_and_librating"] <= min(counts["libration"],counts["low_and_complete"])
        assert counts["low_and_complete"] <= counts["low"] <= counts["low_half"]
        assert counts["libration_change"] <= counts["class_change"]
        assert max(case["errors"].values()) < 1.e-7
        for values in case["quantiles"].values():
            assert len(values)==3 and sorted(values)==values and all(math.isfinite(x) for x in values)
        print(k, "libration", counts["libration"], "low e", counts["low"],
              "both", counts["low_and_librating"], "of", n)
    assert tests["n"] == data["chains"] * tests["per_chain"] == 1200
    for k in "HL":
        tests_k = tests["fits"][k]
        assert tests_k["long"]["low"]["n"] >= tests_k["reference"]["low"]["n"]
        for variant, record in tests_k.items():
            for metric in ("stopped","low","low_complete","low_half"):
                assert math.isclose(record[metric]["n"]/tests["n"],record[metric]["fraction"])
            if variant != "long":
                assert sum(record[j]["n"] for j in ("libration","circulation","stopped","other"))==tests["n"]
    return n


def check_tilts(data):
    with (OUT/"tilt_bins.tsv").open() as stream:
        rows = list(csv.DictReader(stream,delimiter="\t"))
    assert len(rows)==36*len(KEYS)
    geometric = {}
    for k in KEYS:
        bins = [{key:int(value) for key,value in r.items() if key!="fit"} for r in rows if r["fit"]==k]
        assert [(b["left_deg"],b["right_deg"]) for b in bins]==[(i,i+5) for i in range(0,180,5)]
        for b in bins:
            assert min(b.values())>=0
            assert b["libration"]+b["circulation"]+b["stopped"]+b["unclassified"]==b["n"]
            for name, both in [("low","low_and_librating"),("geometric_window","window_and_librating")]:
                assert b[both] <= min(b[name],b["libration"]) <= b["n"]
                assert b[name]+b["libration"]-b[both] <= b["n"]
        fit=data["fits"][k]
        assert sum(b["n"] for b in bins)==fit["n"]
        geometric[k] = sum(b["geometric_window"] for b in bins) / fit["n"]
        for name in ("libration","circulation","stopped","low","low_and_librating"):
            assert sum(b[name] for b in bins)==fit["events"][name]["n"]
    return geometric


def check_controls(data, tests, controls):
    assert set(controls["fits"]) == set(tests["inputs"]) == {"H","L"}
    for field in ("years","step_yr","qstop_au"):
        assert controls[field] == data[field]
    n = controls["n"]
    for k, run in controls["fits"].items():
        fit = data["fits"][k]
        assert n == fit["n"]
        assert tests["inputs"][k] == fit["state_sha256"] == run["state_sha256"]
        assert run["rotated_sha256"] != run["state_sha256"]
        c = {}
        for name,record in run["events"].items():
            assert 0 <= record["n"] <= n and math.isclose(record["n"]/n,record["fraction"])
            c[name] = record["n"]
        assert sum(c[i] for i in ("both","fitted_only","rotated_only","neither")) == n
        assert sum(c[i] for i in ("libration","circulation","stopped","other")) == n
        assert c["both"]+c["rotated_only"] == c["libration"]
        assert c["both"]+c["fitted_only"] == fit["events"]["libration"]["n"]
        assert math.isclose((c["fitted_only"]-c["rotated_only"])/n,run["difference"])
        assert math.isfinite(run["paired_mcse"]) and run["paired_mcse"] >= 0
        print(k,"randomized nodes",c["libration"],"librating of",n)


def verify_inputs():
    """Require the same posterior samples, including the phases of the direct cases."""
    from kozai import sample, fingerprint, take
    from kozai_examples import direct_fingerprint
    data, examples = read("kozai.json"), read("examples.json")
    for k, fit in data["fits"].items():
        d = sample(k)
        if fingerprint(d) != fit["state_sha256"]:
            raise ValueError(f"{k} orbit draws changed. Rerun the dynamics in DYNAMICS.md.")
        if k in examples["fits"]:
            stats = examples["fits"][k]
            if direct_fingerprint(take(d,stats["draw"])) != stats["initial_sha256"]:
                raise ValueError(f"{k} direct orbit changed. Recompute examples.")


def render(write=False):
    data, tests, examples = [read(name) for name in ("kozai.json","kozai_sensitivity.json","examples.json")]
    controls = read("kozai_node.json")
    n = check(data, tests)
    geometric = check_tilts(data)
    check_controls(data, tests, controls)
    check_examples(examples)
    fits = data["fits"]

    def pct(k,name):
        return f'{100*fits[k]["events"][name]["fraction"]:.1f}'

    def timescale(k):
        a,b,c = [x/1000 for x in fits[k]["quantiles"]["t_kl_yr"]]
        return f"{b:.1f}^{{+{c-b:.1f}}}_{{-{b-a:.1f}}}"

    def row(label,cells):
        return label+" & "+" & ".join("$"+c+"$" for c in cells)+r" \\"

    rows = [row(r"$t_{\rm KL}$ (kyr)",[timescale(k) for k in KEYS])]
    for name,title in [("libration","Libration"),("circulation","Circulation"),
                       ("stopped","Early stop"),("low",r"Reached $e_{\rm b}<0.1$")]:
        rows.append(row(title+r" (\%)",[pct(k,name) for k in KEYS]))

    values = {"klN":f"{n:,}","klSubset":f'{tests["n"]:,}'}
    for k in "HL":
        for label,event in [("Lib","libration"), ("Low","low"), ("Stop","stopped")]:
            values["kl"+k+label] = pct(k,event)
        values["kl"+k+"Geo"] = f'{100*geometric[k]:.1f}'
        values["kl"+k+"Rot"] = f'{100*controls["fits"][k]["events"]["libration"]["fraction"]:.1f}'
        values["kl"+k+"RotStop"] = f'{100*controls["fits"][k]["events"]["stopped"]["fraction"]:.1f}'
        values["kl"+k+"Both"] = fits[k]["events"]["low_and_librating"]["n"]
        values["kl"+k+"LibCount"] = f'{fits[k]["events"]["libration"]["n"]:,}'
        values["kl"+k+"LowCount"] = fits[k]["events"]["low"]["n"]
        values["kl"+k+"Direct"] = f'{examples["fits"][k]["min_e_direct"]:.3f}'
        values["kl"+k+"Sec"] = f'{examples["fits"][k]["min_e_sec"]:.3f}'
        values["kl"+k+"Delta"] = f'{examples["fits"][k]["max_abs_de"]:.3f}'
        values["kl"+k+"Span"] = f'{fits[k]["quantiles"]["range_in_libration"][1]:.2f}'
        values["kl"+k+"Fine"] = tests["fits"][k]["fine"]["changed_libration"]
        for label,variant in [("Ten","long"),("One","reference")]:
            values["kl"+k+label] = tests["fits"][k][variant]["low"]["n"]
        for label,variant in [("Wide","q02"),("Strict","q05")]:
            values["kl"+k+label] = f'{100*tests["fits"][k][variant]["libration"]["fraction"]:.1f}'
        values["kl"+k+"Gap"] = round(fits[k]["quantiles"]["mean_peak_gap_yr"][1]/1000)
    values.update(klWLib=pct("W","libration"), klSLib=pct("S","libration"))
    values["klOct"] = f'{fits["H"]["quantiles"]["eps_oct"][1]:.3f}'
    values["klGR"] = f'{fits["H"]["quantiles"]["gr_rad"][1]:.3f}'
    values["klMC"] = f'{max(100*fits[k]["events"]["libration"]["chain_mcse"] for k in "HL"):.1f}'
    macros = [r"\newcommand{\%s}{{%s}}"%(name,value) for name,value in values.items()]
    for name,parts in (("kl_numbers",macros),("kl_rows",rows)):
        contents = "% Generated by analysis/kl_tables.py.\n"+"\n".join(parts)+"\n"
        dest = PAPER/(name+".tex")
        if write:
            dest.write_text(contents)
        elif dest.read_text()!=contents:
            raise ValueError(f"{name}.tex changed. Inspect the summaries before using --write.")
    print("Secular simulations and example tables verified.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true",help="rebuild both generated secular TeX fragments")
    render(p.parse_args().write)
