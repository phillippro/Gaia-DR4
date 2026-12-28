"""Exact-ID overlap and point-estimate sensitivity checks. Standard library only."""
from pathlib import Path
from collections import Counter, defaultdict
from math import log10
import csv
import argparse
import io

ROOT = Path(__file__).resolve().parent
BINS = ("far_inner", "inner", "centre", "outer", "far_outer")


def read(name):
    with (ROOT / "inputs" / (name+".tsv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def band(x, w=0.075):
    return BINS[sum(x >= k*w for k in (-3,-1,1,3))]


def statistics(label, rows, metric="x", w=.075):
    counts = Counter(band(r[metric],w) for r in rows)
    return dict(selection=label, axis=metric, half_width_dex=w, hosts=len({r["host"] for r in rows}),
                orbits=len(rows), **{b:counts[b] for b in BINS},
                centre_hosts=len({r["host"] for r in rows if band(r[metric],w)=="centre"}),
                hosts_in_three_bins=len({r["host"] for r in rows if band(r[metric],w) in BINS[1:4]}))


def compare():
    hs, os = read("hosts"), read("orbits")
    host = {v["host"]:v for v in hs}
    assert len(host) == len(hs) == len({r["source_id"] for r in hs}) == 70
    assert len(os) == len({(o["host"],o["planet"]) for o in os}) == 159
    assert {o["host"] for o in os} == set(host)
    assert all(v["source_id"].isdecimal() and float(v["match_mas"]) < 3 for v in hs)
    assert sum(int(r["pair_A4"]) for r in hs) == 46
    assert sum(int(r["in_parent"]) for r in hs) == 25
    assert sum(not r["plx_main_mas"] for r in hs) == 20
    assert sum(int(r["extra_if_filled"]) for r in hs) == 17
    assert all(not r["plx_main_mas"] and r["plx_all_mas"] and not int(r["in_parent"])
               for r in hs if int(r["extra_if_filled"]))
    assert sum(bool(r["CLS490"]) for r in hs) == 20
    assert sum(int(r["shared_local_transits"] or 0) for r in hs) == 1431
    assert sum(bool(r["OO448_d"]) for r in hs) == 1 and host["HD145675"]["OO448_d"]
    assert sum(bool(r["NSS837_d"]) for r in hs) == 5
    assert sum(bool(r["OO461_d"]) for r in hs) == 1 and host["HD204313"]["OO461_d"]
    assert sum(int(r["wide_refit"]) for r in hs) == 7
    by_host = defaultdict(list)
    full = []
    for o in os:
        h = host[o["host"]]
        by_host[o["host"]].append(o)
        M,m,a,P = map(float,(h["Mstar_A1"],o["m_jup"],o["a_au"],o["P_days"]))
        if not (.6 <= M <= 1.4 and 5 <= m < 20):
            continue
        x = log10(a/(2.7*M))
        k = ((P/365.25)**2 * (M + m/1047.35))**(1/3)
        full.append(dict(host=h["host"], planet=o["planet"], source_id=h["source_id"], Mstar_A1=M,
                         m_Mj=m, m_minus=o["m_minus"], m_plus=o["m_plus"], a_au=a, a_minus=o["a_minus"],
                         a_plus=o["a_plus"], P_days=P, pole_A3=int(o["pole_reported"]), pair_A4=int(h["pair_A4"]),
                         x=x, band=band(x), fixed_P=(2/3)*log10(P/1400), kepler_x=log10(k/(2.7*M)),
                         census=h["census_status"], extra_if_filled=int(h["extra_if_filled"]),
                         CLS490=h["CLS490"], Cui=int(h["Cui"]), wide_refit=int(h["wide_refit"]),
                         OO448_d=h["OO448_d"], NSS837_d=h["NSS837_d"]))
    full.sort(key=lambda r:r["x"])
    counts = [statistics("mass_only",full,w=w) for w in (.05,.075,.10)]
    for key in ("fixed_P","kepler_x"):
        counts.append(statistics("mass_only",full,key))
    for key, cond in [
            ("pole_reported",lambda r:r["pole_A3"]),
            ("pair_A4_host",lambda r:r["pair_A4"]),
            ("outside_CLS490",lambda r:not r["CLS490"]),
            ("outside_CLS490_and_Cui",lambda r:not r["CLS490"] and not r["Cui"]),
            ("in_original_parent",lambda r:r["census"]=="in_parent"),
            ("in_if_missing_plx_filled",lambda r:r["census"]=="in_parent" or r["extra_if_filled"]),
            ("host_0.6_to_lt0.8",lambda r:r["Mstar_A1"]<.8),
            ("host_0.8_to_lt1.0",lambda r:.8<=r["Mstar_A1"]<1.),
            ("host_1.0_to_1.4",lambda r:1.<=r["Mstar_A1"]<=1.4),
            ("companion_5_to_lt10",lambda r:r["m_Mj"]<10),
            ("companion_10_to_lt20",lambda r:r["m_Mj"]>=10),
            ("axis_above_0.5",lambda r:r["a_au"]>.5),
            ("axis_5_to_lt20",lambda r:5<=r["a_au"]<20)]:
        counts.append(statistics(key,[r for r in full if cond(r)]))
    assert [counts[1][b] for b in BINS] == [4,2,5,5,15]
    assert counts[1]["orbits"] == 31 and counts[1]["hosts"] == 23
    assert counts[1]["centre_hosts"] == 5
    assert {r["host"] for r in full if r["band"]=="centre"} == {"HD145675","HD1605","HD67087","HD169830","HD204313"}
    periods = []
    for h in hs:
        for cat in ("OO448","NSS837","OO461"):
            if not h[cat+"_d"]:
                continue
            p = float(h[cat+"_d"])
            def frac(o):
                return abs(p/float(o["P_days"])-1)
            close = min(by_host[h["host"]],key=frac)
            periods.append(dict(host=h["host"],source_id=h["source_id"],sample=cat,period_days=p,
                                nearest_A3=close["planet"], nearest_A3_days=close["P_days"],
                                abs_frac_diff=frac(close), within_20pct=int(frac(close)<=.2)))
    assert len(periods)==7 and sum(r["within_20pct"] for r in periods if r["sample"]=="NSS837")==3
    return {"mass_cut_31.tsv":full, "comparisons.tsv":counts, "period_checks.tsv":periods,
            "missing_parallax.tsv":[h for h in hs if not h["plx_main_mas"]]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true",help="Recreate the four derived tables")
    write = p.parse_args().write
    for name, rows in compare().items():
        f = io.StringIO()
        tab = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        tab.writeheader()
        for row in rows:
            tab.writerow({k:(format(v,".12g") if isinstance(v,float) else v) for k,v in row.items()})
        path = ROOT / name
        if write:
            path.write_bytes(f.getvalue().encode())
        elif f.getvalue().encode()!=path.read_bytes():
            raise ValueError("Mismatch in "+name)
        print(name,len(rows),"rows")
    print("Verified host identities, catalogue counts and the published-value comparison. No occurrence fit.")


if __name__=="__main__":
    main()
