"""Regenerate the reduced inputs from the two original local studies. Read-only upstream."""
import csv
from collections import defaultdict
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SNOW, COP = (Path(x).resolve() for x in sys.argv[1:3])
D = COP / "data"
V = SNOW / "selection"
R = SNOW / "rv_feasibility"
OUT = HERE / "inputs"
OUT.mkdir(exist_ok=True)
fingerprints = {}


def take(path):
    key = "snowline/" + str(path.relative_to(SNOW)) if SNOW in path.parents else "coplanarity/" + str(path.relative_to(COP))
    b = path.read_bytes()
    fingerprints[key] = sha256(b).hexdigest()
    return b


def rows(path):
    return list(csv.DictReader(io.StringIO(take(path).decode()), delimiter="," if path.suffix == ".csv" else "\t"))


def unique(entries, field):
    ans = {r[field]: r for r in entries}
    assert len(ans) == len(entries) and "" not in ans
    return ans


def write(name, data):
    with (OUT / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


archive = json.loads(take(D / "archive_hashes.json"))
for key in ["tmp/zhang.html"] + ["tmp/raw/" + n + ".csv" for n in ("agis", "meta", "agisplus", "metaplus")]:
    assert sha256(take(COP / key)).hexdigest() == archive[key]["sha256"], key
sys.path.insert(0, str(COP / "code"))
import literature
# Only the pure parser is used, never the writer in literature.check.
star_values, rv_values, orbit_values, pair_values = literature.parsed()
for kind, raw, keys in [("stars", star_values, 1), ("orbits", orbit_values, 2), ("pairs", pair_values, 3)]:
    saved = rows(D / ("z26_" + kind + ".csv"))
    ref = {tuple(t[:keys]): t[keys:] for t in raw}
    assert len(ref) == len(raw) == len(saved)
    for item in saved:
        vals = list(item.values())
        k = tuple(vals[:keys])
        exp = ref.pop(k)
        assert all(abs(float(x)-float(y)) < 1e-9 for x,y in zip(vals[keys:],exp)) and len(vals) >= keys + len(exp)
    assert not ref
print("Verified the paper's host, orbit and pair data against the archived v1 HTML.")
alias = literature.unify
star = {alias(t["host"]): t for t in rows(D / "z26_stars.csv")}
paired = {alias(t["host"]) for t in rows(D / "z26_pairs.csv")}
ids = unique([r for r in rows(D / "targets_dr4.csv") if r["zhang"] == "1"], "source_id")
assert len(ids) == len(star) == 70 and set(t["host"] for t in ids.values()) == set(star)
assert max(float(r["match_mas"]) for r in ids.values()) < 3 and len(paired) == 46


def gaia(prefix):
    return unique([r for suffix in ("", "plus") for r in rows(COP / "tmp/raw" / (prefix + suffix + ".csv"))], "source_id")


meta, agis = gaia("meta"), gaia("agis")
sys.path.insert(0, str(V))
from volume import parent, parent_frame
# The original 339385-star census and a sensitivity exercise confined to the 70.
frame = parent()
take(V / "inputs/volume/catalogue.parquet")
take(V / "inputs/dwarf_G.csv")
assert frame.eligible.sum() == 339385 and len(frame) == 504113
raw = set(map(str, frame.source_id))
parent_ids = set(map(str, frame.loc[frame.eligible, "source_id"]))
test = []
for sid in ids:
    m = meta[sid]
    a = agis[sid] if not m["parallax"] else m
    test.append(dict(source_id=int(sid), parallax=float(a["parallax"]), parallax_error=float(a["parallax_error"]),
                     phot_g_mean_mag=float(m["phot_g_mean_mag"]), bp_rp=float(m["bp_rp"])))
import pandas as pd
test = parent_frame(pd.DataFrame(test))
test = {str(t.source_id): t for t in test.itertuples()}
assert test.keys() == ids.keys()
pairs = rows(V / "results/volume_nss_pairs.tsv")
oo = unique([r for r in pairs if r["selected"] == "True"], "source_id")
nss = unique([r for r in pairs if r["nss_selected"] == "True"], "source_id")
assert len(oo) == 448 and len(nss) == 837 and set(oo) | set(nss) <= parent_ids
cls = rows(R / "results/targets.tsv")
good = unique([r for r in cls if r["match"] == "pass"], "dr4_source_id")
pilot = {sid: r for sid,r in good.items() if int(r["kept_visits"]) >= 13}
assert (len(cls),len(good),len(pilot)) == (546,493,490)
cui = {r["source_id"] for r in rows(V / "results/cui_orbits.tsv")}
gilbert = {r["source_id"] for r in rows(V / "inputs/gilbert/classes.tsv")}
cases = {"HD"+r["hd"] for r in rows(SNOW / "outer_orbits/inventory/results/independent.tsv")}
assert len(cases) == 7
with ZipFile(io.BytesIO(take(SNOW / "Snowline_OpenOrbit_repro.zip"))) as pack:
    gold, original = [unique(list(csv.DictReader(io.TextIOWrapper(pack.open(f)))), "source_id")
                      for f in ("Gaia_GOLD_snowline_data.csv", "unflagged.csv")]
assert (len(gold), len(original)) == (1800, 461)
visits = defaultdict(set)
for v in rows(R / "inputs/transits.tsv"):
    visits[v["source_id"]].add(v["transit_id"])
hosts = []
for sid, t in sorted(ids.items(), key=lambda r:r[1]["host"]):
    h = t["host"]
    s, m, ag, q = star[h],meta[sid],agis[sid],test[sid]
    g, col = q.phot_g_mean_mag, q.bp_rp
    photo = 6 <= g < 15 and 0.3 <= col < 2.1
    par = q.parallax >= 5 and q.parallax_error > 0 and q.parallax >= 10*q.parallax_error
    gaia_missing = not m["parallax"]
    assert (sid in raw) == (photo and par and not gaia_missing)
    assert (sid in parent_ids) == (sid in raw and bool(q.eligible))
    if gaia_missing:
        assert ag["unreliable_astrometry"].lower()=="false" and ag["quality_flag"]=="0"
    if sid in pilot:
        assert int(pilot[sid]["in_parent"]) == int(sid in parent_ids)
        assert int(pilot[sid]["in_448"]) == int(sid in oo)
        assert int(pilot[sid]["in_837"]) == int(sid in nss)
        assert len(visits[sid]) == int(pilot[sid]["kept_visits"])
    extra = gaia_missing and photo and par and q.eligible
    reason = ("missing_plx" if gaia_missing else "brightness" if not 6<=g<15 else "colour" if not 0.3<=col<2.1 else
              "parallax" if not par else "mass_or_sequence" if not q.eligible else "in_parent")
    transit_ids = {r["transit_id"] for r in rows(D / "gaia" / (h + ".csv"))}
    hosts.append(dict(host=h, paper_name=s["host"], source_id=sid, match_mas=t["match_mas"], Mstar_A1=s["mstar_solar"],
                      d_pc=s["d_pc"], pair_A4=int(h in paired), G=m["phot_g_mean_mag"], BP_RP=m["bp_rp"],
                      plx_main_mas=m["parallax"], plx_all_mas=ag["parallax"], diagnostic_Mstar=round(q.host_msun,7),
                      colour_resid=round(q.colour_delta,7), census_status=reason, in_parent=int(sid in parent_ids),
                      extra_if_filled=int(extra), OO448_d=oo.get(sid,{}).get("days",""),
                      NSS837_d=nss.get(sid,{}).get("nss_period",""), OO461_d=original.get(sid,{}).get("o_P",""),
                      GOLD1800=int(sid in gold), Gilbert252=int(sid in gilbert), Cui=int(sid in cui),
                      wide_refit=int(h in cases), CLS490=pilot.get(sid,{}).get("name",""),
                      shared_local_transits=len(transit_ids & visits[sid]) if sid in pilot else ""))
write("hosts.tsv", hosts)
write("orbits.tsv", [dict(r,host=alias(r["host"])) for r in rows(D / "z26_orbits.csv")])
(OUT / "source_sha256.txt").write_text("".join(f"{v}  {k}\n" for k,v in sorted(fingerprints.items())))
print("All 70 Gaia matches tested. Parent screen reproduced. Inputs written.")
