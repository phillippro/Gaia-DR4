"""Cross-check the counts with the existing RV pilot code and upstream outputs."""
from pathlib import Path
import sys
import csv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(Path(sys.argv[1]).resolve() / "rv_feasibility"))
import design


def read(path):
    with (HERE/path).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


hosts = {r["host"]:dict(mass_c=r["Mstar_A1"]) for r in read("inputs/hosts.tsv")
         if .6<=float(r["Mstar_A1"])<=1.4}
assert len(hosts)==57
# Feed the Zhang point estimates to the existing band counter. The required
# "K" here is only an inclusion switch, never a new CLS classification.
signals = [dict(status="K",hostname=r["host"],per_med=r["P_days"],axis_med=r["a_au"],mass_med=r["m_jup"])
           for r in read("inputs/orbits.tsv")]
reference = {(r["centre"],r["half_width_dex"]):r for r in design.counts(hosts,signals)
             if r["lower"]==5 and r["upper"]==20}
for row in read("comparisons.tsv")[:4]:
    key = ("nominal" if row["axis"]=="x" else "fixed_period",float(row["half_width_dex"]))
    r = reference[key]
    for f,g in zip(("inner","centre","outer","hosts_in_three_bins"),("inside","central","outside","unique_hosts")):
        assert int(row[f])==r[g],(key,f,g,row[f],r[g])
    print(key, r["inside"], r["central"], r["outside"], r["unique_hosts"],"distinct hosts")
for name in ("HD145675","HD204313","HD169830","HD1605","HD67087"):
    [r] = [r for r in read("mass_cut_31.tsv") if r["host"]==name and r["band"]=="centre"]
    assert int(r["pole_A3"])==1
print("Existing RV pilot routines reproduce all four comparisons.")
