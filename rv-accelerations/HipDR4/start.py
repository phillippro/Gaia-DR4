"""Check archived counts offline with Python 3. Use --fit after compiling both kernels."""
import argparse
import csv
import hashlib
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(ok, label):
    if not ok:
        raise ValueError(label)


def rows(file):
    with (ROOT / "results" / file).open("r", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def check_inputs():
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)


def check_results():
    columns = "strict adopt_extra any_complete any_curved no_kepler unlisted retain_watch recommend".split()
    groups = {col: set() for col in columns}
    ids, hips, expected = set(), set(), {}
    totals = dict.fromkeys(("nh", "ng", "robust_n"), 0)
    for row in rows("Hipparcos_DR4_10307.csv"):
        sid, hip = row["source_id"], int(row["hip"])
        require(sid.isdigit() and row["Gaia_DR4_ID"] == "Gaia DR4 " + sid, sid)
        require(sid not in ids and hip not in hips, f"Duplicate {sid} or HIP {hip}")
        ids.add(sid)
        hips.add(hip)
        for k in columns:
            if row[k] == "True":
                groups[k].add(sid)
        for k in totals:
            totals[k] += int(row[k])
        if row["any_complete"] == "True":
            expected[sid] = (hip, float(row["use_P"]))
    require(len(ids) == 10307, "parent count")
    require(tuple(totals.values()) == (1187675, 824484, 382197), "observations")
    base, extra, combined, curved, absent, unlisted, watch, priority = groups.values()
    require((len(base), len(extra), len(base & extra)) == (294, 11, 2), "overlap")
    require(base | extra == combined and len(combined) == 303, "candidate union")
    require(curved <= combined and len(curved) == 251, "RV curvature")
    require(len(combined & absent) == 263 and len(combined & unlisted) == 249, "catalogue flags")
    require(priority <= watch and len(watch) == 11 and len(priority) == 5, "follow-up flags")
    for file, targets in [("union.csv", combined), ("strict.csv", base), ("priority_rv.csv", priority)]:
        table = list(rows(file))
        require(len(table) == len(targets) and {r["source_id"] for r in table} == targets, file)
        if file == "union.csv":
            for r in table:
                hip, period = expected[r["source_id"]]
                require(hip == int(r["hip"]) and 5 <= period <= 50 and
                        math.isclose(period, float(r["P"]), rel_tol=1e-8), r["source_id"])
    print("10,307 stars | 294 + 11 - 2 = 303 orbit candidates | 251 with RV curvature")
    print("263 absent from both orbit catalogues | 11 for follow-up | 5 priorities")


def fit_examples():
    os.chdir(ROOT)
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    import joint as j
    from types import SimpleNamespace
    j.load()
    al = j.read_al()
    require(len(al) == 10307 and al.keys() == j.refs.keys() == j.hip.keys() == j.rad.keys(),
            "The AL, IAD, reference and velocity samples must match.")
    targets = {int(r["hip"]): r for r in rows("Hipparcos_DR4_10307.csv")
               if r["hip"] in {"66586", "62350"}}
    for hip, dark in [(66586, False), (62350, True)]:
        r = targets[hip]
        sid = int(r["source_id"])
        initial = j.solve(sid, al[sid], limits=True)
        fit = j.solve(sid, al[sid], dense=True, limits=True, dark=dark,
                      initial=j.topars(SimpleNamespace(**initial)))
        prefix = "dark_" if dark else ""
        for key in ("P", "K", "Mdark"):
            require(math.isclose(fit[key], float(r[prefix + key]), rel_tol=0.005),
                    f"HIP {hip}, check {key} and competing periods")
        model = "linked K" if dark else "free K"
        print(f"HIP {hip} ({model})   P = {fit['P']:.4f} yr   K = {fit['K']:.5f} km/s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit", action="store_true", help="Refit two systems with the compiled kernels")
    args = parser.parse_args()
    check_inputs()
    check_results()
    if args.fit:
        fit_examples()
