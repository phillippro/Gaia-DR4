"""Offline regression checks for the archived pilot, Python 3.10+."""
import csv
import statistics
from pathlib import Path

root = Path(__file__).resolve().parent

def rows(path):
    with (root / path).open(newline="") as stream:
        return list(csv.DictReader(stream))

def check(actual, expected):
    if actual != expected:
        raise ValueError(f"Expected {expected}, found {actual}")
    print(actual)

check(len(rows("HD41004_Joint/CORALIE_A.csv")), 149)
check(len(rows("HD41004_Joint/emp_centroids.csv")), 42)
for name in ("emp_centroids.csv", "image_q_centroids.csv"):
    original = (root / "HD41004_Empirical_PSF" / name).read_bytes()
    for folder in ("HD41004_Joint", "HD41004_recovery"):
        if (root / folder / name).read_bytes() != original:
            raise ValueError(f"Centroids differ in {folder}/{name}")
posterior = rows("HD41004_Joint/posterior.csv")
for name, expected in [("mass_Mj", [2.63, 3.31, 4.59, 5.88]),
                       ("ifold_deg", [46.15, 66.66, 82.83, 87.77])]:
    q = statistics.quantiles([float(r[name]) for r in posterior], n=100, method="inclusive")
    print(name, "p16 p50 p84 p95")
    check([round(q[i-1], 2) for i in (16, 50, 84, 95)], expected)
direct = rows("HD41004_recovery/all_direct.csv")
check(len(direct), 392)
check(sum(float(r["mass"]) == 0 for r in direct), 32)
print("Median proxy gain (%)")
check(round(100 * statistics.median(float(r["g_proxy"]) for r in direct), 1), 97.6)
boundary = rows("HD41004_recovery/boundary.csv")
check(len(boundary), 200)
check(set(float(r["mass"]) for r in boundary), {5.88})
print("Upper bounds below injected mass, white then grouped")
for field, count in [("proxy_white95", 30), ("proxy_group95", 31)]:
    check(sum(float(r[field]) < float(r["mass"]) for r in boundary), count)
print("Archived checks passed.")
