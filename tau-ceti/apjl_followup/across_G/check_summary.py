"""Recompute the key counts and medians from the per-source tables, offline."""
from pathlib import Path
from statistics import median
import csv
import math

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def outcome(group, key, expected):
    values = [float(row[key]) for row in group]
    score = (sum(x > 0 for x in values), len(values))
    if score != expected:
        raise ValueError(f"Expected {expected}, got {score}")
    return median(values)


def check():
    seen = set((HERE / "inputs/previous_ids.txt").read_text().split())
    if len(seen) != 2230:
        raise ValueError("Prior exclusions differ")
    used = {}
    for cohort in ("bright", "faint", "orbit", "focus", "check"):
        selected = [r["source_id"] for r in read(f"inputs/{cohort}.tsv")]
        fits = read(f"results/{cohort}_fits.tsv")
        if (len(set(selected)) != len(selected) or seen.intersection(selected)
                or sorted(selected) != sorted(r["source_id"] for r in fits)):
            raise ValueError(f"Membership mismatch in {cohort}")
        seen.update(selected)
        used[cohort] = [r for r in fits if r["status"] == "ok"]
    visits = sum(int(r["visits"]) for rows in used.values() for r in rows)
    if len(seen) != 2230 + 1632 or sum(map(len, used.values())) != 1609 or visits != 130546:
        raise ValueError("Unexpected sample totals")
    print("1,632 new sources, 1,609 usable, 130,546 retained visits")

    field = used["bright"] + used["faint"]
    for low, high, score, expected in [(4, 5, (126, 191), 27.31),
                                        (5, 6, (76, 192), -10.5),
                                        (6, 7, (32, 96), -5.32),
                                        (9, 12, (42, 96), -1.05)]:
        sample = [row for row in field if low <= float(row["G"]) < high]
        b = outcome(sample, "offset", score)
        if round(b, 2) != expected:
            raise ValueError(f"Offset in {low}–{high} differs")
        print(f"G {low}–{high}, {score[0]}/{score[1]} positive offsets, median {b:+.2f} µas")
    repeated = outcome(used["check"], "offset", (45, 96))
    print(f"Independent 6–7 repeat, 51/96 negative, median {repeated:+.2f} µas")

    previous = read("results/earlier_orbits.tsv")
    supp = [r for r in previous if r["run"] == "supp" and 310 <= float(r["period"]) < 410]
    outcome([r for r in supp if float(r["G"]) < 3.81], "C", (28, 28))
    outcome([r for r in supp if 4 <= float(r["G"]) < 5], "C", (9, 18))
    broad = [r for r in read("results/new_orbits.tsv") if 310 <= float(r["period"]) < 410]
    outcome(broad, "C", (123, 240))
    print("Supplementary positive signs 28/28 and 9/18. New main sample 123/240.")

    target = [r for r in read("results/focus_orbits.tsv") if 350 <= float(r["period"]) < 380]
    outcome(target, "C", (87, 144))
    weak = [r for r in target if float(r["axis"]) < 5 * float(r["axis_error"])]
    other = [r for r in target if float(r["axis"]) >= 5 * float(r["axis_error"])]
    outcome(weak, "C", (40, 43))
    outcome(other, "C", (47, 101))
    field_median = median(float(r["offset"]) for r in field if 9 <= float(r["G"]) < 12)
    shift = median(abs(field_median * float(row["C"])**2 / float(row["equivalent"])) for row in weak)
    if not math.isclose(shift, 0.0068228359697813, abs_tol=1e-10):
        raise ValueError("Fixed-orbit amplitude sensitivity differs")
    print(f"Exploratory 350–380 d signs 40/43 and 47/101. Median |ΔA| {100*shift:.2f}%.")


if __name__ == "__main__":
    check()
