"""Build a standalone survey explorer. Preserve identifiers as decimal strings."""
import csv
import html
import json
import sys
from pathlib import Path

from summarize import collect

GROUND = Path("validation/ground")
COLUMNS = """source_id P1 P2 bestP e3 amp old_bic bic free_bic joint_bic joint_rv_gain n nrv
family_proxy deep_n deep_exceed extra_bic pred_ratio folds_better folds_ok survived outer_cycles
dyn_status near_harmonic annual boundary e_limit period_limit flag new_screen old_flag strict_sample
fit_ok rv_status rec1 rec2 rec4 free_pass family_pass dyn_pass joint_pass pred_pass extra_pass rescued""".split()


def table(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def annotations():
    base = {}
    for row in table(GROUND / "results/inventory.csv"):
        base[row["source_id"]] = dict(
            name=html.escape(row["name"]), hip=row["hip"],
            ground=int(row["ground_dates"]), rv_dates=int(row["dates_with_numeric_rv"]))
    shortlist = json.loads((GROUND / "deep/raw/inits.json").read_text())
    folds = table(GROUND / "deep/results/blind.csv")
    for key, target in shortlist.items():
        subset = [r for r in folds if r["target"] == key]
        assert len(subset) == 5
        good = [r for r in subset if r["k2_ok"] == r["k3_ok"] == "True"]
        near = [r for r in good if r["within_5pct"] == "True"]
        base[target["sid"]]["prediction"] = dict(
            valid=len(good), near=len(near), better=sum(float(r["ratio"]) < 1 for r in near),
            ratio=sum(float(r["Q3"]) for r in good) / sum(float(r["Q2"]) for r in good))
    assert len(base) == 48 and len(shortlist) == 6
    return base


def explorer(z, fn):
    rows = json.loads(z.reset_index()[COLUMNS].to_json(orient="records", double_precision=8))
    notes = annotations()
    for row in rows:
        if row["source_id"] in notes:
            row["archive"] = notes[row["source_id"]]
    data = json.dumps(rows, ensure_ascii=False, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    Path(fn).write_text(Path("src/explorer.html").read_text().replace("DATA_HERE", data))


if __name__ == "__main__":
    explorer(collect(tuple(map(int, sys.argv[1:])) or (0, 1))[0], "output/explorer.html")
