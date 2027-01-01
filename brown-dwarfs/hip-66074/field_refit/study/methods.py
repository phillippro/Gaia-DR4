"""Collect the earlier one-sided results alongside the direct fits and both bridge anchors."""
from core import REFERENCE, read, rows, save, sha


def summarize():
    path = REFERENCE / "field_scores.csv"
    assert sha(path) == "d8f5a89a9a21161b8c513123d738cb17e9eace65e93b594849430476f9f84857"

    def k(r):
        return r["law"], r["case"], r["metric"]

    vals = {(r["route"],) + k(r): r for r in rows("scores")}
    result = []
    for old in read(path):
        rec = dict(law=old["law"], case=old["case"], metric=old["metric"])
        for prefix, tag in (
            ("earlier", None),
            ("direct", "direct"),
            ("omit_anchor", "from_omitted"),
            ("all_anchor", "from_all"),
        ):
            z = old if tag is None else vals.get((tag,) + k(old))
            for col in ("value", "run_scale", "support", "change", "change_scale", "change_support"):
                rec[prefix + "_" + col] = z.get(col, z["support"]) if z is not None else ""
        if rec["case"] == "base" and rec["earlier_support"] == "1":
            for attr in ("value", "run_scale"):
                assert abs(float(rec["direct_" + attr]) - float(rec["earlier_" + attr])) < 2.0e-8
        result.append(rec)
    assert len(result) == 84
    save("methods", result)


if __name__ == "__main__":
    summarize()
