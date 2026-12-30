"""Build the numerical rows of Table 1. The final manuscript embeds the rows."""
from select_stars import OUT, LABELS, read
from pathlib import Path
import argparse


def band(name):
    if name == "<3":
        return "$<3$"
    if name == "18+":
        return r"$\geq18$"
    left, right = name.split("-")
    return f"{left}--{right}"


def fmt(r):
    if r is None:
        return r"\nodata"
    s = f"{float(r['C']):+.2f}"
    if s in ("-0.00", "+0.00"):
        s = "0.00"
    return "$" + s + "$"


def rows(root=OUT):
    f = {a["band"]: a for a in read(root / "fields_by_G.tsv")}
    cells = {(a["run"], a["band"], a["interval"]): a for a in read(root / "orbits_by_G.tsv")}
    pieces = []
    for key in LABELS:
        once = False
        if key == "6-9":
            pieces.append(r"\midrule")
        for run, title in [("supp", "Supp."), ("main", "Main")]:
            shorter, c, longer = [cells.get((run, key, j)) for j in ("short", "year", "long")]
            if c is None:
                assert shorter is None and longer is None
                continue
            ref = f[key]
            values = (
                [band(key), ref["n"], f"\u0024{float(ref['median']):+.1f}\u0024"]
                if not once
                else ["", "", ""]
            )
            values.extend(
                [
                    title,
                    shorter["n"] if shorter else "0",
                    fmt(shorter),
                    c["positive"] + "/" + c["n"],
                    fmt(c),
                    longer["n"] if longer else "0",
                    fmt(longer),
                ]
            )
            pieces.append(" & ".join(values) + r" \\")
            once = True
        assert once, key
    return "\n".join(pieces)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=OUT)
    args = p.parse_args()
    print(rows(args.root))
