"""Unseeded, frozen 197-source comparison. Write derived tables into a new directory."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from orbit_catalog import PARAM, PILOT, diff, match, require

HERE = Path(__file__).resolve().parent
DIFF = ("dP_pct", "de", "da_pct", "di_deg")


def read(path):
    with path.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", newline="", encoding="utf8") as f:
        w = csv.DictWriter(
            f, fieldnames=list(dict.fromkeys(k for r in rows for k in r))
        )
        w.writeheader()
        w.writerows(rows)


def metric(ref, group, fit, rows):
    sample = [x for x in rows if x[ref + "_period_d"] is not None]
    d = {"reference": ref, "sample": group, "fit": fit, "n": len(sample)}
    if not sample:
        return d
    d["joint_pass"] = sum(r.get(fit + "_" + ref + "_joint") is True for r in sample)
    for key in DIFF:
        vals = [x[fit + "_" + ref + "_" + key] for x in sample]
        vals = [v for v in vals if v is not None]
        a = np.abs(vals)
        d["n_" + key] = len(a)
        if not vals:
            continue
        d["bias_" + key] = float(np.median(vals))
        for name, q in (("med", 0.50), ("p68", 0.68), ("p90", 0.90)):
            d[name + "_abs_" + key] = float(np.quantile(a, q))
        if key == "dP_pct":
            for tol in [1, 5, 10]:
                d[f"within_{tol}pct"] = int((a <= tol).sum())
    return d


def build(snapshot, base, sens):
    lookup = {r["source_id"]: r for r in sens}
    rows = []
    for b in base:
        if b["sample"] != "nss_two_body_orbit":
            continue
        sid = b["source_id"]
        m = match(snapshot, sid)
        require(
            m["status"] == "covered" and m["nss"] and not m["ambiguous"],
            "Missing NSS primary in pilot " + sid,
        )
        f = lookup[sid]
        row = dict(
            source_id=sid,
            n=int(b["n"]),
            span_d=float(b["span_d"]),
            down=int(b["down"]),
            edge=b["edge"] == "True",
            delta_bic=float(b["delta_bic"]),
            nss_type=m["nss"]["type"],
            nss_significance=m["nss"]["significance"],
            nss_other="|".join(r["type"] for r in m["other"]),
            oo_found=bool(m["oo"]),
            oo_flag_bits=m["oo"]["flag_bits"] if m["oo"] else None,
        )
        models = dict(base={k: float(b[k]) for k in PARAM}, oo=m["oo"], nss=m["nss"])
        for fit in ("wide", "plain"):
            models[fit] = (
                {k: float(f[fit + "_" + k]) for k in PARAM}
                if f[fit + "_status"] == "ok"
                else None
            )
        for name, x in models.items():
            for k in PARAM:
                row[name + "_" + k] = x[k] if x else None
        for ref in ("nss", "oo"):
            cat = models[ref]
            for key in ("base", "wide", "plain") + (("oo",) if ref == "nss" else ()):
                changes = diff(models[key], cat)
                for k, label in zip(PARAM, DIFF):
                    row[key + "_" + ref + "_" + label] = changes[k] if changes else None
                row[key + "_" + ref + "_joint"] = (
                    all(abs(v) <= t for v, t in zip(changes.values(), (5, 0.10, 10, 5)))
                    if changes and None not in changes.values()
                    else None
                )
            row[ref + "_cycles"] = row["span_d"] / cat["period_d"] if cat else None
            for k, s in zip(PARAM, cat["sigma"] if cat else [None] * 4):
                row[ref + "_sigma_" + k] = s
            flags = []
            if not cat:
                flags.append("not_in_catalog")
            else:
                if abs(row["base_" + ref + "_dP_pct"]) > 5:
                    flags.append("period_gt5pct")
                if cat["period_d"] > 2000:
                    flags.append("outside_pmax")
                if row[ref + "_cycles"] < 2:
                    flags.append("short_arc")
                if row["edge"]:
                    flags.append("search_edge")
                if row["base_ecc"] > 0.9:
                    flags.append("high_e")
                if row["delta_bic"] < 10:
                    flags.append("weak_bic")
                if ref == "nss" and row["nss_type"] == "OrbitalPoorlyConstrained":
                    flags.append("weak_nss")
                if ref == "oo" and row["oo_flag_bits"]:
                    flags.append("flagged_oo")
            row[ref + "_checks"] = "|".join(flags)
        rows.append(row)
    require(
        len(set(x["source_id"] for x in rows)) == len(rows) == 197,
        "Expected 197 unique sources",
    )
    groups = []
    for ref in ("nss", "oo"):
        matches = [x for x in rows if x[ref + "_period_d"] is not None]
        sets = dict(
            all=matches,
            common=[x for x in matches if x["oo_found"]],
            two_cycles=[x for x in matches if x[ref + "_cycles"] >= 2],
            short_arc=[x for x in matches if x[ref + "_cycles"] < 2],
            above_2000=[x for x in matches if x[ref + "_period_d"] > 2000],
            within_search=[x for x in matches if 20 <= x[ref + "_period_d"] <= 2000],
            no_edge=[x for x in matches if not x["edge"]],
            oo_clean=[x for x in matches if x["oo_flag_bits"] == 0],
            downweighted=[x for x in matches if x["down"]],
            miss5=[x for x in matches if abs(x["base_" + ref + "_dP_pct"]) > 5],
        )
        for kind in ("Orbital", "AstroSpectroSB1", "OrbitalPoorlyConstrained"):
            sets[kind] = [x for x in matches if x["nss_type"] == kind]
        for label, subset in sets.items():
            for fit in (
                ["base", "wide", "plain", "oo"]
                if ref == "nss"
                else ["base", "wide", "plain"]
            ):
                if fit == "oo" and label != "common":
                    continue
                groups.append(metric(ref, label, fit, subset))
    return rows, groups


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--snapshot", type=Path, default=PILOT)
    p.add_argument("--baseline", type=Path, default=HERE / "validation_801032.csv")
    p.add_argument("--sensitivity", type=Path, default=HERE / "sensitivity_801032.csv")
    a = p.parse_args()
    rows, groups = build(
        json.loads(a.snapshot.read_text()), read(a.baseline), read(a.sensitivity)
    )
    a.out.mkdir(exist_ok=False, parents=True)
    write(a.out / "orbit_comparison_197.csv", rows)
    write(a.out / "orbit_metrics.csv", groups)
    for g in groups:
        if g["sample"] == "all":
            print(
                g["reference"],
                g["fit"],
                g["n"],
                g["within_5pct"],
                *(round(g["med_abs_" + k], 5) for k in DIFF),
            )


if __name__ == "__main__":
    main()
