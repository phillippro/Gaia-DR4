"""Select independent infrared visits of SCR J1845 and snapshot the parent scans."""
import argparse
import json
import shutil
import sys
from collections import defaultdict
from pathlib import Path

from inventory import SOURCE, read, save, sha

A = "6439125097427143808"
B = "6439125097428575360"
PUBLISHED = [
    ("2005-05-01", 1176.0, 1.0, 170.22, 0.08),
    ("2005-05-28", 1170.0, 3.0, 170.20, 0.13),
    ("2006-05-02", 1064.0, 4.0, 177.20, 0.06),
    ("2010-10-20", 817.0, 3.0, 227.92, 0.46),
]


def options():
    by = defaultdict(list)
    for r in read("raw/es_098_science.csv"):
        if r["instrument"] not in ("NAOS+CONICA", "ERIS") or "IMAG" not in r["dp_tech"]:
            continue
        date = r["dp_id"].split(".")[1][:10]
        if date < "2006" or r["filter_path"] not in ("J", "H"):
            continue
        by[date, r["filter_path"]].append(r)
    choices = []
    for (date, band), data in sorted(by.items()):
        for i, r in enumerate(sorted(data, key=lambda r: r["dp_id"])):
            k = "scr_" + date.replace("-", "") + "_" + band + "_%02d" % i
            choices.append(dict(key=k, date=date, index=i, count=len(data), **r))
    return choices


def selected(r):
    day = r["date"]
    if r["instrument"] == "ERIS":
        return day == "2023-06-09" and r["filter_path"] == "J" and r["index"] in (0, 2)
    dates = {
        "J": "2006-05-02 2011-07-21 2011-08-11 2011-09-04 2012-05-10 2012-07-20 2012-08-12 2013-05-06 2015-09-30 2017-04-21",
        "H": "2006-05-02 2011-08-11 2011-09-04 2013-04-25 2017-04-21",
    }
    return day in dates[r["filter_path"]].split()


def checks():
    by = defaultdict(list)
    # Controls on the first two epochs, and an adjacent night in 2006.
    dates = {"2005-05-01": "H", "2005-05-29": "H", "2006-05-03": "J"}
    for r in sorted(read("raw/es_098_science.csv"), key=lambda a: a["dp_id"]):
        day = r["dp_id"].split(".")[1][:10]
        band = r["filter_path"]
        if r["instrument"] != "NAOS+CONICA" or "IMAG" not in r["dp_tech"] or dates.get(day) != band:
            continue
        key = "scold_" + day.replace("-", "") + "_" + band + "_%02d" % len(by[day])
        by[day].append(key)
        yield dict(key=key, date=day, **r)


def spec_options():
    for a in sorted(read("raw/es_098_science.csv"), key=lambda row: row["dp_id"]):
        if a["instrument"] == "CRIRES":
            key = "scspec_" + a["dp_id"].split(".")[1].replace("-", "").replace(":", "")
            yield dict(key=key, **a)


def recipes(mode):
    for r in spec_options() if mode == "spectra" else checks() if mode == "controls" else options():
        key = r["key"]
        if mode in ("spectra", "controls"):
            take = True
        elif mode == "selected":
            take = selected(r)
        elif mode == "pilot":
            take = key in (
                "scr_20060502_J_02",
                "scr_20110721_J_02",
                "scr_20170421_J_02",
                "scr_20230609_J_02",
            )
        elif mode == "j":
            take = (
                r["filter_path"] == "J"
                and "CUBE" not in r["dp_tech"]
                and (r["index"] in (0, 2, 5, 8, 11) or r["instrument"] == "ERIS")
                and r["date"] != "2006-05-03"
            )
        else:
            import re

            take = re.fullmatch(mode, key) is not None
        if take:
            rec = dict(
                key=key,
                service="eso",
                url="https://dataportal.eso.org/dataPortal/file/" + r["dp_id"],
                path="scratch/" + key + ".fits",
                targets=[A, B],
            )
            Path("queries", key + ".json").write_text(json.dumps(rec, indent=2) + "\n")


def parent():
    sys.path.insert(0, str(SOURCE.resolve()))
    import epochs

    base = SOURCE / "observed" / "epoch_scrpair.csv"
    visits, _, _ = epochs.read_file(base)
    assert set(visits.source_id) == {A, B}
    visits.to_csv("input/scr_visits.csv", index=False)
    save(
        "input/scr_relative.csv",
        [
            dict(
                date=d,
                sep_mas=s,
                sigma_sep=se,
                pa_deg=a,
                sigma_pa=sa,
                reference="https://arxiv.org/pdf/1204.0241#page=2",
            )
            for d, s, se, a, sa in PUBLISHED
        ],
    )
    old = SOURCE / "results" / "scr_models.csv"
    save("input/scr_prior_models.csv", [r for r in read(old) if r["name"] == "SCR J1845-6357 B"])
    shutil.copyfile(base, "input/scr_epochs.csv")
    Path("input/scr_provenance.json").write_text(
        json.dumps(
            {str(k): sha(k) for k in (base, old, SOURCE / "epochs.py", SOURCE / "scr1845.py")},
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--prepare")
    p.add_argument("--parent", action="store_true")
    args = p.parse_args()
    if args.prepare:
        recipes(args.prepare)
    if args.parent:
        parent()
