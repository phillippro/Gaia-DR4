"""Index FORS2 observations and select sharp sequences for a relative position check.

Chen et al. (2022) Table 2 is an observing log. Identify repeated exposures
from their mid-times rather than counting both halves of the mosaic as visits.
Only image quality metadata and the predicted *wide* separation set the list.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from indi_extra_input import BA, BB
from indi_model import relative
from indi_timing import coordinates, model
from inventory import read, save


def chen(n):
    return [
        a.split()
        for a in Path(f"raw/indi_chen{n}.tsv").read_text().splitlines()
        if a.strip() and a.split()[0].isdigit()
    ]


def verify_positions():
    reported = chen(3)
    pos = read("input/indi_relative.csv")
    assert len(pos) == len(reported) == 32
    for v, r in zip(reported, pos):
        np.testing.assert_allclose(
            np.array(v[1:], float) * [1, 1000, 1000, 1, 1],
            [float(r[k]) for k in ("year", "sep_mas", "err_sep_mas", "pa_deg", "err_pa_deg")],
            atol=1.0e-8,
        )


def candidates():
    verify_positions()
    book = {r[1]: r for r in chen(2)}
    nights = defaultdict(lambda: defaultdict(list))
    for r in read("raw/es_009_science.csv"):
        if (
            r["instrument"] == "FORS2"
            and r["dp_tech"] == "IMAGE"
            and r["object"].startswith("EPSINDIB_FORS_LONGTERM")
            and r["filter_path"] == "I_BESS"
        ):
            nights[r["dp_id"][6:16]][r["mjd_obs"]].append(r)
    assert len(book) == 84 and set(book) <= set(nights)
    m = model(read("results/indi_naco_log.csv"))
    fit = m.fit()
    pa = fit.p
    epochs = np.array([np.mean([float(k) for k in sorted(v)]) for v in nights.values()])
    baseline = relative(pa, coordinates(epochs)).T
    summary = []
    products = []
    for (day, obs), vec in zip(nights.items(), baseline):
        data = []
        for i, (t, pair) in enumerate(sorted(obs.items())):
            assert len(pair) == 2
            a, b = sorted(pair, key=lambda r: r["dp_id"])
            seeing = float(a["tel_ambi_fwhm_start"] or "-1")
            # The lower ID is expected to be on chip 1. Check the detector and
            # pointing explicitly on the downloaded product before any use.
            key = "fors_" + day.replace("-", "") + "_%02d" % i
            if a["dp_id"] == "FORS2.2016-07-21T09:31:44.906":
                key = "fors_20160721_906"
            data.append(
                dict(
                    key=key,
                    date=day,
                    mjd=t,
                    program=a["prog_id"],
                    target=a["object"],
                    product=a["dp_id"],
                    second_chip=b["dp_id"],
                    seeing=seeing if seeing > 0 else "",
                    seconds=a["exposure"],
                    listed=day in book,
                    sharp=0.0 < seeing <= 0.57,
                    selected=False,
                )
            )
        ok = [r for r in data if r["sharp"]]
        rho = np.linalg.norm(vec)
        if len(ok) >= 5 and day in book and rho > 680.0:
            # Cap each run at eight exposures distributed across the dithers.
            ix = np.round(np.linspace(0, len(ok) - 1, min(8, len(ok)))).astype(int)
            for i in ix:
                ok[i]["selected"] = True
        n = sum(r["selected"] for r in data)
        products.extend(data)
        s = book.get(day, [])
        summary.append(
            dict(
                date=day,
                program="|".join(sorted(set(r["program"] for r in data))),
                exposures=len(data),
                reported=int(s[2]) if s else "",
                reported_seconds=int(s[4]) if s else "",
                sharp=len(ok),
                wide_sep=rho,
                selected=n,
            )
        )
    return summary, products


def build(raw):
    log, rows = candidates()
    save("results/fors_inventory.csv", rows)
    save("results/fors_log.csv", log)
    print(
        "Catalogued visits / exposures / selected",
        len(log),
        len(rows),
        sum(r["selected"] for r in log),
    )
    for r in log:
        if r["selected"]:
            print(r["date"], int(r["wide_sep"]), r["selected"])
    if raw:
        for r in rows:
            if r["selected"]:
                key = r["key"]
                q = dict(
                    key=key,
                    service="eso",
                    url="https://dataportal.eso.org/dataPortal/file/" + r["product"],
                    path="scratch/" + key + ".fits",
                    targets=[BA, BB],
                )
                p = Path("queries/" + key + ".json")
                if p.exists():
                    assert json.loads(p.read_text()) == q
                else:
                    p.write_text(json.dumps(q, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--queries", action="store_true")
    build(parser.parse_args().queries)
