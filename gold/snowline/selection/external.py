"""Independent DR4 fields with archived OpenOrbit fit periods and true orbits."""
import argparse
from pathlib import Path
from hashlib import sha1

import numpy as np
import pandas as pd

from audit import INPUT, OUTPUT, groups, GROUPS, BANDS, band, write, require, accum
from prepare import draws, P_EDGES, M_EDGES


def prepare(root):
    refs = pd.read_csv(INPUT / "validation_blobs.tsv", sep="\t")
    require(
        len(refs) == refs.path.nunique() == 7, "Expected 5 evaluation files and two host tables"
    )
    for x in refs.itertuples(index=False):
        buf = (root / x.path).read_bytes()
        require(
            sha1(b"blob " + str(len(buf)).encode() + b"\0" + buf).hexdigest() == x.git_blob_sha1,
            "Wrong file " + x.path,
        )
    src = root / "gjcc-multipeak"
    obs = pd.read_csv(src / "multi/observed.csv.gz", dtype={"region": str}, index_col="source_id")
    allstars = pd.read_csv(src / "multi/external/layout.csv.gz", dtype={"region": str})
    require(
        len(allstars) == allstars.source_id.nunique() == 3478 and obs.index.is_unique,
        "Bad parent sample",
    )
    test = allstars[
        allstars.m1_msun.between(0.6, 1.4) & allstars.distance_pc.between(0, 500)
    ].copy()
    test = test.sort_values("source_id").set_index("source_id")
    require(len(test) == 564 and test.index.isin(obs.index).all(), "Missing star")
    require(
        np.allclose(obs.loc[test.index, "G"], test.G)
        and (obs.loc[test.index, "region"] == test.region).all(),
        "Bad alignment",
    )
    test["admitted"] = obs.oo
    test["status"] = obs.status
    test["n"] = obs.n
    test["admitted_days"] = obs.oo_period.where(obs.oo.eq(1))
    require(
        obs.loc[test.index, "oo_error"].isna().all() and test.admitted.sum() == 49,
        "Missing decision",
    )
    test.drop(columns=["cells"]).to_csv(
        INPUT / "validation_hosts.csv.gz", compression={"method": "gzip", "mtime": 0}
    )
    # Validate ordering, input stratification, source IDs and both original
    # orbit vectors for *every* host, including those outside the mass cut.
    kept = []
    count = 0
    for region, hosts in allstars.groupby("region"):
        data = pd.read_parquet(src / "evaluation" / (region + ".parquet")).sort_values(
            ["source_id", "trial"]
        )
        require(
            len(data) == 4 * hosts.n_geom.sum() and data.region.astype(str).eq(region).all(),
            "Bad field",
        )
        columns = {
            k: data[k].to_numpy()
            for k in [
                "source_id",
                "trial",
                "pair",
                "positive",
                "noise",
                "P",
                "e",
                "p_bin",
                "m_bin",
                "oo",
                "oo_period",
            ]
        }
        start = 0
        for h in hosts.sort_values("source_id").itertuples(index=False):
            n = h.n_geom
            p_bin, m_bin, period, mass, ecc = draws(h)
            ids = np.arange(n)
            sl = slice(start, start + 4 * n)
            start += 4 * n
            for k, v in [
                ("source_id", h.source_id),
                ("trial", np.arange(4 * n)),
                ("pair", np.tile(np.arange(2 * n), 2)),
                ("positive", np.repeat([False, True], 2 * n)),
                ("noise", np.repeat(["synthetic", "empirical"] * 2, n)),
                ("p_bin", np.tile(p_bin, 4)),
                ("m_bin", np.tile(m_bin, 4)),
            ]:
                require(np.all(columns[k][sl] == v), "Failed " + k + " for " + str(h.source_id))
            for col, v in [("P", period), ("e", ecc)]:
                x = columns[col][sl]
                require(
                    np.isnan(x[: 2 * n]).all()
                    and np.allclose(x[2 * n :], np.tile(v, 2), atol=1.0e-10, rtol=1.0e-9),
                    "Orbit sequence changed",
                )
            if h.source_id not in test.index:
                continue
            area = np.diff(np.log(P_EDGES))[p_bin] * np.diff(np.log(M_EDGES))[m_bin] / n
            det = columns["oo"][sl].reshape(4, n)
            fitted = columns["oo_period"][sl].reshape(4, n)
            # The original 5-20 M_J test and the broader dark-companion range.
            for j in ids[(mass >= 2) & (mass < 50)]:
                kept.append(
                    [h.source_id, j, period[j], mass[j], ecc[j], area[j], *det[:, j], *fitted[:, j]]
                )
        require(start == len(data), "Extra trial rows")
        count += len(data)
    require(count == 200000, "Incomplete evaluation")
    x = pd.DataFrame(
        kept,
        columns=(
            "source_id trial true_days true_mj true_e area "
            "ctrl_syn ctrl_emp syn emp ctrl_days_syn ctrl_days_emp days_syn days_emp"
        ).split(),
    )
    x.to_csv(
        INPUT / "validation_draws.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}
    )
    print("Validated", count, "native rows, saved", len(x), "dark geometries")


def summarize(dest):
    h = pd.read_csv(INPUT / "validation_hosts.csv.gz", dtype={"region": str})
    old = pd.read_csv(INPUT / "field.csv.gz", dtype={"region": str})
    require(
        not h.source_id.isin(old.source_id).any() and not h.region.isin(old.region).any(),
        "Field overlap",
    )
    h["group"] = groups(h.m1_msun)
    census = []
    for g in ["all", *GROUPS]:
        q = h if g == "all" else h[h.group.eq(g)]
        census.append(
            dict(
                group=g,
                hosts=len(q),
                regions=q.region.nunique(),
                admitted=int(q.admitted.sum()),
                missed=int(q.admitted.eq(0).sum()),
                below_triage=int(q.status.eq("below_triage").sum()),
            )
        )
    write(census, "validation_census", dest)
    q = pd.read_csv(INPUT / "validation_draws.csv.gz", float_precision="round_trip").merge(
        h, on="source_id", validate="many_to_one"
    )
    q["band"] = band(q.true_days, q.m1_msun, q.true_mj)
    rows = []
    for tag, noise in [("syn", "synthetic"), ("emp", "empirical")]:
        q["det"] = q[tag].eq(1)
        q["ctrl"] = q["ctrl_" + tag].eq(1)
        q["days"] = q["days_" + tag]
        q["p5"] = q.det & (q.days / q.true_days - 1).abs().le(0.05)
        q["alias"] = q.det & ~q.p5
        require(q.loc[q.det, "days"].gt(0).all(), "Missing fitted period")
        # True m2 is used only to label a period-induced band transition.
        # No measured companion mass or native warning mask is present here.
        q["fit_proxy"] = band(q.days, q.m1_msun, q.true_mj)
        for label, d in [("5-20", q[q.true_mj.ge(5) & q.true_mj.lt(20)]), ("2-50", q)]:
            for g in ["all", *GROUPS]:
                a = d if g == "all" else d[d.group.eq(g)]
                for b in ["all", *BANDS]:
                    z = a if b == "all" else a[a.band.eq(b)]
                    if not len(z):
                        continue
                    v = z[z.det]
                    rows.append(
                        dict(
                            noise=noise,
                            mass=label,
                            group=g,
                            band=b,
                            trials=len(z),
                            hosts=z.source_id.nunique(),
                            regions=z.region.nunique(),
                            detected=len(v),
                            control=int(z.ctrl.sum()),
                            p5=int(z.p5.sum()),
                            mislocated=int(z.alias.sum()),
                            band_changed=int(v.fit_proxy.ne(v.band).sum()),
                            recovered_centre=int(v.fit_proxy.eq("centre").sum()),
                            weighted_det=accum(z.det, z.area),
                            weighted_p5=accum(z.p5, z.area),
                        )
                    )
    write(rows, "validation_periods", dest)
    print("Disjoint fields", len(h), "hosts,", int(h.admitted.sum()), "catalogue orbits")
    print(
        pd.DataFrame(rows)
        .query('group=="all" and band=="all" and mass=="5-20"')
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rebuild", type=Path, help="Optional path to Gaia-DR4 source snapshot")
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    if args.rebuild:
        prepare(args.rebuild)
    summarize(args.out)
