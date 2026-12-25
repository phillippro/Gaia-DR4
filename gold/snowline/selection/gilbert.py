"""Numerical tables 3, 4 and 8 in the source distribution of Gilbert et al. 2612.37650."""
import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd

from audit import INPUT, OUTPUT, GROUPS, band, groups, observed, require, write
from frames import DEFAULT_ARCHIVE, raw
from local_bands import reference
from native import MJ
from overlap import invert
from peaks import multiple_modes
from volume import VOLUME
from volume_catalogue import sample_frame, observed as nearby

BASE = INPUT / "gilbert"
SOURCE = "https://arxiv.org/src/2612.37650v1"
MEMBERS = {
    "mass": (
        "ecc_m2_mrt.txt",
        "bbfbd8230ccbf8b2eb53d380750e5278d8f669e547360f3df49fdf1b4155f6fb",
        50,
    ),
    "ratio": (
        "ecc_q_mrt.txt",
        "ddda98cb05e3d7731a736214469e6295054ca30a802ff269d6f3895434b8ad40",
        53,
    ),
    "classes": (
        "planets_mrt.txt",
        "7aaed2b71e96ff86459b8a4590bb5a70dadd0b75e2bd898ae419a32d8160a818",
        252,
    ),
}


def prepare(archive, folder):
    folder.mkdir(exist_ok=True, parents=True)
    rows = []
    with tarfile.open(archive, "r:*") as t:
        for key, (name, h, n) in MEMBERS.items():
            require(t.getnames().count(name) == 1, "Missing Gilbert table")
            f = t.getmember(name)
            require(f.isfile() and f.size < 1 << 20, "Unexpected table type or size")
            body = t.extractfile(f).read()
            require(sha256(body).hexdigest() == h, "Changed source table " + name)
            if key == "classes":
                a = pd.read_csv(
                    BytesIO(body),
                    sep=r"\s+",
                    skiprows=20,
                    usecols=[0, 1, 2, 3, 4, 5, 6, 7],
                    names=(
                        "source_id paper_type paper_median_mj plus_mj minus_mj "
                        "paper_mode_e plus_e minus_e"
                    ).split(),
                    dtype={"source_id": "int64"},
                    float_precision="round_trip",
                )
            else:
                v = np.loadtxt(BytesIO(body), skiprows=28)
                require(v.shape == (n, 16), "Unexpected number of table cells")
                a = pd.DataFrame(
                    v[:, [0, 1, 2, 7, 8, 9]],
                    columns=["low", "high", "mean", "mean_lo75", "mean_hi75", "mode"],
                )
            require(len(a) == n, "Changed Gilbert study size")
            write(a, key, folder)
            rows.append(
                dict(
                    key=key,
                    source=SOURCE,
                    member=name,
                    sha256=h,
                    n=n,
                    reduced_sha256=sha256((folder / (key + ".tsv")).read_bytes()).hexdigest(),
                )
            )
    write(rows, "members", folder)


def tables(folder=BASE):
    m = pd.read_csv(folder / "members.tsv", sep="\t")
    require(set(m.key) == set(MEMBERS) and len(m) == 3, "Missing numerical source")
    data = {}
    for r in m.itertuples():
        path = folder / (r.key + ".tsv")
        require(
            r.source == SOURCE
            and MEMBERS[r.key] == (r.member, r.sha256, r.n)
            and sha256(path.read_bytes()).hexdigest() == r.reduced_sha256,
            "Changed derived input",
        )
        d = pd.read_csv(path, sep="\t", float_precision="round_trip")
        require(len(d) == r.n, "Missing curve data")
        if r.key != "classes":
            np.testing.assert_array_equal(d.low.to_numpy()[1:], d.high.to_numpy()[:-1])
            require(
                np.all((d.high > d.low) & (d["mean"] >= d.mean_lo75) & (d["mean"] <= d.mean_hi75))
                and d.mean_lo75.gt(0).all()
                and d.mean_hi75.lt(0.9).all(),
                "Invalid published mean",
            )
        else:
            test = pd.read_csv(
                INPUT.parents[1] / "eccentricity" / "inputs" / "table8_examples.tsv", sep="\t"
            )
            pd.testing.assert_frame_equal(d[test.columns].iloc[:10], test, check_exact=True)
            require(
                d.source_id.dtype == np.dtype("int64")
                and d.source_id.is_unique
                and d.paper_type.value_counts().to_dict() == {"G": 126, "S": 126},
                "Changed classes",
            )
        data[r.key] = d
    return data


def matched(a):
    candidates, g = raw(DEFAULT_ARCHIVE)
    census, ids, release = sample_frame()
    d = a.set_index("source_id")
    require(d.index.isin(g.index).all(), "A Table 8 identifier is absent from the working list")
    d = d.join(
        g[["period_days", "m1_msun", "m2_dark_mjup", "distance_pc"]].rename(
            columns={"period_days": "days", "m1_msun": "host_msun", "m2_dark_mjup": "working_mj"}
        )
    )
    d["mass_mj"] = d.paper_median_mj
    d["nominal_days"] = reference(d)
    d["group"] = np.where(d.host_msun.between(0.6, 1.4), groups(d.host_msun), "out")
    d["in_mass"] = d.host_msun.between(0.6, 1.4) & d.mass_mj.ge(5.0) & d.mass_mj.lt(20.0)
    d["fit_band"] = band(d.days, d.host_msun, d.mass_mj)
    d["in_extract"] = d.index.isin(candidates.index)
    d["released"] = d.index.isin(ids)
    require(
        d.index.isin(release.index).tolist() == d.released.tolist(),
        "Missing full matched solutions",
    )
    d["project"] = d.index.isin(observed().source_id)
    d["nearby"] = d.index.isin(nearby(census).source_id)
    d["parent"] = d.index.isin(census.index[census.eligible])
    pub = pd.read_parquet(VOLUME / "published.parquet", columns=["source_id"])
    d["published"] = d.index.isin(pub.source_id)
    r = release.reindex(d.index)
    d["oo_days"] = r.period_days
    d["oo_e"] = r.eccentricity
    d["oo_mask"] = r.flag_bits.fillna(-1).astype(int)
    d["zero"] = d.released & d.oo_mask.eq(0)
    d["agree"] = d.released & abs(d.oo_days / d.days - 1.0).le(0.05)
    d["oo_at_working_host"] = np.nan
    d.loc[d.released, "oo_at_working_host"] = invert(
        r.loc[d.released, "mass_function_msun"].to_numpy(),
        d.loc[d.released, "host_msun"].to_numpy(),
    )
    d["oo_mass_in_paper_interval"] = d.released & d.oo_at_working_host.between(
        d.mass_mj - d.minus_mj, d.mass_mj + d.plus_mj
    )
    d["oo_e_in_paper_interval"] = d.released & d.oo_e.between(
        d.paper_mode_e - d.minus_e, d.paper_mode_e + d.plus_e
    )
    require(
        d.released.sum() == 169
        and d.in_mass.sum() == 162
        and d.group[d.in_mass].eq("high").sum() == 5,
        "Unexpected coverage of the published sample",
    )
    return d


def shuffle(d, seed, n=10000):
    """Permute periods within label and distance group, holding both masses fixed."""
    x = d.reset_index(drop=True)
    idx = x.groupby(["paper_type", x.distance_pc.le(100.0)]).indices
    days = x.days.to_numpy()
    p = x.nominal_days.to_numpy()
    lo, hi = p * 10.0 ** (-1.5 * 0.075), p * 10.0 ** (1.5 * 0.075)
    c = ((days >= lo) & (days < hi)).sum()
    mu = 0.0
    t = np.zeros(n, int)
    rng = np.random.default_rng(seed)
    for unit in idx.values():
        valid = (days[unit][None, :] >= lo[unit, None]) & (days[unit][None, :] < hi[unit, None])
        mu += valid.mean(1).sum()
        jp = np.broadcast_to(np.arange(len(unit)), (n, len(unit)))
        t += valid[jp, rng.permuted(jp, axis=1)].sum(1)
    require(abs(t.mean() - mu) < 6.0 * t.std() / np.sqrt(n) + 1.0e-10, "Incorrect shuffle mean")
    return dict(
        central=c,
        expected=mu,
        lower=np.quantile(t, 0.025),
        upper=np.quantile(t, 0.975),
        shuffle_n=n,
        tail=(1 + np.count_nonzero(t >= c)) / (n + 1),
    )


def measure(d, label, which, seed, rep=4096):
    if which != "gold":
        d = d[d.released if which.startswith("match_") else d.zero].copy()
        if which.endswith("_oo"):
            d["days"] = d.oo_days
    row = dict(paper_type=label, periods=which, n=len(d), **shuffle(d, seed))
    rng = np.random.default_rng([seed, 42])
    sim = {}
    for group in GROUPS:
        x = d[d.group.eq(group)]
        row["n_" + group] = len(x)
        row["central_" + group] = int((band(x.days, x.host_msun, x.mass_mj) == "centre").sum())
        if len(x) >= 8:
            period = x.days.to_numpy()
            row[group] = multiple_modes(period[None, :])[0]
            row["reference_" + group] = multiple_modes(x.nominal_days.to_numpy()[None, :])[0]
            sim[group] = multiple_modes(rng.choice(period, (rep, len(period))))
    if "mid" in sim and "low" in sim:
        row["mid_over_low"] = row["mid"] / row["low"]
        row["nominal_mid_low"] = row["reference_mid"] / row["reference_low"]
        row["ratio_lo"], row["ratio_hi"] = np.quantile(sim["mid"] / sim["low"], [0.025, 0.975])
    return row


def run(dest, folder=BASE):
    d = matched(tables(folder)["classes"])
    write(d.reset_index(), "gilbert_systems", dest)
    summary = []
    measured = []
    for i, label in enumerate(("G", "S", "all")):
        full = d if label == "all" else d[d.paper_type.eq(label)]
        use = full[full.in_mass]
        for name, a in [("all", full), ("5_20", use)]:
            b = a[a.zero]
            row = dict(
                paper_type=label,
                sample=name,
                n=len(a),
                host_median=a.host_msun.median(),
                paper_mass_median=a.mass_mj.median(),
                days_median=a.days.median(),
                zero_median_e_difference=(b.oo_e - b.paper_mode_e).median(),
                zero_median_mass_ratio=(b.oo_at_working_host / b.mass_mj).median(),
            )
            for k in (
                "in_extract",
                "released",
                "zero",
                "agree",
                "parent",
                "project",
                "nearby",
                "published",
                "oo_mass_in_paper_interval",
                "oo_e_in_paper_interval",
            ):
                row[k] = a[k].sum()
            summary.append(row)
        for j, key in enumerate(("gold", "match_gold", "match_oo", "zero_gold", "zero_oo")):
            measured.append(measure(use, label, key, 2026122500 + 10 * i + j))
    write(summary, "gilbert_matches", dest)
    write(measured, "gilbert_periods", dest)
    print(
        pd.DataFrame(summary)[
            ["paper_type", "sample", "n", "released", "zero", "agree", "project", "nearby"]
        ].to_string(index=False),
        flush=True,
    )
    print(
        pd.DataFrame(measured)
        .query("periods=='gold'")[
            [
                "paper_type",
                "n",
                "central",
                "expected",
                "lower",
                "upper",
                "tail",
                "n_low",
                "n_mid",
                "n_high",
                "mid_over_low",
                "ratio_lo",
                "ratio_hi",
            ]
        ]
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--folder", type=Path, default=BASE)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    if args.archive:
        prepare(args.archive, args.folder)
    run(args.out, args.folder)
