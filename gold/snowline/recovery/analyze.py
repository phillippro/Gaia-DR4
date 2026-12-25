"""Compare central-band membership in the catalogue and recovery in the GJCC pilot."""
import argparse
import gzip
import io
import zipfile
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from prepare import HERE, M_EDGES, P_EDGES, require, verify

ARCHIVE = "85d65ab1a0b03ac172e4ad7b71ecd73360b2fb0f3f7a2cc7a4ca80432cc9c5e3"
PILOT = "5979f28a266169649fe77043ba0181635c2aa17fe30d8f37dfd48f2819535492"
EDGES = np.array([-.225, -.075, .075, .225])
BANDS = np.array(["below", "inner", "centre", "outer", "above"])
CLASSES = ["both", "linear_only", "period_only", "neither"]
HOSTS = ["low", "mid", "high"]
NOISE = ["empirical", "synthetic"]


def band(x):
    return BANDS[np.searchsorted(EDGES, x, side="right")]


def classify(data):
    """Same units and half-open bands as the project. Fixed period cancels total mass."""
    d = data.copy()
    total = d.host_msun + d.mass_mj / 1047.35
    period_scale = (d.days / 365.25) ** (2 / 3)
    d["a_au"] = period_scale * total ** (1 / 3)
    d["linear"] = band(np.log10(d.a_au / (2.7 * d.host_msun)))
    d["period"] = band(np.log10(period_scale / 2.7))
    d["radius"] = band(np.log10(d.a_au / 2.7))
    lin = d.linear.eq("centre")
    fix = d.period.eq("centre")
    d["membership"] = np.select([lin & fix, lin, fix], CLASSES[:3], default=CLASSES[3])
    d["host_bin"] = np.select([d.host_msun < .8, d.host_msun < 1.], HOSTS[:2], HOSTS[2])
    return d


def catalogue(archive):
    verify(archive, ARCHIVE)
    with zipfile.ZipFile(archive) as z:
        cat = pd.read_parquet(io.BytesIO(z.read("OpenOrbit_DR4_NSS/candidates.parquet")))
        gold = pd.read_csv(z.open("Gaia_GOLD_snowline_data.csv"), dtype={"source_id": "int64"})
        ref = pd.read_csv(z.open("unflagged.csv"), dtype={"source_id": "int64"})
    require(cat.index.is_unique and cat.index.dtype == "int64" and gold.source_id.is_unique,
            "Expected unique integer source IDs")
    take = (cat.d <= 500) & cat.M1.between(.6, 1.4) & cat.clean & cat.o_ok & (cat.om >= 5) & (cat.om < 20)
    s = cat.loc[take].copy()
    s["in_gold"] = s.index.isin(gold.source_id)
    s["nss_selected"] = s.n_ok & (s.nm >= 5) & (s.nm < 20)
    s["flags"] = s.o_flag_bits.astype(int)
    s = s.rename(columns={"M1": "host_msun", "om": "mass_mj", "o_P": "days",
                          "d": "distance_pc", "o_e": "eccentricity"})
    s = classify(s.reset_index())
    zero = s[s["flags"].eq(0)]
    require(len(s) == 1125 and len(zero) == 461 and
            set(zero.source_id) == set(ref.source_id), "Unflagged sample mismatch")
    require([zero[k].eq("centre").sum() for k in ("linear", "period", "radius")] == [256, 258, 222],
            "Original model counts changed")
    cols = ["source_id", "host_msun", "distance_pc", "mass_mj", "days", "eccentricity",
            "a_au", "host_bin", "flags", "in_gold", "hasn", "nss_selected", "sagree",
            "n_P", "nm", "n_e", "linear", "period", "radius", "membership"]
    return s[cols]


def membership_table(s):
    zero = s["flags"].eq(0)
    rows = []
    for name, keep in [("screened", np.ones(len(s), dtype=bool)), ("warned", ~zero),
                       ("bit4_set", (s["flags"] & 4) != 0), ("zero", zero),
                       ("zero_outside_gold", zero & ~s.in_gold),
                       ("zero_nss", zero & s.nss_selected),
                       ("zero_nss_agree", zero & s.nss_selected & s.sagree)]:
        x = s.loc[keep]
        for group in ["all", *HOSTS]:
            part = x if group == "all" else x[x.host_bin == group]
            counts = part.membership.value_counts().reindex(CLASSES, fill_value=0)
            rows.append(dict(sample=name, host_bin=group, hosts=len(part), **counts.to_dict(),
                             linear_centre=part.linear.eq("centre").sum(),
                             period_centre=part.period.eq("centre").sum(),
                             radius_centre=part.radius.eq("centre").sum()))
    return pd.DataFrame(rows)


def pilot(path):
    raw = gzip.decompress(path.read_bytes())
    types = {"source_id": "int64", "region": str}
    d = pd.read_csv(io.BytesIO(raw), dtype=types)
    if sha256(raw).hexdigest() != PILOT:
        # Allow last-place floating point and line-ending changes in an independent replay.
        ref = gzip.decompress((HERE / "pilot.csv.gz").read_bytes())
        require(sha256(ref).hexdigest() == PILOT, "Packaged pilot checksum mismatch")
        expected = pd.read_csv(io.BytesIO(ref), dtype=types)
        for key in expected:
            if expected[key].dtype.kind == "f":
                np.testing.assert_allclose(d[key], expected[key], atol=1e-13, rtol=1e-13)
            else:
                pd.testing.assert_series_equal(d[key], expected[key])
    require(len(d) == 11974 and d.source_id.nunique() == 735 and d.region.nunique() == 12
            and not d.duplicated(["source_id", "j"]).any(), "Invalid geometry keys")
    for noise in NOISE:
        det = d[noise + "_det"].eq(1)
        hit = d[noise + "_hit"]
        d[noise + "_p5"] = det & hit.ge(1)
        d[noise + "_p1"] = det & hit.eq(2)
    return classify(d)


def cuts(d):
    yield "all", d
    for label in HOSTS:
        yield label, d[d.host_bin == label]
    yield "within_200pc", d[d.distance_pc <= 200]
    yield "beyond_200pc", d[d.distance_pc > 200]
    yield "full_linear_window", d[d.host_msun <= 1.1]
    yield "5_to_10", d[d.mass_mj < 10]
    yield "10_to_20", d[d.mass_mj >= 10]
    yield "e_below_0.3", d[d.e < .3]
    yield "e_0.3_to_0.6", d[(d.e >= .3) & (d.e < .6)]
    yield "e_0.6_up", d[d.e >= .6]


def trial_table(d):
    rows = []
    for sample, x in cuts(d):
        for model in ["linear", "period", "radius", "membership"]:
            for label, group in x.groupby(model):
                for noise in NOISE:
                    det, p5, p1, control = (int(group[noise + "_" + k].sum())
                                            for k in ("det", "p5", "p1", "control"))
                    rows.append(dict(sample=sample, model=model, band=label, noise=noise,
                                     hosts=group.source_id.nunique(), regions=group.region.nunique(),
                                     trials=len(group), detected=det, p5=p5, p1=p1,
                                     control_alarms=control, detection_rate=det/len(group),
                                     recovery5=p5/len(group), recovery1=p1/len(group)))
    return pd.DataFrame(rows)


def matched_rates(x, model, labels):
    """One row per star, with draws in *every* requested bin, equal weight per star."""
    metrics = [noise + "_" + stat for noise in NOISE for stat in ["det", "p5", "p1"]]
    subset = x[x[model].isin(labels)]
    rates = subset.groupby(["source_id", "region", model])[metrics].mean().unstack(model)
    return rates.reindex(columns=pd.MultiIndex.from_product([metrics, labels])).dropna()


def paired_table(d):
    rows = []
    for sample, x in cuts(d):
        for model, labels, contrasts in [
            ("linear", ["inner", "centre", "outer"], [("centre", "inner"), ("centre", "outer")]),
            ("membership", CLASSES[1:3], [("linear_only", "period_only")]),
        ]:
            rates = matched_rates(x, model, labels)
            regions = rates.index.get_level_values("region")
            require(regions.nunique() >= 2, f"Too few regions: {sample}/{model}")
            for a, b in contrasts:
                for noise in NOISE:
                    for metric in ["det", "p5", "p1"]:
                        pair = rates[noise + "_" + metric]
                        delta = pair[a] - pair[b]
                        omitted = [delta[regions != region].mean() for region in regions.unique()]
                        rows.append(dict(sample=sample, model=model, noise=noise, metric=metric,
                                         hosts=len(rates), regions=regions.nunique(), a=a, b=b,
                                         rate_a=pair[a].mean(), rate_b=pair[b].mean(),
                                         difference=delta.mean(), omit_min=min(omitted), omit_max=max(omitted)))
    return pd.DataFrame(rows)


def forward_table(d):
    """Project simple input populations onto true bands using the recorded decisions.

    Each of the 25 log-period x log-mass cells had equal allocation within each
    magnitude bin. The inverse proposal density is proportional to cell log-area
    per draw allocated to that star. Use the full cell widths even for cells
    straddling the 5 or 20 Jupiter-mass cut. The retained fraction accounts for
    the truncated part of the cell.
    """
    def widths(values, edges):
        return np.diff(np.log(edges))[np.searchsorted(edges, values, side="right") - 1]

    base = widths(d.days, P_EDGES) * widths(d.mass_mj, M_EDGES) / d.n_geom
    offsets = {"smooth": None, "linear": np.log10(d.a_au / (2.7 * d.host_msun)),
               "period": np.log10((d.days / 365.25) ** (2 / 3) / 2.7),
               "radius": np.log10(d.a_au / 2.7)}
    stages = ["input"] + [k + "_" + stat for k in NOISE for stat in ["det", "p5"]]
    rows = []
    for scenario, offset in offsets.items():
        weight = base if offset is None else base * (1 + np.exp(-.5 * (offset / .075) ** 2))
        for sample, x in cuts(d):
            if sample not in ["all", *HOSTS, "within_200pc", "beyond_200pc"]:
                continue
            for stage in stages:
                sub = x if stage == "input" else x[x[stage].eq(1)]
                w = weight.loc[sub.index]
                counts = pd.DataFrame(dict(total=w, lin=w * sub.linear.eq("centre"),
                                           fix=w * sub.period.eq("centre")))
                region = counts.groupby(sub.region).sum()
                full = region.sum()
                # A region with no successes has no effect when omitted.
                rest = full - region.reindex(x.region.unique(), fill_value=0)
                require((rest.total > 0).all(), "Insufficient regional support")
                diff = (rest.lin - rest.fix) / rest.total
                by_host = w.groupby(sub.source_id).sum()
                rows.append(dict(scenario=scenario, sample=sample, stage=stage, draws=len(sub),
                                 hosts=len(by_host), effective_hosts=by_host.sum()**2 / (by_host**2).sum(),
                                 linear_share=full.lin/full.total, period_share=full.fix/full.total,
                                 difference=(full.lin-full.fix)/full.total,
                                 omit_min=diff.min(), omit_max=diff.max()))
    return pd.DataFrame(rows)


def compute(archive, subset):
    hosts = catalogue(archive)
    trials = pilot(subset)
    return {"hosts": hosts, "membership": membership_table(hosts),
            "trials": trial_table(trials), "paired": paired_table(trials),
            "forward": forward_table(trials)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=HERE.parent / "Snowline_OpenOrbit_repro.zip")
    ap.add_argument("--pilot", type=Path, default=HERE / "pilot.csv.gz")
    ap.add_argument("--out", type=Path, help="Write new tables instead of checking the references")
    args = ap.parse_args()
    tables = compute(args.archive, args.pilot)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for name, table in tables.items():
        if args.out:
            table.to_csv(args.out / (name + ".tsv"), sep="\t", index=False, float_format="%.15g")
        else:
            ref = pd.read_csv(HERE / "results" / (name + ".tsv"), sep="\t")
            pd.testing.assert_frame_equal(ref, table, check_exact=False, atol=1e-12, rtol=1e-12)
            if name == "hosts":
                require(np.array_equal(ref.source_id, table.source_id), "Source IDs changed")
        print("Wrote" if args.out else "Verified", name, len(table), "rows")


if __name__ == "__main__":
    main()
