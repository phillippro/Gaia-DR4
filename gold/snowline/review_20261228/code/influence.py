"""Conditional one-host deletion, separate from the 53-orbit true-mass fit."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
R = Path(os.environ.get("SNOWLINE_OUT", ROOT / "results"))
S = ROOT / "data"
p = pd.read_csv(R / "main_CLS52.csv", dtype={"name": str})
cal = pd.read_csv(R / "design_response.csv")
grid = np.arange(11) / 10.0
slopes = [0.0, 1 / 3, 1.0, 1.138]
responses = cal.sort_values(["heavy", "hostbin", "abin"]).C.to_numpy().reshape(2, 3, 10)


def loglike(f, g, sig, mode):
    heavy = f.mass_med.ge(3).astype(int).to_numpy()
    masses = f.Ms3.to_numpy() if mode != "CLS_mass" else f.mass_c.to_numpy()
    val = (
        f.axis_med.to_numpy()
        if mode != "Kepler"
        else ((f.per_med.to_numpy() / 365.25) ** 2 * masses) ** (1 / 3.0)
    )
    bin_index = np.searchsorted([0.8, 1.0], f.Ms3.to_numpy(), side="left")
    # The recovery strata and projected-mass class remain fixed in the scale probes.
    C = responses[heavy, bin_index]
    if mode == "flat":
        C = np.ones_like(C)
    x = np.log10(val)
    z = np.log10(masses)
    assert (x >= 0).all() and (x < 1).all()
    total = 0.0
    peak = []
    for j in [0, 1]:
        i = heavy == j

        def nll(alpha):
            mu = alpha + g * z[i]
            prob = np.diff(ndtr((grid[None, :] - mu[:, None]) / sig), axis=1)
            return 0.5 * np.sum(((x[i] - mu) / sig) ** 2) + np.sum(
                np.log((C[i] * prob).sum(axis=1))
            )

        a = minimize_scalar(nll, bounds=(-0.8, 1.8), method="bounded", options={"xatol": 2e-9})
        assert a.success and -0.79 < a.x < 1.79
        total -= a.fun
        peak.append(10 ** a.x)
    return (total, *peak)


def one(f, sig, mode, host):
    ll = np.array([loglike(f, g, sig, mode) for g in slopes])
    return dict(
        removed=host,
        n_orbit=len(f),
        sigma=sig,
        mode=mode,
        linear_minus_P=ll[2, 0] - ll[1, 0],
        linear_minus_au=ll[2, 0] - ll[0, 0],
        disk_minus_linear=ll[3, 0] - ll[2, 0],
        A_linear_light=ll[2, 1],
        A_linear_heavy=ll[2, 2],
    )


out = []
for sig, mode in [
    (0.25, "primary"),
    (0.15, "primary"),
    (0.35, "primary"),
    (0.25, "flat"),
    (0.25, "Kepler"),
    (0.25, "CLS_mass"),
]:
    full = one(p, sig, mode, "none")
    out.append(full)
    for h in sorted(p.host.unique()):
        row = one(p[p.host != h], sig, mode, h)
        row["change_vs_full"] = row["linear_minus_P"] - full["linear_minus_P"]
        out.append(row)
res = pd.DataFrame(out)
res.to_csv(R / "conditional_deletions.csv", index=False, float_format="%.10g")
base = res[(res["mode"] == "primary") & (res.sigma == 0.25)]
print(
    base.reindex(base.change_vs_full.abs().sort_values(ascending=False).index)
    .head()
    .round(3)
    .to_string(index=False)
)
# Change in observed counts at a projected mass cut. Includes possible new entrants.
signals = pd.read_csv(S / "signals.csv", dtype={"name": str})
mem = pd.read_csv(R / "membership_719.csv", dtype={"name": str})
d = signals.merge(mem[mem.in342], on="name")
d = d[d.status.isin(["K", "C"]) & d.axis_med.between(1, 10, inclusive="left") & (d.mass_med < 13)]
out = []
for key in ["Ms3", "mass_c"]:
    for lo in (0.25, 0.29, 0.3, 0.31, 0.35, 0.4, 0.5, 1.0, 3.0):
        det = d[d.mass_med >= lo]
        sub = det[det[key] <= 0.8]
        out.append(
            dict(
                mstar=key,
                mass_min=lo,
                norbits=len(det),
                nlow=len(sub),
                systems="|".join(sub.host),
            )
        )
pd.DataFrame(out).to_csv(R / "low_end.csv", index=False)


# Reconcile the full Zhang parent list, not just the 15 systems used for dynamics.
z = pd.read_csv(S / "zhang_hosts.csv", dtype={"source_id": str})
cc = pd.read_csv(S / "cls_dr4.csv", dtype=str)
d = p.merge(cc, how="left", on="name", validate="m:1").merge(
    z[["source_id", "host", "wide15"]].rename(columns={"host": "Zhang"}),
    how="left",
    left_on="dr4_source_id",
    right_on="source_id",
    validate="m:1",
)
d["by_id"] = d.Zhang.notna()
missing = d[d.dr4_source_id.isna()].host.unique().tolist()
assert missing == ["HD169830"], missing
idx = d.host.eq("HD169830")
d.loc[idx, "Zhang"] = "HD169830"
d.loc[idx, "wide15"] = z.loc[z.host.eq("HD169830"), "wide15"].item()
d.loc[idx, "source_id"] = z[z.host == "HD169830"].source_id.values[0]
d["linked"] = d.Zhang.notna()
d["wide15"] = d.wide15.eq(True)
assert d[d.linked].host.nunique() == 18 and d.linked.sum() == 26
d[
    [
        "name",
        "pl_index",
        "host",
        "dr4_source_id",
        "match",
        "by_id",
        "Zhang",
        "source_id",
        "linked",
        "wide15",
        "y_075",
        "y_inner",
    ]
].to_csv(R / "cls_zhang.csv", index=False)
rows = []
for label, mask in (
    ("all", np.ones(len(d), bool)),
    ("omit15", ~d.wide15),
    ("omit70", ~d.linked),
    ("only70", d.linked),
):
    sub = d[mask]
    print(label, sub.host.nunique(), len(sub), sub.y_inner.sum(), sub.y_075.sum())
    for sig in (0.15, 0.25, 0.35):
        entry = one(sub, sig, "primary", label)
        rows.append(
            dict(
                **entry,
                hosts=sub.host.nunique(),
                inner=sub.y_inner.sum(),
                line075=sub.y_075.sum()
            )
        )
        if sig == 0.25:
            print(round(entry["linear_minus_P"], 3))
pd.DataFrame(rows).to_csv(R / "zhang_sensitivity.csv", index=False, float_format="%.10g")


# Exactly one observed orbit per host. Exhaust all 2^8 admissible choices.
from itertools import product

mult = d.groupby("host").size()
two = sorted(mult[mult == 2].index)
assert len(two) == 8 and len(mult) == 44 and mult.max() == 2
assert d[d.host.isin(two)].linked.all()
ix = {g: list(d[d.host == g].sort_values("axis_med").index) for g in two}
single = list(d[~d.host.isin(two)].index)
rows = []
for choice in product(range(2), repeat=len(two)):
    use = single + [ix[g][v] for g, v in zip(two, choice)]
    assert d.loc[use].host.nunique() == len(use) == 44
    z1 = d.loc[use]
    # 0 indicates the smaller a of the two included orbits, 1 the larger.
    vals = one(z1, 0.25, "primary", "each_host")
    rows.append(dict(**{g: v for g, v in zip(two, choice)}, **vals, orbit_line075=z1.y_075.sum()))
out = pd.DataFrame(rows)
out.to_csv(R / "one_per_host_256.csv", index=False, float_format="%.10g")
print(
    "one-per-host exact range",
    out.linear_minus_P.describe().to_dict(),
    (out.linear_minus_P > 0).sum(),
)
print(
    "by retained HD128311 member",
    out.groupby("HD128311").linear_minus_P.agg(["min", "median", "max", "count"]),
)
print(
    "only hosts with exactly one listed orbit:", one(d.loc[single], 0.25, "primary", "singleton")
)
