"""How much of the separate 5 to 20 au interval is accessible in the Gaia exercise?"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import OUTPUT, checked, observed, require, write
from dr4_epochs import DIRECT
from entrants import posterior_pool
from native import MJ
from overlap import invert
from volume import VOLUME
from volume_catalogue import observed as counted, sample_frame
from volume_nss import add_nss, solutions
from volume_orbits import draws, pool
from volume_power import trials

INTERVALS = ((5.0, 10.0), (10.0, 20.0), (5.0, 20.0))


def radius(p, host, comp):
    with np.errstate(invalid="ignore"):
        return np.cbrt((np.asarray(p) / 365.25) ** 2 * (np.asarray(host) + np.asarray(comp) / MJ))


def wide(x):
    return (x >= 5.0) & (x < 20.0)


def measured():
    a = sample_frame()[0]
    b = add_nss(a, solutions(VOLUME))
    nss = b[b.eligible & b.nss_candidate & b.nss_significance.ge(5.0)].copy()
    nss["days"], nss["mass_mj"] = nss.nss_period, nss.nss_mj
    out, systems = [], []
    for tag, x in [("target", observed()), ("survey", counted(a)), ("nss", nss.reset_index())]:
        r = radius(x.days, x.host_msun, x.mass_mj)
        x["au"] = r
        systems.append(
            x.loc[wide(r), ["source_id", "days", "au", "host_msun", "mass_mj"]].assign(case=tag)
        )
        for lo, hi in INTERVALS:
            s = r[x.mass_mj.ge(lo) & x.mass_mj.lt(hi)]
            out.append(
                dict(
                    case=tag,
                    minimum=lo,
                    maximum=hi,
                    n=len(s),
                    inner=(s < 2.0).sum(),
                    reference=((s >= 2.0) & (s < 5.0)).sum(),
                    wide=wide(s).sum(),
                    beyond=(s >= 20.0).sum(),
                    max_fitted_au=s.max(),
                )
            )
    return out, pd.concat(systems, ignore_index=True)


def uncertain(source):
    # Keep this conditional on the archive of profile samples. Do not infer occurrence.
    if source == "target":
        h, p, _, fm = posterior_pool(DIRECT)
    else:
        h, p, _, fm = draws(pool(VOLUME), VOLUME)
    m = h.M1.to_numpy()[:, None]
    y = invert(fm, m)
    r = radius(p, m, y)
    rows = []
    for lo, hi in INTERVALS:
        ok = (m >= 0.6) & (m <= 1.4) & (y >= lo) & (y < hi)
        a = ok & wide(r)
        for tag, keep in [("selected", h.original), ("expanded", np.ones(len(h), bool))]:
            q = a[keep].mean(1)
            rows.append(
                dict(
                    case=source,
                    minimum=lo,
                    maximum=hi,
                    scope=tag,
                    n=len(q),
                    expected_selected=ok[keep].mean(1).sum(),
                    expected_wide=q.sum(),
                    largest=q.max(),
                    probability_over_half=(q > 0.5).sum(),
                    probability_over_tenth=(q > 0.1).sum(),
                    at_least_one=1.0 - np.prod(1.0 - q),
                )
            )
    return rows


def recovery(x, tag):
    r = radius(x.true_days, x.host_msun, x.true_mj)
    f = radius(x.period_days, x.host_msun, x.fit_mj)
    x = x.assign(true_au=r, fit_au=f)
    rows = []
    for noise, d in x.groupby("noise"):
        for lo, hi in INTERVALS:
            z = d[wide(d.true_au) & d.true_mj.ge(lo) & d.true_mj.lt(hi)]
            # Do not impose a truth window on the complete catalogue of fitted wide orbits.
            keep = wide(d.fit_au) & d.selected
            q = z.selected & wide(z.fit_au)
            require(
                len(z) > 0 and z.true_days.max() <= 8000.0 + 1.0e-6,
                "Missing or altered search range",
            )
            rows.append(
                dict(
                    case=tag,
                    noise=noise,
                    minimum=lo,
                    maximum=hi,
                    stars=z.star.nunique(),
                    trials=len(z),
                    admitted=z.admitted.sum(),
                    selected=z.selected.sum(),
                    selected_p5=(z.selected & z.err.le(0.05)).sum(),
                    selected_wide=q.sum(),
                    selected_wide_p5=(q & z.err.le(0.05)).sum(),
                    max_injected_au=z.true_au.max(),
                    p_selected=np.average(z.selected, weights=z.area),
                    p_selected_wide=np.average(q, weights=z.area),
                    all_fitted_wide=keep.sum(),
                    injected_in_interval=(keep & d.index.isin(z.index)).sum(),
                )
            )
    return rows


def run(dest, only):
    stats, systems = measured()
    write(stats, "wide_counts", dest)
    write(systems, "wide_sources", dest)
    print(pd.DataFrame(stats).to_string(index=False), flush=True)
    q = uncertain("target") + uncertain("survey")
    write(q, "wide_profiles", dest)
    print(pd.DataFrame(q).query("minimum==5 and maximum==20").to_string(index=False), flush=True)
    if only:
        return
    x = checked("target")
    t = recovery(x[x.injected], "target") + recovery(trials(), "survey")
    write(t, "wide_recovery", dest)
    print(pd.DataFrame(t).query("minimum==5 and maximum==20").to_string(index=False), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--measured", action="store_true")
    args = p.parse_args()
    run(args.out, args.measured)
