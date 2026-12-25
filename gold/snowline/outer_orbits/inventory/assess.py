"""Check the seven fits and evaluate the fixed-list five-case comparison."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

from five_model import HD, ADDED, NIGHTLY, HOST, MODES, System, TAU, INPUT, OUT, HERE, data, derive
from posterior import quant, write, read, diagnostics
from forecast_rv import get_draws
from orbit_checks import sensitivity, tilted, weights
from importance import systematic

CONFIG = (
    [("joint", hd) for hd in HD + ADDED]
    + [("gaps", 72659), ("no_binary", 142), ("slow_binary", 142)]
    + [("nightly", hd) for hd in NIGHTLY]
)


def published():
    a = pd.read_table(HERE.parents[1] / "selection/results/cui_orbits.tsv")
    v = a[(a.mass >= 10.0) & (a.mass < 20.0)]
    i = v[(v.au >= 2.0) & (v.au < 5.0)]
    o = v[(v.au >= 5.0) & (v.au < 20.0)].copy()
    o["hd"] = o.hd.astype(int)
    if set(o.hd) != set(HD) or len(i) != 8:
        raise ValueError("Check reference sample")
    extra = a[a.hd.isin(ADDED)].copy()
    if len(extra) != 2 or (extra.mass >= 10.0).any():
        raise ValueError("Both possible entrants originate below the cut")
    extra["hd"] = extra.hd.astype(int)
    return i, pd.concat([o, extra]).set_index("hd")


def boxes(v):
    return (v["mj"] >= 10.0) & (v["mj"] < 20.0) & (v["au"] >= 5.0) & (v["au"] < 20.0)


def parameters(hd, tag, p):
    rng = np.random.default_rng([2026122426, hd, list(MODES).index(tag)])
    star = rng.normal(*HOST[hd], len(p))
    v = derive(p, star)
    v.update(e=p[:, 1], K=p[:, 4], node=np.rad2deg(p[:, 6]) % 360.0, jitter=p[:, 14])
    return star, v


def secondary_factor(s, p, out):
    if not s.binary:
        raise ValueError("Only for the resolved pair")
    z = pd.read_table(out / "secondary_grid.tsv")
    z = z[z.speed == s.shift]
    if len(z) < 2:
        raise ValueError("Missing secondary series for chosen velocity")
    return np.interp(np.interp(p[:, 19], np.arange(len(s.los)), s.los), z.z, z.log_relative)


def assess(lib, folder, out):
    summaries = []
    fits = []
    variants = []
    check = []
    comparison = []
    stars, ref = published()
    for tag, hd in CONFIG:
        s = System(hd, lib, **MODES[tag])
        draws = get_draws(folder, tag, hd)
        p = np.vstack(draws)
        star, v = parameters(hd, tag, p)
        w = np.full(len(p), 1.0 / len(p))
        label = dict(
            hd=hd,
            mode=tag,
            visits=len(s.rv),
            span=np.ptp(s.rv[:, 0]) / 365.25,
            transits=len(s.sky),
            historical=len(s.hip),
            n=len(p),
        )
        b = ref.loc[hd]
        comparison.append(
            dict(
                **label,
                years=b.years,
                mj=b.mass,
                au=b.au,
                e=b.e,
                period_agreement=np.mean(abs(v["period_yr"] / b.years - 1.0) <= 0.2),
                inside=boxes(v).mean(),
                near_period_in_box=np.mean(boxes(v) & (abs(v["period_yr"] / b.years - 1.0) <= 0.2)),
                low_mass=np.mean(v["mj"] < 10.0),
                high_mass=np.mean(v["mj"] >= 20.0),
                too_wide=np.mean(v["au"] >= 20.0),
                less_than_5=np.mean(v["au"] < 5.0)
            )
        )
        a = {**v}
        if s.count > 1:
            j = derive(p[:, 7:], star)
            a.update({"inner_" + k: v0 for k, v0 in j.items()})
            a.update(inner_e=p[:, 8], inner_K=p[:, 11], inner_node=np.rad2deg(p[:, 13]) % 360.0)
            a["radial_gap"] = a["periastron_au"] - j["au"] * (1.0 + p[:, 8])
        if s.binary:
            a["z"] = np.interp(p[:, 19], np.arange(len(s.los)), s.los)
        if s.nrv != len(s.inst):
            raise ValueError("Instrument count")
        for k, name in enumerate(s.inst):
            a["jitter_" + name] = p[:, 15 + k]
        for key, z in a.items():
            summaries.append(dict(**label, quantity=key, **quant(z), sd=np.std(z)))
        for law, u in {"reference": w, **tilted(p, star, v)}.items():
            variants.append(sensitivity(p, v, u / u.sum(), law, label))
        if hd == 72659:
            # Condition the log-period prior on a shorter window without
            # excluding either published central period. All other priors hold.
            for upper in (120, 180, 240):
                ok = v["period_yr"] < upper
                if not ok.any():
                    raise ArithmeticError("No support for the period cap")
                variants.append(sensitivity(p, v, ok / ok.sum(), "cap_" + str(upper) + "yr", label))
        if s.count > 1:
            aj = a["radial_gap"] > 0.0
            variants.append(sensitivity(p, v, aj / aj.sum(), "no_radial_overlap", label))
        if s.binary:
            bll = secondary_factor(s, p, out)
            variants.append(sensitivity(p, v, weights(bll), "secondary", label))
        fit = s.evaluate(p)
        k = fit[:, :2].sum(1).argmax()
        q, res = s.independent(p[k])
        np.testing.assert_allclose(q, fit[k], rtol=1.0e-5, atol=4.0e-5)
        row = dict(
            **label,
            covered=label["span"] / v["period_yr"][k],
            parallax=q[14],
            field=q[15],
            q_hip=q[16],
            ll_rv=q[0],
            ll_sky=q[1],
            q_rv=q[2],
            q_sky=q[3]
        )
        for j, z in enumerate(["rv", "al"]):
            n = len(s.rv) if j == 0 else len(s.sky)
            vv, err = res[j]
            row[z + "_peak"] = np.max(abs(vv[:n]))
            row[z + "_rms"] = np.std(vv[:n] * err[:n])
        r = np.argmax(abs(res[0][0][: len(s.rv)]))
        g = np.argmax(abs(res[1][0][: len(s.sky)]))
        row.update(rv_jd=s.rv[r, 0], al_transit=int(s.gaia.transit_id.iloc[g]))
        fits.append(row)
        for i, b in enumerate(draws):
            a0 = v["mj"][i * len(b) : (i + 1) * len(b)]
            check.append(
                dict(
                    hd=hd,
                    mode=tag,
                    run=i,
                    mass=np.median(a0),
                    period=np.median(b[:, 0] / 365.25),
                    e=np.median(b[:, 1]),
                    box=np.mean(boxes(v)[i * len(b) : (i + 1) * len(b)]),
                )
            )
        print(
            tag,
            hd,
            round(np.median(v["period_yr"]), 3),
            round(np.median(v["mj"]), 3),
            round(np.median(v["e"]), 3),
            round(boxes(v).mean(), 4),
            flush=True,
        )
    write(summaries, "independent", out)
    write(variants, "sensitivity", out)
    write(comparison, "comparison", out)
    write(fits, "fit", out)
    write(check, "replicates", out)


def training(lib, folder, out):
    pilots = []
    sample = []
    for tag, hd in CONFIG:
        s = System(hd, lib, **MODES[tag])
        ch, stats = read(folder, tag, hd)
        p, lp = s.decode(ch[:, :, :, :-1].reshape(-1, s.n))
        if not np.isfinite(lp).all():
            raise ArithmeticError("Pilot outside priors")
        v = dict(**derive(p, np.full(len(p), HOST[hd][0])), e=p[:, 1])
        for key in ("period_yr", "mj", "e", "inclination"):
            z = v[key].reshape(ch.shape[:3])
            pilots.append(dict(hd=hd, mode=tag, quantity=key, **diagnostics(z), **quant(v[key])))
            for k, b in enumerate(stats):
                b[key] = np.median(z[k])
        for b in stats:
            sample.append(dict(hd=hd, mode=tag, **b))
    write(pilots, "pilot_diagnostics", out)
    write(sample, "ensembles", out)


def contrast(folder, out, n=131072):
    # Conditional arithmetic for a fixed published list. Do not add any new
    # stars, refit the eight inner orbits, or use this as a population posterior.
    i, o = published()
    reference = i.e.mean()
    rows = []
    hist = []
    for name, tag142, tag72659 in [
        ("core", "joint", "joint"),
        ("plus_GAPS", "joint", "gaps"),
        ("omit_stellar_pair", "no_binary", "gaps"),
        ("slower_pair", "slow_binary", "gaps"),
    ]:
        ecc = []
        keep = []
        for hd in HD:
            tag = {142: tag142, 72659: tag72659}.get(hd, "joint")
            rng = np.random.default_rng([2026122427, hd])
            draws = np.vstack(get_draws(folder, tag, hd))
            p = draws[rng.integers(len(draws), size=n)]
            v = derive(p, rng.normal(*HOST[hd], n))
            keep.append(boxes(v))
            ecc.append(p[:, 1])
        e = np.stack(ecc)
        ok = np.stack(keep)
        for omit in [0] + list(HD):
            use = np.array(HD) != omit
            for criterion in ("all_listed", "within_box"):
                include = (np.ones_like(ok) if criterion == "all_listed" else ok) & use[:, None]
                count = include.sum(axis=0)
                total = (e * include).sum(axis=0)
                valid = count > 0
                x = reference - total[valid] / count[valid]
                rows.append(
                    dict(
                        scenario=name,
                        omit=omit,
                        criterion=criterion,
                        inner_mean=reference,
                        reference=reference - o.loc[list(HD)].e.mean(),
                        draws=n,
                        nonempty=int(valid.sum()),
                        mean_count=count.mean(),
                        mean_contrast=x.mean(),
                        **quant(x)
                    )
                )
        code = np.sum(ok * (2 ** np.arange(len(HD)))[:, None], axis=0)
        for mask in range(1 << len(HD)):
            members = [str(hd) for j, hd in enumerate(HD) if mask & (1 << j)]
            hist.append(
                dict(
                    scenario=name,
                    subset=",".join(members) or "empty",
                    k=len(members),
                    draws=np.sum(code == mask),
                    fraction=np.mean(code == mask),
                )
            )
    write(rows, "contrast", out)
    write(hist, "subsets", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--pilot", type=Path, default=INPUT / "chains")
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    assess(args.lib, args.folder, args.out)
    contrast(args.folder, args.out)
    training(args.lib, args.pilot, args.out)
