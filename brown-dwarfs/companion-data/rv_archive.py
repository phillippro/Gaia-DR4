"""Distinguish component, provenance and status for every catalogue RV."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

from inventory import FOCUS, read, save
from orbits import EPOCH, design, projected, scans, solve, wave
from pair import info, relative
from queries import catalog
from rv1510 import rv_chi

RV_OUTLIER = {1, 4, 5, 6, 9, 11, 13, 15}


def get():
    return (
        pd.concat(
            [
                pd.read_csv(p, dtype={"source_id": str, "transit_id": str})
                for p in sorted(Path("raw").glob("transits*.csv"))
            ],
            ignore_index=True,
        )
        .sort_values(["source_id", "obs_time_rv"])
        .reset_index(drop=True)
    )


def agg():
    cat = catalog()
    d = get()
    src = {r["source_id"]: r for f in sorted(Path("raw").glob("rmean*csv")) for r in read(f)}
    orbits = {r["source_id"]: r for f in sorted(Path("raw").glob("rorbit*csv")) for r in read(f)}
    assert set(src) == set(d.source_id)
    assert not d.duplicated(["source_id", "transit_id"]).any()
    assert all(r["radial_velocity_origin"] or s not in src for s, r in cat.items())
    result = []
    for s, g in cat.items():
        m = src.get(s, {})
        o = orbits.get(s, {})
        q = d[d.source_id == s]
        z = q[q.rv_validity_flag & (q.radial_velocity_error > 0) & q.radial_velocity.notna()]
        method = m.get("rv_single_method_used", "")
        label = (
            "no RVS records"
            if not m
            else "no valid transit RV"
            if not len(z)
            else "low signal, combined RV"
            if method == "2"
            else "inspect"
        )
        if o:
            label = (
                "known bright binary"
                if s == info(FOCUS[2])["companion_id"]
                else "RVS orbital table"
            )
        if not o and len(z) and method == "1":
            label = "transit RV"
        counts = {}
        for k in [
            "radial_velocity",
            "radial_velocity_error",
            "radial_velocity_origin",
            "rv_nb_transits",
            "rv_renormalised_gof",
            "grvs_mag",
        ]:
            counts[k] = g.get(k, "")
        if len(z):
            tr = z.obs_time_rv.to_numpy()
            se = z.radial_velocity_error.values
            v = z.radial_velocity.values
            counts.update(
                span_d=np.ptp(tr),
                groups7=int(1 + np.sum(np.diff(tr) > 7)),
                med_kms=np.median(v),
                min_kms=v.min(),
                max_kms=v.max(),
                mad_kms=1.4826 * np.median(abs(v - np.median(v))),
                median_formal=np.median(se),
                median_snr=z.expected_sig_to_noise.median(),
                rv_outliers=int(z.outlier_status.isin(RV_OUTLIER).sum()),
            )
            if method == "1" and len(z) >= 3:
                q0, g0 = rv_chi(v, se)
                counts.update(
                    const_kms=g0, chi2=q0, dof=len(z) - 1, p_const=chi2.sf(q0, len(z) - 1)
                )
        result.append(
            dict(
                source_id=s,
                name=g["name"] or "Gaia DR4 " + s,
                role=g["role"],
                status=label,
                single_method=method,
                epochs=len(q),
                valid=len(z),
                records=m.get("nb_transits_total", ""),
                rvs_orbit_d=o.get("period", ""),
                rvs_orbit_K=o.get("semi_amplitude_primary", ""),
                **counts
            )
        )
    save("results/gaia_rv.csv", result)
    print("Epoch parameters", len(d), len(set(d.source_id)), int(d.rv_validity_flag.sum()))
    return result


def test_primaries(d):
    # Could the bright source carry the measured wobble? Assume a dark
    # perturber if the position of a single component is used as a proxy for
    # the spectrum. A luminous secondary can break this approximation.
    out = []
    for sid in FOCUS[3:]:
        comp = info(sid)["companion_id"]
        sky = scans(comp)
        r = next(
            r
            for r in read("input/all_relative_shapes.csv")
            if r["source_id"] == sid and r["window"] == "one cycle"
        )
        p, e, ph = map(float, [r["grid_day"], r["ecc"], r["phase"]])
        w = wave(sky, p, e, ph)
        b, res, cov = solve(np.column_stack([design(sky), w]), sky.y.values, sky.sigma.values)
        rel, x, f = relative(sid)
        coef, _, _ = solve(
            np.column_stack([x, wave(rel, p, e, ph)]), rel.y.values, rel.sigma.values
        )
        z = d[(d.source_id == comp) & d.rv_validity_flag]
        g = catalog()[comp]
        for key, c in [("measured on bright", b[-4:]), ("all differential on bright", -coef[-4:])]:
            for used in ["all valid", "exclude RV outliers"]:
                s = z if used == "all valid" else z[~z.outlier_status.isin(RV_OUTLIER)]
                t = s.obs_time_rv.values - EPOCH
                se = s.radial_velocity_error.values
                y = s.radial_velocity.values
                vel, k = projected(c, t, p, e, ph, float(g["parallax"]))
                expected, seprior = rv_chi(vel, se)
                col = dict(
                    name=r["name"],
                    source_id=sid,
                    reference_id=comp,
                    period_d=p,
                    ecc=e,
                    phase=ph,
                    model=key,
                    selection=used,
                    n=len(y),
                    plx_mas=g["parallax"],
                    axis_mas=np.linalg.norm(c.reshape(2, 2), 2),
                    K_dark=k,
                    model_span=np.ptp(vel),
                    median_err=np.median(se),
                    ideal_difference_sigma=np.sqrt(expected),
                )
                if sid == FOCUS[3]:
                    # The combined CCF method is not a reliable per-transit RV test.
                    out.append(dict(**col, assessment="method 2, sensitivity only"))
                    continue
                q0, m = rv_chi(y, se)
                q1, _ = rv_chi(y, se, vel[None, :] * np.array([[1.0], [-1.0]]))
                design_rv = np.column_stack([np.ones_like(vel), vel])
                b1, r1, c1 = solve(design_rv, y, se)
                out.append(
                    dict(
                        **col,
                        assessment="conditional template",
                        const_chi2=q0,
                        const_tail=chi2.sf(q0, len(y) - 1),
                        fixed_cost=q1.min() - q0,
                        free_multiplier=b1[-1],
                        formal_se=np.sqrt(c1[-1, -1]),
                        free_gain=q0 - r1 @ r1
                    )
                )
    save("results/reference_tests.csv", out)
    for r in out:
        if r["selection"] == "all valid":
            print(
                r["name"],
                r["model"],
                *(
                    round(r.get(k, 0), 3)
                    for k in ["axis_mas", "K_dark", "ideal_difference_sigma", "fixed_cost"]
                )
            )


def clean(v):
    return "" if str(v).lower() in ["nan", "null", "none", "--"] else v


def literature(sources):
    # No name-only guessing. Prefer DR3 identifiers explicitly reconciled in
    # the survey. Catalogue compilations are never treated as independent epochs.
    refs = {x["code_ref"]: x["ADSkey_ref"] for x in read("input/ucs_references.csv")}
    ucdc = {r["source_id"]: r for r in read("input/ucdc.csv")}
    dr3 = {
        r["source_id"]: r["dr3_source_id"]
        for r in read("input/crossmatch.csv")
        if r["dr3_source_id"]
    }
    model = {r["source_id"]: r for r in read("input/ucs_models.csv")}
    rows = []
    for s, x in sources.items():
        m = model.get(s, {})
        k = m.get("dr3_id") or dr3.get(s) or s
        for c in read("input/ucs_main.csv"):
            if not (
                c["sourceID_Gaia_DR3"] == k or (m.get("ucs_name") and m["ucs_name"] == c["name"])
            ):
                continue
            if not clean(c["rv_lit"]):
                continue
            ref = refs.get(c["ref_rv_lit"], c["ref_rv_lit"])
            rows.append(
                dict(
                    source_id=s,
                    name=x["name"],
                    dr3=k,
                    table="UCS lit",
                    label=c["name"],
                    rv_kms=c["rv_lit"],
                    error=clean(c["rverr_lit"]),
                    citation=ref,
                )
            )
        c = ucdc.get(k)
        if c and clean(c["rv"]):
            rows.append(
                dict(
                    source_id=s,
                    name=x["name"],
                    dr3=k,
                    table="UCDC",
                    label=c["short_name"],
                    rv_kms=c["rv"],
                    error=clean(c["err_rv"]),
                    citation=c["rv_ref"],
                )
            )
    for r in rows:
        sid = r["source_id"]
        adjacent = set(sources[sid]["links"].split("|"))
        dup = any(
            a["source_id"] in adjacent and abs(float(a["rv_kms"]) - float(r["rv_kms"])) < 0.005
            for a in rows
        )
        why = "compilation only"
        if dup:
            why = "same value on another component"
        if sid == FOCUS[1]:
            why = "system velocity, use three separate Keck dates"
        if sid == FOCUS[5]:
            why = "resembles primary RV, assignment uncertain"
        if sid == FOCUS[3] and not r["error"]:
            why = "one value without uncertainty"
        r.update(duplicate_in_pair=dup, usage=why)
    save("results/rv_literature.csv", rows)
    return rows


def run():
    agg()
    test_primaries(get())
    literature(catalog())


if __name__ == "__main__":
    run()
