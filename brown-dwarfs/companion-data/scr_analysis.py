"""Fit a two-source wide orbit, test the proposed B signals, and check stability."""
import numpy as np

from inventory import read, save
from orbits import KM, YR, projected
from scr_orbit import SEEDS, TREF, B, Pair, base_test, forward, records

DOMINANT = "60760371612357243"
VARIANTS = [
    ("original", dict(old=True)),
    ("joint", dict()),
    ("no ERIS", dict(no_eris=True)),
    ("no Gaia B", dict(omit_b=True)),
    ("all unblended", dict(full=True)),
    ("remove transit", dict(exclude=DOMINANT)),
    ("alternative velocity", dict(rv=-21.41)),
    ("image errors doubled", dict(floor=2.0)),
    ("independent plates", dict(independent=True)),
    ("NACO north minus", dict(plate="minus")),
    ("NACO north plus", dict(plate="plus")),
    ("low B noise", dict(jitter=1.0)),
    ("high B noise", dict(jitter=5.0)),
    ("q=0.53", dict(fixed_q=0.53)),
    ("B offset and drift", dict(refit=True)),
    ("q=0.53 and B drift", dict(refit=True, fixed_q=0.53)),
]


def candidates():
    return [a for a in read("input/joint_shapes.csv") if a["source_id"] == B]


def templates(label, m, r):
    rows = []
    for a in candidates():
        p, e, phase = [float(a[x]) for x in ("grid_day", "ecc", "phase")]
        c = np.array([float(a[x]) for x in "AFBG"])
        w = m.fixed(p, e, phase, c)
        unit = m.fit(r["theta"], offset=w)
        optimum = m.fit(r["theta"], extra=w[:, None])
        proj = m.tangent(optimum)
        x = m.white(w)
        xp = x - proj @ (proj.T @ x)
        _, K = projected(c, np.array([0.0]), p, e, phase, float(a["parallax_mas"]))
        rows.append(
            dict(
                variant=label,
                window=a["window"],
                p_day=p,
                e=e,
                phase=phase,
                axis_mas=a["axis_mas"],
                projected_K=K,
                chi0=r["chi"],
                chi_fixed=unit["chi"],
                delta_fixed=unit["chi"] - r["chi"],
                delta_gaia=unit["z"][: m.ng] @ unit["z"][: m.ng] - r["z"][: m.ng] @ r["z"][: m.ng],
                delta_images=unit["z"][m.ng :] @ unit["z"][m.ng :]
                - r["z"][m.ng :] @ r["z"][m.ng :],
                scale=optimum["beta"][-1],
                sigma_scale=1.0 / np.linalg.norm(xp),
                delta_best=optimum["chi"] - r["chi"],
                converged=bool(unit["ok"] and optimum["ok"]),
            )
        )
    return rows


def geometry(d, t):
    xy = forward(t, d)
    xy *= (1.0 + 18.2 / KM * 0.250 / 206264.806 * t)[:, None]
    return xy


def leave_out(m, r, values):
    d = m.describe(r)
    t = m.t[m.ng : m.ng + m.n]
    old = geometry(values["original"], t)
    all_xy = geometry(d, t)
    out = []
    for j, im in enumerate(m.im):
        vec = m.angles[m.ng + j]
        obs = im["rho"] * vec
        other = Pair(m.im, exclude=im["date"])
        ans = other.fit(r["theta"])
        dm = other.describe(ans)
        forecast = geometry(dm, t[j : j + 1])[0]
        rr = obs - all_xy[j]
        out.append(
            dict(
                **im,
                year=TREF + t[j] / YR,
                east=obs[0],
                north=obs[1],
                model_east=all_xy[j, 0],
                model_north=all_xy[j, 1],
                res_radial=rr @ vec,
                res_tangent=rr @ np.array([vec[1], -vec[0]]),
                resid=np.linalg.norm(rr),
                old_east=old[j, 0],
                old_north=old[j, 1],
                old_distance=np.linalg.norm(obs - old[j]),
                leave_east=forecast[0],
                leave_north=forecast[1],
                leave_distance=np.linalg.norm(obs - forecast),
                leave_period=dm["period_yr"],
                leave_q=dm["q"],
                leave_mass_B=dm["mass_B_mj"],
                leave_chi_cost=r["chi"] - ans["chi"],
                converged=bool(ans["ok"])
            )
        )
    return out


def profiles(m, r):
    table = []
    for j, seq in [
        (0, [25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 90, 100, 115, 130, 145, 160, 180]),
        (
            3,
            [
                0.25,
                0.30,
                0.35,
                0.4,
                0.45,
                0.5,
                0.53,
                0.55,
                0.6,
                0.65,
                0.7,
                0.75,
                0.8,
                0.85,
                0.9,
                1.0,
                1.1,
                1.2,
                1.35,
                1.5,
            ],
        ),
    ]:
        for x in seq:
            best, _ = m.best([r["theta"], SEEDS[1], SEEDS[5]], locked={j: x})
            table.append(
                dict(
                    fixed="P" if j == 0 else "q",
                    value=x,
                    delta=best["chi"] - r["chi"],
                    **m.describe(best)
                )
            )
    return table


def curves(values):
    rows = []
    t = np.linspace(2004.8, 2024.0, 385)
    for name in ("joint", "original", "q=0.53 and B drift", "no ERIS", "all unblended"):
        v = geometry(values[name], (t - TREF) * YR)
        for y, (a, b) in zip(t, v):
            rows.append(dict(variant=name, year=y, east=a, north=b))
    return rows


def main():
    base = base_test()
    rows = records()
    values = {}
    tested = []
    seeds = []
    nominal = None
    for label, kw in VARIANTS:
        m = Pair(rows, **kw)
        if label == "remove transit":
            assert m.ng == 126
        start = SEEDS if nominal is None else [nominal[1]["theta"], SEEDS[1], SEEDS[5]]
        r, others = m.best(start)
        desc = m.describe(r)
        if label == "original":
            assert desc["chi2"] <= base["chi2"] + 0.001
        if label == "joint":
            nominal = m, r
        values[label] = desc
        for j, a in enumerate(others):
            seeds.append(
                dict(
                    variant=label,
                    start=j,
                    initial_p=start[j][0],
                    initial_e=start[j][1],
                    initial_tp=start[j][2],
                    initial_q=start[j][3],
                    nfev=a["nfev"],
                    **m.describe(a)
                )
            )
        checks = templates(label, m, r)
        tested.extend(checks)
        print(
            label,
            "chi2, P, q, MA, MB",
            *[round(desc[a], 3) for a in ("chi2", "period_yr", "q", "mass_A_mj", "mass_B_mj")],
            "delta chi2",
            *[round(s["delta_fixed"], 2) for s in checks],
            flush=True
        )
    save("results/scr_binary.csv", [dict(variant=k, **v) for k, v in values.items()])
    save("results/scr_starts.csv", seeds)
    save("results/scr_templates.csv", tested)
    save("results/scr_orbits.csv", curves(values))
    save("results/scr_positions.csv", leave_out(*nominal, values))
    print("Profile period and mass ratio", flush=True)
    save("results/scr_profile.csv", profiles(*nominal))


if __name__ == "__main__":
    main()
