"""Test the resolving power of images for the 82-day and 743-day templates."""
from collections import defaultdict

import numpy as np
from astropy.time import Time

from ground import AL, TR
from inventory import read, save
from orbits import JD, YR, solve, wave, xy
from pair import relative
from rv1510 import templates


def summarize():
    rows = read("results/ground.csv")
    groups = defaultdict(list)
    review = []
    for r in rows:
        note = "missing component or insufficient registration"
        use = False
        if r["status"] == "measured":
            inst = r["instrument"]
            note = "retained"
            use = True
            if inst == "naco" and (float(r["B_peak_snr"]) < 3.0 or r["band"] != "J"):
                note = "low peak S/N in poor seeing"
                use = False
            if inst == "naco" and use:
                note = "sparse reference grid, context only"
            if inst == "gmos":
                note = "saturated primary, context only"
            if inst == "ao" and float(r["B_y"]) < 16:
                note = "B near edge, elevated floor"
            if inst == "sofi" and float(r["centroid_change_mas"]) > 80:
                note = "centroid method disagreement"
                use = False
            if use:
                groups[(r["source_id"], inst, int(float(r["mjd"])))].append(r)
        review.append(
            dict(
                frame=r["frame"], source_id=r["source_id"], status=r["status"], used=use, notes=note
            )
        )
    save("results/ground_review.csv", review)
    epochs = []
    for (sid, inst, night), g in groups.items():
        a = lambda k: np.array([float(x[k]) for x in g])
        med = lambda k: np.median(a(k))
        sig = lambda k: 1.4826 * np.median(abs(a(k) - med(k)))
        # Working independent per-night, per-coordinate scales. Avoid shrinking
        # shared instrumental errors by the square root of the dithers.
        floor = {
            "ao": 15.0 if inst == "ao" and min(a("B_y")) < 16 else 5.0,
            "sofi": 20.0,
            "naco": 150.0,
            "gmos": 100.0,
        }[inst]
        sc = max(sig("e_mas"), sig("n_mas"))
        alt = med("centroid_change_mas")
        plate = med("map_error_mas" if inst == "ao" else "plate_contribution_mas")
        err = max(floor, sc, alt, plate)
        e = med("e_mas")
        n = med("n_mas")
        dt = Time(med("mjd"), format="mjd")
        epochs.append(
            dict(
                source_id=sid,
                inst=inst,
                date=dt.isot[:10],
                mjd=med("mjd"),
                year=dt.jyear,
                n=len(g),
                filters="|".join(sorted({r["band"] for r in g})),
                east=e,
                north=n,
                sep_mas=np.hypot(e, n),
                pa_deg=np.degrees(np.arctan2(e, n)) % 360,
                frame_scatter_mas=sc,
                alt_centroid_mas=alt,
                plate_mas=plate,
                floor_mas=floor,
                adopted_mas=err,
                diff_east_mas=e - med("expected_e_mas"),
                diff_north_mas=n - med("expected_n_mas"),
            )
        )
    epochs.sort(key=lambda r: (r["source_id"], r["mjd"]))
    save("results/ground_epochs.csv", epochs)
    return epochs


def test():
    epochs = summarize()
    diagnostics = []
    for sid in (TR, AL):
        relevant = [r for r in epochs if r["source_id"] == sid]
        t = Time([r["mjd"] for r in relevant], format="mjd").tcb.jd - JD
        sigma = np.array([r["adopted_mas"] for r in relevant])
        X = np.stack([np.ones_like(t), t / YR], axis=1) / sigma[:, None]
        Q = np.linalg.qr(X)[0]
        N = np.eye(len(t)) - Q @ Q.T
        Y = np.array([[r["east"], r["north"]] for r in relevant]) / sigma[:, None]
        fit = np.linalg.lstsq(X, Y, rcond=None)[0]
        noise = np.linalg.inv(X.T @ X)
        chi = np.sum((N @ Y) ** 2)
        if sid == TR:
            bank = templates()
        else:
            r = next(
                r
                for r in read("input/all_relative_shapes.csv")
                if r["source_id"] == sid and r["window"] == "one cycle"
            )
            p, e, ph = [float(r[k]) for k in ["grid_day", "ecc", "phase"]]
            d, x, _ = relative(sid)
            free = solve(np.column_stack([x, wave(d, p, e, ph)]), d.y.values, d.sigma.values)[0][
                -4:
            ]
            bank = [
                ("free differential", p, e, ph, free),
                (
                    "capped differential",
                    p,
                    e,
                    ph,
                    np.array([float(r[k]) for k in ["A", "F", "B", "G"]]),
                ),
            ]
        for mode, p, e, ph, c in bank:
            orbital = np.stack(xy(t, p, e, ph), axis=1) @ c.reshape(2, 2).T
            W = orbital / sigma[:, None]
            diagnostics.append(
                dict(
                    source_id=sid,
                    model=mode,
                    period=p,
                    ecc=e,
                    phase=ph,
                    axis_mas=np.linalg.norm(c.reshape(2, 2), 2),
                    n=len(t),
                    span_d=np.ptp(t),
                    df=2 * len(t) - 4,
                    chi_linear=chi,
                    pm_east=fit[1, 0],
                    pm_north=fit[1, 1],
                    pm_error=np.sqrt(noise[1, 1]),
                    known_center_snr=np.linalg.norm(W),
                    linear_removed_snr=np.linalg.norm(N @ W),
                    phase_upper_snr=np.linalg.norm(c.reshape(2, 2), 2)
                    * (1 + e)
                    * np.linalg.norm(1 / sigma),
                    fixed_cost=np.sum((N @ (Y - W)) ** 2) - chi,
                )
            )
    save("results/ground_templates.csv", diagnostics)


if __name__ == "__main__":
    test()
