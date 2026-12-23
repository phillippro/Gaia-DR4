"""Check Gaia conventions against published DR4 orbital solutions and external RV."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from fetch_gaia import IDS

root = Path(__file__).resolve().parent


def components(t, P, e, w, tp):
    M = (t - tp) * (2 * np.pi / P)
    E = M.copy()
    for _ in range(6):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = np.cos(E) - e
    y = np.sqrt(1 - e**2) * np.sin(E)
    u = x * np.cos(w) - y * np.sin(w)
    v = x * np.sin(w) + y * np.cos(w)
    return u, v, e * np.cos(w) + u / (1 - e * np.cos(E))


def compare(tic):
    d = root / str(tic)
    n = pd.read_csv(d / "nss_two_body_orbit.csv")
    a = n[n.solution_type.isin(["Orbital", "AstroSpectroSB1"])].iloc[0]
    r = n[n.solution_type.isin(["SB1", "AstroSpectroSB1"])].iloc[0]
    s = pd.read_csv(d / "ast_transit.csv")
    g = pd.read_csv(d / "gaia_source.csv").iloc[0]
    v = pd.read_csv(d / "rv.csv").query("use")
    rt = v.dt_tcb.to_numpy()
    ga = v.radial_velocity.to_numpy()
    dr = (a.ra - s.ra0.iloc[0]) * 3.6e6 * np.cos(np.deg2rad(a.dec))
    dd = (a.dec - s.dec0.iloc[0]) * 3.6e6
    u, z, _ = components(
        s.dt_tcb.to_numpy(),
        a.period,
        a.eccentricity,
        np.deg2rad(a.arg_periastron),
        a.t_periastron,
    )
    c = np.cos(np.deg2rad(a.inclination))
    o = np.deg2rad(a.pos_ascending_node)
    east = dr + a.pmra * s.dt_tcb / 365.25
    north = dd + a.pmdec * s.dt_tcb / 365.25
    pos = east * s.sina + north * s.cosa + a.parallax * s.parallax_factor_al
    orb = a.semi_major_axis * (
        s.sina * (np.sin(o) * u + np.cos(o) * c * z)
        + s.cosa * (np.cos(o) * u - np.sin(o) * c * z)
    )
    print(
        "TIC",
        tic,
        "dra,ddec [mas]",
        dr,
        dd,
        "NSS parallax",
        a.parallax,
        "tentative bias",
        g.tentative_parallax_bias,
    )
    print(
        "AL residual rms adopted,opposite",
        *[np.mean((s.centroid_pos_al - pos - f * orb) ** 2) ** 0.5 for f in [1, -1]],
    )
    print("AL median centroid formal errors", np.median(s.sigma_al))
    for tag, row in [("ast", a), ("sb1", r)]:
        _, _, dop = components(
            rt,
            row.period,
            row.eccentricity,
            np.deg2rad(row.arg_periastron),
            row.t_periastron,
        )
        scaled = r.semi_amplitude_primary * dop
        print(
            tag,
            "RV rms adopted,opposite",
            *[
                np.mean((ga - r.center_of_mass_velocity - f * scaled) ** 2) ** 0.5
                for f in [1, -1]
            ],
        )
    print("RV median formal errors", np.median(v.radial_velocity_error))
    if tic == 63082902:
        grd = pd.read_csv(d / "ground_rv.csv")
        q = grd.jd_minus_2457000.to_numpy()

        def err(x):
            _, _, dop = components(q, x[0], x[1], np.deg2rad(x[2]), x[3])
            return (
                grd.radial_velocity.to_numpy()
                - x[4] * dop
                - np.where(grd.instrument == "NEID", x[5], x[6])
            )

        fit = least_squares(
            err, [10.29862, 0.01643, 325.0, 2979.98, 73.03, 24.06, 24.06], x_scale="jac"
        )
        print(
            "Ground RV fit P e w Tp K g_NEID g_APO, rms [km/s]",
            fit.x,
            np.sqrt(np.mean(fit.fun**2)),
        )
        print("Ground residuals", fit.fun)


if __name__ == "__main__":
    for tic in IDS:
        compare(tic)
