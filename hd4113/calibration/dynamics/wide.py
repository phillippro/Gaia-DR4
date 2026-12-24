"""Stress test of the wide stellar companion, not a fit to the wide orbit."""
import ctypes as ct
import json
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from secular import GM, MJ, SPEED, OUT, take, subset
from fourth import fourth_parameters
from variants import draws
import sys
from secular import HERE

sys.path.insert(0, str(HERE.parent / "posterior"))
from frame import tangent

# Source 5000774909728716544 (SIMBAD, HD 4113B, I/350) propagated to J2017.5.
BPOS = SkyCoord("00 43 11.8942274280 -37 58 09.168647880", unit=(u.hourangle, u.deg))
BPM = (53.733, -113.983)
MB = 0.55  # Cheetham et al., section 2.
TANGENT = (10.802786344384609, -37.983188172466654)
SCENARIOS = {
    "sky": (0.0, 0.0),
    "front": (-1000.0, -0.60),
    "plane": (0.0, -0.60),
    "back": (1000.0, -0.60),
}
COLUMNS = "duration emin emax C_min C_max t10 stop max_dH max_dL max_constraint".split()


def initial(d, depth_au, speed_kms, *, b_position=None, b_motion=BPM,
            b_epoch=2000., origin=TANGENT, mass=MB):
    """Project B onto the frame of the A-b-C barycenter at J2017.5."""
    if b_position is None:
        b_position=(BPOS.ra.deg, BPOS.dec.deg)
    e, n, pe, pn = tangent(*b_position, *origin, *b_motion)
    # Tangent-plane approximation. Parameterized LOS differences, not inverted
    # catalogue parallax differences or precise barycentric spectroscopic RVs.
    pi = d["parallax"]
    pos = np.column_stack(
        [
            (n + (2017.5-b_epoch) * pn - d["north"]) / pi,
            (e + (2017.5-b_epoch) * pe - d["east"]) / pi,
            np.full(len(pi), depth_au),
        ]
    )
    vel = np.column_stack(
        [
            (pn - d["pmdec"]) / pi,
            (pe - d["pmra"]) / pi,
            np.full(len(pi), speed_kms * 1000.0 / SPEED),
        ]
    )
    r = np.linalg.norm(pos, axis=1)
    h = np.cross(pos, vel)
    norm = np.linalg.norm(h, axis=1)
    N = h / norm[:, None]
    m = d["star"] + d["m_b"] / MJ
    M = m + d["m_C"] / MJ
    mu = GM * (M + mass)
    inv = 2 / r - np.sum(vel ** 2, axis=1) / mu
    outer_a = 1 / inv
    e2 = 1 - norm ** 2 / (mu * outer_a)
    if np.any((e2 < 0) | (e2 >= 1)):
        raise ValueError("Scenario has an unbound orbit")
    lc = m * (M - m) / M * np.sqrt(GM * M * d["a_C"])
    gb = M * mass / (M + mass) * norm
    effective = outer_a * np.sqrt(1 - e2)
    time = np.sqrt(GM * M * d["a_C"]) * effective ** 3 / (GM * mass * d["a_C"] ** 2)
    p = fourth_parameters(d)
    mutual = np.rad2deg(
        np.arccos(np.sum(N * p[:, 6:9], axis=1) / np.linalg.norm(p[:, 6:9], axis=1))
    )
    return (
        np.column_stack([p, N, p[:, 15] / time, lc / gb, d["a_C"]]),
        dict(
            a_B=outer_a,
            e_B=np.sqrt(e2),
            q_B=outer_a * (1 - np.sqrt(e2)),
            time_C_B=time,
            mutual_C_B=mutual,
            sky=np.linalg.norm(pos[:, :2], axis=1),
        ),
    )


@lru_cache(None)
def wide_lib():
    lib = ct.CDLL(str(OUT / "wide.so"))
    lib.wide.argtypes = [ct.c_int, ct.c_void_p, ct.c_double, ct.c_double, ct.c_void_p]
    lib.wide.restype = ct.c_int
    return lib


def evolve(p, years=1.0e7, workers=2, tol=2.0e-11):
    p = np.ascontiguousarray(p, dtype="d")
    assert p.ndim == 2 and p.shape[1] == 24
    out = np.empty((len(p), 10))
    so = wide_lib()

    def chunk(i):
        rc = so.wide(min(12, len(p) - i), p[i:].ctypes.data, years, tol, out[i:].ctypes.data)
        if rc:
            raise ArithmeticError(f"Wide orbit failure {rc} in block {i}")

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(chunk, range(0, len(p), 12)))
    assert np.isfinite(out).all()
    return dict(zip(COLUMNS, out.T))


def main(count=960):
    d = draws("global")
    idx = subset(d, count, 1843)
    part = take(d, idx)
    result = dict(
        n=count,
        sky_position_J2000_deg=[BPOS.ra.deg, BPOS.dec.deg],
        pm_masyr=BPM,
        mass_sun=MB,
        scenarios={},
    )
    with np.load(OUT / "global_fourth.npz") as z:
        order = np.argsort(z["idx"])[idx]
        comparison = z["emin"][order] < 0.1
        reference = z["emin"][order]
    for label, pair in [("alone", (0.0, 0.0)), *SCENARIOS.items()]:
        p, orb = initial(part, *pair)
        if label == "alone":
            p[:, 21] = 0.0
        r = evolve(p)
        low = r["emin"] < 0.1
        info = dict(
            depth_au=pair[0],
            velocity_kms=pair[1],
            orbit={k: np.percentile(a, [16, 50, 84]).tolist() for k, a in orb.items()}
            if label != "alone"
            else {},
            below_10=float(np.mean(low)),
            below_10_first_myr=float(np.mean((r["t10"] > 0) & (r["t10"] < 1.0e6))),
            below_50=float(np.mean(r["emin"] < 0.5)),
            close=float(np.mean(r["stop"] == 1)),
            hierarchy_stop=float(np.mean(r["stop"] == 2)),
            different_class=float(np.mean(low != comparison)),
            n=int(low.sum()),
            max_dH=float(r["max_dH"].max()),
            max_dL=float(r["max_dL"].max()),
            max_constraint=float(r["max_constraint"].max()),
        )
        if label == "alone":
            info["median_min_abs_diff"] = float(np.median(abs(reference - r["emin"])))
            assert info["different_class"] < 0.01
        assert (
            info["max_dL"] < 1.0e-9 and info["max_dH"] < 1.0e-5 and info["max_constraint"] < 1.0e-6
        )
        result["scenarios"][label] = info
        np.savez_compressed(OUT / ("wide_" + label + ".npz"), idx=idx, **orb, **r)
        print(
            label,
            info["below_10"],
            info["below_50"],
            info["close"],
            info["hierarchy_stop"],
            flush=True,
        )
    (OUT / "wide.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
