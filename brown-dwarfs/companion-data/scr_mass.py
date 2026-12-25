"""Check how the visual orbit and fixed predictions behave at imposed component masses."""
import numpy as np
from scipy.optimize import least_squares

from inventory import read, save
from orbits import MJ
from scr_analysis import candidates
from scr_search import setup


def turn(a):
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


def extract(c, h):
    u, s, vt = np.linalg.svd(c.reshape(2, 2))
    incl = np.sign(np.linalg.det(c.reshape(2, 2))) * s[1] / s[0]
    z = np.r_[h[:3], np.arctan2(u[1, 0], u[0, 0]), np.arctan2(vt[0, 1], vt[0, 0]), incl]
    assert np.allclose(matrix(z), c / s[0])
    return z


def matrix(h):
    return (turn(h[3]) @ np.diag([1.0, h[5]]) @ turn(h[4]).T).ravel()


def scale_fit(m, ma, mb, p0, shift):
    """The physical relative axis is fixed at each period. Its angular scale follows parallax."""
    ratio = mb / ma
    y = m.y - m.white(shift)

    def profile(q, full=False):
        h = np.r_[q[:3], ratio]
        a_au = ((ma + mb) * q[0] ** 2 / MJ) ** (1.0 / 3.0)
        coeff = a_au * matrix(q)
        X = m.wbase.copy()
        X[:, 4] += m.white(m.shape(h) @ coeff)
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        z = y - X @ beta
        if not full:
            return z
        return dict(
            param=q,
            chi2=z @ z,
            astro_chi=z[: m.ng] @ z[: m.ng],
            image_chi=z[m.ng :] @ z[m.ng :],
            parallax=beta[4],
            period=q[0],
            ecc=q[1],
            tp=q[2],
            cosi=q[5],
            axis_mas=a_au * beta[4],
        )

    best = least_squares(
        profile,
        p0,
        bounds=([12.0, 0.001, 1970.0, -30.0, -30.0, -1.0], [180.0, 0.96, 2040.0, 30.0, 30.0, 1.0]),
        x_scale=[20.0, 0.25, 4.0, 0.3, 0.3, 0.15],
        ftol=2.0e-10,
        xtol=2.0e-10,
        gtol=1.0e-8,
        max_nfev=450,
    )
    sol = profile(best.x, True)
    sol["ok"] = bool(best.success)
    return sol


def check():
    template = next(r for r in candidates() if r["window"] == "short")
    ff = [float(template[k]) for k in ("grid_day", "ecc", "phase")]
    near = next(
        r
        for r in read("results/scr_timing.csv")
        if r["data"] == "joint" and r["window"] == "half cell"
    )
    alt = [float(near["best_p"]), ff[1], float(near["best_phase"])]
    coeff = np.array([float(template[x]) for x in "AFBG"])
    epochs = []
    cases = []
    for case in (
        "joint",
        "all unblended",
        "remove transit",
        "B offset and drift",
        "image errors doubled",
        "no Gaia B",
    ):
        m, r = setup(case)
        w0 = m.fixed(*ff, coeff)
        w1 = m.fixed(*alt, coeff)
        z = np.zeros_like(w0)

        def costs(x, name):
            a = m.fit(r["theta"], offset=x)
            loss = a["chi"] - r["chi"]
            v = a["z"][m.ng :] @ a["z"][m.ng :] - r["z"][m.ng :] @ r["z"][m.ng :]
            assert a["ok"]
            return {name + "_delta": loss, name + "_images": v, name + "_gaia": loss - v}

        epochs.append(dict(variant=case, **costs(w0, "fixed"), **costs(w1, "near")))
        x = extract(r["coef"], r["theta"])
        for ma, mb in [(80.0, 45.0), (90.0, 45.0), (85.0, 60.0), (97.0, 75.0), (105.0, 90.0)]:
            seeds = [x, np.r_[70.0, 0.4, 1996.0, x[3:]], np.r_[130.0, 0.35, 1999.0, x[3:]]]

            def best(starts, w):
                a = [scale_fit(m, ma, mb, p, w) for p in starts]
                return min((i for i in a if i["ok"]), key=lambda b: b["chi2"])

            a = best(seeds, z)
            fixed = best([a["param"], x], w0)
            altfit = best([a["param"], x], w1)
            ans = dict(
                variant=case,
                ma=ma,
                mb=mb,
                ratio=mb / ma,
                null_unconstrained=r["chi"],
                chi_cost=a["chi2"] - r["chi"],
                delta_fixed=fixed["chi2"] - a["chi2"],
                delta_near=altfit["chi2"] - a["chi2"],
                **{k: v for k, v in a.items() if k != "param"}
            )
            print(
                case,
                ma,
                mb,
                *[round(ans[k], 2) for k in ("period", "chi_cost", "delta_fixed", "delta_near")],
                flush=True
            )
            cases.append(ans)
    save("results/scr_mass.csv", cases)
    save("results/scr_timing_tests.csv", epochs)


if __name__ == "__main__":
    check()
