"""Physical stress test with a common A-B Keplerian and both inner RV signals.

This deliberately uses the SOAR archive only for the relative positions.
It does not append superseded versions of those data or the catalogue
motion. Pixel calibration and nuisance scales are fixed for this diagnostic.
"""
import argparse
import time
import numpy as np
from observations import b, OUT, CACHE, velocities, speckle, pairs
from predict import PERIODS, design, observed


def relative(omit=False, floor=2.0):
    values = []
    for r in speckle():
        if omit and int(r["year"]) == 2014:
            continue
        sig = lambda k: max(floor, r[k])
        values.append(
            [
                r["jd"],
                r["sep_mas"],
                sig("radial_mas"),
                r["pa_deg"],
                np.degrees(sig("tangential_mas") / r["sep_mas"]),
            ]
        )
    return np.array(values).T


class Coupled(b.Joint):
    def __init__(
        self, method="empirical", soar="student", ma=0.70, mb=0.4, al=0.25, gamma_width=None
    ):
        t, va, vb, _, _ = velocities()
        rel = relative(soar == "omit2014", 1.0 if soar == "floor1" else 2.0)
        super().__init__(((t, va), (t, vb), rel), ma, mb, gamma_width=gamma_width)
        self.robust = soar != "normal"
        self.method = method
        self.al = al
        self.d = d = observed()
        # Position, motion, parallax, colour and third scan-angle harmonics.
        # The physical A-B orbit now supplies the curvature.
        self.X = design(d)[:, [0, 1, 2, 3, 4, 5, 8, 9]]
        self.pin = np.linalg.pinv(self.X)
        self.proj = np.vstack((np.sin(d["h"]), np.cos(d["h"])))
        self.scan = d["bjd_tcb"]
        self.tt = np.r_[self.ta, rel[0], self.scan]
        self.N = len(t)
        self.M = self.N + len(rel[0])
        self.role = soar

    def terms(self, x):
        N, M = self.N, self.M
        rel, vel = b.outer(self.tt, x, self.total, self.plx)
        P, e, M0, omega, K, ci, node = x[6:13]
        u, v, rv = b.ellipse(M0 + b.TAU * (self.tt - b.REF_A) / P, e, omega)
        planet = b.reflex_axis(x[6:]) * b.sky(u[N:], v[N:], node, ci)
        a = self.ya - K * rv[:N] + vel[:N] * (self.mb / self.total)
        c = self.yb - b.inner(self.ta, x[13:], b.REF_B)[2] - vel[:N] * (self.ma / self.total)
        ga, gb = self.offsets(a, c)
        da = (a - ga) / 10.0
        db = (c - gb) / 600.0
        _, rho, dr, phi, dphi = self.rel
        east, north = self.plx * (rel[:, N:M] - planet[:, : M - N])
        angle = (np.arctan2(east, north) - np.radians(phi) + np.pi) % b.TAU - np.pi
        sky = np.stack(((np.hypot(east, north) - rho) / dr, angle / np.radians(dphi)))
        if self.robust:
            q = (sky * sky).sum(axis=0)
            sky = sky * np.sqrt(6 * np.log1p(q / 4) / np.maximum(q, 1e-30))
        pred = self.plx * (-rel[:, M:] * (self.mb / self.total) + planet[:, M - N :])
        val = self.d["empirical" if self.method == "outside" else self.method] - (
            pred * self.proj
        ).sum(axis=0)
        ast = (val - self.X @ (self.pin @ val)) / self.al
        link = [] if self.gamma_width is None else [(ga - gb) / self.gamma_width]
        return da, db, sky.ravel(), ast, np.asarray(link)

    def residual(self, x):
        a, bv, rel, ast, link = self.terms(x)
        return (
            np.concatenate((a, bv, rel, link))
            if self.method == "outside"
            else np.concatenate((a, bv, rel, ast, link))
        )

    def record(self, x, fit, tag, i):
        da, db, sky, ast, link = self.terms(x)
        rv = -b.outer(self.ta, x, self.total, self.plx)[1] * self.mb / self.total
        slope = np.polyfit((self.ta - b.REF_A) / b.YEAR, rv, 1)[0]
        _, vv, ax, ecc, _, _ = b.state(x, self.total, self.plx)
        peri = ax * (1 - ecc)
        apo = (self.ma * (x[6] / b.YEAR) ** 2) ** (1 / 3) * (1 + x[7])
        mag = np.hypot(x[0], x[1])
        radius = np.hypot(mag / self.plx, x[2])
        acc = self.mb * b.TAU ** 2 * mag / radius ** 3
        return dict(
            case=tag,
            method=self.method,
            soar=self.role,
            ma=self.ma,
            mb=self.mb,
            scale=self.al,
            start=i,
            success=bool(fit.success),
            nfev=fit.nfev,
            score=fit.fun @ fit.fun,
            rv_A=da @ da,
            rv_B=db @ db,
            SOAR=sky @ sky,
            AL=ast @ ast,
            offset_penalty=link @ link,
            rms_al=self.al * np.sqrt(np.mean(ast * ast)),
            drift_A_mps_yr=slope,
            acc_masyr2=acc,
            peri_AB_au=peri,
            apo_Ab_au=apo,
            overlap=peri <= apo,
            a_AB_au=ax,
            e_AB=ecc,
            alpha_mas=b.reflex_axis(x[6:]) * self.plx,
            near_limit=(
                abs(x[2]) >= 119.99
                or ax > 599.95
                or abs(x[11]) > 0.98495
                or x[7] > 0.94995
                or x[10] > 499.99
            ),
            **dict(zip(b.PARAMS, x)),
        )


def starts(period, n=12):
    t, va, vb, _, _ = velocities()
    secondary = pairs.secondary(t, vb)
    rng = np.random.default_rng(3442 + period)
    bank = np.load(CACHE / f"rv_trend_{period}_31.npy")
    for j in range(n):
        z = (-75.0, 75.0, -42.0, 42.0, -110.0, 110.0)[j % 6]
        x = b.initial(z, (-0.55 if (j // 2) % 2 else 0.55), period, (j * 2.39996) % b.TAU)
        x[13:] = secondary
        x[11] = 0.6 if (j // 2) % 2 == 0 else -0.6
        if j >= 4:
            P, e, f, w, K = bank[rng.integers(len(bank))]
            x[6:11] = P, e, -b.TAU * f, w, K
        yield x


def trial(m, tag, x, i, period):
    start = time.monotonic()
    fit, res = m.fit(x, period=period, max_nfev=210)
    r = m.record(fit, res, tag, i)
    if not res.success:
        a, q = m.fit(fit, period=period, max_nfev=120, method="dogbox")
        if q.success and q.cost <= res.cost * 1.00001:
            r = m.record(a, q, tag, i)
    print(
        tag,
        period,
        i,
        r["success"],
        round(r["score"], 3),
        round(r["drift_A_mps_yr"], 2),
        round(r["peri_AB_au"], 1),
        round(r["rms_al"], 3),
        round(time.monotonic() - start, 1),
        flush=True,
    )
    return r


CASES = {
    "standard": {},
    "outside": dict(method="outside"),
    "offset": dict(gamma_width=1000.0),
    "normal": dict(soar="normal"),
    "floor1": dict(soar="floor1"),
    "omit2014": dict(soar="omit2014"),
    "alternate": dict(method="alternate"),
    "low_q": dict(method="low_q"),
    "high_q": dict(method="high_q"),
    "heavy": dict(ma=0.85, mb=0.45),
    "wide_al": dict(al=0.5),
}


def run(n, extra, filename):
    rows = []
    best = []
    for tag, kwargs in list(CASES.items())[: None if extra else 2]:
        model = Coupled(**kwargs)
        for p in PERIODS:
            initial = list(starts(p, n))
            if tag != "standard":
                source = [
                    r for r in rows if r["case"] == "standard" and r["P_A_d"] == p and r["success"]
                ]
                seeds = []
                for subset in [
                    source,
                    [r for r in source if r["z_au"] > 0],
                    [r for r in source if r["z_au"] < 0],
                ]:
                    if subset:
                        row = min(subset, key=lambda r: r["score"])
                        if row not in seeds:
                            seeds.append(row)
                initial = [b.unpack(r) for r in seeds] + initial[: (4 if tag == "outside" else 2)]
            case = []
            for j, x in enumerate(initial):
                row = trial(model, tag, x, j, p)
                rows.append(row)
                if row["success"]:
                    case.append(row)
                b.write_table(OUT / (filename + "_all.tsv"), rows)
            if not case:
                raise ValueError("no converged solution in " + tag)
            best.append(min(case, key=lambda r: r["score"]))
            b.write_table(OUT / (filename + ".tsv"), best)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--starts", type=int, default=12)
    p.add_argument("--short", action="store_true")
    args = p.parse_args()
    run(args.starts, not args.short, "coupled")
