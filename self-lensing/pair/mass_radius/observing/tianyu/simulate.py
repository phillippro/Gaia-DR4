"""Tianyu-I forward planning for TIC 63082902. Run from this directory."""

import os, sys, tempfile, subprocess
from pathlib import Path
from functools import lru_cache
import ctypes as ct
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.optimize import brentq

from astropy.constants import h, c
import astropy.units as au
from astropy.coordinates import AltAz
from astropy.time import Time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1]))
import windows
import sed

BASE = HERE.parents[1]
RADIUS = np.array([0.91, 1.54])
EARTH = 6371.0 / 695700.0
LIMB = np.array([0.6834, 0.0718])
BIN = 5.0
DUTY = 0.90
GRID = [100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 800]
SCENES = [(0, 0), (50, 0), (100, 0), (100, 50), (200, 50), (100, 100)]
TAGS = ["known", "time", "fixedR", "posterior"]
RNG = np.random.default_rng(19349556)


@lru_cache(None)
def kernel():
    with tempfile.TemporaryDirectory() as path:
        lib = Path(path) / "pulse.so"
        subprocess.run(
            [
                os.getenv("CXX", "g++"),
                "-O3",
                "-std=c++17",
                "-shared",
                "-fPIC",
                str(HERE / "pulse.cpp"),
                "-o",
                str(lib),
            ],
            check=True,
        )
        obj = ct.CDLL(str(lib))
        assert obj.load_lens(os.fsencode(BASE / "lens/grid.bin")) == 1
        fn = obj.synth
        fn.argtypes = [
            ct.c_int,
            ct.c_void_p,
            ct.c_int,
            ct.c_void_p,
            ct.c_double,
            ct.c_int,
            ct.c_void_p,
        ]
        fn.restype = None
        return fn


def synth(x, t, width=BIN, sub=13):
    x = np.ascontiguousarray(x, float)
    t = np.ascontiguousarray(t, float)
    y = np.zeros((len(x), len(t)), float)
    assert x.shape[1] == 8
    kernel()(len(x), x.ctypes.data, len(t), t.ctypes.data, width, sub, y.ctypes.data)
    assert np.isfinite(y).all()
    return y


def load(table):
    d = pd.read_csv(BASE / "results" / f"{table}.csv.gz")
    # Kp transmission is a broad optical stand-in, not a laboratory Tianyu throughput.
    # Preserve the posterior deviations of the two TESS limb coefficients.
    d["ud"] = LIMB[0] + d.u - 0.48
    d["vd"] = LIMB[1] + d.v - 0.16
    d = d[(d.ud + d.vd < 1) & (d.ud > 0) & (d.ud + 2 * d.vd > 0)].copy()
    star, wd = sed.evaluate(
        d.T1,
        d.R1,
        d.T2,
        d.R2,
        d.M2,
        d.EBV,
        1000 / d.plx,
        feh=-0.081,
        m1=d.M1,
        return_flux=True,
    )
    # Photon weights for the seven XP bins spanning 425-850 nm.
    wt = np.log(
        np.array([475, 525, 575, 625, 700, 775, 850])
        / np.array([425, 475, 525, 575, 625, 700, 775])
    )
    f1 = star[:, :7] @ wt
    f2 = d.cal * (wd[:, :7] @ wt)
    d["light"] = f2 / (f1 + f2)
    return d


class Event:
    def __init__(self, row, models, isideal=False):
        self.row = row
        self.ideal = isideal
        if isideal:
            self.t = np.arange(-110 + BIN / 2, 110, BIN)
        else:
            # Keep only full bins wholly within the visibility interval.
            self.t = np.arange(
                row.left_min + BIN / 2, row.right_min - BIN / 2 + 1e-7, BIN
            )
        self.B = np.c_[np.ones(len(self.t)), self.t / 60]
        self.K = np.exp(-abs(self.t[:, None] - self.t) / 30)
        self.air = np.full(len(self.t), 1.2)
        if not self.ideal:
            tt = Time(row.mid_utc, scale="utc") + self.t * au.min
            self.air = windows.star.transform_to(
                AltAz(obstime=tt, location=windows.site)
            ).secz.value
        self.sky = (
            21.0
            if row.moon_alt_deg <= 0
            else (17.5 if row.moon_dist_deg < 30 else 19.5)
        )
        self.white = noise(self.air, self.sky)["total"]
        self.rows = []
        self.v = {}
        mid = models[0].median(numeric_only=True)
        for i, d in enumerate(models):
            shift = (d.tc + d.P * row.cycle - row.btjd_tdb).values * 1440
            r = RADIUS[i] * EARTH
            known = np.array(
                [
                    [
                        0.0,
                        mid.tau * 1440,
                        mid.b,
                        mid.RE_R1,
                        r / mid.R1,
                        *LIMB,
                        d.light.median(),
                    ]
                ]
            )
            varied = np.c_[
                shift, d.tau * 1440, d.b, d.RE_R1, r / d.R1, d.ud, d.vd, d.light
            ]
            if np.mean(abs(shift)) > 15:
                raise ValueError("Miscentered conjunction")
            for tag in TAGS:
                if tag == "known":
                    x = known
                if tag == "time":
                    times = (
                        models[0].tc + models[0].P * row.cycle - row.btjd_tdb
                    ).to_numpy() * 1440
                    x = np.tile(known, (len(times), 1))
                    x[:, 0] = times
                if tag == "fixedR":
                    x = varied
                if tag == "posterior":
                    x = varied.copy()
                    x[:, 4] = d.R2 / d.R1
                self.v[tag, i] = synth(x, self.t)
                if isideal:
                    peak = synth(
                        np.c_[np.zeros(len(x)), x[:, 1:]], np.array([0.0]), 0, 1
                    ).ravel()
                    self.rows.append(
                        dict(
                            case=tag,
                            model=["compact", "large"][i],
                            n=len(x),
                            peak16=np.quantile(peak, 0.16),
                            peak50=np.median(peak),
                            peak84=np.quantile(peak, 0.84),
                            radius=np.median(
                                x[:, 4] * (mid.R1 if tag in ["known", "time"] else d.R1)
                            )
                            / EARTH,
                            wd_light=np.median(x[:, 7]),
                        )
                    )
        self.diff = self.v["known", 0][0] - self.v["known", 1][0]
        self.scale = synth(
            np.array(
                [
                    [
                        0.0,
                        mid.tau * 1440,
                        mid.b,
                        mid.RE_R1,
                        RADIUS[i] * EARTH / mid.R1,
                        *LIMB,
                        models[i].light.median(),
                    ]
                    for i in range(2)
                ]
            ),
            [0],
            0,
            1,
        ).ravel() @ np.array([1.0, -1.0])
        self.h = self.diff / self.scale

    def score(self, white, red, curve=False):
        w = self.white if white is None else np.full(len(self.t), white)
        C = np.diag(w * w) + red * red * self.K
        B = self.B if not curve else np.c_[self.B, self.B[:, 1] ** 2]
        z = np.linalg.solve(C, np.c_[self.h, B])
        u = z[:, 0] - z[:, 1:] @ np.linalg.solve(B.T @ z[:, 1:], B.T @ z[:, 0])
        info = u @ self.h
        assert np.max(abs(u @ B)) < 1e-10
        assert np.isclose(u @ C @ u, info, rtol=1e-8)
        return info, {key: val @ u for key, val in self.v.items()}


xp = pd.read_csv(HERE.parents[2] / "uv3/63082902_xp.csv").query(
    "400<=wavelength_nm<=850"
)
wave = xp.wavelength_nm.to_numpy()
photon = np.trapezoid(xp.flux_Wm2nm * wave * 1e-9 / (h.value * c.value), wave)


def noise(air, sky=19.5, eta=0.30, frame=3.0):
    # AB sky surface brightness, 49 pixels, 90 three-second exposures per bin.
    aperture = 49 * 1.3**2
    t = 60 * BIN * DUTY
    throughput = np.pi / 4 * eta
    sky_counts = (
        3631e-26
        * 10 ** (-0.4 * sky)
        * np.log(850.0 / 400)
        / h.value
        * throughput
        * aperture
        * t
    )
    counts = photon * throughput * 10 ** (-0.4 * 0.12 * air) * t
    shot = 1e6 / np.sqrt(counts)
    back = 1e6 * np.sqrt(sky_counts + 49 * (t / frame) * 3**2) / counts
    scin = 1.5e6 * np.sqrt(1e-5 * air**3 / t) * np.exp(-4200.0 / 8000)
    ref = np.sqrt(shot**2 + scin**2 + back**2) / np.sqrt(5.0)
    return dict(
        counts=counts,
        shot=shot,
        sky_read=back,
        scint=scin,
        ref=ref,
        total=np.sqrt(shot**2 + scin**2 + back**2 + ref**2),
    )


def calc(a, b, s, full=False):
    # Smaller R implies larger lensed amplitude. Conditional noise is Gaussian.
    delta = a.mean() - b.mean()
    mid = (a.mean() + b.mean()) / 2
    sd = np.sqrt(s * s + (a.var() + b.var()) / 2)
    acc = [ndtr((a - mid) / s).mean(), ndtr((mid - b) / s).mean()]
    row = dict(
        delta_ppm=delta,
        sd_compact=a.std(),
        sd_large=b.std(),
        sigma_obs=s,
        d=delta / sd,
        acc_compact=acc[0],
        acc_large=acc[1],
        acc_min=min(acc),
    )
    if full:
        for k in [3, 5]:
            # Model-based one-sided critical values, not empirically measured tail rates.
            alpha = ndtr(-k)
            upper = brentq(
                lambda x: ndtr((b - x) / s).mean() - alpha,
                b.min() - 8 * s,
                b.max() + 8 * s,
            )
            lower = brentq(
                lambda x: ndtr((x - a) / s).mean() - alpha,
                a.min() - 8 * s,
                a.max() + 8 * s,
            )
            pc = ndtr((a - upper) / s).mean()
            pl = ndtr((lower - b) / s).mean()
            row.update(
                {
                    f"power{k}_compact": pc,
                    f"power{k}_large": pl,
                    f"power{k}_min": min(pc, pl),
                }
            )
    return row


def experiment(events, white, red, shared, n=None, curve=False):
    info = 0.0
    num = {k: 0.0 for k in events[0].v}
    for e in events:
        w, values = e.score(white, red, curve)
        info += w
        for k in num:
            num[k] += values[k]
    obs = np.hypot(1 / np.sqrt(info * (n or 1)), shared)
    return {tag: (num[tag, 0] / info, num[tag, 1] / info, obs) for tag in TAGS}


def grid(ideal, evs):
    rows = []
    for w in GRID:
        for r, c0 in SCENES:
            for schedule, events in [
                ("one", [ideal]),
                ("seven", evs),
                ("late", evs[3:]),
            ]:
                for tag, (a, b, s) in experiment(events, w, r, c0).items():
                    row = calc(a, b, s, True)
                    rows.append(
                        dict(
                            schedule=schedule,
                            n=len(events),
                            case=tag,
                            white=w,
                            red=r,
                            common=c0,
                            **row,
                        )
                    )
    return pd.DataFrame(rows)


def ideal_counts(ideal):
    rows = []
    for white in GRID:
        for red, common in SCENES:
            for tag, (a, b, s) in experiment([ideal], white, red, common).items():
                stats = calc(a, b, s, True)
                row = dict(case=tag, white=white, red=red, common=common, **stats)
                delta = stats["delta_ppm"]
                var = (a.var() + b.var()) / 2 + common**2
                for label, target in [("d3", 3), ("d5", 5)]:
                    v = (delta / target) ** 2 - var
                    row["N_" + label] = (
                        int(np.ceil((s * s - common**2) / v)) if v > 0 else None
                    )

                # Exact predictive tails of the discrete signal mixture with Gaussian noise.
                @lru_cache(None)
                def power(n):
                    sigma = np.sqrt((s * s - common**2) / n + common**2)
                    return calc(a, b, sigma, True)

                for label, key in [
                    ("p3", "power3_min"),
                    ("p5", "power5_min"),
                    ("acc95", "acc_min"),
                ]:
                    lo = 0
                    hi = 64
                    if power(hi)[key] < 0.95:
                        row["N_" + label] = None
                        continue
                    while hi - lo > 1:
                        mid = (lo + hi) // 2
                        if power(mid)[key] >= 0.95:
                            hi = mid
                        else:
                            lo = mid
                    row["N_" + label] = hi
                rows.append(row)
    return pd.DataFrame(rows)


def limits(fn):
    # Timing uncertainty makes fixed-template responses nonmonotone in white
    # noise when OU noise dominates. Find the high-noise boundary on a grid.
    xs = np.array(
        [
            5,
            12,
            25,
            40,
            60,
            80,
            100,
            120,
            150,
            175,
            200,
            250,
            300,
            350,
            400,
            500,
            800,
            1000,
            1500,
            3000,
            5000,
        ]
    )
    ok = np.array([fn(x) >= 0 for x in xs])
    if not ok.any():
        return np.nan
    j = np.where(ok)[0][-1]
    return brentq(fn, xs[j], xs[j + 1]) if j + 1 < len(xs) else xs[j]


def thresholds(seqs):
    rows = []
    for schedule, events in seqs.items():
        for red, common in SCENES:

            @lru_cache(None)
            def compute(x):
                return experiment(events, x, red, common)

            for tag in TAGS:

                @lru_cache(None)
                def metrics(x):
                    a, b, s = compute(x)[tag]
                    return calc(a, b, s, True)

                row = dict(
                    schedule=schedule, n=len(events), case=tag, red=red, common=common
                )
                for key, y in [
                    ("d3", 3.0),
                    ("d5", 5.0),
                    ("p3", 0.95),
                    ("p5", 0.95),
                    ("acc95", 0.95),
                ]:
                    val = "acc_min" if key == "acc95" else "d"
                    if key in ("p3", "p5"):
                        val = "power" + key[1] + "_min"
                        y = 0.95
                    fn = lambda x: metrics(x)[val] - y
                    row["max_white_" + key] = limits(fn)
                rows.append(row)
    return pd.DataFrame(rows)


def injections(events, red, common, white=None, n=30000, curve=False):
    stat = experiment(events, white, red, common, curve=curve)
    info = 0
    noise_sum = np.zeros(n)
    for ev in events:
        w = ev.white if white is None else np.full(len(ev.t), white)
        C = np.diag(w * w) + red * red * ev.K
        B = ev.B if not curve else np.c_[ev.B, ev.B[:, 1] ** 2]
        z = np.linalg.solve(C, np.c_[ev.h, B])
        u = z[:, 0] - z[:, 1:] @ np.linalg.solve(B.T @ z[:, 1:], B.T @ z[:, 0])
        info += ev.h @ u
        # The sufficient statistic is linear. Draw every exposure, project out baseline,
        # and combine the injected model from the same physical draw over all nights.
        noise_sum += RNG.normal(size=(n, len(u))) @ (np.linalg.cholesky(C).T @ u)
    noise_sum = noise_sum / info + RNG.normal(0, common, n)
    rows = []
    for tag, (a, b, s) in stat.items():
        mid = (a.mean() + b.mean()) / 2
        c = a[RNG.integers(len(a), size=n)] + noise_sum
        l = b[RNG.integers(len(b), size=n)] - noise_sum
        row = dict(
            case=tag,
            n=len(events),
            red=red,
            common=common,
            curve=curve,
            N_trials_each=n,
            emp_sigma=noise_sum.std(),
            emp_acc_c=np.mean(c > mid),
            emp_acc_l=np.mean(l < mid),
            **calc(a, b, s, True),
        )
        assert abs(s / noise_sum.std() - 1) < 0.03
        assert (
            max(
                abs(row["emp_acc_c"] - row["acc_compact"]),
                abs(row["emp_acc_l"] - row["acc_large"]),
            )
            < 0.013
        )
        rows.append(row)
    return rows


def main():
    models = [load("native"), load("inflated")]
    tab = pd.read_csv(HERE.parent / "results/front.csv")
    sel = tab[tab.priority.isin(["full", "pulse_only"])]
    assert len(sel) == 7
    news = [Event(r, models) for r in sel.itertuples()]
    ideal = Event(sel.iloc[0], models, True)
    save(pd.DataFrame(ideal.rows), "peaks")
    seqs = {"one": [ideal], "seven": news, "late": news[3:]}
    noiseinfo = []
    for eta in [0.2, 0.3, 0.4]:
        for sky in [17.5, 19.5, 21.0]:
            for air in [1.0, 1.2, 1.5, 2.0]:
                noiseinfo.append(
                    dict(eta=eta, sky=sky, air=air, **noise(air, sky, eta))
                )
    save(pd.DataFrame(noiseinfo), "noise")
    nights = []
    for event in news:
        x = event.row
        info, _ = event.score(None, 100.0)
        a, b, s = experiment([event], None, 100, 50)["posterior"]
        nights.append(
            dict(
                cycle=x.cycle,
                mid_cst=x.mid_cst,
                start_cst=x.start_cst,
                end_cst=x.end_cst,
                minutes=len(event.t) * 5,
                bins=len(event.t),
                sky=event.sky,
                airmed=np.median(event.air),
                white_med=np.median(event.white),
                white_min=event.white.min(),
                white_max=event.white.max(),
                independent_peak_sigma=info**-0.5,
                **calc(a, b, s, True),
            )
        )
    save(pd.DataFrame(nights), "nights")
    ordered = sorted(news, key=lambda e: e.score(None, 100)[0], reverse=True)
    additions = []
    for strategy, order in [
        ("by_information", ordered),
        ("calendar", news),
        ("late", news[3:]),
    ]:
        for n in range(1, len(order) + 1):
            for tag, (a, b, s) in experiment(order[:n], None, 100, 50).items():
                additions.append(
                    dict(
                        strategy=strategy,
                        n=n,
                        case=tag,
                        cycle=int(order[n - 1].row.cycle),
                        date_added=order[n - 1].row.mid_cst,
                        **calc(a, b, s, True),
                    )
                )
    save(pd.DataFrame(additions), "increments")
    recovery = []
    for label, events in [(str(e.row.cycle), [e]) for e in news] + [
        ("seven", news),
        ("late", news[3:]),
    ]:
        for key, (a, b, s) in experiment(events, None, 100, 50).items():
            for desc, signals in [("compact", a), ("large", b)]:
                recovery.append(
                    dict(
                        visit=label,
                        case=key,
                        model=desc,
                        n=len(events),
                        amplitude=np.mean(signals),
                        sigma_obs=s,
                        mean_snr=np.mean(signals) / s,
                        detect3=ndtr(signals / s - 3).mean(),
                        detect5=ndtr(signals / s - 5).mean(),
                    )
                )
    save(pd.DataFrame(recovery), "pulse_detection")
    save(ideal_counts(ideal), "ideal")
    save(grid(ideal, news), "fixed")
    cases = []
    for selected, events in [
        ("seven", news),
        ("late", news[3:]),
        ("full_only", [e for e in news if e.row.priority == "full"]),
    ]:
        for r, c0 in SCENES:
            for curve in [False, True]:
                for row in injections(events, r, c0, curve=curve):
                    cases.append(dict(schedule=selected, **row))
    save(pd.DataFrame(cases), "injections")
    save(thresholds(seqs), "thresholds")
    # Reuse generated exposure curves in a predictive-shape sensitivity check.
    from shape import validate

    validate(news, models, calc, save)
    print("Photons m^-2 s^-1", photon)


def save(df, name):
    df.to_csv(HERE / (name + ".csv"), index=False, float_format="%.8g")
    print(name, len(df), flush=True)


if __name__ == "__main__":
    main()
