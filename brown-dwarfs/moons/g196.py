"""Independent Gaia check of the tentative G 196-3 B signal from 2014.

The 228.46 +/-14 day search region is from section 5.5 and Fig. 16 of
https://arxiv.org/pdf/1406.1345#page=14 . No infrared points enter the fit.
"""
import numpy as np
import pandas as pd

from epochs import design
from physical import semiaxis
from search import Scan, angular, score, tail, wave
from survey import NOISE, draw

ID = "824017070904063488"
P, WIDTH = 228.46, 14.0


def statistic(fraction, df, k):
    if k == 4:
        return score(fraction, df)
    if k == 2:
        return -((df - 2) * 0.5) * np.log10(1 - np.clip(fraction, 0.0, 1 - 1e-14))
    raise ValueError("Expected one or two coordinates")


def fits(s, periods, k):
    a = np.array([wave(s.data, p)[:, :k] / s.sigma[:, None] for p in periods])
    v = a - s.q @ (s.q.T @ a)
    q, r = np.linalg.qr(v)
    bank = q.transpose(0, 2, 1)
    covmap = np.linalg.solve(r, bank)
    c = covmap @ s.z
    gain = ((bank @ s.z) ** 2).sum(axis=1)
    east = np.hypot(c[:, 0], c[:, 1])
    full = angular(c) if k == 4 else east
    return bank, covmap, east, full, statistic(gain / s.chi, s.df0, k)


def simulations(s, bank, covmap, noise):
    nf, k, n = bank.shape
    dirs = [m.reshape(-1, n) for m in (bank, covmap)]
    results = []
    for i in range(0, noise.shape[1], 256):
        z = s.resid(noise[:, i : i + 256])
        b, a = [(x @ z).reshape(nf, k, -1) for x in dirs]
        chi = (z * z).sum(axis=0)
        stat = statistic((b * b).sum(axis=1) / chi, s.df0, k)
        east = np.hypot(a[:, 0], a[:, 1])
        full = semiaxis(a.transpose(0, 2, 1)) if k == 4 else east
        results.append(
            np.array([stat[nf // 2], stat.max(axis=0), east.max(axis=0), full.max(axis=0)])
        )
    return np.hstack(results)


def test(samples, shared, out, count=9999):
    d = samples[ID][0]
    period = P + np.linspace(-WIDTH, WIDTH, 257)
    mid = len(period) // 2
    summaries, band = [], []
    for label, x in [
        ("baseline", design(d)),
        ("scan harmonic 3", design(d, harmonics=True)),
        ("linear motion", design(d, 1)),
    ]:
        s = Scan(d, x, build=False)
        for k in (4, 2):
            bank, covmap, east, full, stat = fits(s, period, k)
            j = int(stat.argmax())
            r = dict(
                source_id=ID,
                variant=label,
                axes=k // 2,
                n=len(d),
                n_null=count,
                period=P,
                half_width=WIDTH,
                fixed_score=stat[mid],
                fixed_east_mas=east[mid],
                fixed_alpha_mas=full[mid],
                peak_d=period[j],
                peak_score=stat[j],
                peak_east_mas=east[j],
                peak_alpha_mas=full[j],
                max_east_mas=east.max(),
                max_alpha_mas=full.max(),
            )
            for kind in NOISE:
                z = draw(s, ID, shared[ID], kind, count, stage=47)
                null = simulations(s, bank, covmap, z)
                r[kind + "_fixed_fap"] = tail(null[0], stat[mid])
                r[kind + "_band_fap"] = tail(null[1], stat[j])
                # Triangle inequality, maximum error norm on a discrete band.
                # A diagnostic upper envelope conditional on the noise model.
                for name, vec, q in [("east", east, null[2]), ("alpha", full, null[3])]:
                    upper = vec.max() + np.quantile(q, 0.95, method="higher")
                    r[kind + "_" + name + "_upper95_mas"] = upper
            summaries.append(r)
            band.append(
                pd.DataFrame(
                    dict(
                        variant=label,
                        axes=k // 2,
                        period_d=period,
                        score=stat,
                        east_mas=east,
                        alpha_mas=full,
                    )
                )
            )
    pd.DataFrame(summaries).to_csv(out / "g196_test.csv", index=False, float_format="%.10g")
    pd.concat(band).to_csv(out / "g196_band.csv", index=False, float_format="%.10g")
    print("G 196-3 B", summaries[0], flush=True)
