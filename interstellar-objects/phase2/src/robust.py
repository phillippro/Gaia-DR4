"""Independent CCD fits and exact finite-mixture evidences conditional on the preliminary positions."""

from common import *
from scipy.special import logsumexp, ndtr
from scipy.optimize import brentq
import itertools

M = 206264806.24709636


def project(a):
    t = (a.epoch.to_numpy() - a.epoch.iloc[0]) * 86400
    u = vec(a.ra.to_numpy(), a.dec.to_numpy())
    v = vec(a.ra.to_numpy() + 90, np.zeros(len(a)))
    angle = np.radians(np.mean(a.position_angle_scan))
    e = v[0] * np.sin(angle) + np.cross(u[0], v[0]) * np.cos(angle)
    al = (u - u[0]) @ e * M
    # Project the same celestial AL vector onto each CCD local tangent basis.
    coeff = np.stack((v @ e, np.cross(u, v) @ e), 1)
    sx, sy, corr = [
        a[k].to_numpy()
        for k in ["ra_error_random", "dec_error_random", "ra_dec_correlation_random"]
    ]
    COV = np.stack([sx**2, sx * sy * corr, sx * sy * corr, sy**2], 1).reshape(-1, 2, 2)
    var = np.einsum("ij,ijk,ik->i", coeff, COV, coeff)
    return t, al, var, np.linalg.eigvalsh(COV)[:, 0], e


def wls(t, y, var):
    w = 1 / var
    x = t - np.average(t, weights=w)
    b = (x * w) @ y / ((x * w) @ x)
    return b, ((x * w) @ x) ** -0.5


def mixture(t, y, var, floor=3, eps=0.03, inflate=10):
    # Exact enumeration of per-CCD Gaussian scale mixtures. A common transit
    # shift cancels under a flat intercept marginalization in every hypothesis.
    label = np.array(list(itertools.product([0, 1], repeat=len(t))))
    V = (var + floor**2) * np.where(label, inflate**2, 1.0)
    w = 1 / V
    s = w.sum(1)
    x = t - (w @ t / s)[:, None]
    Y = y - (w @ y / s)[:, None]
    prec = (w * x * x).sum(1)
    b = (w * x * Y).sum(1) / prec
    chi = (w * (Y - b[:, None] * x) ** 2).sum(1)
    logmass = np.where(label, np.log(eps), np.log1p(-eps)).sum(1) - 0.5 * (
        np.log(V).sum(1) + np.log(s) + chi + np.log(prec)
    )
    return b, 1 / prec, logmass, label


def density(u, var):
    return -0.5 * (u * u / var + np.log(2 * np.pi * var))


def summarize(q, width=15.0):
    b, v, l, labels = q
    z0 = logsumexp(l + density(b, v))
    lw = l + density(b, v + width**2)
    z1 = logsumexp(lw)
    p = np.exp(lw - z1)
    mean = b * width**2 / (v + width**2)
    sd = np.sqrt(v * width**2 / (v + width**2))

    def cdf(t):
        return p @ ndtr((t - mean) / sd)

    def quant(r):
        return brentq(
            lambda x: cdf(x) - r, mean.min() - 12 * sd.max(), mean.max() + 12 * sd.max()
        )

    return dict(
        lo=quant(0.025),
        slope=quant(0.5),
        hi=quant(0.975),
        logBF=(z1 - z0) / np.log(10),
        p_sign=min(cdf(0), 1 - cdf(0)),
        outprob=p @ labels,
    )


def joint(mixes, expected, directions, times, span, extra=0.25, width=15):
    # Linked conditional velocity prior. A common isotropic angular acceleration
    # changes sign about the midpoint; SM endpoint error projects onto all ALs.
    z = np.array(
        [
            [logsumexp(l + density(b, v)), logsumexp(l + density(b, v + width**2))]
            for b, v, l, _ in mixes
        ]
    )
    if len(z) < 2:
        return dict(
            model="single_only", logBF_free_static=(z[0, 1] - z[0, 0]) / np.log(10)
        )
    n = len(z)
    h = np.asarray(times) / (span / 2)
    D = np.stack(directions)
    A = D @ D.T
    cov = (extra**2 * np.outer(h, h) + 2 * (150 / span) ** 2) * A + np.eye(n) * 0.05**2
    idx = np.indices(tuple(len(m[0]) for m in mixes)).reshape(n, -1)
    d = np.column_stack([m[0][i] for i, m in zip(idx, mixes)]) - expected
    V = np.broadcast_to(cov, (len(d), n, n)).copy()
    V[:, np.arange(n), np.arange(n)] += np.column_stack(
        [m[1][i] for i, m in zip(idx, mixes)]
    )
    ll = sum(m[2][i] for i, m in zip(idx, mixes)) - 0.5 * (
        np.linalg.slogdet(V)[1]
        + np.einsum("ij,ij->i", d, np.linalg.solve(V, d[..., None])[..., 0])
        + n * np.log(2 * np.pi)
    )
    models = list(itertools.product([0, 1], repeat=n))
    other = np.array([z[np.arange(n), bits].sum() for bits in models])
    scores = np.r_[
        other[0],
        logsumexp(ll),
        logsumexp(other[1:-1]) - np.log(len(other) - 2),
        other[-1],
    ]
    names = ["static", "linked", "mixed", "independent"]
    out = dict(model=names[np.argmax(scores)])
    out.update({"p_" + k: x for k, x in zip(names, np.exp(scores - logsumexp(scores)))})
    out["logBF_split_link"] = (
        logsumexp(scores[[0, 2, 3]]) - np.log(3) - scores[1]
    ) / np.log(10)
    return out


def analyze():
    raw = pd.read_parquet(B / "data" / "ccd.parquet")
    raw = raw[raw.source_id.isin(ids)].sort_values("epoch")
    raw.to_csv(R / "all_ccds.csv", index=False)
    archive = pd.read_csv(B / "results" / "motion.csv").set_index("transit_id")
    points = []
    slopes = []
    los = []
    mods = []
    strict = []
    for sid in ids:
        g = sel.query("source_id==@sid").sort_values("epoch")
        span = np.ptp(g.epoch) * 86400
        mid = g.epoch.min() + span / 172800
        vectors = vec(g.ra.values, g.dec.values)
        rate = (vectors[-1] - vectors[0]) * M / span
        design = []
        ex = []
        directions = []
        times = []
        usable = []
        for row in g.itertuples():
            a = raw[raw.transit_id == row.tid]
            x = a[a.astrometric_outcome_ccd == 1]
            rec = dict(
                source_id=sid,
                visit=row.visit,
                tid=row.tid,
                utc=row.utc,
                raw=len(a),
                n=len(x),
                G=a.g_mag.iloc[0] if len(a) else np.nan,
            )
            if len(a):
                rec.update(
                    astro_flag=int(a.astrometric_outcome_transit.iloc[0]),
                    photo_flag=int(a.spectrophotometric_outcome_transit.iloc[0]),
                )
            if len(x) < 2:
                slopes.append(rec)
                continue
            t, y, var, ev, e = project(x)
            b, err = wls(t, y, ev + 9)
            std, se = wls(t, y, var + 9)
            old = archive.loc[row.tid]
            assert abs(b - old.observed_al) < 0.0002 and abs(err - old.err_al) < 0.0002
            chain = rate @ e
            usable.append(len(x) >= 3 and np.ptp(t) >= 9 and rec["astro_flag"] == 1)
            ex.append(chain)
            directions.append(e)
            times.append((x.epoch.mean() - mid) * 86400)
            design.append((t, y, var))
            rec.update(
                span_s=np.ptp(t),
                original=b,
                original_se=err,
                projected=std,
                proj_se=se,
                chain=chain,
                sm_sigma=np.sqrt(2) * 150 / span,
            )
            for fl in (1, 3, 6, 10):
                o = summarize(mixture(t, y, var, fl))
                op = o.pop("outprob")
                if fl == 3:
                    rec.update(o)
                    for i, r in enumerate(x.itertuples()):
                        points.append(
                            dict(
                                source_id=sid,
                                visit=row.visit,
                                tid=row.tid,
                                obs=r.observation_id,
                                t=t[i],
                                y=y[i],
                                sigma=np.sqrt(var[i] + 9),
                                prob_out=op[i],
                            )
                        )
                else:
                    rec.update(
                        {
                            key + str(fl): o[key]
                            for key in ["slope", "logBF", "lo", "hi"]
                        }
                    )
            if len(x) > 2:
                l = []
                for i, r in enumerate(x.itertuples()):
                    use = np.arange(len(x)) != i
                    a0 = summarize(mixture(t[use], y[use], var[use]))
                    a0.pop("outprob")
                    los.append(
                        dict(
                            source_id=sid,
                            visit=row.visit,
                            tid=row.tid,
                            excluded=r.observation_id,
                            remaining=sum(use),
                            **a0,
                        )
                    )
                    l.append(a0)
                rec.update(
                    loo_min=min(z["slope"] for z in l),
                    loo_max=max(z["slope"] for z in l),
                    loo_min_logBF=min(z["logBF"] for z in l),
                    loo_same_sign=all(
                        z["lo"] * z["hi"] > 0 and z["slope"] * rec["slope"] > 0
                        for z in l
                    ),
                )
            slopes.append(rec)
        for fl, extra, width in [
            (3, 0.25, 15),
            (1, 0.25, 15),
            (6, 0.25, 15),
            (10, 0.25, 15),
            (3, 1, 15),
            (3, 3, 15),
            (3, 0.25, 5),
            (3, 0.25, 40),
        ]:
            mix = [mixture(*args, floor=fl) for args in design]
            if not all(usable):
                take = lambda a: [v for v, k in zip(a, usable) if k]
                strict.append(
                    dict(
                        source_id=sid,
                        floor=fl,
                        bend=extra,
                        width=width,
                        **joint(
                            take(mix),
                            take(ex),
                            take(directions),
                            take(times),
                            span,
                            extra,
                            width,
                        ),
                    )
                )
            mods.append(
                dict(
                    source_id=sid,
                    floor=fl,
                    bend=extra,
                    width=width,
                    **joint(mix, ex, directions, times, span, extra, width),
                )
            )
    for nm, v in zip(
        ["strict", "points", "slopes", "loo", "models"],
        [strict, points, slopes, los, mods],
    ):
        pd.DataFrame(v).to_csv(R / (nm + ".csv"), index=False)
    print(
        pd.DataFrame(slopes)[
            [
                "source_id",
                "visit",
                "n",
                "slope",
                "lo",
                "hi",
                "logBF",
                "loo_min",
                "loo_max",
                "loo_same_sign",
                "logBF6",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(pd.DataFrame(mods).iloc[::8].round(4).to_string(index=False))


if __name__ == "__main__":
    analyze()
