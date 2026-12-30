"""Velocity and intermediate astrometry checks at the two reported periods.

Each example uses a single circular ephemeris, the same reference-star
procedure, and a common physical orbit. Each mission gets its own five
sky coefficients. No mission's proper motion is used twice.
"""
from types import SimpleNamespace
from scipy.optimize import minimize_scalar
from pathlib import Path
import numpy as np
from select_stars import *
from case_inputs import HD, TAU
from projection import design, analyze, response, residual
from measure import GEO_PERIODS
from reduce import one, decode
from physical import nominal, angles, sky_matrix, ephemeris, dynamical, best_fixed

EPOCH = 2451545.0 + 17.5 * 365.25


def scalar(r):
    return SimpleNamespace(
        **{
            k: float(r[k])
            for k in ("P", "dP", "plx", "t0", "alpha", "node", "omega", "e", "inc", "K")
        }
    )


def hip(o):
    f = DATA / ("H%06d.d" % int(o["HIP"]))
    lines = f.read_text().splitlines()
    dt = np.loadtxt(f, comments="#")
    n0, nr = map(int, lines[8][1:].split()[-2:])
    assert len(dt) == n0 and (dt[:, -1] <= 0).sum() == nr
    v = dt[dt[:, -1] > 0]
    _, t, p, a, b, y, err = v.T
    X = np.stack([a, b, t * a, t * b, p], axis=1)
    assert np.linalg.norm(X.T @ (y / err ** 2)) < 0.5
    return (t + 1991.25 - 2017.5) * 365.25, X, y * 1000, err * 1000


def nights(sid, guard=True):
    if sid == HD:
        q = list(read(DATA / "hd_elodie.tsv"))
        return (
            np.array([float(r["t"]) - EPOCH for r in q]),
            np.array([float(r["rv"]) for r in q]),
            np.ones(len(q), int),
        )
    exp = list(read(DATA / "tau_espresso.tsv.gz"))
    center = np.median([float(r["rv"]) for r in exp])
    groups = collections.defaultdict(list)
    for r in exp:
        val, t = float(r["rv"]), float(r["t"])
        assert int(t) == int(r["night"])
        if not guard or abs(val - center) < 1000:
            groups[int(t)].append((t, val))
    n = np.array([len(z) for z in groups.values()])
    t, v = np.stack([np.median(z, axis=0) for z in groups.values()]).T
    assert n.sum() == 2078 - int(guard) and len(n) == 113
    return t - EPOCH, v, n


def floor(t, P, K):
    F = np.column_stack((np.cos(2 * np.pi * t / P), np.sin(2 * np.pi * t / P)))
    _, s, V = np.linalg.svd(F - F.mean(0), full_matrices=False)
    return K * s[-1] / np.sqrt(len(F))


def rms(a):
    return float(np.sqrt(np.mean(a * a)))


def velocity(o, t, y):
    # Keep orbital phase tied to the catalog, test both node signs.
    v = dynamical(t, ephemeris(o), o.plx, True) @ nominal(o)[4:] / o.K
    v = v - v.mean()
    z = y - y.mean()
    B = v @ z / (v @ v)
    s = rms(z - B * v) * np.sqrt(len(v) / (len(v) - 2) / (v @ v))
    low = floor(t, o.P, o.K)
    residuals = [rms(z - a * o.K * v) for a in [1, -1]]
    return dict(n=len(t), K=o.K, B=B, se=s, rms=rms(z), node_rms=residuals, minimum=low)


def season_check(o, t, y):
    # Remove one zero point in each observing season in a separate stress test.
    groups = np.floor((t + EPOCH - 2451649.5) / 365.25).astype(int)
    years = np.unique(groups)
    Z = (groups[:, None] == years[None, :]).astype(float)
    velocity_template = dynamical(t, ephemeris(o), o.plx, True) @ nominal(o)[4:] / o.K
    v = velocity_template - velocity_template.mean()
    z = y - y.mean()
    B = v @ z / (v @ v)
    residuals = z - B * v
    # Cluster sandwich with finite sample correction at fixed ephemeris.
    scores = (Z.T @ (v * residuals)) / (v @ v)
    G = len(years)
    N = len(t)
    se = np.linalg.norm(scores) * np.sqrt(G / (G - 1.0) * (N - 1.0) / (N - 2.0))

    def low(p, Q):
        mat = np.column_stack((np.cos(2 * np.pi * t / p), np.sin(2 * np.pi * t / p)))
        rem = mat - Q @ (Q.T @ mat)
        return (o.K * o.P / p) * np.linalg.svd(rem, compute_uv=False)[-1] / np.sqrt(N)

    def interval(H):
        Q = np.linalg.qr(H)[0]
        left, right = o.P - 2 * o.dP, o.P + 2 * o.dP
        vals = np.linspace(left, right, 501)
        floors = np.array([low(p, Q) for p in vals])
        candidates = [(floors[0], left), (floors[-1], right)]
        for i in range(1, len(vals) - 1):
            if floors[i - 1] >= floors[i] <= floors[i + 1]:
                test = minimize_scalar(
                    lambda p: low(p, Q), bounds=(vals[i - 1], vals[i + 1]), method="bounded"
                )
                if test.success:
                    candidates.append((test.fun, test.x))
        m, p = min(candidates)
        rem = y - Q @ (Q.T @ y)
        return dict(period=p, minimum=m, nominal=low(o.P, Q), measured=rms(rem))

    return dict(
        seasons=int(G), cluster_se=se, one_mean=interval(np.ones((N, 1))), per_season=interval(Z)
    )


def projection_check(D, orbit):
    # Report the sequential weighted RMS of a noise-free catalog template.
    answer = {}
    H = np.column_stack([D.X, np.ones(len(D.t))])
    for name, sigma in [("precision", D.sigma), ("equal", np.ones(len(D.t)))]:
        W = 1 / sigma
        u = orbit * W
        a = H * W[:, None]
        mean = lambda z: z - W * ((W @ z) / (W @ W))
        result = {}
        for n, key in [(4, "position_motion"), (5, "sky"), (6, "intercept")]:
            z = residual(a[:, :n], u)
            result[key] = np.linalg.norm(z) / np.linalg.norm(W)
            if n == 5:
                r = mean(z)
                d = mean(residual(a[:, :5], -W))
                result["centered_cosine"] = float(r @ d / np.linalg.norm(r) / np.linalg.norm(d))
        answer[name] = result
    return answer


def source(r):
    sid = r["source_id"]
    v = dict(r, run="case", interval="year", band=label(float(r["G"])))
    name = sid + ".csv.gz"
    rec, rows = one(v, decode(DATA / name, [sid])[sid], name)
    assert rec["status"] == "ok" and rec["count_delta"] == 0
    return design(rows), rec, rows


def block(code, t, X, y, sigma, o, free=False):
    V = code == "V"
    comp = dynamical(t, ephemeris(o), o.plx, V)
    B = comp if V else sky_matrix(comp, X[:, :2])
    local = np.s_[4:6] if V else np.s_[:4]
    if code == "G":
        # Establish one scale before comparing the two intercept choices.
        full = np.column_stack((X, np.ones(len(t)), B))
        resid = residual(full / sigma[:, None], y / sigma)
        scale = np.sqrt(resid @ resid / (len(t) - full.shape[1]))
        sigma = sigma * scale
        if free:
            X = np.column_stack((X, np.ones(len(t))))
    elif V:
        full = np.column_stack((X, B))
        resid = residual(full, y)
        sigma = np.full(len(t), np.sqrt(resid @ resid / (len(t) - full.shape[1])))
    q = residual(X / sigma[:, None], np.column_stack([y, B]) / sigma[:, None])
    F = np.zeros((len(t), 6))
    F[:, local] = q[:, 1:]
    return SimpleNamespace(
        key=code, F=F, y=q[:, 0], X=X, noise=sigma, obs=y, t=t, raw=B, local=local
    )


def joint(r, D, free):
    o = scalar(r)
    sid = r["source_id"]
    vt, vy, _ = nights(sid)
    blocks = [
        block("G", D.t, D.X, D.y, D.sigma, o, free),
        block("H", *hip(r), o),
        block("V", vt, np.ones((len(vt), 1)), vy, np.ones(len(vt)), o),
    ]
    A = np.vstack([b.F for b in blocks])
    z = np.concatenate([b.y for b in blocks])
    model, info = best_fixed(A, z, o)
    assert info["psd_check"] or (info["stationary"] < 1.0e-4 and info["repeats"] >= 2)
    assert abs(angles(nominal(o), o.P, o.e, o.plx)["K"] - o.K) < 1e-5
    qa = min([nominal(o), nominal(o, -1)], key=lambda x: np.linalg.norm(z - A @ x))
    info.update(angles(model, o.P, o.e, o.plx))
    info.update(
        gain=z @ z - np.linalg.norm(z - A @ model) ** 2,
        q=model.tolist(),
        published_gain=z @ z - np.linalg.norm(z - A @ qa) ** 2,
    )
    info["psd_check"] = bool(info["psd_check"])
    points = []
    curve = []
    for b in blocks:
        v = b.F @ model
        pred = b.F @ qa
        b0 = b.y * b.noise
        vv = v * b.noise
        pp = pred * b.noise
        info[b.key + "_N"] = len(v)
        info[b.key + "_gain"] = v @ (2 * b.y - v)
        info[b.key + "_noise"] = float(np.median(b.noise))
        if b.key == "V":
            true = b.raw @ model[b.local]
            ydisp = b.obs - b.obs.mean()
            catalog = b.raw @ qa[b.local]
            gamma, cat_gamma = true.mean(), catalog.mean()
            for p in np.linspace(0.0, 1.0, 401):
                row = dynamical(np.array([p * o.P]), ephemeris(o), o.plx, True)[0]
                curve.append(
                    dict(phase=p, joint=row @ model[4:] - gamma, nominal=row @ qa[4:] - cat_gamma)
                )
            pp = catalog - cat_gamma
            vv = true - gamma
            b0 = ydisp
        for i in range(len(v)):
            points.append(
                dict(
                    block=b.key,
                    t=b.t[i],
                    phase=(b.t[i] / o.P) % 1,
                    observed=b0[i],
                    sigma=b.noise[i],
                    nominal=pp[i],
                    joint=vv[i],
                )
            )
    return info, points, curve


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, np.generic):
        return x.item()
    return x


def run():
    result = {}
    for r in read(DATA / "case_elements.tsv"):
        sid = r["source_id"]
        o = scalar(r)
        assert o.e == 0
        D, rec, rows = source(r)
        prefix = "tau" if sid == TAU else "hd"
        save(OUT / (prefix + "_visits.tsv"), rows)
        orbit = sky_matrix(dynamical(D.t, ephemeris(o), o.plx), D.X[:, :2]) @ nominal(o)[:4]
        stats = {metric: analyze(D, orbit, metric) for metric in ("precision", "equal", "rho50")}
        stats["coverage"] = rec
        stats["template_rms"] = projection_check(D, orbit)
        t, y, n = nights(sid)
        stats["rv"] = velocity(o, t, y)
        stats["rv"]["exposures"] = n.sum()
        stats["name"] = r["label"]
        stats["period"] = o.P
        if sid == TAU:
            assert abs(stats["precision"]["C"] - 0.75929) < 0.0003
            assert abs(stats["rv"]["B"] - 0.20126) < 1.0e-4
            assert abs(stats["rv"]["minimum"] - 20.63) < 0.01
            stats["all_exposures"] = velocity(o, *nights(sid, False)[:2])
            stats["season"] = season_check(o, t, y)
            print("Season test", stats["season"], "projection", stats["template_rms"])
            d = response(D, GEO_PERIODS)
            save(OUT / "tau_power.tsv", [dict(period=p, power=x) for p, x in zip(GEO_PERIODS, d)])
            stats["power385"] = d[GEO_PERIODS == 385.2].item()
            stats["power365"] = d[GEO_PERIODS == 365.25].item()
            save(OUT / "tau_track.tsv", [dict(day=t, projected_uas=v) for t, v in zip(D.t, orbit)])
        print(
            prefix,
            "C",
            stats["precision"]["C"],
            "loss",
            stats["precision"]["power"],
            "b",
            stats["precision"]["offset"],
            "s",
            stats["precision"]["scale"],
            "scale_free",
            stats["precision"]["free_scale"],
            "velocity",
            stats["rv"],
        )
        for name, free in [("baseline", False), ("intercept", True)]:
            fit, pts, curve = joint(r, D, free)
            stats[name] = fit
            print(
                prefix,
                name,
                {
                    k: fit[k]
                    for k in [
                        "K",
                        "alpha_mas",
                        "inc",
                        "gain",
                        "G_gain",
                        "H_gain",
                        "V_gain",
                        "psd_check",
                    ]
                },
            )
            save(OUT / (prefix + "_" + name + "_data.tsv"), pts)
            save(OUT / (prefix + "_" + name + "_curve.tsv"), curve)
        result[prefix] = stats
    dump(OUT / "cases.json", clean(result))


if __name__ == "__main__":
    run()
