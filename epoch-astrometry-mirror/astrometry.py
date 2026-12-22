"""Quick-look Gaia DR4 AL fits. Read-only, no server or catalogue dependencies."""

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

YEAR = 365.25
REF = 7.5 * YEAR  # J2017.5 TCB in days since J2010.0.
PARAM = ("dalpha_star_mas", "ddelta_mas", "parallax_mas", "pmra_masyr", "pmdec_masyr")
MODEL = "dr4-al-1"
TAU = 2 * np.pi
DAY_NS = 86400 * 10**9
COLS = [
    "source_id",
    "transit_id",
    "ra0",
    "dec0",
    "obs_time_tcb",
    "obs_time_bary_corr",
    "scan_pos_angle",
    "parallax_factor_al",
    "centroid_pos_al",
    "centroid_pos_error_al",
    "used_by_agis_al",
]


class FitError(ValueError):
    """Expected data or parameter problem. Safe to show in the student UI."""


def settings(args):
    cfg = dict(
        selection="agis",
        method="huber",
        threshold=2.5,
        floor=0.10,
        pmin=20.0,
        pmax=2000.0,
        seed=0.0,
    )
    if set(args) - set(cfg):
        raise FitError("未知分析选项。")
    cfg.update(args)
    if cfg["method"] not in ("none", "huber", "clip") or cfg["selection"] not in (
        "agis",
        "af",
    ):
        raise FitError("无效的测量选择或离群点处理。")
    for k in ("threshold", "floor", "pmin", "pmax", "seed"):
        try:
            cfg[k] = float(cfg[k])
        except (TypeError, ValueError, OverflowError):
            raise FitError("请输入有效数字。") from None
        if not math.isfinite(cfg[k]):
            raise FitError("参数必须为有限值。")
    if not 1.5 <= cfg["threshold"] <= 10 or not 0 <= cfg["floor"] <= 10:
        raise FitError("阈值应在 1.5–10 之间，噪声下限应在 0–10 mas 之间。")
    if not 2 <= cfg["pmin"] < cfg["pmax"] <= 5000 or cfg["pmax"] < 1.02 * cfg["pmin"]:
        raise FitError("周期范围为 2–5000 天，上限至少比下限大 2%。")
    if cfg["seed"] and not cfg["pmin"] <= cfg["seed"] <= cfg["pmax"]:
        raise FitError("指定的轨道初值必须在搜索范围内。")
    return cfg


@dataclass
class Series:
    sid: str
    ra: float
    dec: float
    ids: list
    nccd: np.ndarray
    time: np.ndarray
    east: np.ndarray
    north: np.ndarray
    pf: np.ndarray
    y: np.ndarray
    sig: np.ndarray
    original: int

    def design(self):
        dt = self.time / YEAR
        return np.column_stack(
            (self.east, self.north, self.pf, self.east * dt, self.north * dt)
        )


def valid(x):
    return x is not None and math.isfinite(x)


def collapse(table, cfg):
    """Weighted AF transit means. Each transit contributes one datum to the fits."""
    if not set(COLS) <= set(table.column_names) or not table.num_rows:
        raise FitError("缺少 DR4 天测列或没有过境记录。")
    if table.num_rows > 1500:
        raise FitError("超过在线分析的 1500 次过境上限，请导出 Parquet 离线处理。")
    rows = table.select(COLS).to_pylist()
    if len({r["source_id"] for r in rows}) != 1 or len(
        {r["transit_id"] for r in rows}
    ) != len(rows):
        raise FitError("需要单源数据，且不能含有重复过境。")
    grouped = []
    for row in rows:
        pf, corr = row["parallax_factor_al"], row["obs_time_bary_corr"]
        if not (valid(pf) and valid(corr)):
            continue
        obs = []
        for i, t in enumerate(row["obs_time_tcb"] or []):
            if not 1 <= i <= 9 or not valid(t):
                continue  # exclude SM

            def pick(key):
                v = row[key] or []
                return v[i] if i < len(v) else None

            if cfg["selection"] == "agis" and pick("used_by_agis_al") is not True:
                continue
            y, err, theta = map(
                pick, ("centroid_pos_al", "centroid_pos_error_al", "scan_pos_angle")
            )
            if not all(map(valid, (y, err, theta))) or err <= 0:
                continue
            th = math.radians(theta)
            obs.append(
                (
                    (t + float(corr)) / DAY_NS - REF,
                    math.sin(th),
                    math.cos(th),
                    y,
                    1 / err**2,
                )
            )
        if not obs:
            continue
        v = np.array(obs)
        w = v[:, 4]
        t, east, north, y = np.average(v[:, :4], axis=0, weights=w)
        sig = math.sqrt(1 / w.sum() + cfg["floor"] ** 2)
        grouped.append((t, str(row["transit_id"]), len(v), east, north, pf, y, sig))
    if len(grouped) < 8:
        raise FitError(
            f"仅有 {len(grouped)} 次可用过境。五参数快检至少需要 8 次，请核对 AGIS 筛选或导出原片。"
        )
    t, ids, n, e, b, pf, y, s = zip(*sorted(grouped))
    return Series(
        str(rows[0]["source_id"]),
        rows[0]["ra0"],
        rows[0]["dec0"],
        list(ids),
        np.array(n),
        *map(np.array, (t, e, b, pf, y, s)),
        len(rows),
    )


def solve(a, y, w):
    sw = np.sqrt(w)
    x = a * sw[:, None]
    co, _, rank, s = np.linalg.lstsq(x, y * sw, rcond=1e-10)
    if rank < a.shape[1] or s[-1] / s[0] < 1e-9:
        raise FitError("扫描方向或时间覆盖不足，模型不满秩或病态。")
    resid = y - a @ co
    chi = float(w @ np.square(resid))
    return co, resid, chi, float(s[0] / s[-1])


def robust(series, cfg):
    """Huber IRLS or explicit clipping. Freeze the weights after the null fit."""
    a = series.design()
    y, s = series.y, series.sig
    base = 1 / s**2
    factor = np.ones(len(y))
    raw = solve(a, y, base)
    converged = False
    for it in range(30):
        fit = solve(a, y, base * factor)
        z = fit[1] / s
        u = z[factor > 0]
        scale = max(1.0, 1.4826 * float(np.median(np.abs(u - np.median(u)))))
        rel = np.abs(z) / (cfg["threshold"] * scale)
        f = np.ones(len(y))
        if cfg["method"] == "huber":
            f = 1 / np.maximum(1.0, rel)
        elif cfg["method"] == "clip":
            f = factor * (rel <= 1)
        if np.count_nonzero(f) < 8:
            raise FitError("剔除后不足 8 次过境，请增大阈值或改用 Huber。")
        if np.max(np.abs(f - factor)) < 1e-6:
            converged = True
            factor = f
            break
        factor = f
    w = factor * base
    return solve(a, y, w), raw, w, factor, scale, converged


def spectrum(s, w, pmin, pmax):
    """Generalized floating-mean residual LS and scan-projected astrometric LS."""
    a = s.design()
    sw = np.sqrt(w)
    good = w > 0
    baseline = float(np.ptp(s.time[good]))
    lo, hi = 1 / pmax, 1 / pmin
    n = max(80, math.ceil(8 * baseline * (hi - lo)) + 1)
    if n > 10000:
        raise FitError("频率点过多，请缩小周期范围。")
    freqs = np.linspace(lo, hi, n)
    # Project the nuisance columns out of BOTH data and trial harmonics.
    q = np.linalg.qr(a * sw[:, None], mode="reduced")[0]
    r = s.y * sw
    r -= q @ (q.T @ r)
    mu = sw / np.linalg.norm(sw)
    scalar = r - mu * (mu @ r)
    if r @ r < 1e-16 or scalar @ scalar < 1e-16:
        raise FitError("残差接近零，无法定义相对功率。")

    def power(x, proj, y):
        z = x * sw[None, :, None]
        z -= proj @ (proj.T @ z)
        u, sv, _ = np.linalg.svd(z, full_matrices=False)
        g = np.sum(np.square(u.transpose(0, 2, 1) @ y), axis=1) / (y @ y)
        return np.where(sv[:, -1] > 1e-8 * sv[:, 0], np.clip(g, 0, 1), 0)

    chunks = []
    for j in range(0, n, 128):
        ph = TAU * freqs[j : j + 128, None] * s.time[None, :]
        c, b = np.cos(ph), np.sin(ph)
        projected = np.stack((s.east * c, s.east * b, s.north * c, s.north * b), axis=2)
        chunks.append(
            np.column_stack(
                (
                    power(projected, q, r),
                    power(np.stack((c, b), axis=2), mu[:, None], scalar),
                )
            )
        )
    return freqs, np.vstack(chunks)


def peaks(freqs, power, span, n=5):
    loc = np.flatnonzero(
        (power >= np.r_[-1, power[:-1]]) & (power >= np.r_[power[1:], -1])
    )
    result = []
    for i in loc[np.argsort(-power[loc])]:
        if all(abs(freqs[i] - freqs[h]) * span >= 0.75 for h in result):
            result.append(int(i))
        if len(result) >= n:
            break
    return [
        dict(
            period_d=float(1 / freqs[i]),
            power=float(power[i]),
            edge=i in (0, len(freqs) - 1),
        )
        for i in result
    ]


def eccentric_anomaly(mean, e):
    """Solve Kepler's equation for elliptic orbits, 0 <= e <= 0.95."""
    m = (mean + np.pi) % TAU - np.pi
    E = m + 0.85 * e * np.sign(m)
    for _ in range(18):
        delta = (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        E -= delta
        if np.max(abs(delta)) < 2e-13:
            break
    if np.max(abs(E - e * np.sin(E) - m)) > 1e-10:
        raise FitError("开普勒方程未收敛。")
    return E


def orbit_design(s, period, e, phase):
    E = eccentric_anomaly(TAU * s.time / period + phase, e)
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    # North = A X + F Y, east = B X + G Y.
    return np.column_stack((s.north * x, s.east * x, s.north * y, s.east * y))


def elements(beta):
    A, B, F, G = beta
    m = np.array([[A, F], [B, G]])
    a = np.linalg.svd(m, compute_uv=False)[0]
    if a < 1e-12:
        raise FitError("轨道振幅过小。")
    cosi = float(np.clip((A * G - B * F) / a**2, -1.0, 1.0))
    plus = math.atan2(B - F, A + G)
    minus = math.atan2(B + F, A - G)
    node = (plus + minus) / 2 % np.pi
    peri = (plus - node) % TAU
    return dict(
        a_mas=float(a),
        i_deg=math.degrees(math.acos(cosi)),
        node_deg=math.degrees(node),
        omega_deg=math.degrees(peri),
        ABFG_mas=beta.tolist(),
    )


def search(s, w, span, cfg, top):
    """Variable projection: three nonlinear elements, nine linear coefficients."""
    low, high = span / cfg["pmax"], span / cfg["pmin"]
    chosen = cfg["seed"]
    seeds = [chosen] if chosen else [r["period_d"] for r in top[:4]]
    if not chosen and seeds:
        seeds.extend([seeds[0] / 2, seeds[0] * 2])
    trials = []
    sw = np.sqrt(w)
    a = s.design()

    def matrix(v):
        return np.column_stack((a, orbit_design(s, span / v[0], v[1], v[2])))

    def objective(v):
        X = matrix(v) * sw[:, None]
        yy = s.y * sw
        co, _, rank, _ = np.linalg.lstsq(X, yy, rcond=1e-10)
        return X @ co - yy if rank == 9 else np.full(len(yy), 1e10)

    for seed in seeds:
        center = span / seed
        if center < low - 1e-9 or center > high + 1e-9:
            continue
        lo = max(low, center - 0.70, center * 0.65)
        hi = min(high, center + 0.70, center * 1.45)
        if hi <= lo:
            continue
        for e, phase in ((0.06, 0.0), (0.5, 2.1), (0.72, 4.2)):
            res = least_squares(
                objective,
                [np.clip(center, lo, hi), e, phase],
                bounds=([lo, 0, -TAU], [hi, 0.95, 2 * TAU]),
                max_nfev=70,
                ftol=1e-8,
                xtol=1e-8,
            )
            if not res.success:
                continue
            v = res.x
            try:
                beta, r, chi, cond = solve(matrix(v), s.y, w)
                elem = elements(beta[5:])
            except FitError:
                continue
            trials.append(
                (chi, v, beta, r, cond, elem, seed, min(v[0] - lo, hi - v[0]) < 1e-4)
            )
    if not trials:
        raise FitError("未找到收敛且满秩的轨道。请调整搜索范围。")
    trials.sort(key=lambda t: t[0])
    chi, v, beta, r, cond, elem, seed, edge = trials[0]
    P = span / v[0]
    phase = v[2] % TAU
    other = []
    for candidate in trials[1:]:
        f = candidate[1][0]
        if abs(f - v[0]) > 0.2 and all(
            abs(span / item["period_d"] - f) > 0.2 for item in other
        ):
            other.append(
                dict(period_d=float(span / f), delta_chi2=float(candidate[0] - chi))
            )
        if len(other) >= 3:
            break
    return dict(
        **elem,
        period_d=float(P),
        ecc=float(v[1]),
        mean_anomaly_deg=math.degrees(phase),
        peri_tcb_days=float(REF - P * phase / TAU),
        chi2=chi,
        condition=cond,
        edge=bool(edge),
        initial_period_d=float(seed),
        cycles=float(v[0]),
        alternatives=other,
        joint_five=beta[:5].tolist(),
    ), r


def wrms(y, w):
    return float(np.sqrt((y * y) @ w / w.sum()))


def analyze(s, cfg):
    fit, raw, w, factor, scale, converged = robust(s, cfg)
    beta, r, chi, cond = fit
    good = w > 0
    n = int(good.sum())
    span = float(np.ptp(s.time[good]))
    normal = s.design() * np.sqrt(w)[:, None]
    inv = np.linalg.pinv(normal, rcond=1e-10)
    cov = inv @ inv.T * max(1.0, chi / (n - 5))
    warning = []
    if not converged:
        warning.append("稳健权重未完全收敛。请与不降权结果比较。")
    if cond > 1e4:
        warning.append("五参数矩阵接近退化，建议检查扫描方向和观测跨度。")
    if cfg["selection"] == "af":
        warning.append("包含未被 AGIS 采用的 AF 测量，请核查质量标记。")
    if beta[2] <= 0:
        warning.append("五参数视差非正，不可直接反演距离。")
    out = dict(
        model=MODEL,
        source_id=s.sid,
        ra0=s.ra,
        dec0=s.dec,
        epoch=2017.5,
        config=cfg,
        span_d=span,
        original=s.original,
        n=len(s.time),
        used=n,
        af=int(s.nccd.sum()),
        scale=scale,
        down=int(np.sum((factor > 0) & (factor < 0.999999))),
        removed=int(np.sum(~good)),
        names=list(PARAM),
        five=beta.tolist(),
        error=np.sqrt(np.diag(cov)).tolist(),
        cov=cov.tolist(),
        raw_five=raw[0].tolist(),
        raw_wrms=wrms(raw[1], 1 / s.sig**2),
        wrms=wrms(r, w),
        chi2=chi,
        reduced_chi2=chi / (n - 5),
        condition=cond,
        warnings=warning,
        periodogram=[],
        projected_peaks=[],
        scalar_peaks=[],
        orbit=None,
    )
    resid_orb = [None] * len(s.time)
    try:
        if n < 15 or span <= 0:
            raise FitError("有效过境不足 15 次或无时间跨度，仅返回五参数。")
        f, p = spectrum(s, w, cfg["pmin"], cfg["pmax"])
        out["periodogram"] = np.column_stack((1 / f, p)).tolist()
        for j, name in enumerate(("projected_peaks", "scalar_peaks")):
            out[name] = peaks(f, p[:, j], span)
        if n < 24:
            raise FitError("有效过境不足 24 次，跳过 12 参数轨道。")
        orb, ro = search(s, w, span, cfg, out["projected_peaks"])
        out["orbit"] = orb
        orb.update(
            wrms=wrms(ro, w), delta_bic=float(chi - orb["chi2"] - 7 * math.log(n))
        )
        resid_orb = ro.tolist()
        if orb["delta_bic"] < 10:
            warning.append("轨道相对五参数的 ΔBIC 不足 10，未提供强模型偏好。")
        if orb["edge"]:
            warning.append("周期触及局部搜索边界，请改变初值或扩大范围。")
        if orb["cycles"] < 2:
            warning.append("覆盖不足两个周期，长周期弧段与自行可能混淆。")
        if abs(1 / orb["period_d"] - 1 / YEAR) * span < 1:
            warning.append("接近一年频率，轨道与年周视差容易混淆。")
        if orb["ecc"] > 0.9:
            warning.append("高偏心率解接近上限，请检查近心点覆盖和离群点。")
        if orb["ecc"] < 0.03:
            warning.append("近圆轨道的近心点时刻和近心角不稳定。")
        if abs(math.sin(math.radians(orb["i_deg"]))) < 0.1:
            warning.append("近面向轨道，节点和近心角不稳定。")
        if orb["alternatives"] and orb["alternatives"][0]["delta_chi2"] < 10:
            warning.append("存在拟合质量接近的其他周期，请比较不同峰。")
    except FitError as exc:
        warning.append(str(exc))
    out["columns"] = [
        "transit_id",
        "tcb_bary_days_since_j2010",
        "n_af",
        "al_mas",
        "sigma_mas",
        "weight_factor",
        "residual_5p_mas",
        "residual_orbit_mas",
        "east_factor",
        "north_factor",
        "parallax_factor_al",
    ]
    out["rows"] = [
        [
            s.ids[k],
            float(s.time[k] + REF),
            int(s.nccd[k]),
            float(s.y[k]),
            float(s.sig[k]),
            float(factor[k]),
            float(r[k]),
            resid_orb[k],
            float(s.east[k]),
            float(s.north[k]),
            float(s.pf[k]),
        ]
        for k in range(len(s.time))
    ]
    return out


def run(table, **options):
    cfg = settings(options)
    return analyze(collapse(table, cfg), cfg)


def predictive_check(series, cfg):
    """Use the earlier 75 percent only. Never clip the prediction residuals."""
    from dataclasses import fields

    cut = int(0.75 * len(series.y))
    if cut < 24:
        return {"message": "时间留出检验至少需要 32 次有效过境。"}

    def take(v):
        return v[:cut] if isinstance(v, (list, np.ndarray)) else v

    train = Series(**{f.name: take(getattr(series, f.name)) for f in fields(series)})
    train.original = cut
    try:
        d = analyze(train, cfg)
    except FitError:
        return {"message": "前段数据不足以独立求解。"}
    k = d["orbit"]
    if k is None:
        return {"message": "前段轨道没有收敛或过境不足。"}
    pred5 = series.design() @ d["five"]
    pred = (
        series.design() @ k["joint_five"]
        + orbit_design(
            series, k["period_d"], k["ecc"], math.radians(k["mean_anomaly_deg"])
        )
        @ k["ABFG_mas"]
    )

    def rms(model):
        return float(np.sqrt(np.mean(np.square((model - series.y)[cut:]))))

    return dict(
        n_train=cut,
        n_test=len(series.y) - cut,
        last_train_tcb_days=float(series.time[cut - 1] + REF),
        train_period_d=k["period_d"],
        test_rms_5p_mas=rms(pred5),
        test_rms_orbit_mas=rms(pred),
        constrained=bool(cfg["seed"]),
        train_warnings=d["warnings"],
    )
