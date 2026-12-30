"""Along-scan offset diagnostics with matched orbital fits and an optional field prior.

The public functions operate on one source at a time. Angles for the orbit
are in radians, displacements and standard deviations are in microarcseconds,
times are in days relative to a common epoch, and gate weights are dimensionless.
All fitted nuisance columns are projected out of BOTH data and trial signals.
"""
from dataclasses import dataclass
from pathlib import Path
import argparse, csv, gzip, json
import numpy as np

HERE = Path(__file__).resolve().parent
YEAR = 365.25
TAU = "2452378776434477184"
RCOND = 1e-10


def _need(condition, message):
    if not condition:
        raise ValueError(message)


def rows(file):
    path = Path(file)
    op = gzip.open if path.suffix == ".gz" else open
    sep = "," if path.name.endswith((".csv", ".csv.gz")) else "\t"
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter=sep)


def decode_mixture(w):
    out = {}
    for item in str(w).split(","):
        key, sep, value = item.strip().partition(":")
        gate = int(key)
        _need(
            0 <= gate <= 12 and gate not in out,
            "Decode the gate flags first or check duplicate gate IDs.",
        )
        out[gate] = float(value) if sep else 1.0
    _need(
        all(v > 0 and np.isfinite(v) for v in out.values())
        and abs(sum(out.values()) - 1) < 1e-8,
        "Gate shares must be positive and sum to one.",
    )
    return out


def residual(A, y):
    """Whiten before calling. Return the part orthogonal to col(A)."""
    Q = basis(A)
    return y - Q @ (Q.T @ y)


def basis(A):
    a = np.asarray(A, dtype=float)
    _need(a.ndim == 2 and np.isfinite(a).all(), "Expected a finite design matrix.")
    if a.shape[1] == 0:
        return a.copy()
    norms = np.linalg.norm(a, axis=0)
    good = norms > 0
    if not np.any(good):
        return a[:, :0]
    u, s, _ = np.linalg.svd(a[:, good] / norms[good], full_matrices=False)
    return u[:, s > s[0] * RCOND]


def conditional_basis(A, B):
    """Rank after removing nuisance terms. Compare to the ORIGINAL column norm."""
    B = np.asarray(B, dtype=float)
    scale = np.linalg.norm(B, axis=0)
    _need(np.all(scale > 0), "One or more trial columns are identically zero.")
    V = residual(A, B / scale)
    u, s, _ = np.linalg.svd(V, full_matrices=False)
    return u[:, s > RCOND], s


@dataclass
class Visits:
    sid: str
    t: np.ndarray
    X: np.ndarray
    y: np.ndarray
    shares: np.ndarray
    gates: tuple
    group: np.ndarray
    sigma: np.ndarray
    errors_given: bool = False

    def __post_init__(self):
        n = len(self.t)
        _need(
            self.X.shape[0] == n
            and self.X.shape[1] >= 5
            and self.y.shape == self.sigma.shape == (n,)
            and self.group.shape == (n,)
            and self.shares.shape == (n, len(self.gates)),
            "Inconsistent data shapes.",
        )
        for x in [self.t, self.X, self.y, self.shares, self.sigma]:
            _need(np.all(np.isfinite(x)), "Non-finite measurement, design or error.")
        _need(np.all(self.sigma > 0), "Standard errors must be positive.")
        _need(
            np.all(self.shares >= 0) and np.allclose(self.shares.sum(1), 1, rtol=0, atol=1e-8),
            "Every row needs positive total gate weight of one.",
        )
        _need(
            len(self.gates) == len(set(self.gates)) and np.all(self.shares.sum(0) > 0),
            "Empty or duplicated gate columns.",
        )
        _need(
            n > self.X.shape[1] and basis(self.X).shape[1] == self.X.shape[1],
            "Insufficient rank for base sky model.",
        )

    def take(self, idx):
        S = self.shares[idx]
        keep = S.sum(0) > 0
        return Visits(
            self.sid,
            self.t[idx],
            self.X[idx],
            self.y[idx],
            S[:, keep],
            tuple(np.asarray(self.gates)[keep].tolist()),
            self.group[idx],
            self.sigma[idx],
            self.errors_given,
        )

    def gate_basis(self):
        # Free common intercept + deviations relative to the best covered gate.
        ref = int(np.argmax(self.shares.sum(0)))
        other = [k for k in range(len(self.gates)) if k != ref]
        m = np.column_stack([np.ones(len(self.t)), self.shares[:, other]])
        return m, self.gates[ref], [self.gates[k] for k in other]

    def details(self):
        support = {}
        for name, frac in zip(self.gates, self.shares.T):
            use = frac > 0.5
            support[str(name)] = {
                "total_weight": float(frac.sum()),
                "majority_visits": int(use.sum()),
                "majority_groups": int(np.unique(self.group[use]).size),
            }
        return support


def load_visits(data, centre="weighted", colour=False):
    """Read either bundled aggregates or user data in the schema in README.md."""
    r = list(data)
    _need(len(r) > 0, "No visits remain.")
    ids = {str(x["source_id"]) for x in r}
    _need(len(ids) == 1, "Analyze one source at a time.")
    _need(len(set(str(x["transit_id"]) for x in r)) == len(r), "Duplicate transit rows.")
    col = lambda k: np.array([float(x[k]) for x in r])
    t = col("year_offset") if "year_offset" in r[0] else col("t_day") / YEAR
    e, n = col("east"), col("north")
    me, mn = (col("mu_e"), col("mu_n")) if "mu_e" in r[0] else (t * e, t * n)
    X = np.column_stack([e, n, me, mn, col("pf")])
    if colour:
        name = "colour_median" if centre == "median" else "colour_mean"
        if name not in r[0] and centre != "median":
            name = "colour_al"
        _need(name in r[0], "No matching colour factor supplied for this estimator.")
        X = np.column_stack([X, col(name)])
    _need(
        not any(int(x.get("upper_flags", 0)) for x in r),
        "Resolve or exclude flagged gate windows first.",
    )
    mix = [decode_mixture(x.get("gate_weights", x.get("gate", ""))) for x in r]
    if centre == "median" and any(len(m) > 1 for m in mix):
        raise ValueError(
            "A mixed-gate median has no linear gate weights. Select pure visits or means."
        )
    gates = tuple(sorted({g for m in mix for g in m}))
    shares = np.array([[m.get(g, 0.0) for g in gates] for m in mix])
    name = "median_uas" if centre == "median" else "mean_uas"
    y = col("al_uas" if "al_uas" in r[0] else (name if name in r[0] else centre))
    err = "sigma_uas" in r[0] and not (centre == "median" and "median_uas" in r[0])
    sigma = col("sigma_uas") if err else np.ones(len(t))
    return Visits(
        ids.pop(),
        YEAR * t,
        X,
        y,
        shares,
        gates,
        np.array([str(x["group"]) for x in r]),
        sigma,
        err,
    )


def orbital_terms(D, period, ecc=0.0, t_peri=0.0):
    """Four Thiele–Innes columns, with the epoch in days from the origin of D.t."""
    _need(
        np.isfinite([period, ecc, t_peri]).all() and period > 0 and 0 <= ecc < 1,
        "Require finite period > 0 and eccentricity in [0,1).",
    )
    M = np.remainder(2 * np.pi * (D.t - t_peri) / period + np.pi, 2 * np.pi) - np.pi
    if ecc:
        a, b = M - ecc, M + ecc
        for _ in range(60):
            mid = (a + b) * 0.5
            lower = mid - ecc * np.sin(mid) < M
            a, b = np.where(lower, mid, a), np.where(lower, b, mid)
        E = (a + b) * 0.5
    else:
        E = M
    U, V = np.cos(E) - ecc, np.sqrt(1.0 - ecc ** 2) * np.sin(E)
    return np.column_stack([D.X[:, :2] * U[:, None], D.X[:, :2] * V[:, None]])


def projected_track(F, inc, node, omega, axis=1.0):
    """Stellar orbit, east and north, using the same signs as the Letter."""
    ci, cn, sn, co, so = np.cos(inc), np.cos(node), np.sin(node), np.cos(omega), np.sin(omega)
    B = sn * co + cn * so * ci
    A = cn * co - sn * so * ci
    G = -sn * so + cn * co * ci
    H = -cn * so - sn * co * ci
    return F @ np.array([B, A, G, H]) * axis


def overlap(X, track, Z=None):
    """Residual fractions in whitened coordinates. Signed C always uses minus one.

    Z is the whitened offset basis with a whitened plus-one first column.
    Its span can contain additional gate effects. C uses only the common column.
    """
    if Z is None:
        Z = np.ones((len(X), 1))
    track = np.asarray(track, dtype=float).reshape(-1)
    d = -residual(X, Z[:, 0])
    v = residual(X, track)
    _need(
        np.linalg.norm(d) > RCOND * np.linalg.norm(Z[:, 0]),
        "Sky fit absorbs the common offset.",
    )
    _need(
        np.linalg.norm(v) > RCOND * np.linalg.norm(track), "Orbit vanishes under the sky fit."
    )
    c = np.clip((v @ d) / np.linalg.norm(v) / np.linalg.norm(d), -1, 1)
    Q, _ = conditional_basis(X, Z)
    loss = float(np.clip(np.sum((Q.T @ v) ** 2) / (v @ v), 0, 1))
    # A weighted mean projects onto the whitened common column. Demeaning
    # whitened vectors with an unweighted mean would use the wrong direction.
    u = Z[:, 0]
    mean_v = float((u @ v) / (u @ u))
    mean_d = float((u @ d) / (u @ u))
    v0 = v - u * mean_v
    d0 = d - u * mean_d
    centered = None
    if np.linalg.norm(d0) > RCOND * np.linalg.norm(d) and np.linalg.norm(
        v0
    ) > RCOND * np.linalg.norm(v):
        centered = float(np.clip((v0 @ d0) / np.linalg.norm(v0) / np.linalg.norm(d0), -1, 1))
    left = max(0.0, float(1.0 - c * c))
    return dict(
        C=float(c),
        offset_information=float(d @ d),
        common_power_loss=float(c * c),
        gate_power_loss=loss,
        gate_extra_power_loss=max(0.0, loss - float(c * c)),
        gate_rank=int(Q.shape[1]),
        equivalent_signed_offset=float(-(v @ d) / (d @ d)),
        # Equation 3. Multiply by the signed offset subtracted from the input.
        scale_change_per_unit_subtracted=float((v @ d) / (v @ v)),
        remaining_rms_fraction=float(np.sqrt(left)),
        remaining_fixed_scale_information=left,
        fixed_scale_se_factor=float(1.0 / np.sqrt(left)) if left > 1.0e-14 else None,
        centered_correlation=centered,
    )


def _ls(A, y):
    """Solve scaled full model. A low rank result has no unique coefficients."""
    norms = np.linalg.norm(A, axis=0)
    scale = np.where(norms == 0, 1.0, norms)
    A0 = A / scale
    beta, _, rank, s = np.linalg.lstsq(A0, y, rcond=RCOND)
    res = y - A0 @ beta
    unique = rank == A.shape[1]
    info = dict(
        rss=float(res @ res),
        rank=int(rank),
        ncols=int(A.shape[1]),
        dof=int(len(y) - rank),
        identifiable=bool(unique and len(y) > rank),
        scaled_condition=float(s.max() / s.min()) if unique else None,
    )
    return info, (beta / scale if info["identifiable"] else None)


def _tests(X, y, Z, F):
    """Return nested model comparisons with the very same weights and rows."""
    if F.ndim == 1:
        F = F[:, None]
    out = {}
    for k, J in enumerate([X[:, :0], Z[:, :1], Z]):
        A = np.column_stack([X, J])
        m0, b0 = _ls(A, y)
        m1, b1 = _ls(np.column_stack([A, F]), y)
        for fit, b in [(m0, b0), (m1, b1)]:
            fit["zero_terms_uas"] = None if b is None else b[X.shape[1] : A.shape[1]].tolist()
        m1["orbit_coefficients"] = None if b1 is None else b1[A.shape[1] :].tolist()
        m1["vs"] = "M" + str(k)
        m1["delta_rss"] = float(m0["rss"] - m1["rss"])
        m1["rank_gain"] = m1["rank"] - m0["rank"]
        m1["fraction_fitted"] = m1["delta_rss"] / m0["rss"] if m0["rss"] > 1e-20 else None
        if k == 2 and Z.shape[1] == 1:
            m0["equivalent_to"] = "M1"
            m1["equivalent_to"] = "M4"
        out["M" + str(k)] = m0
        out["M" + str(k + 3)] = m1
    return {k: out[k] for k in sorted(out)}


def _cholesky(covariance, n):
    K = np.asarray(covariance, float)
    _need(
        K.shape == (n, n)
        and np.isfinite(K).all()
        and np.allclose(K, K.T, atol=1e-12, rtol=1e-10),
        "Expected a finite symmetric covariance in row order.",
    )
    try:
        return np.linalg.cholesky(K)
    except np.linalg.LinAlgError as exc:
        raise ValueError("The covariance must be positive definite.") from exc


def weighted_cosine(X, track, *, sigma=None, covariance=None, contrasts=None):
    """Equation 2 for a fixed AL track, plus a direct nested-fit check.

    sigma denotes standard deviations and covariance is Sigma, not its inverse.
    Optional contrasts supplement a common offset. They never replace the
    first column of ones. A common physical offset has the opposite sign
    to the coefficient multiplying d = -M_W 1.
    """
    x = np.asarray(X, float)
    _need(x.ndim == 2, "A two-dimensional sky design is required.")
    n = len(x)
    y = np.asarray(track, float).reshape(-1)
    _need(
        y.shape == (n,) and np.isfinite(y).all(), "One finite track value per row is required."
    )
    _need(
        not (sigma is not None and covariance is not None),
        "Choose standard deviations or a full covariance.",
    )
    z = np.ones((n, 1))
    if contrasts is not None:
        extra = np.asarray(contrasts, float)
        if extra.ndim == 1:
            extra = extra[:, None]
        _need(
            extra.ndim == 2 and extra.shape[0] == n and np.isfinite(extra).all(),
            "Expected finite additional contrasts in the same row order.",
        )
        z = np.column_stack([z, extra[:, np.any(extra != 0.0, axis=0)]])
    U = np.column_stack([x, y, z])
    if sigma is not None:
        s = np.asarray(sigma, float)
        _need(
            s.shape == (n,) and np.all(s > 0) and np.isfinite(s).all(),
            "Invalid standard deviations.",
        )
        U = U / s[:, None]
    elif covariance is not None:
        U = np.linalg.solve(_cholesky(covariance, n), U)
    j = x.shape[1]
    H, f, B = U[:, :j], U[:, j], U[:, j + 1 :]
    return _audited_overlap(H, f, B)


def _audited_overlap(H, f, B):
    """Recompute both power losses using direct fits after whitening."""
    _need(basis(H).shape[1] == H.shape[1], "Deficient astrometric design.")
    info = overlap(H, f, B)
    q0, _ = _ls(H, f)
    q1, _ = _ls(np.column_stack([H, B[:, 0]]), f)
    qg, _ = _ls(np.column_stack([H, B]), f)
    info.update(
        rss_sky=q0["rss"],
        rss_common=q1["rss"],
        rss_gates=qg["rss"],
        diagnostic_C2=1.0 - q1["rss"] / q0["rss"],
        diagnostic_total_gate_loss=1.0 - qg["rss"] / q0["rss"],
    )
    _need(
        abs(info["diagnostic_C2"] - info["common_power_loss"]) < 1e-8,
        "Unstable intercept projection. Inspect conditioning and precision.",
    )
    _need(
        abs(info["gate_power_loss"] - info["diagnostic_total_gate_loss"]) < 1.0e-8,
        "Unstable gate projection. Inspect conditioning and precision.",
    )
    return info


def constrained_offset(X, y, track, mean, width, *, sigma=None, covariance=None):
    """Fit a scalar multiplier of a fixed track, marginalizing one AL zero point.

    Use a finite, nonnegative predictive width for the target in the same
    angular units as y. A zero width gives exact subtraction. Inputs must
    contain absolute noise scales. All returns use fixed covariance and
    orbit shape. The standard error is conditional on that model.
    """
    _need((sigma is None) != (covariance is None), "Supply one absolute noise model.")
    _need(
        np.isfinite(mean) and np.isfinite(width) and width >= 0,
        "Expected a finite predicted mean and nonnegative predictive width.",
    )
    x = np.asarray(X, dtype=float)
    o = np.asarray(track, dtype=float).reshape(-1)
    data = np.asarray(y, dtype=float).reshape(-1)
    _need(data.shape == o.shape and np.isfinite(data).all(), "Expected one datum per visit.")
    info = weighted_cosine(x, o, sigma=sigma, covariance=covariance)
    if sigma is not None:
        S = np.diag(np.asarray(sigma, float) ** 2)
    else:
        S = np.asarray(covariance, float)
    # Broadcasting adds width^2 to every element, including off-diagonal pairs.
    L = _cholesky(S + float(width) ** 2, len(o))
    z = np.linalg.solve(L, np.column_stack([x, o, data - mean]))
    A, u, v = z[:, :-2], z[:, -2], z[:, -1]
    base, _ = _ls(A, v)
    orbit, coeff = _ls(z[:, :-1], v)
    _need(coeff is not None, "Fixed scale cannot be determined in this metric.")
    w = residual(A, u)
    new_info = float(w @ w)
    weight = 1.0 - 1.0 / (1.0 + float(width) ** 2 * info["offset_information"])
    loss = weight * info["common_power_loss"]
    _need(
        new_info > 0
        and np.isclose(new_info / info["rss_sky"], 1.0 - loss, atol=1e-9, rtol=1e-8),
        "The two information calculations disagree. Check the conditioning.",
    )
    return dict(
        C_W=info["C"],
        D=info["offset_information"],
        lambda_offset=weight,
        fractional_information_loss=loss,
        remaining_information=1.0 - loss,
        offset_mean=float(mean),
        predictive_sd=float(width),
        scale=float(coeff[-1]),
        conditional_scale_error=float(1.0 / np.sqrt(new_info)),
        null_rss=base["rss"],
        orbit_rss=orbit["rss"],
        delta_chi2=float(base["rss"] - orbit["rss"]),
    )


def block_covariance(D, rho):
    """Sensitivity model with common within-group correlation and known scales."""
    _need(
        D.errors_given,
        "For a group correlation give visit standard deviations in microarcseconds.",
    )
    _need(
        np.isfinite(rho) and 0.0 <= rho < 1.0, "For this sensitivity grid require 0 <= rho < 1."
    )
    blocks = D.group[:, None] == D.group[None, :]
    return np.outer(D.sigma, D.sigma) * ((1.0 - rho) * np.eye(len(D.t)) + rho * blocks)


def six_models(D, F, covariance=None):
    """Relative RSS for unit weights or chi square with supplied uncertainties."""
    sig = D.sigma
    Z, ref, other = D.gate_basis()
    F = np.asarray(F, float).reshape(len(D.t), -1)
    _need(np.isfinite(F).all() and F.shape[1] > 0, "Provide a finite trial orbit.")
    if covariance is None:
        X = D.X / sig[:, None]
        Z = Z / sig[:, None]
        F = F / sig[:, None]
        y = D.y / sig
    else:
        L = _cholesky(covariance, len(D.t))
        H = np.linalg.solve(L, np.column_stack([D.y, D.X, Z, F]))
        j = 1 + D.X.shape[1]
        k = j + Z.shape[1]
        y, X, Z, F = H[:, 0], H[:, 1:j], H[:, j:k], H[:, k:]
    out = dict(
        source_id=D.sid,
        n=len(sig),
        sky_columns=X.shape[1],
        scale="chi square"
        if D.errors_given or covariance is not None
        else "sum of squared microarcseconds",
        gate_reference=ref,
        contrast_order=other,
        support=D.details(),
        models=_tests(X, y, Z, F),
    )
    Q, _ = conditional_basis(X, F)
    W, _ = conditional_basis(X, Z)
    warn = []
    if F.shape[1] == 1:
        out["overlap"] = _audited_overlap(X, F[:, 0], Z)
    if Q.shape[1] and W.shape[1]:
        out["principal_power_fractions"] = (
            (np.linalg.svd(W.T @ Q, compute_uv=False) ** 2).clip(0, 1).tolist()
        )
    if len(D.gates) == 1:
        warn.append("No gate contrast is identifiable. M2=M1 and M5=M4.")
    elif any(
        v["majority_groups"] < 3 or v["majority_visits"] < 5 for v in D.details().values()
    ):
        warn.append("Sparse gate support. Treat free gate contrasts as sensitivity tests only.")
    if not all(m["identifiable"] for m in out["models"].values()):
        warn.append(
            "A model has deficient rank or no residual degrees of freedom. Do not interpret its coefficients."
        )
    if out.get("principal_power_fractions", [0])[0] > 0.95:
        warn.append(
            "An orbit direction loses over 95% of its residual power to the offset basis."
        )
    out["warnings"] = warn
    return out


def marginal_fit(D, F, mean, covariance, noise_covariance=None):
    """Compare matched fits after integrating over independently predicted gate levels.

    mean and covariance refer to absolute gate zero points in D.gates order,
    in microarcseconds and squared microarcseconds. Include prediction scatter.
    There is no second free offset. Covariance normalization is identical for
    both hypotheses. A supplied dense noise covariance supersedes diagonal errors.
    """
    Z = D.shares
    n, k = Z.shape
    m = np.asarray(mean, float)
    V = np.asarray(covariance, float)
    _need(
        m.shape == (k,) and V.shape == (k, k) and np.isfinite(m).all() and np.isfinite(V).all(),
        "Check reference gate order, dimensions, and units.",
    )
    _need(
        np.allclose(V, V.T, atol=1e-12, rtol=1e-10) and np.linalg.eigvalsh(V).min() >= 0,
        "Invalid reference covariance.",
    )
    if noise_covariance is None:
        _need(
            D.errors_given,
            "A reference correction requires a noise model in squared microarcseconds.",
        )
        W = np.diag(D.sigma ** 2)
    else:
        W = np.asarray(noise_covariance, float)
        _need(
            W.shape == (n, n) and np.isfinite(W).all() and np.allclose(W, W.T),
            "Check the noise covariance.",
        )
        np.linalg.cholesky(W)
    mu = Z @ m
    U = Z @ V @ Z.T
    K = W + U
    L = np.linalg.cholesky(K)
    F = np.asarray(F, float).reshape(n, -1)
    _need(np.isfinite(F).all() and F.shape[1] > 0, "Provide a finite orbit.")
    R = np.linalg.solve(L, np.column_stack([D.y - mu, D.X, F]))
    A = R[:, 1 : 1 + D.X.shape[1]]
    raw, b0 = _ls(A, R[:, 0])
    fit, b1 = _ls(R[:, 1:], R[:, 0])
    _need(b0 is not None and b1 is not None, "Non-identifiable conditional fit.")
    ans = dict(
        gate_order=list(D.gates),
        offset_mean_uas=mu,
        offset_cov_uas2=U,
        mean_adjusted_uas=D.y - mu,
        effective_cov_uas2=K,
        null=raw,
        orbit=fit,
        delta_chi2=float(raw["rss"] - fit["rss"]),
        orbit_coefficients=b1[D.X.shape[1] :],
    )
    Q, s, Vt = np.linalg.svd(R[:, 1:], full_matrices=False)
    Vb = (Vt.T / s ** 2) @ Vt
    ans["orbit_covariance"] = Vb[D.X.shape[1] :, D.X.shape[1] :]
    return ans


def coefficient_prior(D, F, ref):
    """Require explicit, independently validated calibration before applying it."""
    _need(
        ref.get("validated_for_target") is True, "Use a held-out validation before correcting."
    )
    _need(ref.get("source_id") == D.sid, "This external prediction is for a different source.")
    ids = ref.get("training_ids")
    _need(
        isinstance(ids, (list, tuple))
        and len(ids) > 0
        and all(isinstance(x, str) and x.strip() == x and x for x in ids)
        and len(set(ids)) == len(ids)
        and D.sid not in ids,
        "Supply distinct string training IDs excluding the target.",
    )
    _need(list(D.gates) == ref.get("gates"), "External gate ordering is inconsistent.")
    _need(
        "mean_uas" in ref and "predictive_cov_uas2" in ref,
        "Supply both the predictive mean and its full covariance.",
    )
    return marginal_fit(
        D, F, ref["mean_uas"], ref["predictive_cov_uas2"], ref.get("noise_cov_uas2")
    )


def binary_output(path, obj):
    if path.exists():
        raise FileExistsError(path)
    np.savez_compressed(path, **{k: v for k, v in obj.items() if isinstance(v, np.ndarray)})


def search(D, grid, angles=None, reference=None, covariance=None):
    """Evaluate a supplied grid of Kepler geometries with matched nuisance models.

    grid is an iterable of (period in days, eccentricity, time of periastron).
    Orientations are linear unless angles=(inclination,node,omega) is supplied
    in radians. This routine does not turn a maximum into a p value.
    """
    Z, _, _ = D.gate_basis()
    base_w = None
    if covariance is None:
        A = D.X / D.sigma[:, None]
        S = Z / D.sigma[:, None]
        b = D.y / D.sigma
    else:
        L0 = _cholesky(covariance, len(D.t))
        base_w = np.linalg.solve(L0, np.eye(len(D.t)))
        A = base_w @ D.X
        S = base_w @ Z
        b = base_w @ D.y
    prep = []
    for name, X in [("M3_M0", A), ("M4_M1", np.c_[A, S[:, 0]]), ("M5_M2", np.c_[A, S])]:
        U = basis(X)
        y = b - U @ (U.T @ b)
        prep.append((name, U, y, X.shape[1], base_w))
    if reference is not None:
        m, V, K = reference
        V = np.asarray(V, float)
        if (
            V.shape != (len(D.gates), len(D.gates))
            or not np.allclose(V, V.T)
            or np.min(np.linalg.eigvalsh(V)) < 0
        ):
            raise ValueError("Invalid predictive covariance.")
        if K is None:
            K = covariance
        if K is None:
            if not D.errors_given:
                raise ValueError("Noise covariance required.")
            K = np.diag(D.sigma ** 2)
        K = np.asarray(K, float)
        _need(
            K.shape == (len(D.t), len(D.t)) and np.allclose(K, K.T),
            "Invalid supplied noise matrix.",
        )
        np.linalg.cholesky(K)
        L = np.linalg.cholesky(K + D.shares @ V @ D.shares.T)
        transform = np.linalg.solve(L, np.eye(len(D.t)))
        X = transform @ D.X
        U = basis(X)
        y = transform @ (D.y - D.shares @ np.asarray(m, float))
        prep.append(("external", U, y - U @ (U.T @ y), X.shape[1], transform))
    for p, e, t in grid:
        O = orbital_terms(D, p, e, t)
        if angles is not None:
            O = projected_track(O, *angles)[:, None]
        F = O / D.sigma[:, None]
        z = dict(period=p, ecc=e, t_peri=t)
        for name, U, y, k, trans in prep:
            f = F if trans is None else trans @ O
            norms = np.linalg.norm(f, axis=0)
            f = f / np.where(norms > 0, norms, 1.0)
            T, s, _ = np.linalg.svd(f - U @ (U.T @ f), full_matrices=False)
            good = s > RCOND
            z[name + "_rank_gain"] = int(good.sum())
            ok = bool(
                np.all(good)
                and good.sum() == f.shape[1]
                and U.shape[1] == k
                and k + f.shape[1] < len(D.t)
                and (y @ y) > 1.0e-20
            )
            delta = float(np.sum((T[:, good].T @ y) ** 2)) if ok else None
            z[name + "_delta"] = delta
            z[name + "_fraction"] = delta / float(y @ y) if ok else None
        yield z


def scan_output(path, D, arg, result, prior, covariance=None):
    if path.exists():
        raise FileExistsError(path)
    if arg.trials:
        grid = [
            (float(v["period"]), float(v["ecc"]), float(v["t_peri"])) for v in rows(arg.trials)
        ]
    else:
        periods = np.unique(np.r_[16000.0 / np.arange(10, 801), 310.0, 365.25, 385.2, 410.0])
        grid = [(p, arg.ecc, arg.epoch) for p in periods]
    if not grid:
        raise ValueError("Empty Kepler grid.")
    angles = np.deg2rad(arg.fixed) if arg.fixed else None
    ref = (
        (prior["mean_uas"], prior["predictive_cov_uas2"], prior.get("noise_cov_uas2"))
        if prior
        else None
    )
    scores = list(search(D, grid, angles, ref, covariance))
    result["scan"] = {
        "trials": len(scores),
        "warning": "Reproduce the entire search on matched nulls before interpreting maxima.",
    }
    for key in [c for c in scores[0] if c.endswith("_fraction")]:
        valid = [r for r in scores if r[key] is not None]
        peak = max(valid, key=lambda r: r[key]) if valid else None
        result["scan"][key] = dict(
            eligible=len(valid),
            best=None
            if peak is None
            else {k: peak[k] for k in ["period", "ecc", "t_peri", key]},
        )
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scores[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(scores)


def cli():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument(
        "file", nargs="?", type=Path, default=HERE.parent / "uniform/results/tau_visits.tsv"
    )
    a.add_argument("--source", help="Select an exact decimal source ID.")
    a.add_argument("--period", type=float, default=385.2, help="Trial period in days.")
    a.add_argument("--ecc", type=float, default=0.0)
    a.add_argument(
        "--epoch", type=float, default=0.0, help="Periastron in days since the reference epoch."
    )
    a.add_argument(
        "--fixed",
        nargs=3,
        type=float,
        metavar=("I", "NODE", "OMEGA"),
        help="Angles in degrees. Fit only the amplitude of this unit track.",
    )
    a.add_argument(
        "--axis-uas",
        type=float,
        help="For a fixed shape, report its equivalent offset at this published semimajor axis. Fits still estimate the scale in microarcseconds.",
    )
    a.add_argument(
        "--colour", action="store_true", help="Include the supplied AL colour column."
    )
    a.add_argument(
        "--median",
        action="store_true",
        help="Only for pure-gate visits. Bundled visit medians use equal weights.",
    )
    a.add_argument("--prior", type=Path, help="Validated independent calibration JSON.")
    a.add_argument(
        "--export", type=Path, help="New .npz of the mean-adjusted series AND full covariance."
    )
    a.add_argument(
        "--scan",
        type=Path,
        help="Write a NEW TSV of period-search results (default 795 circular periods).",
    )
    a.add_argument(
        "--trials",
        type=Path,
        help="Instead use a table of period,ecc,t_peri. Supply --scan too.",
    )
    errors = a.add_mutually_exclusive_group()
    errors.add_argument(
        "--rho",
        type=float,
        help="Assumed within-group correlation (0 to <1). Requires visit standard deviations.",
    )
    errors.add_argument(
        "--covariance",
        type=Path,
        help="Dense positive definite .npy covariance in squared microarcseconds in retained row order.",
    )
    arg = a.parse_args()
    if arg.trials and not arg.scan:
        a.error("--trials needs --scan.")
    if arg.axis_uas is not None and (
        not arg.fixed or not np.isfinite(arg.axis_uas) or arg.axis_uas <= 0.0
    ):
        a.error("Supply a positive --axis-uas together with --fixed.")
    if arg.scan and arg.export and arg.scan.resolve() == arg.export.resolve():
        a.error("Use separate files for the scan and the adjusted observations.")
    for output in (arg.export, arg.scan):
        if output and output.exists():
            a.error("Choose a new filename. Already exists: " + str(output))
    if arg.file.name == "visits.tsv.gz" and arg.source is None:
        a.error("For the population table specify one --source identifier.")
    selected = [r for r in rows(arg.file) if arg.source is None or r["source_id"] == arg.source]
    clean = [r for r in selected if not int(r.get("upper_flags", 0))]
    D = load_visits(clean, "median" if arg.median else "weighted", arg.colour)
    F = orbital_terms(D, arg.period, arg.ecc, arg.epoch)
    if arg.fixed:
        F = projected_track(F, *np.deg2rad(arg.fixed))
    prior = json.loads(arg.prior.read_text()) if arg.prior else None
    if arg.prior and (not isinstance(prior, dict) or not prior):
        a.error("Supply a nonempty prior JSON object.")
    if prior and "assumed_sigma_uas" in prior:
        from dataclasses import replace

        if not D.errors_given:
            D = replace(
                D, sigma=np.full(len(D.t), float(prior["assumed_sigma_uas"])), errors_given=True
            )
    covariance = np.load(arg.covariance, allow_pickle=False) if arg.covariance else None
    if arg.rho is not None:
        covariance = block_covariance(D, arg.rho)
    if prior is not None:
        if covariance is not None:
            if "noise_cov_uas2" in prior:
                raise ValueError("Two noise models were supplied.")
            prior["noise_cov_uas2"] = covariance
        elif "noise_cov_uas2" in prior:
            covariance = np.asarray(prior["noise_cov_uas2"], float)
    out = six_models(D, F, covariance)
    out["assumed_within_group_correlation"] = arg.rho
    if arg.fixed:
        out["overlap"][
            "equivalent_offset_unit"
        ] = "microarcseconds per microarcsecond of semimajor axis"
        if arg.axis_uas is not None:
            out["overlap"]["nominal_axis_uas"] = arg.axis_uas
            out["overlap"]["nominal_equivalent_offset_uas"] = (
                arg.axis_uas * out["overlap"]["equivalent_signed_offset"]
            )
    out["excluded_flagged_visits"] = len(selected) - len(clean)
    out["trial"] = dict(
        period_days=arg.period, ecc=arg.ecc, epoch_days=arg.epoch, angles_deg=arg.fixed
    )
    if arg.prior:
        if prior.get("visit_estimator") and prior["visit_estimator"] != (
            "median" if arg.median else "weighted"
        ):
            raise ValueError("Use the same visit estimator as the calibration.")
        result = coefficient_prior(D, F, prior)
        if arg.export:
            _need(
                arg.export.suffix == ".npz", "Use .npz for the adjustment and its covariance."
            )
            result["transit_id"] = np.array([str(r["transit_id"]) for r in clean])
            result["t_day"] = D.t
            result["source_id"] = np.array(D.sid)
            result["original_al_uas"] = D.y
            result["group"] = D.group
            result["sky_design"] = D.X
            result["gate_ids"] = np.array(D.gates)
            result["gate_shares"] = D.shares
            result["trial_columns"] = F.reshape(len(D.t), -1)
            result["trial_json"] = np.array(json.dumps(out["trial"], allow_nan=False))
            binary_output(arg.export, result)
        keys = (
            "gate_order",
            "null",
            "orbit",
            "delta_chi2",
            "orbit_coefficients",
            "orbit_covariance",
        )
        out["external"] = {
            k: result[k].tolist() if isinstance(result[k], np.ndarray) else result[k]
            for k in keys
        }
    elif arg.export:
        raise ValueError("No adjusted data are exported without a reference prior.")
    if arg.scan:
        scan_output(arg.scan, D, arg, out, prior, covariance)
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    cli()
