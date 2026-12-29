"""Explicit time-domain validation and ideal known-frequency curvature test."""

from fit import *
from scipy.linalg import solve_triangular
from scipy.stats import norm

rng = np.random.default_rng(4930)
out = []
for j, p in period.items():
    a = pd.read_csv("audit.csv").set_index("target").loc[j]
    I, M, K, om, B, J, _ = np.median(np.load(f"draw{j}.npy"), axis=0)
    R = {27: 1, 4: 1.12, 32: 1.2}[j]
    m = {27: 0.9, 4: 1.12, 32: 0.89}[j]
    sep = K * p * 86400 / 2 / np.pi / 695700 / np.sin(np.radians(I)) * (1 + m / M)
    n = 2 * np.pi * 365.25 / p
    ratio = M / (M + m) * (sep / R) ** 2 / 0.08
    ds = (
        (2 + 1.5 * M / m)
        * M
        * m
        / (M + m) ** 2
        * n
        * (2 * np.pi * 4.92549e-6 * (M + m) / (p * 86400)) ** (2 / 3)
    )
    for T in [10, 20]:
        for model, act, tide in [("quiet", 0.3, 0.5), ("active", 3, 5)]:
            blocks = []
            for year in range(T):
                day = 365.25 * year + np.sort(
                    rng.choice(175, 100, False) + rng.uniform(0, 0.18, 100)
                )
                t = day / 365.25 - T / 2
                h = 2 * np.pi * (27 * 365.25 + day - 6400) / p - a.phi
                c, s = np.cos(h), np.sin(h)
                H = np.column_stack((np.cos(2 * h), np.sin(2 * h)))
                C = (
                    np.eye(100)
                    + act**2
                    * np.cos(h[:, None] - h)
                    * np.exp(-abs(day[:, None] - day) / 32)
                    + tide**2 * H @ H.T
                )
                A = np.column_stack(
                    (np.ones(100), c, s, s * t, s * t * t, H, H * t[:, None], c * t)
                )
                blocks.append((t, c, A, np.linalg.cholesky(C)))
            for q in [0, 1e-6, 3e-6, 1e-5, 3e-5]:
                freq = ds - 1.5 * n * q * (R / sep) ** 2 * (1 + ratio)
                X = []
                Y = []
                for t, c, A, L in blocks:
                    X.append(
                        solve_triangular(
                            L,
                            (
                                np.column_stack(
                                    (A, c * np.sin(freq * t), c * np.cos(freq * t))
                                )
                                if q
                                else A
                            ),
                            lower=True,
                        )
                    )
                    # Include arbitrary static and secular tidal harmonics
                    Y.append(
                        solve_triangular(
                            L, A[:, 5:9] @ np.array([500, -250, 0.3, 0.1]), lower=True
                        )
                    )
                X = np.vstack(X)
                Y = np.concatenate(Y)
                Q, Rmat = np.linalg.qr(X, mode="reduced")
                W = np.linalg.solve(Rmat, Q.T)[9]
                se = np.linalg.norm(W)
                # Inject time samples explicitly in whitened coordinates, refit all terms
                count = 4000
                rv = []
                for _ in range(count // 250):
                    data = Y[:, None] + rng.normal(size=(len(Y), 250))
                    if q:
                        data += X[:, 10:] @ rng.normal(
                            0, abs(J) * q * np.deg2rad(1) / abs(freq), (2, 250)
                        )
                    rv.extend(W @ data)
                rv = np.array(rv)
                assert abs(W @ X[:, 9] - 1) < 1e-5
                out.append(
                    [
                        j,
                        T,
                        model,
                        q,
                        freq,
                        se,
                        rv.std(),
                        np.mean(abs(rv / se) > norm.isf(0.005)),
                        np.mean(abs((rv + B * 0.5) / se) > norm.isf(0.005)),
                        se / B,
                    ]
                )
pd.DataFrame(
    out,
    columns="bh years model J2 freq slope_se empirical_se fpr power err_proj".split(),
).to_csv("curvature.csv", index=False, float_format="%.7g")
