"""Profile unknown stellar precession frequency with matched null calibration."""

from fit import *
from scipy.linalg import solve_triangular
from scipy.stats import norm

rng = np.random.default_rng(4930)
out = []
extra = np.random.default_rng(13853)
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
    for T in [10, 15, 20]:
        for nv, sig in [(30, 1), (100, 1), (150, 0.3), (100, 3), (150, 0.1)]:
            for model, act, tide in [("quiet", 0.3, 0.5), ("active", 3, 5)]:
                blocks = []
                for year in range(T):
                    day = 365.25 * year + np.sort(
                        rng.choice(175, nv, False) + rng.uniform(0, 0.18, nv)
                    )
                    t = day / 365.25 - T / 2
                    h = 2 * np.pi * (27 * 365.25 + day - 6400) / p - a.phi
                    c, s = np.cos(h), np.sin(h)
                    H = np.column_stack((np.cos(2 * h), np.sin(2 * h)))
                    C = (
                        sig**2 * np.eye(nv)
                        + act**2
                        * np.cos(h[:, None] - h)
                        * np.exp(-abs(day[:, None] - day) / 32)
                        + tide**2 * H @ H.T
                    )
                    A = np.column_stack(
                        (np.ones(nv), c, s, s * t, s * t * t, H, H * t[:, None], c * t)
                    )
                    blocks.append((t, c, A, np.linalg.cholesky(C)))
                # Profile the quadrupole frequency over a fixed grid.
                # Remove common nuisance columns before all comparisons.
                qs = np.geomspace(1e-6, 3e-5, 65)
                freq = ds - 1.5 * n * qs * (R / sep) ** 2 * (1 + ratio)
                mats = []
                for t, c, A, L in blocks:
                    h = t[:, None] * freq
                    mats.append(
                        solve_triangular(
                            L,
                            np.column_stack(
                                [A, c[:, None] * np.sin(h), c[:, None] * np.cos(h)]
                            ),
                            lower=True,
                        )
                    )
                mat = np.vstack(mats)
                rr = np.linalg.qr(mat, mode="r")[9:, 9:]
                u = rr[:, 0]
                Z = rr[:, 1:].reshape(len(u), 2, -1).transpose(2, 0, 1)

                def orth(Z):
                    return np.linalg.qr(Z, mode="reduced")[0]

                null = orth(Z)
                alt = orth(
                    np.concatenate(
                        [Z, np.broadcast_to(u, (len(qs), len(u)))[:, :, None]], axis=2
                    )
                )

                def profile(Q, y):
                    pr = (Q.transpose(0, 2, 1).reshape(-1, len(u)) @ y).reshape(
                        len(qs), Q.shape[2], -1
                    )
                    return (pr**2).sum(1).max(0)

                def score(y):
                    return profile(alt, y) - profile(null, y)

                def generate(N):
                    ind = rng.integers(len(qs), size=N)
                    ab = (
                        rng.normal(size=(2, N))
                        * abs(J)
                        * qs[ind]
                        * np.deg2rad(1)
                        / abs(freq[ind])
                    )
                    return (
                        rng.normal(size=(len(u), N))
                        + np.einsum("nki,in->kn", Z[ind], ab),
                        ind,
                    )

                threshold = np.quantile(score(generate(6000)[0]), 0.99)
                y, idx = generate(6000)
                fpr = score(y) > threshold
                det = score(y + 0.5 * B * u[:, None]) > threshold
                draws = np.load(f"draw{j}.npy")
                ix = extra.integers(len(draws), size=len(idx))
                spin = 0.7 * extra.uniform(-1, 1, len(idx))
                ylabel = y * 1.0
                # Hold precession frequency and activity fixed at fiducial stellar properties.
                sample = score(ylabel + u[:, None] * draws[ix, 4] * spin) > threshold
                out.append(
                    [
                        j,
                        T,
                        nv,
                        sig,
                        model,
                        threshold,
                        fpr.mean(),
                        det.mean(),
                        sample.mean(),
                        det[qs[idx] < 4e-6].mean(),
                        det[qs[idx] >= 1e-5].mean(),
                    ]
                )
pd.DataFrame(
    out,
    columns="bh years peryr sigma model threshold fpr power isotropic slow fast".split(),
).to_csv("search.csv", index=False, float_format="%.7g")
