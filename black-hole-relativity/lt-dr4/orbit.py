from fit import *

rng = np.random.default_rng(20261229)
summary = []
for j, p in period.items():
    (gam, K, phi), cv, counts, ca, g, tr, sr = rv(j)
    t, x, z, b, y, s, n = base(j)
    src = pd.read_csv("sources.csv").set_index("source_id").loc[int(ids[j])]
    # weighted projection of five nuisance columns
    h = 2 * np.pi * (t - 6400) / p
    A = np.column_stack([b, x * np.cos(h), z * np.cos(h), x * np.sin(h), z * np.sin(h)])
    c, q = ls(A, y, s)
    C = np.linalg.inv((A.T / s**2) @ A)
    c[4] -= src.tentative_parallax_bias
    C[4, 4] += 0.02**2
    N = 160000
    w = rng.uniform(-1, 1, N)
    si = np.sqrt(1 - w * w)
    o = rng.uniform(0, 2 * np.pi, N)
    D = rng.multivariate_normal([K * np.cos(phi), K * np.sin(phi)], cv[1:, 1:], N)
    k = np.hypot(*D.T)
    ph = np.arctan2(*D.T[::-1])
    star = rng.normal({27: 0.9, 4: 1.12, 32: 0.89}[j], 0.08, N)
    f = 1.036149e-7 * p * k**3 / si**3
    m = f + star
    for i in range(14):
        m = f * (1 + star / m) ** 2
    a = k * p * 86400 / 2 / np.pi / 149597870.7 / si
    U = np.array([np.sin(o), np.cos(o)]).T
    V = np.array([np.cos(o), -np.sin(o)]).T * w[:, None]
    co, ss = np.cos(ph)[:, None], np.sin(ph)[:, None]
    # RV is proportional to cos(h-phi); projection on sky = U cos + V sin
    model = np.column_stack(
        [np.ones(N), a[:, None] * np.column_stack([U * co - V * ss, U * ss + V * co])]
    )
    W = np.linalg.inv(C[4:, 4:])
    den = np.sum((model @ W) * model, axis=1)
    pl = (model @ (W @ c[4:])) / den
    chi = np.sum(
        ((model * pl[:, None] - c[4:]) @ W) * (model * pl[:, None] - c[4:]), axis=1
    )
    weight = np.exp(-0.5 * chi) / np.sqrt(den) * (m < 50)
    weight /= sum(weight)
    I = rng.choice(N, 20000, p=weight)
    om = (
        (2 + 1.5 * star / m)
        * 4.92549e-6
        * m
        * m
        / (star + m)
        * (2 * np.pi / (p * 86400)) ** 2
        * 31557600
    )
    B = om * 1000 * k * w / si
    R = {27: 1.0, 4: 1.12, 32: 1.2}[j]
    jcoef = (
        1.5
        * 2
        * np.pi
        * 365.25
        / p
        * (R * 0.00465047 / (a * (1 + star / m))) ** 2
        * 1000
        * k
        * w
        / si
    )
    X = np.column_stack(
        [
            np.degrees(np.arccos(w)),
            m,
            k,
            om * 206265,
            abs(B),
            jcoef,
            om * a * pl * 1e3 * 20,
        ]
    )[I]
    np.save(f"draw{j}", X)
    print(
        "ESS",
        1 / (weight @ weight),
        np.round(np.percentile(X, [16, 50, 84], axis=0), 5),
    )
    summary.append(
        [
            j,
            len(t),
            sum(n),
            ls(b, y, s)[1] - q,
            q,
            *counts,
            K,
            ca[1],
            phi,
            1 / (weight @ weight),
        ]
    )
pd.DataFrame(
    summary,
    columns="target al ccd gain chi2 total finite valid inlier spectra match K Kca phi ess".split(),
).to_csv("audit.csv", index=False)
