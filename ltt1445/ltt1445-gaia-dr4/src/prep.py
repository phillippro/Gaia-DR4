import glob

for star, f, mu in zip(
    "ABC",
    ["5153091836072107136", "5153091836072107008", "5153091836071381248"],
    [(-370, -267), (-333, -304), (-436, -194)],
):
    import numpy as np, pandas as pd

    g = pd.read_csv(f + ".csv")
    print(star, g.iloc[0][["ra0", "dec0", "agis_source_excess_noise"]], len(g))
    rows = []
    for r in g.itertuples():
        if pd.isna(r.centroid_pos_al):
            continue

        def arr(z):
            return np.fromstring(z.strip("()"), sep=",")

        k = np.array(
            [v.strip() == "true" for v in r.used_by_agis_al.strip("()").split(",")]
        )
        if not k.any():
            continue
        t = np.mean(arr(r.obs_time_tcb)[k]) / 3.15576e16 - 7.5
        ang = np.deg2rad(arr(r.scan_pos_angle)[k])
        w = arr(r.centroid_pos_error_al)[k] ** -2
        x, y = np.sin(ang), np.cos(ang)
        al = arr(r.centroid_pos_al)[k] - t * (mu[0] * x + mu[1] * y)
        rows.append(
            [
                t,
                np.average(x, weights=w),
                np.average(y, weights=w),
                r.parallax_factor_al,
                np.average(al, weights=w),
                w.sum() ** -0.5,
                len(al),
            ]
        )
    a = np.array(rows)
    a = a[a[:, 0].argsort()]
    np.savetxt(star + ".txt", a)
    t, x, y, p, z, s, n = a.T
    print(len(t), n.sum(), min(t), max(t), np.median(s))
    for j in range(1, 5):
        D = np.array([p] + [f * t**i for i in range(j + 1) for f in (x, y)]).T
        b = np.linalg.lstsq(D, z, rcond=None)[0]
        print(b, np.std(z - D @ b))
