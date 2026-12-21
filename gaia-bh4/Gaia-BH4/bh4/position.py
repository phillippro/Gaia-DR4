from lc import *

for s, pp, *_ in np.loadtxt("rotation.txt"):
    s = int(s)
    z = zipfile.ZipFile(f"{s}.zip")
    F = fits.open(io.BytesIO(z.read(z.namelist()[0])))
    w = WCS(F[2].header)
    x, y = w.world_to_pixel_values(199.560751, -49.645904)
    t = np.load(f"s{s}.npz")["t"]
    T = F[1].data
    from scipy.spatial import cKDTree

    jj = np.flatnonzero(np.isfinite(T["TIME"]))
    dd, idx = cKDTree(T["TIME"][jj, None]).query(t[:, None])
    j = jj[idx]
    a = T["FLUX"][j].astype(float)
    Y, X = np.mgrid[:9, :9]
    R = np.hypot(X - x, Y - y)
    arg = 2 * np.pi * t / pp
    rot = np.stack([np.cos(arg * i + v) for i in [1, 2, 3] for v in [0, -np.pi / 2]], 1)
    M = np.load(f"s{s}.npz")["M"]
    co = np.linalg.lstsq(np.c_[rot, M], a.reshape(len(t), -1), rcond=None)[0].reshape(
        -1, 9, 9
    )
    k = np.hypot(co[0], co[1])
    u = k * (R < 2)
    xx = (u * X).sum() / u.sum()
    yy = (u * Y).sum() / u.sum()
    print(
        s,
        pp,
        *np.round(
            [
                x,
                y,
                xx,
                yy,
                np.hypot(x - xx, y - yy),
                np.corrcoef(k[R < 2], -co[8][R < 2])[0, 1],
            ],
            3,
        ),
        np.unravel_index(np.argmax(k), k.shape),
    )
