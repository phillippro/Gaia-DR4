from view import *
from scipy.optimize import least_squares
from scipy.ndimage import label, center_of_mass, map_coordinates, distance_transform_edt
import pandas as pd

rows = []
for f in sorted(glob.glob("*fits")):
    h, d, w, t, xy = load(f)
    q = h["DQ"].data
    if "long" in f or "b3" in f:
        continue
    if f.startswith("jw"):
        Y, X = np.ogrid[:2048, :2048]
        z, n = label((~np.isfinite(d)) & (Y > 1450) & (Y < 2010) & (X < 850) & (X > 60))
        k = np.argsort(np.bincount(z.ravel()))[-4:-1]
        init = np.array(center_of_mass(~np.isfinite(d), z, k))[:, ::-1][[2, 1, 0]]
        ax, ay = np.rint(init[0]).astype(int)
        im = d[ay - 95 : ay + 96, ax - 95 : ax + 96].copy()
        im = im[
            tuple(
                distance_transform_edt(
                    ~np.isfinite(im), return_distances=False, return_indices=True
                )
            )
        ]
        # template coordinates relative to rounded reference pixel
        bx, by = np.rint(init[1]).astype(int)
        Y, X = np.mgrid[by - 65 : by + 66, bx - 65 : bx + 66]
        D = d[Y, X]
        r = np.min([np.hypot(X - i, Y - j) for i, j in init[1:]], 0)

        def fit(rmin):
            ok = np.isfinite(D) & (r > rmin) & (r < 50) & (D > 0)
            x = X[ok]
            y = Y[ok]
            data = D[ok]

            def res(p):
                m = sum(
                    l * map_coordinates(im, [95 + y - j, 95 + x - i], order=1)
                    for i, j, l in p.reshape(2, 3)
                )
                return (data - m) / np.sqrt(50 + data)

            v = np.column_stack([init[1:] - init[0] + [ax, ay], [0.7, 0.42]]).ravel()
            sol = least_squares(
                res,
                v,
                bounds=(v - [3, 3, 0.65, 3, 3, 0.4], v + [3, 3, 0.8, 3, 3, 0.8]),
                loss="soft_l1",
                f_scale=3,
                diff_step=1.0e-6,
            )
            return np.vstack([[ax, ay], sol.x.reshape(2, 3)[:, :2]])

        pos = fit(16)
        alt = fit(20)
    else:
        init = {
            "n6": [[124, 127], [197, 198], [185, 185]],
            "j9": [[492, 519], [719, 321], [683, 349]],
            "ie": [[74, 113], [60, 168], [58, 178]],
            "ij": [[288, 339], [232, 178], [223, 149]],
        }["ij" if f.startswith("iej") else f[:2]]

        def fit(rad):
            out = []
            for i, j in init:
                y, x = np.mgrid[j - rad : j + rad + 1, i - rad : i + rad + 1]
                v = d[y, x].astype(float)
                ok = np.isfinite(v) & ((q[y, x] & 256) == 0)
                x, y, v = x[ok], y[ok], v[ok]
                v /= np.percentile(v, 97)

                def res(p):
                    a, b, h, s, l, g = p
                    return (
                        v
                        - g
                        - h * (1 + ((x - a) / s) ** 2 + ((y - b) / l) ** 2) ** -1.8
                    )

                sol = least_squares(
                    res,
                    [i, j, 1.5, 1.6, 1.6, 0.01],
                    bounds=(
                        [i - 4, j - 4, 0, 0.45, 0.45, -1],
                        [i + 4, j + 4, 50, 8, 8, 1],
                    ),
                    loss="soft_l1",
                    f_scale=0.06,
                )
                out.append(sol.x[:2])
            return np.array(out)

        pos = fit(5)
        alt = fit(4)

    def sky(a):
        v = w.all_pix2world(a, 0)
        return ((v[1:] - v[0]) * [np.cos(np.deg2rad(v[0, 1])), 1] * 3.6e6).ravel()

    u = sky(pos)
    delta = max(abs(sky(alt) - u))
    print(f, pos.round(2).ravel(), u.round(1), round(delta, 2), flush=True)
    rows.append([f, 2017.5 + t, *pos.ravel(), *u, delta])
pd.DataFrame(
    rows, columns="file year xA yA xB yB xC yC BA_E BA_N CA_E CA_N maxshift_mas".split()
).to_csv("frames.csv", index=False)
