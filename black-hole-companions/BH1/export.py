import pandas as pd, numpy as np

rows = []
for j in [-1, 0, 1, 2]:
    z = np.load("posterior%d.npz" % j)
    c = z["chain"].copy()
    keys = ["Pb", "eb", "Mb", "plx", "ib", "nodeb", "wb", "Kb"]
    c[:, :, 0] = np.exp(c[:, :, 0])
    if j >= 0:
        keys += ["Pp", "ep", "Mp", "cosip", "nodep", "wp", "mass", "mutual_deg", "K_ms"]
        c[:, :, 8] = np.exp(c[:, :, 8])
        c[:, :, 14] = np.exp(c[:, :, 14])
        ci = c[:, :, 11]
        si = np.sqrt(1 - ci**2)
        mutual = np.rad2deg(
            np.arccos(
                np.cos(c[:, :, 4]) * ci
                + np.sin(c[:, :, 4]) * si * np.cos(c[:, :, 5] - c[:, :, 12])
            )
        )
        k = (
            2
            * np.pi
            * 1731456.84
            * (c[:, :, 8] / 365.25) ** (2 / 3)
            * (c[:, :, 14] / 332946)
            / (0.93 + c[:, :, 14] / 332946) ** (2 / 3)
            / c[:, :, 8]
            * si
            / np.sqrt(1 - c[:, :, 9] ** 2)
        )
        c = np.dstack([c, mutual, k])
    for h, key in enumerate(keys):
        rows.append(
            [
                j,
                key,
                *np.percentile(c[:, :, h], [16, 50, 84]),
                float(z["chi"]),
                float(z["acc"]),
            ]
        )
pd.DataFrame(rows, columns="mode param q16 q50 q84 chisq accept".split()).to_csv(
    "parameters.csv", index=False
)
