import numpy as np, zipfile, io, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import warnings

warnings.filterwarnings("ignore")
S = [11, 37, 38, 64, 99, 100, 101, 102]
P = 1.8777948
Tc = 4498.064


def mat(t):
    ph = 2 * np.pi * (t - Tc) / P
    return np.array(
        [np.cos(i * ph + j) for i in range(1, 7) for j in [0, -np.pi / 2]]
    ).T


def baseline(t):
    x = (t - t.mean()) / t.ptp() if hasattr(t, "ptp") else (t - t.mean()) / np.ptp(t)
    return np.stack(
        [x**i for i in range(4)]
        + [np.maximum(0, x - k) ** 3 for k in np.arange(-0.4, 0.41, 0.1)],
        1,
    )


def extract(s):
    f = fits.open(f"{s}.fits")[1].data
    ok = (f["QUALITY"] == 0) & np.isfinite(f["SAP_FLUX"] + f["TIME"])
    t = f["TIME"][ok]
    b = (f["SAP_FLUX"][ok].astype(float) - 1) * 1e3
    z = zipfile.ZipFile(f"{s}.zip")
    F = fits.open(io.BytesIO(z.read(z.namelist()[0])))
    w = WCS(F[2].header)
    x, y = w.world_to_pixel_values(199.560751, -49.645904)
    T = F[1].data
    from scipy.spatial import cKDTree

    jj = np.flatnonzero(np.isfinite(T["TIME"]))
    dd, idx = cKDTree(T["TIME"][jj, None]).query(t[:, None])
    j = jj[idx]
    print("max dt", dd.max())
    a = T["FLUX"][j].astype(float)
    Y, X = np.mgrid[:9, :9]
    R = np.hypot(X - x, Y - y)
    pix = a[:, R < 1.35].sum(1)
    H = mat(t)
    B = baseline(t)
    M = np.c_[H, B]
    ok = (
        (dd < 0.0013)
        & np.isfinite(pix)
        & (abs(b - np.median(b)) < 80)
        & np.isfinite(a).all(axis=(1, 2))
    )
    for i in range(4):
        q = np.linalg.lstsq(M[ok], b[ok], rcond=None)[0]
        r = b - M @ q
        ok &= abs(r) < 6 * 1.4826 * np.median(abs(r[ok]))
    t = t[ok]
    a = a[ok]
    b = b[ok]
    M = M[ok]
    B = B[ok]
    pix = pix[ok]
    q = np.linalg.lstsq(M, b, rcond=None)[0]
    bb = b - B @ q[12:]
    outer = a[:, R > 2.5]
    outer -= np.median(outer, axis=0)
    outer /= np.std(outer, axis=0) + 1e-6
    U = np.linalg.svd(outer, full_matrices=False)[0][:, :5]
    M = np.c_[M, U]
    B = M[:, 12:]
    k = np.linalg.lstsq(M, a.reshape(len(t), -1), rcond=None)[0][:12].reshape(-1, 9, 9)
    amp = -k[2]
    u = np.clip(amp, 0, None) * (R < 1.8)
    xx = (u * X).sum() / u.sum()
    yy = (u * Y).sum() / u.sum()
    pp = 1000 * (pix / np.median(pix) - 1)
    qp = np.linalg.lstsq(M, pp, rcond=None)[0]
    pp -= B @ qp[12:]
    print(
        s,
        len(t),
        np.round([x, y, xx, yy], 2),
        np.round(q[:8], 3),
        np.round(qp[:6], 3),
        np.round(np.std(bb - M[:, :12] @ q[:12]), 2),
    )
    np.savez(f"s{s}.npz", t=t, b=bb, pix=pp, M=M, amp=amp, x=x, y=y)
    return [s, len(t), x, y, xx, yy, *q[:8], *qp[:8]]


if __name__ == "__main__":
    a = [extract(s) for s in S]
    pd.DataFrame(
        a,
        columns=["sector", "N", "x", "y", "dx_center", "dy_center"]
        + [w + z + str(i) for w in ["sap", "pixel"] for i in range(1, 5) for z in "cs"],
    ).to_csv("harmonics.csv", index=False)
