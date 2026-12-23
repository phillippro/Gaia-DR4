"""Joint two-atmosphere likelihood terms for TIC 63082902. See README.md."""

from pathlib import Path
import numpy as np

with np.load(Path(__file__).with_name("surface.npz")) as data:
    obs, cov, primary, DA, names, G0 = (
        data[k] for k in ("obs", "cov", "primary", "DA", "bands", "G0")
    )
icov = np.linalg.inv(cov[:-2, :-2])
ivar = 1 / np.diag(cov)[-2:]
mode = {
    "both": np.ones(2),
    "fuv": np.array([1, 0]),
    "nuv": np.array([0, 1]),
    "none": np.zeros(2),
}


def _idx(u, n):
    u = np.clip(u, 0, n - 1)
    k = np.minimum(u.astype(np.intp), n - 2)
    return k, (u - k)[..., None, None]


def _mix(a, b, f):
    return a + f * (b - a)


def _star(t, z, g):
    i, x = _idx((t - 3500) / 250, 12)
    j, y = _idx(np.where(z < 0, 1 + 2 * z, 1 + 5 * z), 3)
    k, w = _idx((g - 3.5) * 2, 4)

    def plane(q):
        lo = _mix(primary[q, j, k], primary[q, j, k + 1], w)
        hi = _mix(primary[q, j + 1, k], primary[q, j + 1, k + 1], w)
        return _mix(lo, hi, y)

    return _mix(plane(i), plane(i + 1), x)


def _dwarf(t, g):
    i, x = _idx((t - 6000) / 100, 241)
    j, y = _idx(g * 20 - 147, 42)
    return _mix(
        _mix(DA[i, j], DA[i, j + 1], y), _mix(DA[i + 1, j], DA[i + 1, j + 1], y), x
    )


def evaluate(
    t1,
    r1,
    t2,
    r2,
    m2,
    ebv,
    dpc,
    feh=0.0,
    nuv_extra=0.0,
    fuv_extra=0.0,
    uv="both",
    m1=0.65,
    return_g=False,
    spot_area=0.0,
    spot_ratio=0.85,
    return_flux=False,
):
    """Return log L_SED, TESS WD fraction, FUV, NUV, log g_WD, and optionally G WD fraction.

    Temperatures in K, radii and masses in solar units, distance in pc, UV fluxes in µJy.
    T1 denotes unspotted temperature. Any extra UV flux is defined at the observer.
    return_flux=True instead returns (K-star µJy, WD µJy) in the order specified by names.
    """
    (
        t1,
        r1,
        t2,
        r2,
        m2,
        ebv,
        dpc,
        feh,
        nuv_extra,
        fuv_extra,
        m1,
        spot_area,
        spot_ratio,
    ) = np.broadcast_arrays(
        *[
            np.asarray(x, dtype=float)
            for x in (
                t1,
                r1,
                t2,
                r2,
                m2,
                ebv,
                dpc,
                feh,
                nuv_extra,
                fuv_extra,
                m1,
                spot_area,
                spot_ratio,
            )
        ]
    )
    g1 = np.log10(G0 * m1 / r1**2)
    g2 = np.log10(G0 * m2 / r2**2)
    ok = (
        (t1 >= 3500)
        & (t1 <= 6250)
        & (t2 >= 6000)
        & (t2 <= 30000)
        & (feh >= -0.5)
        & (feh <= 0.2)
        & (ebv >= 0)
        & (ebv <= 0.06)
        & (g2 >= 7.4)
        & (g2 <= 9.4)
        & (g1 >= 3.5)
        & (g1 <= 5)
        & (spot_area >= 0)
        & (spot_area <= 1)
        & (r1 > 0)
        & (r2 > 0)
        & (dpc > 0)
    )

    def redden(f):
        return np.exp(_mix(f[..., 0, :], f[..., 1, :], ebv[..., None] / 0.06))

    f1 = redden(_star(t1, feh, g1))
    if np.any(spot_area):
        tc = t1 * spot_ratio
        ok &= (spot_area == 0) | ((tc >= 3500) & (tc <= t1))
        f1 = _mix(f1, redden(_star(tc, feh, g1)), spot_area[..., None])
    f1 *= (r1 * 10 / dpc)[..., None] ** 2
    f2 = redden(_dwarf(t2, g2)) * (r2 * 10 / dpc)[..., None] ** 2
    if return_flux:
        return f1, f2
    flux = f1 + f2
    flux[..., -4] += fuv_extra
    flux[..., -3] += nuv_extra
    residual = flux[..., :-2] - obs
    v = residual[..., :-2]
    chi = np.sum((v @ icov) * v, axis=-1) + np.sum(
        residual[..., -2:] ** 2 * (ivar * mode[uv]), axis=-1
    )
    result = (
        np.where(ok, -0.5 * chi, -np.inf),
        f2[..., -2] / flux[..., -2],
        flux[..., -4],
        flux[..., -3],
        g2,
    )
    return result + (f2[..., -1] / flux[..., -1],) if return_g else result
