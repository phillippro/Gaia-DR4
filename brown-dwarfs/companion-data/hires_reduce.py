"""Extract the 1998 Keck/HIRES red orders of DENIS-P J0021 and standards."""

from functools import lru_cache

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d, map_coordinates, median_filter
from scipy.signal import find_peaks

from inventory import read, save

iers.conf.auto_download = False
iers.conf.auto_max_age = None
OBS = EarthLocation.from_geodetic(-155.4783 * u.deg, 19.8283 * u.deg, 4160 * u.m)
STAR = ["target", "24780", "25257", "26256", "31811", "52001", "53084"]
KEYS = STAR + ["05887", "06039", "06203"]
C = 299792.458
# Order centres at the middle of the archived flat, starting at the first
# full order on the CCD. Omit the partial order against the low-Y border.
YC = np.array([49, 98, 150, 203, 259, 317, 377, 440, 505, 572, 643, 717, 795, 876, 960], float)
X = np.arange(12, 1034)
Z = (X - 523.0) / 512.0


@lru_cache(maxsize=2)
def frame(key):
    a, h = fits.getdata("raw/hires_" + key + ".fits", header=True)
    a = a.astype(float)
    assert a.shape == (1024, 1151) and h["BINNING"] == "2,2" and h["DECKNAME"] == "D1"
    assert abs(h["XDANGL"] - 1.428) < 0.0005 and abs(h["ECHANGL"]) < 0.001
    a -= np.median(a[:, 1060:1140], axis=1, keepdims=True)
    return a[:, X], h


def stripe(image, trace, shift):
    yi = trace[None, :] + np.atleast_1d(shift)[:, None]
    return map_coordinates(
        image, [yi, np.broadcast_to(np.arange(image.shape[1]), yi.shape)], order=1, mode="nearest"
    )


def robustpoly(x, y, deg, tol, w=None):
    ok = np.isfinite(x + y)
    for it in range(6):
        if ok.sum() <= deg + 1:
            raise ValueError("too few data for polynomial")
        coef = np.polyfit(x[ok], y[ok], deg, w=None if w is None else w[ok])
        r = y - np.polyval(coef, x)
        mask = abs(r) < max(4 * 1.4826 * np.median(abs(r[ok])), tol)
        if np.array_equal(ok, mask):
            break
        ok = mask
    return coef, r, ok


def traces(flat=None, centers=YC):
    if flat is None:
        flat = (frame("05887")[0] + frame("06039")[0]) / 2
    approx = centers[:, None] + np.linspace(16.0, 20.0, len(centers))[:, None] * Z[None, :]
    traces = []
    for y in approx:
        q = stripe(flat, y, np.arange(-26, 27))
        # The inter-order gap is small at the blue end. Detect the first
        # transition on either side of the illuminated central region.
        bright = q > np.median(q[19:34], axis=0) * 0.42
        l = 26.0 - np.argmax(~bright[26::-1], axis=0)
        h = 26.0 + np.argmax(~bright[26:], axis=0)

        def edge(x, step):
            i = np.arange(len(x))
            a, b = q[x, i], q[x + step, i]
            return x + step * np.clip(
                (np.median(q[19:34], axis=0) * 0.42 - a) / (b - a + 1.0e-8), 0, 1
            )

        lo = edge(l.astype(int), 1)
        hi = edge(h.astype(int), -1)
        mid = y + (lo + hi) * 0.5 - 26.0
        mid[hi - lo < 27] = np.nan
        co, rr, ok = robustpoly(Z, mid, 3, 0.45)
        if ok.sum() < 650:
            raise ValueError((ok.sum(), np.nanmedian(hi - lo), y[len(X) // 2]))
        traces.append(np.polyval(co, Z))
    return np.array(traces), flat


def arcpeaks(trace, arc=None):
    a = frame("06203")[0] if arc is None else arc
    out = []
    for j, y in enumerate(trace):
        v = np.median(stripe(a, y, np.arange(-4, 5)), axis=0)
        base = median_filter(v, 23)
        ix, k = find_peaks(v - base, prominence=92, distance=3)
        good = (ix > 3) & (ix < len(X) - 4)
        for t, p in zip(ix[good], k["prominences"][good]):
            vals = (v - base)[t - 1 : t + 2]
            z = vals.clip(min=1.0)
            off = 0.5 * (z[0] - z[2]) / min(-1.0e-6, z[0] + z[2] - 2 * z[1])
            sat = v[t] > 61500
            x = X[t] + np.clip(off, -0.5, 0.5)
            out.append(dict(idx=j, x=x, peak=v[t], height=p, saturated=bool(sat)))
    return out


def seed(peaks, count=15):
    # Coarse global blind registration in order times wavelength, with
    # independent cross-correlations per order, then a sum over orders.
    from scipy.fft import irfft, next_fast_len, rfft

    lines = np.loadtxt("raw/thar_uves.dat")[:, 1]
    # With the historical red cross disperser, m*lambda is approximately
    # 356400 Angstrom, and |d(m*lambda)/dx| is near 5 A per binned pixel.
    # Work at a resolution coarser than a slit width to tolerate curvature.
    center = 356400.0
    step = 3.0
    size = 6001
    h = size // 2
    L = next_fast_len(2 * size + 1)
    x, y, j = np.array([[p["x"], p["height"], p["idx"]] for p in peaks if p["height"] > 190]).T
    j = j.astype(int)
    x -= 523.0
    f = []
    for order0 in range(49, 62):
        orders = order0 - np.arange(count)
        arr = np.zeros((count, size))
        for i, m in enumerate(orders):
            b = np.rint((lines * m - center) / step).astype(int) + h
            arr[i, b[(b >= 0) & (b < size)]] = 1.0
        arr = gaussian_filter1d(arr, 2.5, axis=1)
        f.append(rfft(arr, L, axis=1))
    F = np.array(f)
    rows = []
    for slope in np.r_[-np.arange(4.45, 5.53, 0.025), np.arange(4.45, 5.53, 0.025)]:
        arr = np.zeros((count, size))
        b = np.rint(x * slope / step).astype(int) + h
        arr[j, b] = np.clip(np.log10(y) - 1.65, 0.75, 2.6)
        arr /= np.maximum(arr.sum(axis=1)[:, None], 5.0) ** 0.5
        H = rfft(arr, L, axis=1)
        cc = irfft(np.sum(F * H[None, :, :].conj(), axis=1), L, axis=1)
        cc = np.concatenate([cc[:, -1800:], cc[:, :1801]], axis=1)
        # Remove local density of line identifications as a nuisance.
        diff = cc - gaussian_filter1d(cc, 33, axis=1)
        for l, c in enumerate(diff):
            p = c.argmax()
            rows.append((c[p] / np.std(c), 49 + l, center + (p - 1800) * step, slope))
    rows.sort(reverse=True)
    return rows


def design(u, v, deg=4):
    u, v = np.broadcast_arrays(u, v)
    return np.stack([u ** a * v ** (d - a) for d in range(deg + 1) for a in range(d + 1)], axis=-1)


def solution(peaks, global_check=False, base=55, zero=356515.0, slope=4.960, min_lines=160):
    # Offsets in this seed come from the broad maximum of seed() and the
    # residual modes in broad CCD zones. Refine using unsaturated lines only.
    if global_check:
        z = seed(peaks)[0]
        assert z[1] == 55 and z[3] > 0 and abs(z[2] - 356515) < 150
    x, j, h, s = np.array(
        [[q["x"] - 523, q["idx"], q["height"], int(q["saturated"])] for q in peaks]
    ).T
    m = base - j
    atlas = np.loadtxt("raw/thar_uves.dat")[:, 1]
    L = zero + slope * x - 0.00032 * x * x - 0.10 * j * j - 0.45 * j + 0.0014 * x * j
    M = design(x / 512, (j - 7) / 7)
    for k, width in enumerate(
        [16, 12, 10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1.2, 1.0, 0.8, 0.65, 0.55, 0.5, 0.5]
    ):
        ns = 6 if k < 4 else 10 if k < 9 else 15
        B = M[:, :ns]
        for _ in range(10):
            dist = L / m
            i = np.searchsorted(atlas, dist).clip(1, len(atlas) - 1)
            near = i - ((dist - atlas[i - 1]) < (atlas[i] - dist)).astype(int)
            r = m * atlas[near] - L
            use = (abs(r) < 2 * width) & (s == 0) & (h > 130)
            wt = (
                np.sqrt(np.maximum(0.0, np.log10(h) - 1.99))
                * np.exp(-0.25 * (r / width) ** 2)
                * use
            )
            b = np.linalg.lstsq(wt[:, None] * B, wt * r, rcond=None)[0]
            L += B @ b
    co = np.linalg.lstsq(M, L, rcond=None)[0]
    assert use.sum() > min_lines, (base, use.sum())
    check = np.zeros(len(j)) + np.nan
    for o in np.unique(j):
        keep = use & (j != o)
        z = np.linalg.lstsq(M[keep] * wt[keep, None], (m * atlas[near] * wt)[keep], rcond=None)[0]
        check[j == o] = (M @ z - m * atlas[near])[j == o]
    for i, p in enumerate(peaks):
        p.update(
            order=int(m[i]),
            wave=L[i] / m[i],
            nearest=atlas[near[i]],
            selected=bool(use[i]),
            velocity_residual=-r[i] / L[i] * C,
            out_of_order=check[i] / L[i] * C,
        )
    print(
        "arc",
        use.sum(),
        "rms",
        np.std(r[use] / L[use] * C),
        "leave order out",
        np.std(check[use] / L[use] * C),
    )
    return co


def waves(co, x, j, base=55):
    return (design((x - 523.0) / 512.0, (j - 7) / 7) @ co) / (base - j)


def skyorder(img, center):
    # Subtract the sky at the same column from both sides of the trace.
    z = stripe(img, center, np.r_[-13:-7, 8:14])
    return np.median(z, axis=0)


def extract_order(y, flat, img):
    # Exclude flat-field defects. For red-region fringing use a low-order
    # blaze removal. The scale is in ADU per illuminated pixel.
    rows = np.arange(-15, 16.0)
    f = stripe(flat, y, rows)
    z = stripe(img, y, rows)
    sky = skyorder(img, y)
    blaze = np.median(f, axis=0)
    good = (blaze > 0.58 * median_filter(blaze, 65)) & (np.min(f[10:21], axis=0) > 0.65 * blaze)
    work = (z - sky[None, :]) / np.maximum(f, 50.0) * np.median(blaze)
    # Fit the trace on small column bins to accommodate atmospheric dispersion.
    bins = []
    for indices in np.array_split(np.arange(len(X)), 16):
        section = np.nanmedian(work[:, indices], axis=1)
        ref = abs(rows) < 8
        fit = section[ref]
        if fit.max() < 6:
            continue
        c = rows[ref][fit.argmax()]
        u = abs(rows - c) <= 3.0
        if abs(c) >= 6:
            continue
        zz = section[u].clip(0)
        center = (rows[u] @ zz) / zz.sum()
        width = np.sqrt(((rows[u] - center) ** 2 @ zz) / zz.sum())
        bins.append((np.mean(Z[indices]), center, width))
    if len(bins) < 5:
        return (
            dict(shift=np.nan, shift_range=np.nan, sigma=np.nan, good=0, signal=0, snr=0),
            np.zeros((7, len(X))),
        )
    bx, bc, bw = np.array(bins).T
    coef, res, ok = robustpoly(bx, bc, 2, 0.34)
    corr = np.polyval(coef, Z)
    sigma = np.clip(np.median(bw[ok]), 0.66, 2.3)
    offset = rows[:, None] - corr[None, :]
    profile = np.exp(-0.5 * (offset / sigma) ** 2)
    profile[abs(offset) > 4.0] = 0.0
    profile /= profile.sum(axis=0)
    okmask = (np.abs(offset) < 3.8) & (f > 0.70 * blaze)
    inv = 1.0 / (40.0 + np.maximum(sky, 0.0) + np.maximum(z, 0.0) * 0.75)
    # Reject cosmic rays iteratively using the profile residual. Keep a
    # separate aperture estimate for tests of sensitivity to the weights.
    for _ in range(3):
        iv = inv * okmask
        den = (iv * profile ** 2).sum(axis=0)
        flux = (iv * profile * work).sum(axis=0) / den.clip(1.0e-12)
        delta = work - flux * profile
        test = np.sqrt(np.maximum(1 / inv, 1.0) + (0.14 * flux * profile) ** 2)
        okmask &= np.abs(delta) < 5.5 * test
    valid = (
        good
        & (okmask.sum(axis=0) > 3)
        & (den > 0)
        & (abs(corr) < 5.0)
        & (sky < np.median(sky) + np.maximum(80.0, np.median(np.maximum(z, 0)) * 3))
    )
    error = 1 / np.sqrt(den.clip(1.0e-12))
    aperture = np.sum(np.where(abs(offset) <= 3.1, work, 0.0), axis=0)
    return (
        dict(
            shift=np.median(corr),
            shift_range=np.ptp(corr),
            sigma=sigma,
            good=int(valid.sum()),
            signal=np.median(flux[valid]),
            snr=np.median(flux[valid] / error[valid]),
        ),
        np.stack([flux, error, valid, aperture, sky, corr, blaze]),
    )


def run():
    tr, flat = traces()
    arc = arcpeaks(tr)
    co = solution(arc, global_check=True)
    save("results/hires_arc.csv", arc)
    wave = waves(co, X[None, :], np.arange(len(tr))[:, None])
    meta = []
    extracts = []
    orders = []
    for k in STAR:
        im, h = frame(k)
        r = next(
            a
            for a in read("raw/hires_night.csv")
            if a["koaid"][12:17] == ("35868" if k == "target" else k)
        )
        pos = SkyCoord(float(r["ra"]) * u.deg, float(r["dec"]) * u.deg)
        t = Time(
            float(r["mjd"]) + float(r["elaptime"]) / 172800.0,
            format="mjd",
            scale="utc",
            location=OBS,
        )
        bc = pos.radial_velocity_correction(obstime=t).to_value("km/s")
        meta.append(
            dict(
                key=k,
                object=r["object"],
                koaid=r["koaid"],
                exposure=r["elaptime"],
                mjd_mid=t.mjd,
                bjd_tdb=(t.tdb + t.light_travel_time(pos)).jd,
                bc_kms=bc,
                airmass=h.get("AIRMASS"),
                ra=r["ra"],
                dec=r["dec"],
            )
        )
        blocks = []
        print("star", k, r["object"], bc, flush=True)
        for j, y in enumerate(tr):
            z, data = extract_order(y, flat, im)
            orders.append(dict(key=k, j=j, order=55 - j, lo=wave[j].min(), hi=wave[j].max(), **z))
            blocks.append(data)
        extracts.append(blocks)
        print("order SNR", np.round([a["snr"] for a in orders[-15:]], 1))
    save("results/hires_stars.csv", meta)
    save("results/hires_orders.csv", orders)
    np.savez_compressed(
        "scratch/hires_spectra.npz", wave=wave, traces=tr, coeff=co, star=np.stack(extracts)
    )


if __name__ == "__main__":
    run()
