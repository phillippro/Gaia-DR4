"""Relative velocities from public combined-nod CRIRES+ H-band products.

Velocity extraction never sees a numerical value from the published RV series.
Each validation spectrum is excluded from its own reference. The two additional
nights never enter any template. Positive signals are redward.
"""
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

from atmosphere import C, gfilter
from calibrate import HOT

ROOT = "results/"


def get():
    headers = pd.read_csv("input/crires_headers.csv")
    t = pd.read_csv(ROOT + "crires_telluric.csv")
    v = np.load("scratch/calibrated.npy")
    assert len(headers) + len(HOT) == len(v)
    return headers, t[t.source >= 0].set_index(["h", "source"]), v[len(HOT) :]


def smooth(v, iv, sig):
    den = gfilter(iv, sig)
    return gfilter(v * iv, sig) / np.maximum(den, 1.0e-9)


def source(w, y, s, ok, trans, dv, berv, lo=0.84, max_deriv=0.09):
    valid = (ok > 0) & (trans > lo) & (abs(dv) < max_deriv)
    if valid.sum() < 250:
        return None
    # Convert topocentric to barycentric. The log term also applies to the
    # barycentric correction provided as a multiplicative velocity correction.
    x = C * np.log(w) + C * np.log1p(berv / C)
    flux = y / np.maximum(0.25, trans)
    err = np.hypot(s / np.maximum(0.25, trans), 0.012 + 0.20 * abs(1 - trans))
    iv = valid / err ** 2
    cont = smooth(flux, iv, 42.0)
    keep = (cont > 0.4) & (cont < 2.0) & (flux > 0) & (flux < 2.0)
    iv = iv * keep * np.clip(cont, 0.5, 1.75) ** 2
    a = flux / np.maximum(0.4, cont) - 1
    a = np.where(iv > 0, a, 0.0)
    return x, a, iv


def resample(spec, grid, vel):
    x, a, w = spec
    f = lambda val: np.interp(grid + vel, x, val, left=0.0, right=0.0)
    return f(a * w), f(w)


def accumulate(data, grid, rv, train):
    flux = []
    weights = []
    for i, spec in enumerate(data):
        if spec is None or not train[i]:
            flux.append(np.zeros_like(grid))
            weights.append(np.zeros_like(grid))
        else:
            b, w = resample(spec, grid, rv[i])
            flux.append(b)
            weights.append(w)
    # Clip bad pixels against the initial template without removing any dates.
    w = np.array(weights)
    a = np.array(flux) / np.maximum(w, 0.0001)
    mean = (a * w).sum(0) / np.maximum(w.sum(0), 0.0001)
    keep = abs(a - mean) * np.sqrt(w) < 4.0
    w *= keep
    return a * w, w


def match(x, y, iv, grid, z, w, sigma=1.9, prior=0.0):
    # Smooth slightly to suppress derivative noise in the many weak lines.
    wt = gfilter(w, sigma)
    tr = gfilter(z, sigma) / np.maximum(wt, 1.0)
    fun = CubicSpline(grid, tr)
    dv = prior
    for j in range(4):
        xx = x - dv
        n = np.interp(xx, grid, wt, left=0.0, right=0.0)
        t = fun(xx)
        v = iv / (1 + iv / np.maximum(n, 0.001))
        v *= (n > max(30.0, np.median(wt) * 0.1)) & (iv > 0)
        if (v > 0).sum() < 100:
            return None
        dx = fun(xx, 1)
        # Remove residual differences in local continuum and depth.
        X = np.column_stack([np.ones(len(y)), t, -dx])
        v = v / (1.0 + ((y - t) * np.sqrt(v) / 4.0) ** 2)
        A = X.T * v
        cov = np.linalg.inv(A @ X)
        fit = cov @ (A @ y)
        if abs(fit[1]) < 0.05:
            return None
        change = fit[2] / np.clip(fit[1], 0.65, 1.35)
        dv += np.clip(change, -1.5, 1.5)
        if abs(change) < 0.001:
            break
    noise = np.sqrt(cov[2, 2])
    res = y - fit[0] - t * fit[1] - fit[2] * X[:, 2]
    return dict(
        shift=dv,
        shift_err=noise,
        amp=fit[1],
        scatter=np.sqrt(np.average(res ** 2, weights=v)),
        pixels=int((v > 0).sum()),
    )


def segments(d, t, a, rv, lo=0.84, sigma=1.8, use_published_only=True):
    train = d.published.to_numpy() if use_published_only else d.pix_snr.values > 6
    out = []
    for h in range(a.shape[1]):
        data = [source(*q, v, lo=lo) if q[0, 0] > 0 else None for q, v in zip(a[:, h], d.bary_kms)]
        mid = np.median([z[0][0] for z in data if z is not None])
        grid = np.arange(mid - 100.0, mid + 2220.0, 1.0)
        z, w = accumulate(data, grid, rv, train)
        ztot = z.sum(0)
        wtot = w.sum(0)
        for i, s in enumerate(data):
            if s is None:
                continue
            m = match(*s, grid, ztot - z[i], wtot - w[i], sigma, rv[i])
            if m is None:
                continue
            cal = t.loc[h, i]
            # Propagate a separate zero-point error contribution for each chip.
            out.append(
                dict(
                    index=i,
                    h=h,
                    o=h // 3 + 2,
                    det=h % 3 + 1,
                    **m,
                    cal_se=cal.shift_se,
                    cal_slope_se=cal.slope_se,
                    cal_offset=cal["shift"],
                    cal_water=cal.scale_water,
                    snr=cal.snr
                )
            )
    return pd.DataFrame(out)


def estimate(q, n, max_wave=0.70, scale=0.55, omit=(), fitoffset=False):
    table = q[
        (q.amp > 0.35)
        & (q.amp < 1.8)
        & (q.cal_se < max_wave)
        & (q.shift_err < 2.0)
        & (~q.h.isin(omit))
    ].copy()
    table["s"] = np.hypot(table.shift_err, scale * table.cal_se)
    w = np.zeros((n, 21))
    x = np.zeros_like(w)
    w[table["index"], table.h] = table.s ** -2
    x[table["index"], table.h] = table["shift"]
    b = np.zeros(21)
    r = np.zeros(n)

    def mean(v, g, axis):
        return np.sum(v * g, axis=axis) / np.maximum(np.sum(g, axis=axis), 1.0e-9)

    for j in range(8):
        v = w / (1 + (w * (x - b - r[:, None]) ** 2) / 9.0)
        r = mean(x - b, v, 1)
        if fitoffset:
            b = mean(x - r[:, None], v, 0)
            b -= np.average(b, weights=v.sum(0))
    cnt = (v > 0).sum(1)
    err = np.maximum(v.sum(1), 1.0e-10) ** -0.5
    chi = np.sum((x - b - r[:, None]) ** 2 * v, axis=1) / np.maximum(1, cnt - 1)
    r[cnt < 3] = np.nan
    err[cnt < 3] = np.nan
    return r, err, chi, cnt


def check(d, q, label="standard", **opts):
    v, e, chi, n = estimate(q, len(d), **opts)
    err = np.sqrt(chi.clip(1)) * e
    target = d.signal.values / 1.0e3
    good = np.isfinite(target + v)
    zero = np.nanmedian(v - target)
    res = v - target - zero
    slope = np.polyfit(target[good], v[good], 1)[0]
    corr = np.corrcoef(target[good], v[good])[0, 1]
    row = dict(
        model=label,
        n=int(good.sum()),
        zero_ms=1000 * zero,
        rms_ms=1.0e3 * np.nanmean(res ** 2) ** 0.5,
        mad_ms=1482.6 * np.nanmedian(abs(res)),
        correlation=corr,
        slope=slope,
    )
    out = d[["date", "bjd_tdb", "published", "signal", "error", "pix_snr"]].copy()
    out["raw_ms"] = 1.0e3 * v
    out["relative_ms"] = 1.0e3 * (v - zero)
    out["internal_ms"] = 1.0e3 * err
    out["residual_ms"] = res * 1.0e3
    out["reduced_chi2"] = chi
    out["chips"] = n
    out["model"] = label
    for i in d.index[~d.published]:
        row["mjd" + str(int(d.obs_mjd.iloc[i]))] = out.relative_ms.iloc[i]
    print(
        label,
        *(round(row[k], 3) for k in ["rms_ms", "mad_ms", "correlation", "slope", "mjd61028"]),
        flush=True
    )
    return row, out


def initial():
    d, t, a = get()
    base = segments(d, t, a, np.zeros(len(d)))
    base.to_csv(ROOT + "cd_segments.csv", index=False)
    row, out = check(d, base)
    out.to_csv(ROOT + "cd_trial.csv", index=False)
    print(
        out[["date", "signal", "relative_ms", "internal_ms", "residual_ms", "chips"]]
        .round(1)
        .to_string(index=False)
    )


if __name__ == "__main__":
    initial()
