"""Direct differential-velocity experiments on pre-upgrade CRIRES cuts.

Cross-correlate separate stars on adjacent slit traces or exactly repeated
spectral settings of GJ 1048 B. All quoted shifts are component 2 minus 1.
The natural velocity window here is for measuring *differences*.
"""
import numpy as np

from atmosphere import C, gfilter
from inventory import save
from legacy_rv import peak, samples


def highpass(x, f, w, small, big):
    dx = np.median(np.diff(x))

    def smooth(s):
        W = gfilter(w, s / dx)
        return gfilter(w * f, s / dx) / np.maximum(1.0e-9, W), W

    a, wt = smooth(small)
    b, n = smooth(big)
    return (a / np.clip(b, 0.5, 2.0) - 1.0), np.where((wt > 0.4) & (n > 0.38), wt, 0.0)


def compare(first, last, shift, cut=0.90, smooth=7.0, width=70.0, omit=None):
    arrays = []
    for k, data in [first, last]:
        w, f, e, ok, T, dv = data
        x = C * np.log(w) + C * np.log1p(k["bary_kms"] / C)
        f = f / np.maximum(T, 0.25)
        use = ok.astype(bool) & (T > cut) & (abs(dv) < 0.026) & (e < 0.30)
        use &= abs(f - 1) < np.maximum(0.48, 5.0 * e)
        if use.sum() < 170:
            return
        inv = use / (e ** 2 + (0.04 + 0.2 * (1.0 - T)) ** 2)
        u, v = highpass(x, f, inv / np.median(inv[use]), smooth, width)
        arrays.append((x, u, v))
    x = np.arange(max(r[0][0] for r in arrays) + 40, min(r[0][-1] for r in arrays) - 40, 2.0)
    z1 = x[:, None] - 0.5 * shift
    z2 = x[:, None] + 0.5 * shift

    def interp(arr, z):
        xx, y, w = arr
        return np.interp(z, xx, y), np.interp(z, xx, w)

    a, wa = interp(arrays[0], z1)
    b, wb = interp(arrays[1], z2)
    w = np.sqrt(wa * wb)
    if omit is not None:
        w[np.array_split(np.arange(len(x)), 8)[omit]] = 0.0
    norm = w.sum(0).clip(1.0e-12)
    a -= (w * a).sum(0) / norm
    b -= (w * b).sum(0) / norm
    ab = (w * a * b).sum(0)
    return ab / np.sqrt(np.maximum(1.0e-18, (w * a * a).sum(0) * (w * b * b).sum(0)))


def differential():
    rows = []
    for system in ["indi", "gj"]:
        old = {}
        for k, data in samples(system):
            chip = k["chip"]
            if system == "indi":
                label = k["key"]
                isfirst = k["component"] == "Ba"
            else:
                label = "2009-09-10 minus 02"
                if k["key"] not in ["2009-09-02", "2009-09-10"] or chip != 3:
                    continue
                isfirst = k["key"] == "2009-09-02"
            key = (label, chip, k["extraction"], k["subset"])
            if isfirst:
                old[key] = k, data
                continue
            if key not in old:
                continue
            v = np.arange(-48.0, 48.1, 0.5)
            for smooth, trans in [(7.0, 0.90), (4.0, 0.90), (11.0, 0.90), (7.0, 0.97), (7.0, 0.80)]:
                q = compare(old[key], (k, data), v, trans, smooth)
                if q is None:
                    continue
                r = peak(v, q, 24.0)
                jack = []
                if (
                    k["subset"] == "all"
                    and k["extraction"] == "main"
                    and smooth == 7.0
                    and trans == 0.90
                ):
                    for a in range(8):
                        y = compare(old[key], (k, data), v, trans, smooth, omit=a)
                        jack.append(peak(v, y, 24.0)["best_kms"])
                rows.append(
                    dict(
                        system=system,
                        key=label,
                        chip=chip,
                        extraction=k["extraction"],
                        subset=k["subset"],
                        smoothing_kms=smooth,
                        threshold=trans,
                        **r,
                        omit_min=min(jack) if jack else "",
                        omit_max=max(jack) if jack else ""
                    )
                )
    save("results/jband_differential.csv", rows)


def indi_compare():
    import pandas as pd
    from astropy.time import Time

    from indi import Model, data, relative
    from orbits import YR, projected

    d = pd.read_csv("results/jband_peaks.csv", dtype={"key": str})
    f = d[(d.component.isin(["Ba", "Bb"])) & (d.key == "1299.404")]
    epoch = pd.read_csv("results/indi_epochs.csv")
    p = Model(*data(epoch)).fit().p
    meta = pd.read_csv("input/indi_crires.csv")
    bjd = meta[meta.lambda_nm > 1290].bjd_tdb.mean()
    year = Time(bjd, format="jd", scale="tdb").tcb.jyear
    pos = relative(p, np.array([year]))[:, 0]
    rv, K = projected(p[9:13], np.array([(year - p[2]) * YR]), p[0] * YR, p[1], 0.0, p[8])
    predictions = dict(
        bjd_tdb=bjd,
        binary_abs_dv=abs(rv[0]),
        binary_K=K,
        sep_mas=np.linalg.norm(pos),
        pa_deg=np.degrees(np.arctan2(*pos)) % 360,
    )
    rows = []
    for (method, sub, vs, cut), g in f.groupby(["extraction", "subset", "vsini", "transmit"]):
        a, b = (g[g.component == c].iloc[0] for c in ["Ba", "Bb"])
        rows.append(
            dict(
                **predictions,
                method=method,
                subset=sub,
                vsini=vs,
                threshold=cut,
                Ba=a.best_kms,
                Bb=b.best_kms,
                Bb_minus_Ba=b.best_kms - a.best_kms,
                center=(a.best_kms + p[3] * b.best_kms) / (1.0 + p[3])
            )
        )
    save("results/indi_jband.csv", rows)


if __name__ == "__main__":
    indi_compare()
    differential()
